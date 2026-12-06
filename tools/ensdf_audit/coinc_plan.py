#!/usr/bin/env python3
"""Regenerate SandiaDecay gamma-gamma coincidence lists from ENSDF decay datasets, as an xmledit plan.

The <coincidentGamma> lists date from a 2019 import.  Many are incomplete (Hf-181's 133.02 keV line, 43 % per
decay, has none, so its 133-482 keV cascade is never summed) and some are wrong (Hf-181 345.93 -> 136.26 keV
is 0.0019 where the 136.26 keV level's balance gives 0.36; several Ir-192 EC links exceed 1).  For each
transition with an ENSDF decay dataset this script:

1. assigns the library gammas to ENSDF placements (ensdfaudit.placement: energy, then intensity per parent
   decay, so a mode SandiaDecay splits by child isomer is compared on the same footing);
2. recomputes every list in the library's convention with coinc.regenerate(): the following-direction
   P(partner | this gamma), ICC-aware (ENSDF CC, else GEANT4's), including indirect cascades, isomers
   treated as prompt, links below 1e-6 dropped.  Topology is ENSDF's; photon intensities are the library's,
   scaled to ENSDF's per-decay-mode basis (evaluated lines the library lacks keep ENSDF's flux);
3. writes one replace_coinc_list op per gamma whose list changes, asserting the current list, plus a set_id
   op for every partner that has no id yet.

A link is only recomputed when ENSDF places both gammas.  A link involving a gamma ENSDF does not place (or
an uncertain or ambiguous placement, an E0 record, or a non-gamma partner) is kept with its current value, as is the
whole list of such a gamma, unless it is broken: a partner id that names no product, or a link to or from a
verified E0 record (which emits no photon), is dropped; a value above 1 (which no probability can be) is
recomputed from the enricher's level scheme (fl/tl, library intensities, conversion coefficients), or dropped
when the two gammas are not both placed in one cascade.

The new lists carry no a2/a4: run tools/cascade_enrich/enrich_cascade_data on the edited file to add them
(twice, to confirm idempotence), then regenerate the minimized files.

Usage:
  coinc_plan.py <ensdf zip|dir> <sandia.decay.xml> <plan.json> [--parents FILE|all] [--report links.tsv]
                [--evaluable gammas.tsv] [--apply out.xml]
--parents names a file of parent symbols (whitespace separated; default config/common_nuclides.txt).
--evaluable lists the gammas whose links this script recomputes (parent, child, mode, energy text, occurrence among
the transition's gammas of that energy text): a link between two of them is ENSDF's, whatever the edges a later
enrichment gives the records (a line ENSDF places twice gets one edge, but links from both placements).
"""

import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ensdfaudit import coinc, g4, placement, scheme, sdxml, xmledit, zipindex  # noqa: E402

DEFAULT_PARENTS = os.path.join(HERE, 'config', 'common_nuclides.txt')
DEFAULT_G4 = os.environ.get('G4LEVELGAMMADATA',
                            '/Users/wcjohns/install/GEANT4-11.4.0/share/Geant4/data/PhotonEvaporation6.1.2')
THRESHOLD = 1e-6
SAME_REL = 0.005    # a link within 0.5 % of the regenerated value keeps its current text
MAX_P = 1.0005      # a kept link above this is not a probability: dropped
# Lines a decay data set places with no intensity, given their Adopted Levels share of their level's decay (gamma RI
# per level there): with no flux the level's measured lines look like its whole decay.  La-132 (4.8 h): the 1944.4 keV
# level emits 816.6 keV (no RI) besides 912.50 and 1479.7 keV, Adopted Levels 100 : 7 : 4; links to 912.5 / 1479.7 keV
# came out 0.783 / 0.215, about 8x (fifth review).  Giving every such line the flux ENSDF's level balance leaves changed
# 710 lists in 64 parents and is a separate review.  transition key -> {ENSDF energy: {ENSDF energy: adopted RI}}.
ADOPTED_SHARES = {
  ('La132', 'Ba132', 'ec'): {'816.6': {'816.6': 100.0, '912.50': 7.0, '1479.7': 4.0}},
}


def fmt(p):
  return '%.6g' % p


class _Comp:
  """What coinc.regenerate() needs of a compare.TransitionComparison."""

  class Row:
    def __init__(self, lg, p):
      self.lg, self.p = lg, p

  def __init__(self, tr, sch, results):
    self.tr, self.scheme = tr, sch
    self.rows = [self.Row(r.lg, r.p) for r in results if r.p is not None]


def g4_alpha(levels):
  def fallback(energy, ei, ef):
    best = None
    for lv in (levels or {}).values():
      if abs(lv.energy - ei) > 1.5:
        continue
      for (fi, eg, ri, mult, mix, icc) in lv.gammas:
        d = abs(eg - energy)
        # Never a photon-free edge's sentinel: multiplying a photon line by it swallows the level's flux.
        if d < 0.6 and not placement.g4_is_e0(eg, mult, icc) and (best is None or d < best[0]):
          best = (d, icc)
    return best[1] if best else None
  return fallback


def is_e0(g):
  """A photon-free record: verified E0, or GEANT4's ICC sentinel above 100 keV or with code 1 (CeeLo's
  convention; below 100 keV real E3/M4 coefficients exceed 1e4)."""
  return g.a.get('e0Verified') in ('1', 'true') or (
    (g.icc or 0.0) >= 1e4 and (g.energy > 100.0 or g.a.get('mult') == '1'))


class Topology:
  """The enricher's level scheme of one transition: each gamma's GEANT4 edge (fl/tl), with the library's
  intensities and conversion coefficients.  Used for a link ENSDF cannot evaluate whose stored value is not
  a probability."""

  def __init__(self, tr):
    self.edges = collections.defaultdict(list)    # from level -> [(to level, transition intensity)]
    self.out = collections.defaultdict(float)
    for g in tr.gammas:
      if g.fl is None or g.tl is None or g.tl >= g.fl or g.intensity <= 0:
        continue
      T = g.intensity if is_e0(g) else g.intensity * (1.0 + (g.icc or 0.0))
      self.out[g.fl] += T
      self.edges[g.fl].append((g.tl, T))
    self.memo = {}

  def reach(self, level, target):
    """Probability that a cascade from `level` passes through `target` (levels are numbered upwards)."""
    if level == target:
      return 1.0
    if level < target or self.out[level] <= 0:
      return 0.0
    key = (level, target)
    if key not in self.memo:
      self.memo[key] = sum(T / self.out[level] * self.reach(to, target) for to, T in self.edges[level])
    return self.memo[key]

  def following(self, gi, gj):
    """P(gj's photon | gi), gj below gi; None when the two are not both placed."""
    if gi.tl is None or gj.fl is None or is_e0(gj) or self.out[gj.fl] <= 0:
      return None
    return self.reach(gi.tl, gj.fl) * gj.intensity / self.out[gj.fl]


def plan_transition(tr, sch, levels, ops, report, counts, evaluated=None):
  """Ops for one transition.  With no ENSDF scheme (sch None) only broken links are dropped.  `evaluated`, if a
  list, gets (parent, child, mode, energy text, occurrence) of every gamma whose links are recomputed."""
  if sch is None:
    lists, evaluable = {}, set()
  else:
    results = placement.place(tr.gammas, sch, levels, tr.br or 1.0)
    extra = {}
    for etext, shares in ADOPTED_SHARES.get(tuple(tr.key), {}).items():
      p = [q for q in sch.placements if q.g.e.text == etext and q.lvl_i is not None and q.lvl_f is not None]
      assert len(p) == 1 and p[0].transition is None and not p[0].photon, (tr.key, etext)
      others = [q for q in sch.placements if q.lvl_i is p[0].lvl_i and q is not p[0]]
      assert sorted(q.g.e.text for q in others) == sorted(k for k in shares if k != etext), (tr.key, etext)
      assert all(q.transition for q in others), (tr.key, etext)
      extra[id(p[0])] = sum(q.transition for q in others) * shares[etext] / sum(shares[q.g.e.text] for q in others)
    lists, _ = coinc.regenerate(_Comp(tr, sch, results), threshold=THRESHOLD,
                                lib_scale=(tr.br or 1.0) / (sch.ds.BR or 1.0), extra_transition=extra)
    # Gammas whose links can be evaluated: placed by ENSDF (not uncertain or ambiguous), emitting photons.
    evaluable = {id(r.lg) for r in results
                 if r.p is not None and r.p.lvl_i is not None and r.p.lvl_f is not None
                 and r.p.g.q not in '?S' and not r.p.ambiguous and not is_e0(r.lg)}
  by_id = tr.by_id()
  key = [tr.parent, tr.child, tr.mode]
  occ, occ_of = collections.Counter(), {}
  for g in tr.gammas:
    occ_of[id(g)] = occ[g.a['energy']]
    occ[g.a['energy']] += 1
  if evaluated is not None:
    evaluated.extend((tr.parent, tr.child, tr.mode, g.a['energy'], occ_of[id(g)])
                     for g in tr.gammas if id(g) in evaluable)

  def select(g):
    op = {'energy': g.a['energy']}
    if g.id is not None:
      op['id'] = g.id
    else:
      op['occurrence'] = occ_of[id(g)]
    return op

  used = set()           # integer ids in use or referenced (a few old ids are not integers)
  for p in tr.products:
    for t in ([p.id] if p.id is not None else []) + [c['id'] for c in p.coinc]:
      if t.isdigit():
        used.add(int(t))
  new_ids = {}

  def id_for(g):
    if g.id is not None:
      return g.id
    if id(g) not in new_ids:
      nid = str(max(used | {int(x) for x in new_ids.values()} | {-1}) + 1)
      new_ids[id(g)] = nid
      ops.append(dict(op='set_id', tr=key, new=nid, why='coincidence partner needs an id',
                      **select(g)))
      counts['ids assigned'] += 1
    return new_ids[id(g)]

  def photon_free(x):
    return x.a.get('e0Verified') in ('1', 'true')

  topology = Topology(tr)

  def kept(g, cid, ctext, links, rows):
    """Keep a link ENSDF cannot evaluate, unless it is broken: a partner id that names no product or emits
    no photon (a verified E0) is dropped; a value above 1 (2019-import errors such as Ga-72 402.0 ->
    2940.2 keV at 1.23) is recomputed from the enricher's level scheme, or dropped if it cannot be."""
    partner = by_id.get(cid)
    if partner is None:
      rows.append((None, ctext, None, 'dropped-dangling', cid))
    elif photon_free(partner):
      rows.append((partner, ctext, None, 'dropped-e0', cid))
    elif float(ctext) > MAX_P:
      P = topology.following(g, partner) if partner.kind == 'gamma' else None
      if P is not None and P >= THRESHOLD:
        links.append([cid, fmt(P)])
        rows.append((partner, ctext, fmt(P), 'recomputed-from-levels', cid))
      else:
        rows.append((partner, ctext, None, 'dropped-impossible', cid))
    else:
      links.append([cid, ctext])

  for g in tr.gammas:
    old = [(c['id'], c['intensity']) for c in g.coinc]
    links, rows = [], []
    if id(g) not in evaluable:
      counts['lists kept: gamma not evaluable'] += bool(old)
      for cid, ctext in old:
        if photon_free(g):       # no photon, so no list
          rows.append((by_id.get(cid), ctext, None, 'dropped-e0', cid))
        else:
          kept(g, cid, ctext, links, rows)
      if rows:
        ops.append(dict(op='replace_coinc_list', tr=key, links=links, old=[list(x) for x in old],
                        why='dropped links to no product or above 1 (coinc_plan.py)', **select(g)))
        counts['lists replaced'] += 1
      for partner, prev, ptext, how, cid in rows:
        counts['links ' + how] += 1
        report.append((tr.parent, tr.child, tr.mode, g.a['energy'], g.a.get('intensity', ''),
                       partner.a['energy'] if partner is not None else '?' + cid, prev or '', ptext or '', how, ''))
      continue
    regen = {id(x): P for x, P in lists.get(id(g), []) if id(x) in evaluable}
    listed = set()
    for cid, ctext in old:          # current links, in their current order
      partner = by_id.get(cid)
      if partner is None or partner.kind != 'gamma' or id(partner) not in evaluable:
        kept(g, cid, ctext, links, rows)   # ENSDF cannot evaluate this link
        continue
      listed.add(id(partner))
      P = regen.get(id(partner))
      if P is None:
        rows.append((partner, ctext, None, 'removed', cid))
        continue
      if abs(P - float(ctext)) <= SAME_REL * max(P, float(ctext)) and float(ctext) <= 1.0:
        links.append([cid, ctext])
        rows.append((partner, ctext, ctext, 'same', cid))
      else:
        links.append([cid, fmt(P)])
        rows.append((partner, ctext, fmt(P), 'changed', cid))
    for x in sorted((x for x in tr.gammas if id(x) in regen and id(x) not in listed), key=lambda x: x.energy):
      links.append([id_for(x), fmt(regen[id(x)])])
      rows.append((x, None, fmt(regen[id(x)]), 'added', None))
    if any(how != 'same' for _, _, _, how, _ in rows):
      ops.append(dict(op='replace_coinc_list', tr=key, links=links, old=[list(x) for x in old],
                      why='regenerated from ENSDF placements (coinc_plan.py)', **select(g)))
      counts['lists replaced'] += 1
    for partner, prev, ptext, how, cid in rows:
      counts['links ' + how] += 1
      if how == 'same':
        continue
      adjacent = (partner is not None and g.tl is not None and partner.fl is not None
                  and g.tl == partner.fl)
      report.append((tr.parent, tr.child, tr.mode, g.a['energy'], g.a.get('intensity', ''),
                     partner.a['energy'] if partner is not None else '?' + cid, prev or '', ptext or '', how,
                     'adjacent' if adjacent else ''))


def main(argv):
  args = list(argv)
  opts = {}
  for flag in ('--parents', '--report', '--evaluable', '--apply', '--g4'):
    if flag in args:
      i = args.index(flag)
      opts[flag] = args[i + 1]
      del args[i:i + 2]
  if len(args) != 3:
    sys.exit(__doc__)
  ensdf_src, xml_path, plan_path = args
  parents = None
  if opts.get('--parents', DEFAULT_PARENTS) != 'all':
    with open(opts.get('--parents', DEFAULT_PARENTS)) as f:
      parents = set(t for ln in f for t in ln.split('#')[0].split())
  levels_dir = opts.get('--g4', DEFAULT_G4)
  idx = zipindex.Index(ensdf_src)
  lib = sdxml.Library(xml_path)
  keys = collections.Counter(t.key for t in lib.transitions)
  ops, report, counts, evaluated = [], [], collections.Counter(), []
  g4cache = {}
  for tr in lib.transitions:
    if (parents is not None and tr.parent not in parents) or len(tr.gammas) < 2:
      continue
    if keys[tr.key] != 1:
      counts['transitions skipped (duplicate)'] += 1
      continue
    if tr.parent not in lib.nuclides or tr.child not in lib.nuclides:
      counts['transitions with an unknown nuclide (broken links only)'] += 1
      plan_transition(tr, None, None, ops, report, counts, evaluated)
      continue
    pn, cn = lib.nuclides[tr.parent], lib.nuclides[tr.child]
    cza = (int(cn['atomicNumber']), int(cn['massNumber']))
    d = idx.find((int(pn['atomicNumber']), int(pn['massNumber'])), cza, tr.mode,
                 int(pn.get('isomerNumber', '0')), lib.half_life(tr.parent))
    if d is None:
      counts['transitions without a decay dataset (broken links only)'] += 1
      plan_transition(tr, None, None, ops, report, counts, evaluated)
      continue
    if cza not in g4cache:
      try:
        g4cache[cza] = g4.load(levels_dir, *cza)
      except OSError:
        g4cache[cza] = None
    levels = g4cache[cza]
    counts['transitions'] += 1
    plan_transition(tr, scheme.Scheme(d.ds, cza[1], alpha_fallback=g4_alpha(levels)), levels, ops, report,
                    counts, evaluated)
  with open(plan_path, 'w') as f:
    json.dump({'description': 'Coincidence lists regenerated from ENSDF decay-dataset placements '
                              '(%s); see coinc_plan.py' % os.path.basename(os.path.normpath(ensdf_src)),
               'ops': ops}, f, indent=0)
  if '--report' in opts:
    with open(opts['--report'], 'w') as f:
      f.write('parent\tchild\tmode\tgamma\tintensity\tpartner\told\tnew\tchange\tadjacent\n')
      for r in report:
        f.write('\t'.join(str(x) for x in r) + '\n')
  if '--evaluable' in opts:
    with open(opts['--evaluable'], 'w') as f:
      f.write('parent\tchild\tmode\tenergy\toccurrence\n')
      for r in evaluated:
        f.write('\t'.join(str(x) for x in r) + '\n')
  for k, v in sorted(counts.items()):
    print('  %7d  %s' % (v, k))
  print('wrote %d ops to %s' % (len(ops), plan_path))
  if '--apply' in opts:
    xmledit.apply_plans(xml_path, [plan_path], opts['--apply'])
    print('wrote', opts['--apply'])


if __name__ == '__main__':
  main(sys.argv[1:])
