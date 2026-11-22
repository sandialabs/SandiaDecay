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
whole list of such a gamma.  So the plan never drops information ENSDF cannot evaluate.

The new lists carry no a2/a4: run tools/cascade_enrich/enrich_cascade_data on the edited file to add them
(twice, to confirm idempotence), then regenerate the minimized files.

Usage:
  coinc_plan.py <ensdf zip|dir> <sandia.decay.xml> <plan.json> [--parents FILE|all] [--report links.tsv]
                [--apply out.xml]
--parents names a file of parent symbols (whitespace separated; default config/common_nuclides.txt).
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
        if d < 0.6 and (best is None or d < best[0]):
          best = (d, icc)
    return best[1] if best else None
  return fallback


def is_e0(g):
  """A photon-free record: verified E0, or GEANT4's ICC sentinel above 100 keV or with code 1 (CeeLo's
  convention; below 100 keV real E3/M4 coefficients exceed 1e4)."""
  return g.a.get('e0Verified') in ('1', 'true') or (
    (g.icc or 0.0) >= 1e4 and (g.energy > 100.0 or g.a.get('mult') == '1'))


def plan_transition(tr, sch, levels, ops, report, counts):
  results = placement.place(tr.gammas, sch, levels, tr.br or 1.0)
  lists, _ = coinc.regenerate(_Comp(tr, sch, results), threshold=THRESHOLD,
                              lib_scale=(tr.br or 1.0) / (sch.ds.BR or 1.0))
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

  for g in tr.gammas:
    old = [(c['id'], c['intensity']) for c in g.coinc]
    if id(g) not in evaluable:
      counts['lists kept: gamma not evaluable'] += bool(old)
      continue
    regen = {id(x): P for x, P in lists.get(id(g), []) if id(x) in evaluable}
    links, rows = [], []
    listed = set()
    for cid, ctext in old:          # current links, in their current order
      partner = by_id.get(cid)
      if partner is None or partner.kind != 'gamma' or id(partner) not in evaluable:
        links.append([cid, ctext])  # ENSDF cannot evaluate this link: keep it
        continue
      listed.add(id(partner))
      P = regen.get(id(partner))
      if P is None:
        rows.append((partner, ctext, None, 'removed'))
        continue
      if abs(P - float(ctext)) <= SAME_REL * max(P, float(ctext)):
        links.append([cid, ctext])
        rows.append((partner, ctext, ctext, 'same'))
      else:
        links.append([cid, fmt(P)])
        rows.append((partner, ctext, fmt(P), 'changed'))
    for x in sorted((x for x in tr.gammas if id(x) in regen and id(x) not in listed), key=lambda x: x.energy):
      links.append([id_for(x), fmt(regen[id(x)])])
      rows.append((x, None, fmt(regen[id(x)]), 'added'))
    if any(how != 'same' for _, _, _, how in rows):
      ops.append(dict(op='replace_coinc_list', tr=key, links=links, old=[list(x) for x in old],
                      why='regenerated from ENSDF placements (coinc_plan.py)', **select(g)))
      counts['lists replaced'] += 1
    for partner, prev, ptext, how in rows:
      counts['links ' + how] += 1
      if how == 'same':
        continue
      adjacent = g.tl is not None and partner.fl is not None and g.tl == partner.fl
      report.append((tr.parent, tr.child, tr.mode, g.a['energy'], g.a.get('intensity', ''),
                     partner.a['energy'], prev or '', ptext or '', how, 'adjacent' if adjacent else ''))


def main(argv):
  args = list(argv)
  opts = {}
  for flag in ('--parents', '--report', '--apply', '--g4'):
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
  ops, report, counts = [], [], collections.Counter()
  g4cache = {}
  for tr in lib.transitions:
    if (parents is not None and tr.parent not in parents) or len(tr.gammas) < 2:
      continue
    if keys[tr.key] != 1 or tr.parent not in lib.nuclides or tr.child not in lib.nuclides:
      counts['transitions skipped (duplicate or unknown nuclide)'] += 1
      continue
    pn, cn = lib.nuclides[tr.parent], lib.nuclides[tr.child]
    cza = (int(cn['atomicNumber']), int(cn['massNumber']))
    d = idx.find((int(pn['atomicNumber']), int(pn['massNumber'])), cza, tr.mode,
                 int(pn.get('isomerNumber', '0')), lib.half_life(tr.parent))
    if d is None:
      counts['transitions without a decay dataset'] += 1
      continue
    if cza not in g4cache:
      try:
        g4cache[cza] = g4.load(levels_dir, *cza)
      except OSError:
        g4cache[cza] = None
    levels = g4cache[cza]
    counts['transitions'] += 1
    plan_transition(tr, scheme.Scheme(d.ds, cza[1], alpha_fallback=g4_alpha(levels)), levels, ops, report,
                    counts)
  with open(plan_path, 'w') as f:
    json.dump({'description': 'Coincidence lists regenerated from ENSDF decay-dataset placements '
                              '(%s); see coinc_plan.py' % os.path.basename(os.path.normpath(ensdf_src)),
               'ops': ops}, f, indent=0)
  if '--report' in opts:
    with open(opts['--report'], 'w') as f:
      f.write('parent\tchild\tmode\tgamma\tintensity\tpartner\told\tnew\tchange\tadjacent\n')
      for r in report:
        f.write('\t'.join(str(x) for x in r) + '\n')
  for k, v in sorted(counts.items()):
    print('  %7d  %s' % (v, k))
  print('wrote %d ops to %s' % (len(ops), plan_path))
  if '--apply' in opts:
    xmledit.apply_plans(xml_path, [plan_path], opts['--apply'])
    print('wrote', opts['--apply'])


if __name__ == '__main__':
  main(sys.argv[1:])
