#!/usr/bin/env python3
"""Build ensdf_placements.tsv: the GEANT4 level-scheme edges ENSDF's decay datasets allow for each gamma.

enrich_cascade_data matches each SandiaDecay gamma to a GEANT4 PhotonEvaporation edge (fl/tl).  GEANT4's
scheme is the adopted levels of every reaction, so its energy + coincidence-structure matcher can pick an
edge the decay does not populate (Sb-122's 564 keV line from a 2972 keV level, Ra-225's 40.0 keV line on a
145 -> 105 keV edge).  An ENSDF decay dataset places each line in the decay itself.  For every SandiaDecay
transition with a decay dataset, this script assigns its gammas to the dataset's placements and finds the
GEANT4 edges consistent with each placement (tools/ensdf_audit/ensdfaudit/placement.py), then writes:

  select  the consistent edges, best first.  The enricher keeps its matcher's edge when it is one of
          them, otherwise takes the first;
  reject  ENSDF places the gamma, but no GEANT4 edge the matcher could accept is consistent with the
          placement: the gamma gets no topology rather than a wrong one;
  e0      a select row for a line the decay dataset lists as a pure E0 transition with no photon (RI blank,
          an upper limit, or between two J = 0 levels; placement.ensdf_pure_e0),
          on GEANT4's photon-free E0 edge: the enricher also marks it e0Verified, so SandiaDecay keeps
          its intensity as level flux but emits no photon (Pa-230's 634.9 keV E0 was a 0.29/decay
          "photon").

A gamma gets no row when ENSDF says nothing: no line, an unplaced, uncertain, unobserved or ambiguous
placement, or no dataset.  Every placed gamma gets one, even when its edge looks certain: without a row it
counts as matcher-only and can lose its edge to a near-duplicate record.  Rows name the gamma by the energy
text of the transition's <gamma>, its occurrence among gammas with that text and its intensity text (and
the transition by its occurrence among transitions with the same parent, child and mode), so the table
depends only on the SandiaDecay lines, ENSDF and GEANT4: regenerate it when any of them changes (the
enricher fails on a row that names a missing gamma, a changed intensity or a missing edge).

Usage: make_ensdf_placement_table.py <ensdf_YYMMDD.zip | unzipped dir> <PhotonEvaporation dir>
                                     <sandia.decay.xml> <out.tsv> [--report report.tsv]
The ENSDF distribution is at https://www.nndc.bnl.gov/ensdfarchivals/ .  Standard library only.
"""

import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'ensdf_audit'))

from ensdfaudit import g4, placement, scheme, sdxml, zipindex  # noqa: E402

# enrich_cascade_data's StructureMatch acceptance cap (MatchParams accept_tol, rel_tol): the matcher can
# only accept a GEANT4 edge within this window, so a reject row is only needed when there is one.
ACCEPT_TOL, REL_TOL = 1.5, 5e-4


def accept_window(e):
  return max(ACCEPT_TOL, REL_TOL * e)


def is_e0_edge(levels, a, b, eg):
  return any(fi == b and abs(e - eg) < 1e-6 and placement.g4_is_e0(e, mult, icc)
             for (fi, e, ri, mult, mix, icc) in levels[a].gammas)


def all_edges(levels):
  """Every GEANT4 edge, photon-free E0 ones included (the matcher can pick those)."""
  return [(eg, lv, levels[fi]) for lv in levels.values() for (fi, eg, ri, mult, mix, icc) in lv.gammas
          if fi in levels]


def main(ensdf_src, g4dir, xml_path, out_path, report_path=None):
  idx = zipindex.Index(ensdf_src)
  lib = sdxml.Library(xml_path)
  cache = {}

  def g4scheme(Z, A):
    if (Z, A) not in cache:
      try:
        lv = g4.load(g4dir, Z, A)
        cache[(Z, A)] = (lv, sorted(all_edges(lv), key=lambda x: x[0]))
      except OSError:
        cache[(Z, A)] = (None, [])
    return cache[(Z, A)]

  rows, report = [], []
  counts = collections.Counter()
  tr_seen = collections.Counter()
  for tr in lib.transitions:
    tr_occ = tr_seen[tr.key]
    tr_seen[tr.key] += 1
    if not tr.gammas or tr.parent not in lib.nuclides or tr.child not in lib.nuclides:
      continue
    pn, cn = lib.nuclides[tr.parent], lib.nuclides[tr.child]
    pza = (int(pn['atomicNumber']), int(pn['massNumber']))
    cza = (int(cn['atomicNumber']), int(cn['massNumber']))
    d = idx.find(pza, cza, tr.mode, int(pn.get('isomerNumber', '0')), lib.half_life(tr.parent))
    if d is None:
      counts['gammas without a decay dataset'] += len(tr.gammas)
      continue
    levels, edges = g4scheme(*cza)
    if levels is None:
      counts['gammas without a GEANT4 level file'] += len(tr.gammas)
      continue
    results = placement.place(tr.gammas, scheme.Scheme(d.ds, cza[1]), levels, tr.br or 1.0)
    seen = collections.Counter()
    for r in results:
      text = r.lg.a['energy']
      occ = seen[text]
      seen[text] += 1
      counts[r.status] += 1
      action = None
      if r.status == 'edges':
        action = 'e0' if (placement.ensdf_pure_e0(r.p) and all(
          is_e0_edge(levels, a, b, e) for a, b, e in r.edges)) else 'select'
      elif r.status == 'no-g4-edge' and placement.edges_near(edges, r.lg.energy, accept_window(r.lg.energy)):
        action = 'reject'
      p = r.p
      ens = ('%s %s->%s' % (p.g.e.text, p.lvl_i.e.text if p.lvl_i else '?', p.lvl_f.e.text if p.lvl_f else '?')
             if p is not None else '')
      if action:
        counts['row ' + action] += 1
        if not rows or rows[-1][0] != (tr.key, tr_occ):
          rows.append(((tr.key, tr_occ), '# %s %s %s %d: %s' % (tr.parent, tr.child, tr.mode, tr_occ, d.dsid)))
        rows.append(((tr.key, tr_occ), '\t'.join(str(x) for x in (
          action, tr.parent, tr.child, tr.mode, tr_occ, text, occ, r.lg.a.get('intensity', ''),
          ','.join('%d:%d:%.4f' % (a, b, e) for a, b, e in r.edges) or '-', ens))))
      if report_path:
        report.append((tr.parent, tr.child, tr.mode, tr_occ, text, occ, r.lg.a.get('intensity', ''), r.status,
                       action or '', ','.join('%d:%d' % (a, b) for a, b, e in r.edges), ens, d.dsid))

  src_name = os.path.basename(os.path.normpath(ensdf_src))
  with open(out_path, 'w') as f:
    f.write('# GEANT4 edges allowed by ENSDF decay-dataset placements, for enrich_cascade_data.\n'
            '# Generated by make_ensdf_placement_table.py from %s, %s and the gamma lines of\n'
            '# sandia.decay.xml; regenerate it when any of them changes.\n'
            '#\n'
            '# action parent child mode transition energy occurrence intensity edges ensdf_placement\n'
            '#   transition: index among the <transition>s with this parent, child and mode (usually 0)\n'
            '#   energy/occurrence: the <gamma> energy text and its index among the transition\'s gammas with\n'
            '#     that text; intensity: its intensity text (the enricher checks both)\n'
            '#   select: edges = from_level:to_level:gamma_keV,... (GEANT4 level indices and gamma energy) that\n'
            '#     are consistent with the ENSDF placement, best first\n'
            '#   reject: ENSDF places the gamma where GEANT4 has no acceptable edge; edges = -\n'
            '#   e0: as select, for a pure-E0 line (no photon) on GEANT4 E0 edges; the enricher sets e0Verified\n'
            '#   ensdf_placement: gamma keV, initial->final level keV (for reference)\n'
            '# A "# parent child mode transition: dataset" line names the ENSDF dataset of the rows below it.\n'
            % (src_name, os.path.basename(os.path.normpath(g4dir))))
    for _, line in rows:
      f.write(line + '\n')
  if report_path:
    with open(report_path, 'w') as f:
      f.write('parent\tchild\tmode\ttransition\tenergy\toccurrence\tintensity\tstatus\taction\tedges\tensdf\tdataset\n')
      for row in report:
        f.write('\t'.join(str(x) for x in row) + '\n')
  print('wrote %d rows to %s' % (len(rows), out_path))
  for k, v in sorted(counts.items()):
    print('  %7d  %s' % (v, k))


if __name__ == '__main__':
  args = sys.argv[1:]
  report = None
  if '--report' in args:
    i = args.index('--report')
    report = args[i + 1]
    del args[i:i + 2]
  if len(args) != 4:
    sys.exit(__doc__)
  main(*args, report_path=report)
