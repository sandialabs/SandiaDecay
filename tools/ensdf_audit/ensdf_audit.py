#!/usr/bin/env python3
"""Audit SandiaDecay's decay data for a decay chain against ENSDF.

Stdlib only.  Subcommands:
  fetch     download ENSDF decay datasets (NuDat3) and IAEA CSVs into snapshots/
  compare   per-transition, line-by-line comparison of the XML against ENSDF
  chain     yields per root decay at given ages, clustered at detector resolution
  levels    per-level flux balance (ENSDF placements and the library's topology)
  coinc     gamma-gamma coincidence probabilities derived from the ENSDF level
            scheme vs the library's coincidentGamma lists
  report    run everything and write a Markdown/TSV audit report
  edit      apply a JSON edit plan to the full XML (surgical, fail-closed)

Run `ensdf_audit.py <subcommand> -h` for options.
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

DEFAULT_CONFIG = os.path.join(HERE, 'config', 'u238_chain.json')
DEFAULT_SNAPDIR = os.path.join(HERE, 'snapshots')
DEFAULT_XML = os.path.join(HERE, '..', '..', 'sandia.decay.xml')
DEFAULT_G4 = os.environ.get('G4LEVELGAMMADATA',
  '/Users/wcjohns/install/GEANT4-11.4.0/share/Geant4/data/PhotonEvaporation6.1.2')


def load_config(path):
  with open(path) as f:
    return json.load(f)


def cmd_fetch(args):
  from ensdfaudit import fetch
  fetch.fetch_all(load_config(args.config), args.snapdir, refresh=args.refresh)


def _classify(args):
  from ensdfaudit import sdxml, compare, forensic, chain
  cfg = load_config(args.config)
  lib = sdxml.Library(args.xml)
  cs = compare.compare_chain(lib, cfg, args.snapdir, args.g4)
  rois = forensic.load_rois(args.rois)
  fc = forensic.Classifier(lib, cs, cfg, args.snapdir, rois, age_s=args.age * chain.YEAR)
  fc.run()
  return cfg, lib, fc


def cmd_report(args):
  from ensdfaudit import report
  cfg, lib, fc = _classify(args)
  report.write(args.out, fc, lib, cfg, ages=tuple(args.ages))
  print('wrote', args.out)


def cmd_compare(args):
  cfg, lib, fc = _classify(args)
  for c in fc.cs:
    if args.nuclide and c.tr.parent != args.nuclide:
      continue
    print('## %s->%s %s  (%s)  norm=%s' % (c.tr.parent, c.tr.child, c.tr.mode, c.ds.citation,
                                          '%.4f' % c.norm if c.norm else '-'))
    for r in c.rows:
      if r.cls in ('OK', 'NORM') and not args.all:
        continue
      print('  %-11s %9.3f  lib=%-10s ens=%-10s chain(lib)=%-9.3g chain(ens)=%-9.3g %-14s %s' % (
        r.cls, r.energy, '%.4g' % r.i_lib if r.i_lib is not None else '-',
        '%.4g' % r.i_ens if r.i_ens is not None else '-', r.chain_lib, r.chain_ens,
        ','.join(sorted(r.tags)), r.note))


def main(argv=None):
  ap = argparse.ArgumentParser(description=__doc__,
                               formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('--config', default=DEFAULT_CONFIG)
  ap.add_argument('--snapdir', default=DEFAULT_SNAPDIR)
  sub = ap.add_subparsers(dest='cmd', required=True)

  p = sub.add_parser('fetch', help='download snapshots')
  p.add_argument('--refresh', action='store_true', help='re-download existing files')
  p.set_defaults(func=cmd_fetch)

  def common(p):
    p.add_argument('--xml', default=DEFAULT_XML)
    p.add_argument('--g4', default=DEFAULT_G4, help='GEANT4 PhotonEvaporation directory')
    p.add_argument('--rois', default=None, help='TSV of preset ROIs (preset, lo_eff, hi_eff) for VIS tags')
    p.add_argument('--age', type=float, default=20.0, help='age (years) for chain yields')

  p = sub.add_parser('compare', help='per-line comparison and classification')
  common(p)
  p.add_argument('--nuclide', help='only this parent')
  p.add_argument('--all', action='store_true', help='also print OK/NORM lines')
  p.set_defaults(func=cmd_compare)

  p = sub.add_parser('report', help='write TSV tables of the full audit')
  common(p)
  p.add_argument('--out', required=True)
  p.add_argument('--ages', type=float, nargs='+', default=[20.0, 1.0, 5.0e6])
  p.set_defaults(func=cmd_report)

  args = ap.parse_args(argv)
  args.func(args)


if __name__ == '__main__':
  main()
