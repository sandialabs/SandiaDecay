"""Classify every library-vs-ENSDF difference and explain where it came from.

The aim is not to adopt ENSDF wholesale but to answer, line by line, "why does
SandiaDecay have this value?"  Classes:

  OK        agrees with the evaluation
  NORM      differs only by the transition-wide factor (a normalization/vintage
            difference shared by every line of the transition)
  RI        intensity differs beyond that factor and the uncertainty
  EN        energy differs (secondary tag on a pair)
  FLUX      the library photon intensity is really the transition flux
            (gamma + conversion electrons): I(1+alpha) > 1, or it matches the
            level's flux where ENSDF has no RI and conversion dominates
  DUP       a line counted twice (several library records where the evaluation
            has one intensity-carrying placement)
  PLACE     the evaluation has another placement of a library line that the
            library lacks (doublet partner missing)
  MERGED    one library record holds the sum of an evaluated multiplet
  MISSING   evaluated line absent from the library
  MISATTR   library line filed under the wrong chain member (same chain yield
            found in another transition's evaluation, absent from the library there)
  SPLIT     library line that holds its own evaluated value plus another chain
            member's line at the same energy
  DROPPED   library-only line present in an older evaluation (IAEA 2007 serving)
  UNSUPPORTED  library-only line found in no evaluation
  NOEVAL    the evaluation lists the line without an intensity
"""

import csv
import math
import os

from . import chain

ANCHORS = (120.35, 120.9, 140.76, 143.76, 145.912, 163.105, 163.38, 182.52, 185.71, 194.94,
           202.11, 205.309, 221.4, 238.632, 240.99, 258.26, 739.95, 742.77, 763.13, 766.37,
           785.37, 786.25, 1000.99)


def load_rois(path):
  rois = []
  if path and os.path.exists(path):
    with open(path) as f:
      for r in csv.DictReader(f, delimiter='\t'):
        rois.append((r['preset'], float(r['lo_eff']), float(r['hi_eff'])))
  return rois


def iaea_lines(snapdir, cfg_tr):
  """Older-vintage lines for this transition from the IAEA CSV, per branch decay."""
  nuc = cfg_tr.get('iaea')
  if not nuc:
    return []
  path = os.path.join(snapdir, 'iaea_%s_g.csv' % nuc)
  if not os.path.exists(path):
    return []
  want = {'a': 'A', 'b-': 'B-', 'it': 'IT', 'ec': 'EC'}.get(cfg_tr['mode'], cfg_tr['mode'].upper())
  out = []
  with open(path) as f:
    for r in csv.DictReader(f):
      try:
        pe = float(r['p_energy'])
      except (ValueError, KeyError):
        continue
      if abs(pe - cfg_tr.get('iaea_parent_level', 0.0)) > 0.01 or r['decay'] != want:
        continue
      if not r['intensity'] or not r['energy']:
        continue
      br = float(r['decay_%']) / 100.0 if r['decay_%'] else 1.0
      out.append((float(r['energy']), float(r['intensity']) / 100.0 / (br or 1.0)))
  return out


class Classifier:
  def __init__(self, lib, comparisons, config, snapdir, rois=None, age_s=20 * chain.YEAR):
    self.lib = lib
    self.cs = [c for c in comparisons if c.scheme is not None]
    self.config = config
    self.snapdir = snapdir
    self.rois = rois or []
    self.ratios = chain.activity_ratios(lib, config['root'], age_s)
    self.cfg_by_key = {(t['parent'], t['child'], t['mode']): t for t in config['transitions']}

  def chain_factor(self, tr):
    return self.ratios.get(tr.parent, 0.0) * (tr.br or 0.0)

  def tags_for(self, energy):
    tags = set()
    for preset, lo, hi in self.rois:
      if lo <= energy <= hi:
        tags.add('VIS-multi' if ('multiple' in preset or 'Multi' in preset) else 'VIS')
    if any(abs(energy - a) < 0.06 for a in ANCHORS):
      tags.add('ANCHOR')
    return tags

  def run(self):
    for c in self.cs:
      self._classify_transition(c)
    self._cross_nuclide()
    return self.cs

  # -------------------------------------------------------------------------
  def _classify_transition(self, c):
    f, _ = c.norm_factor()
    c.norm = f
    old = iaea_lines(self.snapdir, self.cfg_by_key.get(c.tr.key, {}))
    lib_by_e = {}
    for g in c.tr.gammas:
      lib_by_e.setdefault(round(g.energy, 2), []).append(g)
    for r in c.rows:
      r.chain_lib = (r.i_lib or 0.0) * self.chain_factor(c.tr)
      r.chain_ens = (r.i_ens or 0.0) * self.chain_factor(c.tr)
      r.tags |= self.tags_for(r.energy)
      if r.status == 'pair':
        self._classify_pair(c, r, f, lib_by_e)
      elif r.status == 'ens-only':
        self._classify_ens_only(c, r)
      else:
        r.cls = 'EXTRA'
        hit = [o for o in old if abs(o[0] - r.energy) < 0.6]
        r.old = hit
    # MERGED vs PLACE: an ENSDF-only placement at the energy of a library line
    for r in c.rows:
      if r.status != 'ens-only' or r.cls not in ('PLACE?',):
        continue
      partner = r.partner
      tot = (partner.i_ens or 0.0) + (r.i_ens or 0.0)
      if partner.i_lib and tot and abs(partner.i_lib / tot / (f or 1.0) - 1.0) < 0.08:
        r.cls = 'MERGED'
        partner.cls = 'MERGED'
        r.note = 'library %.4g = sum of placements %.4g x factor %.3f' % (partner.i_lib, tot, f or 1.0)
        partner.note = r.note
      else:
        r.cls = 'PLACE'
        r.note = 'library has only the %s->%s placement of this line' % (partner.p.ei, partner.p.ef)

  def _classify_pair(self, c, r, f, lib_by_e):
    p, lg = r.p, r.lg
    alpha = lg.icc if lg.icc is not None else p.alpha
    same = lib_by_e.get(round(lg.energy, 2), [])
    # FLUX: photon intensity that is really transition flux
    if alpha is not None and lg.intensity * (1.0 + alpha) > 1.0:
      r.cls = 'FLUX'
      r.note = 'I(1+alpha) = %.3g transitions per decay' % (lg.intensity * (1.0 + alpha))
    if p.photon is None:
      d = c.scheme.derived_photon(p)
      r.derived = d
      if r.cls != 'FLUX':
        r.cls = 'NOEVAL'
        if d is not None and alpha:
          if d > 0 and lg.intensity / d > 20 and 0.2 < lg.intensity / (d * (1 + alpha)) < 5:
            r.cls = 'FLUX'
          r.note = 'ENSDF gives no RI; flux balance implies %.3g photons (alpha %.3g)' % (d, alpha)
      # several library copies where ENSDF carries the intensity on one placement only
      if len(same) > 1 and any(q.p is not None and q.p.photon for q in c.rows
                               if q.lg is not None and q.lg in same and q is not r):
        r.cls = 'DUP'
        r.note = '%d library records at %s keV; ENSDF puts the intensity on one placement' % (
          len(same), lg.a['energy'])
      return
    rel = (p.photon_unc / p.photon) if p.photon_unc else 0.1
    tol = max(0.03, 2.0 * rel)
    ratio = r.ratio
    if r.cls == 'FLUX':
      pass
    elif abs(ratio - 1.0) <= tol:
      r.cls = 'OK'
    elif f and abs(ratio / f - 1.0) <= tol:
      r.cls = 'NORM'
    elif abs(ratio - 2.0 * (f or 1.0)) <= 2 * tol * (f or 1.0) and len(same) > 1:
      r.cls = 'DUP'
    else:
      r.cls = 'RI'
    if r.dE is not None and abs(r.dE) > max(0.1, 2.0 * (p.g.e.unc or 0.05)):
      r.tags.add('EN')

  def _classify_ens_only(self, c, r):
    if r.p.photon is None:
      r.cls = 'NOEVAL'
      return
    if c.scheme.photopeak_weight(r.p) == 0.0:
      r.cls = 'OK'
      r.note = "undivided ('&') multiplet copy: the photopeak counts once"
      return
    partner = None
    for q in c.rows:
      if q.status == 'pair' and abs(q.lg.energy - r.p.energy) <= 0.3:
        partner = q
    if partner is not None:
      r.cls = 'PLACE?'
      r.partner = partner
    else:
      r.cls = 'MISSING'

  # -------------------------------------------------------------------------
  def _cross_nuclide(self):
    """Library-only lines (and inflated pairs) explained by another chain member."""
    ens_only = []
    for c in self.cs:
      for r in c.rows:
        if r.status == 'ens-only' and r.p.photon:
          ens_only.append((c, r))
    for c in self.cs:
      for r in c.rows:
        if r.status == 'lib-only':
          y = r.chain_lib
          best = None
          for c2, r2 in ens_only:
            if c2 is c or abs(r2.energy - r.energy) > 1.5 or not r2.chain_ens:
              continue
            q = y / r2.chain_ens
            if 0.5 < q < 2.0 and (best is None or abs(math.log(q)) < abs(math.log(best[2]))):
              best = (c2, r2, q)
          if best:
            r.cls = 'MISATTR'
            r.note = 'chain yield %.3g matches %s->%s %.2f keV (%.3g, ratio %.2f)' % (
              y, best[0].tr.parent, best[0].tr.child, best[1].energy, best[1].chain_ens, best[2])
            best[1].cls = 'MISATTR'
            best[1].note = 'held by %s->%s %s keV in the library' % (c.tr.parent, c.tr.child,
                                                                     r.lg.a['energy'])
            r.tags.add('NEUTRAL@eq')
            best[1].tags.add('NEUTRAL@eq')
          elif getattr(r, 'old', None):
            r.cls = 'DROPPED'
            r.note = 'in the IAEA (older-vintage) serving at %s' % ', '.join(
              '%.2f keV I=%.3g' % o for o in r.old)
          else:
            r.cls = 'UNSUPPORTED'
        elif r.status == 'pair' and r.ratio and r.ratio > 1.5 and r.cls in ('RI',):
          excess = r.chain_lib - r.chain_ens
          others = [(c2, r2) for c2, r2 in ens_only
                    if c2 is not c and abs(r2.energy - r.energy) <= 1.0 and r2.chain_ens]
          tot = sum(r2.chain_ens for _, r2 in others)
          if tot and 0.6 < excess / tot < 1.6:
            r.cls = 'SPLIT'
            r.note = ('library = own %.3g + %s (chain yields); excess/others = %.2f' % (
              r.chain_ens, ' + '.join('%s %.2f keV %.3g' % (c2.tr.parent, r2.energy, r2.chain_ens)
                                      for c2, r2 in others), excess / tot))
            for c2, r2 in others:
              r2.cls = 'SPLIT'
              r2.note = 'folded into %s->%s %s keV in the library' % (c.tr.parent, c.tr.child,
                                                                      r.lg.a['energy'])
