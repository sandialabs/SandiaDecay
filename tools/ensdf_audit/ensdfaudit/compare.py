"""Line-by-line comparison of one library transition against its ENSDF dataset."""

import math
import os
import statistics

from . import ensdf, g4, match, scheme, fetch


class Row:
  """One comparison row: a matched pair, a library-only line or an ENSDF-only line."""

  def __init__(self, tr, lg=None, p=None, cost=None, g4levels=None):
    self.tr, self.lg, self.p, self.cost = tr, lg, p, cost
    self.g4levels = g4levels
    self.cls = ''          # forensic class (filled by forensic.py)
    self.note = ''
    self.tags = set()

  @property
  def status(self):
    return 'pair' if (self.lg and self.p) else ('lib-only' if self.lg else 'ens-only')

  @property
  def energy(self):
    return self.lg.energy if self.lg else self.p.energy

  @property
  def i_lib(self):
    return self.lg.intensity if self.lg else None

  @property
  def i_ens(self):
    return self.p.photon if self.p else None

  @property
  def ratio(self):
    if self.i_lib is not None and self.i_ens:
      return self.i_lib / self.i_ens
    return None

  @property
  def z(self):
    if self.i_lib is None or not self.i_ens or not self.p.photon_unc:
      return None
    return (self.i_lib - self.i_ens) / self.p.photon_unc

  @property
  def dE(self):
    if self.lg and self.p:
      return self.lg.energy - self.p.energy
    return None

  def lib_levels(self):
    if not self.lg or self.g4levels is None:
      return None, None
    fl, tl = self.lg.fl, self.lg.tl
    ef = self.g4levels[fl].energy if fl in self.g4levels else None
    et = self.g4levels[tl].energy if tl in self.g4levels else None
    return ef, et


class TransitionComparison:
  def __init__(self, lib, cfg_tr, snapdir, g4dir=None):
    self.cfg = cfg_tr
    self.lib = lib
    self.tr = lib.transition(cfg_tr['parent'], cfg_tr['child'], cfg_tr['mode'])
    child = lib.nuclides[cfg_tr['child']]
    self.A = int(child['massNumber'])
    self.Z = int(child['atomicNumber'])
    self.g4levels = None
    if g4dir:
      try:
        self.g4levels = g4.load(g4dir, self.Z, self.A)
      except OSError:
        self.g4levels = None
    self.ds = None
    self.scheme = None
    self.rows = []
    if cfg_tr.get('dsid'):
      self.ds = ensdf.load(os.path.join(snapdir, fetch.snapshot_name(cfg_tr['nucleus'], cfg_tr['dsid'])))
      self.scheme = scheme.Scheme(self.ds, self.A, alpha_fallback=self._g4_alpha)
      self._compare()

  def _g4_alpha(self, energy, ei, ef):
    if self.g4levels is None:
      return None
    best = None
    for lv in self.g4levels.values():
      if abs(lv.energy - ei) > 1.0:
        continue
      for (fi, eg, ri, mult, mix, icc) in lv.gammas:
        d = abs(eg - energy)
        if d < 0.6 and (best is None or d < best[0]):
          best = (d, icc)
    return best[1] if best else None

  def _compare(self):
    lib_g = self.tr.gammas
    plist = self.scheme.all()
    pairs, un_l, un_e = match.assign(lib_g, plist, self.g4levels)
    rows = [Row(self.tr, lg, p, c, self.g4levels) for lg, p, c in pairs]
    rows += [Row(self.tr, lg, None, None, self.g4levels) for lg in un_l]
    rows += [Row(self.tr, None, p, None, self.g4levels) for p in un_e]
    rows.sort(key=lambda r: (r.energy, r.status))
    self.rows = rows

  def norm_factor(self, min_frac=0.005, max_rel_unc=0.25):
    """Median library/ENSDF ratio over well-measured, reasonably strong lines:
    a dataset-wide factor (normalization or vintage) rather than per-line change."""
    if not self.rows:
      return None, 0
    imax = max((r.i_ens or 0.0) for r in self.rows)
    rs = []
    for r in self.rows:
      if r.ratio is None or r.i_ens < min_frac * imax:
        continue
      ru = (r.p.photon_unc / r.i_ens) if r.p.photon_unc else None
      if ru is not None and ru > max_rel_unc:
        continue
      rs.append(r.ratio)
    if not rs:
      return None, 0
    return statistics.median(rs), len(rs)

  def table(self, min_intensity=0.0):
    out = []
    for r in self.rows:
      il, ie = r.i_lib, r.i_ens
      if max(il or 0.0, ie or 0.0) < min_intensity:
        continue
      ef, et = r.lib_levels()
      p = r.p
      out.append({
        'parent': self.tr.parent, 'child': self.tr.child, 'mode': self.tr.mode,
        'status': r.status,
        'E_lib': r.lg.a['energy'] if r.lg else '',
        'I_lib': '%.6g' % il if il is not None else '',
        'id': (r.lg.id or '') if r.lg else '',
        'lib_lvl': ('%s->%s' % ('%.2f' % ef if ef is not None else '?', '%.2f' % et if et is not None else '?')) if r.lg and r.lg.fl is not None else '',
        'icc_lib': r.lg.a.get('iccTotal', '') if r.lg else '',
        'E_ens': p.g.e.text if p else '',
        'I_ens': '%.6g' % ie if ie is not None else '',
        'dI_ens': '%.3g' % p.photon_unc if p and p.photon_unc else '',
        'RI': (p.g.ri.text + (' ' + p.g.ri.qual if p.g.ri.qual else '')) if p else '',
        'ens_lvl': ('%s->%s' % (p.ei, p.ef)) if p else '',
        'mult': p.g.mult if p else '',
        'cc': p.g.cc.text if p else '',
        'flag': (p.g.flag + p.g.q).strip() if p else '',
        'ratio': '%.4f' % r.ratio if r.ratio is not None else '',
        'z': '%.2f' % r.z if r.z is not None else '',
        'dE': '%.3f' % r.dE if r.dE is not None else '',
        'class': r.cls, 'tags': ','.join(sorted(r.tags)), 'note': r.note,
      })
    return out


def compare_chain(lib, config, snapdir, g4dir=None, only=None):
  out = []
  for t in config['transitions']:
    if only and t['parent'] not in only:
      continue
    try:
      out.append(TransitionComparison(lib, t, snapdir, g4dir))
    except KeyError as e:
      print('skip', t['parent'], t['child'], t['mode'], e)
  return out


def write_tsv(path, rows):
  if not rows:
    return
  keys = list(rows[0].keys())
  with open(path, 'w') as f:
    f.write('\t'.join(keys) + '\n')
    for r in rows:
      f.write('\t'.join(str(r[k]) for k in keys) + '\n')
