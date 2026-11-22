"""ENSDF level scheme: absolute intensities, final-level placement, flux.

Intensities are expressed the way SandiaDecay stores them: per decay through
this transition (branch).  ENSDF gives RI on a relative scale, NR converts RI to
photons per 100 decays of the branch, and BR converts per-branch to per-parent.
Where RI is absent but a %IG continuation is given (photons per 100 PARENT
decays) we use %IG/BR.

Multiply placed gammas: ENSDF col-77 '@' means the RI is already divided among
the placements, '&' means undivided (each placement carries the full RI, so the
photopeak yield must count it once), and '*' marks a multiply placed gamma whose
treatment the dataset documents (in the A=234 evaluation the weak component
simply has no RI).  `photopeak_weight` returns the multiplier to use when summing
photon yields per energy.
"""

import math

from . import ensdf

AMU_KEV = 931494.10242


class Placement:
  """A gamma with resolved initial and final level and absolute intensities."""
  __slots__ = ('g', 'ei', 'ef', 'lvl_i', 'lvl_f', 'photon', 'photon_unc', 'alpha', 'alpha_src',
               'transition', 'ambiguous', 'note')

  def __init__(self, g):
    self.g = g
    self.lvl_i = g.level
    self.ei = g.level.energy if g.level is not None else None
    self.lvl_f = None
    self.ef = None
    self.photon = None        # photons per branch decay
    self.photon_unc = None
    self.alpha = None
    self.alpha_src = None
    self.transition = None    # gamma + conversion electrons per branch decay
    self.ambiguous = False
    self.note = ''

  @property
  def energy(self):
    return self.g.energy

  def __repr__(self):
    return 'Placement(%.3f %s->%s I=%s a=%s)' % (self.g.energy, self.ei, self.ef, self.photon, self.alpha)


class Scheme:
  def __init__(self, ds, mass_number, alpha_fallback=None):
    """`alpha_fallback(energy, ei, ef)` may supply a conversion coefficient for
    gammas ENSDF leaves blank (e.g. GEANT4's), tagged in alpha_src."""
    self.ds = ds
    self.A = mass_number
    self.placements = []
    self.unplaced = []
    self._build(alpha_fallback)

  def _final_level(self, p):
    g = p.g
    if g.energy is None or p.ei is None:
      p.note = 'non-numeric gamma or level energy'
      return
    if 'FL' in g.cont:
      target, fam = ensdf.parse_energy(g.cont['FL'].split()[0])
    else:
      recoil = g.energy ** 2 / (2.0 * self.A * AMU_KEV)
      target, fam = p.ei - g.energy - recoil, g.level.family
    if target is None:
      p.note = 'unreadable FL=%s' % g.cont.get('FL')
      return
    best = []
    for lv in self.ds.levels:
      if lv.energy is None or lv.family != fam or lv is g.level:
        continue
      d = abs(lv.energy - target)
      tol = max(0.6, 3.0 * math.hypot(lv.e.unc or 0.0, g.e.unc or 0.0))
      if d <= tol:
        best.append((d, lv))
    best.sort(key=lambda x: x[0])
    if not best:
      # Older gamma energies can sit up to ~0.7 keV off the adopted level difference; accept the
      # nearest level within 1 keV when nothing else is close.
      near = sorted(((abs(lv.energy - target), lv) for lv in self.ds.levels
                     if lv.energy is not None and lv.family == fam and lv is not g.level), key=lambda x: x[0])
      if near and near[0][0] <= 1.0 and (len(near) < 2 or near[1][0] - near[0][0] > 5.0):
        p.lvl_f, p.ef = near[0][1], near[0][1].energy
        p.note = 'final level %.3f is %.2f keV from Ei - Eg' % (p.ef, near[0][0])
        return
      p.note = 'no final level within tolerance of %.2f' % target
      return
    p.lvl_f = best[0][1]
    p.ef = p.lvl_f.energy
    named = 'FL' in g.cont and best[0][0] < 0.01      # the evaluator named this level exactly
    if len(best) > 1 and best[1][0] - best[0][0] < 0.3 and not named:
      p.ambiguous = True
      p.note = 'final level ambiguous: %s' % ', '.join('%.3f' % b[1].energy for b in best[:3])

  def _build(self, alpha_fallback):
    ds = self.ds
    NR, NT, BR = ds.NR, ds.NT, ds.BR
    for g in ds.gammas():
      p = Placement(g)
      if g.level is None:
        self.unplaced.append(p)
      else:
        self._final_level(p)
        self.placements.append(p)
      # photon intensity per branch decay
      if g.ri.is_number and NR is not None:
        p.photon = g.ri.val * NR / 100.0
        if g.ri.unc is not None:
          p.photon_unc = g.ri.unc * NR / 100.0
      elif '%IG' in g.cont:
        v = _cont_value(g.cont['%IG'])
        if v is not None:
          p.photon = v[0] / 100.0 / BR
          p.photon_unc = v[1] / 100.0 / BR if v[1] is not None else None
      # conversion coefficient
      if g.cc.val is not None:
        p.alpha, p.alpha_src = g.cc.val, 'ENSDF'
      elif alpha_fallback is not None and p.ef is not None:
        a = alpha_fallback(g.energy, p.ei, p.ef)
        if a is not None:
          p.alpha, p.alpha_src = a, 'G4'
      # transition intensity
      if g.ti.is_number and NT is not None and p.photon is None:
        p.transition = g.ti.val * NT / 100.0
        if p.alpha is not None:
          p.photon = p.transition / (1.0 + p.alpha)
      elif p.photon is not None:
        p.transition = p.photon * (1.0 + (p.alpha or 0.0))

  def derived_photon(self, p):
    """Photon intensity implied by flux balance for a gamma ENSDF gives no RI
    for: (in-flow + direct feed - other out-flow of its initial level)/(1+alpha).
    Only meaningful when the gamma is (nearly) the level's sole de-excitation."""
    lv = p.lvl_i
    if lv is None or p.alpha is None:
      return None
    inflow = sum(q.transition for q in self.placements if q.lvl_f is lv and q.transition)
    other = sum(q.transition for q in self.placements if q.lvl_i is lv and q is not p and q.transition)
    feed = 0.0
    if lv.feed is not None and lv.feed.i.is_number:
      NB = self.ds.NB
      feed = lv.feed.i.val * (NB if (NB is not None and lv.feed.kind in 'BE') else 1.0) / 100.0
    net = inflow + feed - other
    return max(0.0, net) / (1.0 + p.alpha) if net > 0 else 0.0

  def photopeak_weight(self, p):
    """1 normally; 0 for the duplicate copies of an undivided ('&') multiplet."""
    if p.g.flag != '&':
      return 1.0
    same = [q for q in self.placements + self.unplaced
            if q.g.flag == '&' and abs(q.energy - p.energy) < 1e-6 and q.photon is not None]
    return 1.0 if same and same[0] is p else 0.0

  def all(self):
    return self.placements + self.unplaced

  def level_balance(self):
    """Per level: out-flow, in-flow (both transition intensities per branch decay),
    and the evaluated direct feed (B/E/A record, per branch decay)."""
    lv_out, lv_in = {}, {}
    for p in self.placements:
      if p.transition is None:
        continue
      lv_out[id(p.lvl_i)] = lv_out.get(id(p.lvl_i), 0.0) + p.transition
      if p.lvl_f is not None:
        lv_in[id(p.lvl_f)] = lv_in.get(id(p.lvl_f), 0.0) + p.transition
    NB = self.ds.NB
    rows = []
    for lv in self.ds.levels:
      fd = None
      if lv.feed is not None and lv.feed.i.is_number:
        # Beta/EC intensities scale with NB (or NR when NB is blank); alpha IA is per 100 alpha decays.
        scale = NB if (NB is not None and lv.feed.kind in 'BE') else 1.0
        fd = lv.feed.i.val * scale / 100.0
      rows.append({'level': lv, 'energy': lv.energy, 'J': lv.J, 'out': lv_out.get(id(lv), 0.0),
                   'in': lv_in.get(id(lv), 0.0), 'feed': fd})
    return rows


def _cont_value(text):
  """'0.028 +17-13' or 'AP 0.0035' or '0.24 3' -> (value, unc) or None for limits."""
  t = text.split()
  if not t:
    return None
  if t[0] in ('LT', 'LE', 'GT', 'GE', '<', '>'):
    return None
  if t[0] in ('AP', 'CA', 'SY'):
    t = t[1:]
  v = ensdf.parse_value(t[0], t[1] if len(t) > 1 else '')
  return (v.val, v.unc) if v.val is not None else None
