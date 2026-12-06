"""Gamma-gamma coincidence probabilities from a level scheme.

For a gamma t from level i(t) to f(t), with photon intensity I(t) and conversion
coefficient alpha(t), its transition intensity is T = I(1+alpha).  With
out(L) the total transition intensity leaving level L:

  b(t) = T(t)/out(i(t))       branching of level i(t) into t
  g(t) = I(t)/out(i(t))       probability that de-exciting i(t) emits photon t

  R(A,B)  probability that a cascade at level A passes through level B
          (R(B,B) = 1; R(A,B) = sum over t from A of b(t) R(f(t),B))
  P(L)    population of level L per decay (direct feed plus in-flow)

  following:  P(j|i) = R(f(i), i(j)) g(j)                    (j below i)
  preceding:  P(j|i) = P(i(j)) g(j) R(f(j), i(i)) / P(i(i))   (j above i)

These satisfy W(i) P(j|i) = W(j) P(i|j) with W(t) = P(i(t)) g(t), the photon
yield per decay.  Levels whose half-life exceeds `prompt_window` seconds break
the cascade (a delayed photon is not in coincidence).

The scheme here is ENSDF's (placements and conversion coefficients); photon
intensities may be overridden per placement (e.g. by the library's values) so
that stored conditionals agree with what SandiaDecay emits.
"""

import math
import re

_T_UNITS = {'Y': 3.15576e7, 'D': 86400.0, 'H': 3600.0, 'M': 60.0, 'S': 1.0, 'MS': 1e-3,
            'US': 1e-6, 'NS': 1e-9, 'PS': 1e-12, 'FS': 1e-15, 'AS': 1e-18}


def half_life_seconds(text):
  m = re.match(r'^\s*([0-9.Ee+-]+)\s*([A-Z]+)', text or '')
  if not m:
    return None
  try:
    return float(m.group(1)) * _T_UNITS.get(m.group(2), float('nan'))
  except ValueError:
    return None


class Engine:
  def __init__(self, scheme, photon=None, prompt_window=None, transition=None):
    """`photon` optionally maps id(placement) -> photon intensity to use;
    `transition` maps id(placement) -> transition intensity for photon-free (E0) records."""
    self.s = scheme
    self.photon = photon or {}
    self.transition = transition or {}
    self.levels = [lv for lv in scheme.ds.levels if lv.energy is not None]
    self.lid = {id(lv): k for k, lv in enumerate(self.levels)}
    self.prompt_window = prompt_window
    self.broken = set()
    if prompt_window is not None:
      for lv in self.levels:
        t = half_life_seconds(lv.T)
        if t is not None and t > prompt_window:
          self.broken.add(id(lv))
    self.pl = [p for p in scheme.placements if p.lvl_i is not None and p.lvl_f is not None]
    self._out = {}
    for p in self.pl:
      self._out[id(p.lvl_i)] = self._out.get(id(p.lvl_i), 0.0) + self.T(p)
    self._reach_cache = {}
    self._pop = None

  def I(self, p):
    v = self.photon.get(id(p))
    if v is not None:
      return v
    return p.photon or 0.0

  def T(self, p):
    if id(p) in self.transition:
      return self.transition[id(p)]
    i = self.I(p)
    if i:
      return i * (1.0 + (p.alpha or 0.0))
    return p.transition or 0.0   # TI-only (e.g. conversion-dominated) transitions

  def b(self, p):
    o = self._out.get(id(p.lvl_i), 0.0)
    return self.T(p) / o if o > 0 else 0.0

  def g(self, p):
    o = self._out.get(id(p.lvl_i), 0.0)
    return self.I(p) / o if o > 0 else 0.0

  def reach_to(self, target):
    """{id(level): R(level, target)} for every level."""
    key = id(target)
    if key in self._reach_cache:
      return self._reach_cache[key]
    R = {key: 1.0}
    for lv in sorted(self.levels, key=lambda l: l.energy):
      if lv is target or lv.energy <= target.energy:
        continue
      if id(lv) in self.broken:
        R[id(lv)] = 0.0
        continue
      s = 0.0
      for p in self.pl:
        if p.lvl_i is lv:
          s += self.b(p) * R.get(id(p.lvl_f), 0.0)
      R[id(lv)] = s
    self._reach_cache[key] = R
    return R

  def populations(self):
    """P(L) per branch decay from the evaluated direct feeds plus in-flow.
    Without a feed record, a level's population is its out-flow (gamma balance)."""
    if self._pop is not None:
      return self._pop
    NB = self.s.ds.NB
    P = {}
    for lv in sorted(self.levels, key=lambda l: -l.energy):
      feed = 0.0
      if lv.feed is not None and lv.feed.i.is_number:
        feed = lv.feed.i.val * (NB if (NB is not None and lv.feed.kind in 'BE') else 1.0) / 100.0
      inflow = sum(P.get(id(p.lvl_i), 0.0) * self.b(p) for p in self.pl if p.lvl_f is lv)
      P[id(lv)] = feed + inflow
    self._pop = P
    return P

  def gamma_balance_populations(self):
    """P(L) = out(L) (gamma-ray balance): NR-consistent, independent of beta feeds."""
    return {id(lv): self._out.get(id(lv), 0.0) for lv in self.levels}

  def following(self, i, j):
    if id(i.lvl_f) in self.broken and i.lvl_f is not j.lvl_i:
      return 0.0
    R = self.reach_to(j.lvl_i)
    return R.get(id(i.lvl_f), 0.0) * self.g(j)

  def preceding(self, i, j, pops=None):
    P = pops or self.gamma_balance_populations()
    pi = P.get(id(i.lvl_i), 0.0)
    if pi <= 0:
      return 0.0
    R = self.reach_to(i.lvl_i)
    if id(j.lvl_f) in self.broken and j.lvl_f is not i.lvl_i:
      return 0.0
    return P.get(id(j.lvl_i), 0.0) * self.g(j) * R.get(id(j.lvl_f), 0.0) / pi

  def conditional(self, i, j, pops=None):
    """P(j|i) for any ordering (0 if the two cannot occur in one cascade)."""
    if j.lvl_i.energy <= i.lvl_f.energy + 1e-6:
      return self.following(i, j), 'following'
    if i.lvl_i.energy <= j.lvl_f.energy + 1e-6:
      return self.preceding(i, j, pops), 'preceding'
    return 0.0, 'exclusive'

  def following_list(self, i, min_p=0.0):
    out = []
    for j in self.pl:
      if j is i:
        continue
      if j.lvl_i.energy <= i.lvl_f.energy + 1e-6:
        v = self.following(i, j)
        if v > min_p:
          out.append((j, v))
    return out


def regenerate(comp, threshold=1e-6, energy_tol=0.3, lib_scale=1.0, extra_transition=None):
  """Coincidence lists for every library gamma of one transition, in the library's
  convention (following-direction P(partner | this gamma), ICC-aware, indirect
  cascades, isomers treated as prompt).

  Topology and conversion coefficients come from the ENSDF scheme; photon
  intensities are the library's, mapped onto ENSDF placements.  A library line
  that merges several evaluated placements is spread over them in proportion to
  the evaluated intensities.  Returns ({id(lib_gamma): [(lib_gamma, P), ...]},
  [lib gammas that are partners but have no id]).

  Evaluated lines the library does not emit keep ENSDF's transition flux (Engine.T falls back
  to it), so a level's branching mixes library and ENSDF intensities.  `lib_scale` puts the
  library's on ENSDF's scale: library intensities are per decay through the SandiaDecay
  transition, ENSDF's per decay through the decay mode, so lib_scale = the transition's branch
  ratio / ENSDF's BR (they differ where SandiaDecay splits a mode by child isomer).
  `extra_transition` ({id(placement): transition intensity per branch decay}) gives flux to evaluated lines that
  have none (no intensity in the data set, not in the library), so their level's other lines do not take it.
  """
  scaled = lambda g: g.intensity * lib_scale
  s = comp.scheme
  paired = {}
  for r in comp.rows:
    if r.lg is not None and r.p is not None and r.p.lvl_i is not None and r.p.lvl_f is not None:
      paired[id(r.lg)] = r.p
  taken = {id(p) for p in paired.values()}
  # weights: library gamma -> [(placement, weight)]
  w = {}
  for g in comp.tr.gammas:
    p0 = paired.get(id(g))
    if p0 is None:
      continue
    # Another placement shares the line only if ENSDF measured it (a RI or TI value, not a limit).
    # A %IG beside a blank or limit RI is no measured split: At-205's uncertain 1167.81 -> 783
    # placement of 384.61 keV carries the 369 keV line's %IG; Ir-188's uncertain 1307.9 keV
    # ('not observed' in this decay, RI < 5.2, %IG 0.4(4)) took 73 % of the measured 1307.64 line.
    group = [p0] + [p for p in s.placements if id(p) not in taken and p.lvl_i is not None
                    and p.lvl_f is not None and abs(p.energy - g.energy) <= energy_tol
                    and (p.g.ri.is_number or p.g.ti.is_number)]
    ws = [(p, p.photon or 0.0) for p in group]
    tot = sum(x for _, x in ws)
    w[id(g)] = [(p, x / tot) for p, x in ws if x > 0] if tot > 0 else [(p0, 1.0)]
  photon = {}
  for g in comp.tr.gammas:
    for p, x in w.get(id(g), []):
      photon[id(p)] = photon.get(id(p), 0.0) + scaled(g) * x
  for p in s.placements:          # evaluated lines the library does not emit carry no photons
    photon.setdefault(id(p), 0.0)
  # A pure E0 record (verified, or GEANT4's sentinel ICC) emits no photon; its intensity is the
  # transition flux.  Multiplying it by the sentinel would swallow its level's whole branching.
  is_e0 = lambda g: g.a.get('e0Verified') in ('1', 'true') or (
    (g.icc or 0.0) >= 1e4 and (g.energy > 100.0 or g.a.get('mult') == '1'))  # CeeLo's convention
  trans = {}
  for g in comp.tr.gammas:
    if is_e0(g):
      for p, x in w.get(id(g), []):
        trans[id(p)] = trans.get(id(p), 0.0) + scaled(g) * x
        photon[id(p)] = 0.0
  for k, v in (extra_transition or {}).items():
    trans.setdefault(k, v)
  eng = Engine(s, photon=photon, transition=trans)
  gam = [g for g in comp.tr.gammas if id(g) in w and not is_e0(g)]
  out, need_id = {}, set()
  for gi in gam:
    lst = []
    for gj in gam:
      if gj is gi or gj.intensity <= 0:
        continue
      P = 0.0
      for k, wk in w[id(gi)]:
        for l, wl in w[id(gj)]:
          ph = photon.get(id(l), 0.0)
          if ph <= 0:
            continue
          if l.lvl_i.energy <= k.lvl_f.energy + 1e-6:
            P += wk * eng.following(k, l) * (scaled(gj) * wl / ph)
      if P >= threshold:
        lst.append((gj, P))
        if gj.id is None:
          need_id.add(id(gj))
    lst.sort(key=lambda x: x[0].energy)
    out[id(gi)] = lst
  return out, [g for g in comp.tr.gammas if id(g) in need_id]
