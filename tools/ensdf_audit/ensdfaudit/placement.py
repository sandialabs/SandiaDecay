"""Place a SandiaDecay transition's gammas on GEANT4 level-scheme edges using an ENSDF decay dataset.

enrich_cascade_data (tools/cascade_enrich) gives each gamma the GEANT4 PhotonEvaporation edge it
belongs to (fl/tl).  GEANT4's level scheme merges every reaction's levels and gammas (the adopted
levels), so matching a gamma to it by energy alone is ambiguous in dense schemes.  The ENSDF decay
dataset says where the gamma sits in *this* decay.  For each library gamma this module finds the
GEANT4 edges consistent with that placement:

1. library gammas are assigned to ENSDF placements (match.assign: energy, then intensity, so two
   library records of one energy go to the placements whose intensities they carry);
2. each ENSDF level gets its candidate GEANT4 levels.  Level energies can differ between a decay
   dataset and GEANT4's (older) adopted levels: the 2026 Th-234 evaluation puts Pa-234m at 76.5 keV,
   GEANT4 at 73.92+X.  So candidates come from the gammas: each placement votes for the GEANT4 edges
   with its gamma energy whose levels lie within MAX_LEVEL_SHIFT of its own (or, for a GEANT4 floating
   band, at the band's offset: the one most placements agree on); a GEANT4 level within
   LEVEL_TOL of the ENSDF energy is a weak candidate (GEANT4 also has near-duplicate levels, e.g.
   U-234's three near 1023.8 keV);
3. the consistent edges are the GEANT4 edges from a candidate of the initial level to a candidate of
   the final level, with a gamma energy within EDGE_TOL of the library's.  For a multiply placed
   ENSDF gamma, the placements no other library record took are consistent too.

An edge whose GEANT4 level spin/parity contradicts a firm ENSDF assignment is dropped when another edge
agrees; alone, it is kept (a revised assignment, or one of GEANT4's spurious near-zero levels in Os-190).
Where the dataset names the final level (FL=), only the nearest of GEANT4's near-degenerate levels counts
(In-104's 93.22 and 93.48 keV levels).
A GEANT4 photon-free E0 edge (g4_is_e0) only takes an ENSDF E0 line (Rh-104 has a 0+ and a 2+ level
near 1793 keV).  Placements whose final level is ambiguous,
uncertain (?) or unobserved (S) give no information.

The edges are ordered best first: most votes, then the closest gamma energy.
"""

import bisect
import math
import re

from . import match

MAX_LEVEL_SHIFT = 5.0     # keV: largest dataset-vs-GEANT4 level energy difference considered


def g4_is_e0(energy, mult, icc):
  """A GEANT4 photon-free E0 edge: the ICC sentinel (>= 1e4), above 100 keV or with code 1.  Below
  100 keV genuine E3/M4 coefficients exceed 1e4 (Tc-99m 2.17 keV), so the sentinel alone is not enough;
  this is CeeLo's convention (SandiaDecayCascade.cpp is_e0)."""
  return icc >= 1e4 and (energy > 100.0 or mult == 1)
WEAK_VOTE = 0.25          # an energy-only level match


def level_tol(e):
  return max(1.0, 1e-3 * abs(e))


def gamma_tol(eg, unc=None):
  """Gamma energy window for an ENSDF placement voting for a GEANT4 edge."""
  return max(0.6, 3.0 * (unc or 0.0), 5e-4 * eg)


def edge_tol(eg):
  """Library-vs-GEANT4 gamma energy window for a consistent edge (wider than the enricher's
  1.5 keV / 0.05% acceptance cap: the level placement establishes the identity)."""
  return max(1.5, 1e-3 * eg)


class Result:
  __slots__ = ('lg', 'p', 'status', 'edges', 'note')

  def __init__(self, lg, p=None, status='', edges=None, note=''):
    self.lg, self.p, self.status = lg, p, status
    self.edges = edges or []      # [(from_index, to_index, g4_gamma_keV)], best first
    self.note = note


def g4_edges(g4levels):
  """[(gamma keV, from level, to level)] sorted by energy; GEANT4's photon-free E0 edges are left out
  (a photon line never belongs on one)."""
  out = []
  for lv in g4levels.values():
    for (fi, eg, ri, mult, mix, icc) in lv.gammas:
      if fi in g4levels and not g4_is_e0(eg, mult, icc):
        out.append((eg, lv, g4levels[fi]))
  out.sort(key=lambda x: x[0])
  return out


def _j_zero(lv):
  """A firm J = 0 ENSDF level ('0+' or '0-')."""
  return lv is not None and re.match(r'^0[+-]$', (lv.J or '').strip()) is not None


def ensdf_pure_e0(p):
  """True for an ENSDF line that is a pure E0 transition: it emits no photon, only conversion electrons (and
  pairs).  Its RI is normally blank, but some datasets fill it: with an upper limit, i.e. no photon seen
  (Pa-228 EC 178.14 keV, RI <= 0.2 and "no gamma seen"; U-232 alpha 831 keV), or between two J = 0 levels,
  which no single photon can connect, with the transition intensity (I-118 B+ 957 keV, RI = TI).  An RI
  measured on any other E0 line is left as a photon."""
  mult = re.sub(r'[\[\]()\s]', '', (p.g.mult or '').upper())
  if mult != 'E0':
    return False
  ri = p.g.ri
  if not (ri.val and ri.val > 0) or ri.qual in ('LT', 'LE'):
    return True
  return _j_zero(p.lvl_i) and _j_zero(p.lvl_f)


def _ensdf_jpi(lv):
  """(J, parity) for a firm single ENSDF assignment such as '3/2-' or '0+'; None if tentative, multiple
  or absent."""
  m = re.match(r'^(\d+)(/2)?([+-])$', (lv.J or '').strip())
  if not m:
    return None
  return (int(m.group(1)) / (2.0 if m.group(2) else 1.0), 1 if m.group(3) == '+' else -1)


def _g4_jpi(g):
  """(J, parity) of a GEANT4 level (J signed by parity; 99 = unknown), or None."""
  if g.J is None or abs(g.J) > 50:
    return None
  return (abs(g.J), -1 if math.copysign(1.0, g.J) < 0 else 1)


def _jpi_conflict(ens_level, g4_level):
  a, b = _ensdf_jpi(ens_level), _g4_jpi(g4_level)
  return a is not None and b is not None and a != b


def edges_near(edges, energy, tol):
  keys = [x[0] for x in edges]
  return edges[bisect.bisect_left(keys, energy - tol):bisect.bisect_right(keys, energy + tol)]


def _same_family(ens_level, g4_level):
  return (ens_level.family == '') == (g4_level.flag == '-')


def _band_offsets(placements, edges):
  """{GEANT4 floating flag ("+X", ...): its offset from the ENSDF levels}.  A floating band sits at one
  unknown offset; each placement offers the offsets of the band edges with its gamma energy, and the
  offset most placements agree on (within 1 keV) is the band's."""
  offers = {}
  for p in placements:
    if p.lvl_i is None or p.lvl_f is None or p.ei is None or p.ef is None or p.energy is None:
      continue
    tol = max(gamma_tol(p.energy, p.g.e.unc), edge_tol(p.energy))
    found = [(a.flag, a.energy - p.ei) for eg, a, b in edges_near(edges, p.energy, tol)
             if a.flag != '-' and a.flag == b.flag and abs((a.energy - p.ei) - (b.energy - p.ef)) <= 2.0 * tol]
    for flag, d in found:
      offers.setdefault(flag, []).append((d, 1.0 / len(found)))
  out = {}
  for flag, ds in offers.items():
    support = lambda x: sum(w for d, w in ds if abs(d - x) <= 1.0)
    best = max((d for d, w in ds), key=lambda x: (support(x), -abs(x)))
    out[flag] = best
  return out


def level_candidates(placements, g4levels, edges):
  """{id(ENSDF level): {G4 level index: weight}}."""
  offsets = _band_offsets(placements, edges)
  votes = {}
  levels = {}
  for p in placements:
    if p.lvl_i is None or p.lvl_f is None or p.ei is None or p.ef is None or p.energy is None:
      continue
    levels[id(p.lvl_i)], levels[id(p.lvl_f)] = p.lvl_i, p.lvl_f
    tol = max(gamma_tol(p.energy, p.g.e.unc), edge_tol(p.energy))
    cands = []
    for eg, a, b in edges_near(edges, p.energy, tol):
      # A floating ENSDF level ("X+...") or GEANT4 level ("+X") may have been resolved since, so
      # the family is not required to agree; the shared gamma energy identifies the edge.  A
      # GEANT4 floating band (both levels "+X") sits at its band offset from the ENSDF levels.
      di, df = a.energy - p.ei, b.energy - p.ef
      if abs(di - df) > 2.0 * tol:
        continue
      near = abs(di) <= MAX_LEVEL_SHIFT and abs(df) <= MAX_LEVEL_SHIFT
      band = a.flag != '-' and a.flag == b.flag and abs(di - offsets.get(a.flag, 1e9)) <= 1.0
      if near or band:
        cands.append((a.index, b.index))
    for ai, bi in cands:
      for lv, gi in ((p.lvl_i, ai), (p.lvl_f, bi)):
        d = votes.setdefault(id(lv), {})
        d[gi] = d.get(gi, 0.0) + 1.0 / len(cands)
  # Keep the well-voted candidates (a spurious vote from an unrelated edge of the same energy is
  # outvoted by the level's other gammas), plus GEANT4 levels at the ENSDF energy.
  out = {}
  for key, d in votes.items():
    top = max(d.values())
    out[key] = {g: w for g, w in d.items() if w >= 0.5 * top}
  for key, lv in levels.items():
    for g in g4levels.values():
      if _same_family(lv, g) and abs(g.energy - lv.energy) <= level_tol(lv.energy):
        d = out.setdefault(key, {})
        d[g.index] = d.get(g.index, 0.0) + WEAK_VOTE
  return out


def consistent_edges(p, energy, cands, g4levels):
  ci = cands.get(id(p.lvl_i), {})
  cf = cands.get(id(p.lvl_f), {})
  if 'FL' in p.g.cont and cf:
    # The evaluator named the final level: of GEANT4's near-degenerate levels only the nearest is it
    # (Sn-104 148.1 keV feeds In-104's 93.48 keV isomer, not the 93.22 keV level).
    near = min(abs(g4levels[g].energy - p.ef) for g in cf)
    cf = {g: w for g, w in cf.items() if abs(g4levels[g].energy - p.ef) <= near + 0.1}
  e0_ok = ensdf_pure_e0(p)      # only a pure ENSDF E0 line may sit on a photon-free edge
  out = []
  for a, wa in ci.items():
    for (fi, eg, ri, mult, mix, icc) in g4levels[a].gammas:
      if fi in cf and (e0_ok or not g4_is_e0(eg, mult, icc)) and abs(eg - energy) <= edge_tol(energy):
        conflict = _jpi_conflict(p.lvl_i, g4levels[a]) or _jpi_conflict(p.lvl_f, g4levels[fi])
        # A pure E0 line prefers GEANT4's photon-free edge.
        conflict = conflict or (e0_ok and not g4_is_e0(eg, mult, icc))
        out.append((conflict, -(wa * cf[fi]), abs(eg - (p.energy if p.energy is not None else energy)),
                    a, fi, eg))
  # An edge whose level spin/parity contradicts a firm ENSDF assignment is dropped when another edge
  # agrees; alone, it is kept (a revised assignment, or GEANT4's spurious near-zero levels in Os-190).
  if any(not x[0] for x in out):
    out = [x for x in out if not x[0]]
  out = [x[1:] for x in out]
  out.sort()
  seen, edges = set(), []
  for _, _, a, b, eg in out:      # GEANT4 can list one edge twice
    if (a, b) not in seen:
      seen.add((a, b))
      edges.append((a, b, eg))
  return edges


class _PerDecay:
  """A library gamma as match.assign sees it: intensity per parent decay, no GEANT4 level."""
  __slots__ = ('lg', 'energy', 'intensity', 'fl')

  def __init__(self, lg, scale):
    self.lg, self.energy, self.intensity, self.fl = lg, lg.energy, lg.intensity * scale, None


def place(lib_gammas, sch, g4levels, lib_branch=1.0):
  """[Result] for every library gamma (same order).  status is one of
  'edges' (consistent GEANT4 edges found), 'no-g4-edge' (ENSDF places it; no consistent GEANT4 edge),
  'no-ensdf-line', 'ensdf-unplaced', 'ensdf-uncertain' (an uncertain or unobserved placement),
  'ensdf-no-final-level', 'ensdf-ambiguous' (two final levels fit), 'no-g4-scheme'.

  Intensities are compared per parent decay: the library's times `lib_branch` (its transition's
  branch ratio; SandiaDecay splits a decay mode by child isomer), ENSDF's times the dataset's BR."""
  plist = sch.all()
  ens_br = sch.ds.BR if sch.ds.BR else 1.0
  saved = [(p, p.photon) for p in plist]
  proxies = [_PerDecay(lg, lib_branch) for lg in lib_gammas]
  try:
    for p in plist:
      if p.photon is not None:
        p.photon *= ens_br
    pairs, un_l, un_e = match.assign(proxies, plist, None)
  finally:
    for p, v in saved:
      p.photon = v
  by_lg = {id(x.lg): p for x, p, c in pairs}
  taken = {id(p) for p in by_lg.values()}
  edges = g4_edges(g4levels) if g4levels else []
  cands = level_candidates(sch.placements, g4levels, edges) if g4levels else {}
  out = []
  for lg in lib_gammas:
    p = by_lg.get(id(lg))
    if p is None:
      out.append(Result(lg, None, 'no-ensdf-line'))
      continue
    if p.lvl_i is None:
      out.append(Result(lg, p, 'ensdf-unplaced'))
      continue
    if p.g.q in '?S':
      out.append(Result(lg, p, 'ensdf-uncertain'))
      continue
    if p.lvl_f is None:
      out.append(Result(lg, p, 'ensdf-no-final-level', note=p.note))
      continue
    if p.ambiguous:
      out.append(Result(lg, p, 'ensdf-ambiguous', note=p.note))
      continue
    if not g4levels:
      out.append(Result(lg, p, 'no-g4-scheme'))
      continue
    found = consistent_edges(p, lg.energy, cands, g4levels)
    if p.g.flag in '&@*':
      # Other placements of a multiply placed gamma that no library record took.
      for q in sch.placements:
        if (q is p or id(q) in taken or q.g.flag not in '&@*' or q.lvl_f is None or q.g.q in '?S'
            or q.energy is None or abs(q.energy - p.energy) > 1e-6):
          continue
        for e in consistent_edges(q, lg.energy, cands, g4levels):
          if all(e[:2] != f[:2] for f in found):
            found.append(e)
    out.append(Result(lg, p, 'edges' if found else 'no-g4-edge', found))
  return out
