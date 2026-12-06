"""Assign library gammas to ENSDF placements within one decay transition.

Energy alone cannot separate doublets (e.g. Pa-234's two 880.5 keV placements),
so the cost also uses the initial level (when the enricher gave the library
gamma a GEANT4 `fl`) and the intensity ratio.  Candidates are grouped into
connected components (lines within the energy window of one another) and each
component is solved exactly by enumeration when small, greedily otherwise.
"""

import itertools
import math

UNMATCHED_COST = 60.0


def energy_window(e_lib, p):
  de = p.g.e.unc if p.g.e.unc is not None else 0.1
  return max(0.5, 3.0 * de, 2e-4 * e_lib)


def pair_cost(lg, p, g4levels):
  dE = abs(lg.energy - p.energy)
  win = energy_window(lg.energy, p)
  if dE > win:
    return None
  cost = (dE / max(0.05, (p.g.e.unc or 0.05))) ** 2
  cost = min(cost, 25.0)
  # Initial-level consistency from the library's GEANT4 topology, when present.
  if g4levels is not None and lg.fl is not None and p.ei is not None and lg.fl in g4levels:
    dl = abs(g4levels[lg.fl].energy - p.ei)
    if dl > 1.5:
      cost += 20.0
    else:
      cost -= 2.0 * (1.5 - dl)       # reward an exact level match (doublets)
  # Intensity agreement (log ratio), capped: it only breaks ties between doublet
  # members and must not unmatch a line whose intensity is grossly wrong.
  if p.photon and lg.intensity > 0:
    cost += min(15.0, 1.5 * math.log(lg.intensity / p.photon) ** 2)
  elif lg.intensity > 0 and not p.photon:
    # A placement without an ENSDF intensity (uncertain, unobserved or unquantified) may be a weak
    # library line, but is unlikely to be a strong one: Ag-105's 344.52 keV line (0.41 per decay) took
    # the '?' 344.51 keV placement over the RI-1000 344.61 keV one on energy alone.  Only lines above
    # 1 % per decay pay more, so near-equal weak doublets are not reshuffled by rounding.
    cost += 3.0 + min(12.0, 1.5 * max(0.0, math.log10(lg.intensity / 1e-2)) ** 2)
  return cost


def assign(lib_gammas, placements, g4levels=None, max_exact=8):
  """Return (pairs, unmatched_lib, unmatched_ens); pairs is a list of (lg, p, cost)."""
  cands = {}
  for i, lg in enumerate(lib_gammas):
    for j, p in enumerate(placements):
      c = pair_cost(lg, p, g4levels)
      if c is not None:
        cands[(i, j)] = c
  # connected components over the bipartite candidate graph
  parent = {}

  def find(x):
    while parent.setdefault(x, x) != x:
      parent[x] = parent[parent[x]]
      x = parent[x]
    return x

  for (i, j) in cands:
    parent[find(('L', i))] = find(('E', j))
  comps = {}
  for (i, j) in cands:
    comps.setdefault(find(('L', i)), set()).add((i, j))

  pairs = []
  used_l, used_e = set(), set()
  for edges in comps.values():
    Ls = sorted({i for i, _ in edges})
    Es = sorted({j for _, j in edges})
    best = None
    if len(Ls) <= max_exact and len(Es) <= max_exact:
      # enumerate injective partial assignments of Ls into Es
      for k in range(min(len(Ls), len(Es)), -1, -1):
        for lsub in itertools.combinations(Ls, k):
          for esub in itertools.permutations(Es, k):
            if not all((l, e) in cands for l, e in zip(lsub, esub)):
              continue
            c = sum(cands[(l, e)] for l, e in zip(lsub, esub))
            c += UNMATCHED_COST * ((len(Ls) - k) + (len(Es) - k)) / 2.0
            if best is None or c < best[0]:
              best = (c, list(zip(lsub, esub)))
    else:
      chosen = []
      ul, ue = set(), set()
      for (l, e), c in sorted(((k, v) for k, v in cands.items() if k in edges), key=lambda kv: kv[1]):
        if l in ul or e in ue:
          continue
        chosen.append((l, e))
        ul.add(l)
        ue.add(e)
      best = (0.0, chosen)
    for l, e in best[1]:
      pairs.append((lib_gammas[l], placements[e], cands[(l, e)]))
      used_l.add(l)
      used_e.add(e)
  un_l = [lg for i, lg in enumerate(lib_gammas) if i not in used_l]
  un_e = [p for j, p in enumerate(placements) if j not in used_e]
  return pairs, un_l, un_e
