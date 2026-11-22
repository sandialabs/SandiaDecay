"""Chain yields: photons per decay of the chain's root at a given age.

This is what a consumer like RelActCalcAuto sees: every line of every progeny,
weighted by that progeny's activity relative to the root.  Activities come from
the analytic Bateman solution summed over every path through the decay graph,
in Decimal arithmetic so nearly-cancelling terms (long-lived root, short-lived
progeny) keep their precision.  Half-lives and branch ratios are the library's.
"""

import decimal
import math
from decimal import Decimal as D

YEAR = 365.25 * 24 * 3600.0
decimal.getcontext().prec = 60


def decay_graph(lib, root):
  """{nuclide: [(child, branch_ratio, transition), ...]} for everything below root."""
  graph, todo = {}, [root]
  while todo:
    n = todo.pop()
    if n in graph:
      continue
    edges = []
    for t in lib.transitions_of(n):
      if t.child and t.br and t.child in lib.nuclides:
        edges.append((t.child, t.br, t))
        todo.append(t.child)
    graph[n] = edges
  return graph


def _paths(graph, root):
  out = []

  def walk(n, path, brs):
    out.append((list(path), list(brs)))
    for child, br, _ in graph.get(n, []):
      walk(child, path + [child], brs + [br])
  walk(root, [root], [])
  return out


def activity_ratios(lib, root, age_s):
  """{nuclide: A(nuclide)/A(root)} at age_s seconds for a pure-root source at t=0."""
  graph = decay_graph(lib, root)
  lam = {}
  for n in graph:
    hl = lib.half_life(n)
    lam[n] = D(0) if math.isinf(hl) else D(math.log(2)) / D(hl)
  t = D(age_s)
  A = {}
  for path, brs in _paths(graph, root):
    n = path[-1]
    if lam[n] == 0:
      continue
    ls = [lam[x] for x in path]
    # Perturb exact duplicates (never expected in a real chain) to keep the formula finite.
    for i in range(len(ls)):
      for j in range(i):
        if ls[i] == ls[j]:
          ls[i] *= D('1.000000001')
    coef = D(1)
    for k in range(len(ls) - 1):
      coef *= D(brs[k]) * ls[k]
    s = D(0)
    for i in range(len(ls)):
      den = D(1)
      for j in range(len(ls)):
        if j != i:
          den *= (ls[j] - ls[i])
      s += (-ls[i] * t).exp() / den
    N = coef * s
    A[n] = A.get(n, D(0)) + ls[-1] * N
  root_A = lam[root] * (-lam[root] * t).exp()
  return {n: float(a / root_A) for n, a in A.items()}


def library_lines(lib, root, age_s, kinds=('gamma', 'xray')):
  """[(energy, yield_per_root_decay, transition, product)] from the library."""
  ratios = activity_ratios(lib, root, age_s)
  out = []
  for n, r in ratios.items():
    for t in lib.transitions_of(n):
      if not t.br:
        continue
      for p in t.products:
        if p.kind in kinds and p.intensity > 0:
          out.append((p.energy, r * t.br * p.intensity, t, p))
  return out


def ensdf_lines(lib, root, age_s, comparisons, exclude=None):
  """Same, but with each transition's gamma intensities replaced by ENSDF's
  (photopeak-weighted); transitions with no ENSDF dataset keep library values.
  `exclude` maps (parent, child, mode) -> energies listed in that dataset but
  emitted by another transition (e.g. Th-234's listing of Pa-234m's IT gamma)."""
  ratios = activity_ratios(lib, root, age_s)
  by_key = {c.tr.key: c for c in comparisons if c.scheme is not None}
  exclude = exclude or {}
  out = []
  for n, r in ratios.items():
    for t in lib.transitions_of(n):
      if not t.br:
        continue
      c = by_key.get(t.key)
      if c is None:
        for p in t.gammas:
          if p.intensity > 0:
            out.append((p.energy, r * t.br * p.intensity, t, p))
        continue
      skip = exclude.get(t.key, [])
      for p in c.scheme.all():
        if p.photon is None or any(abs(p.energy - e) < 0.05 for e in skip):
          continue
        w = c.scheme.photopeak_weight(p)
        if w > 0:
          out.append((p.energy, r * t.br * p.photon * w, t, p))
  return out


def hpge_fwhm(e):
  return math.sqrt(0.79 + 0.0017 * e)


def czt_fwhm(e):
  return 0.025 * math.sqrt(662.0 * max(e, 1.0))


def cluster(lines, fwhm, k=1.0):
  """Single-linkage clusters of (energy, yield, ...) within k*FWHM; returns
  [(centroid, total_yield, members)]."""
  srt = sorted(lines, key=lambda x: x[0])
  out, cur = [], []
  for ln in srt:
    if cur and ln[0] - cur[-1][0] > k * fwhm(0.5 * (ln[0] + cur[-1][0])):
      out.append(cur)
      cur = []
    cur.append(ln)
  if cur:
    out.append(cur)
  res = []
  for c in out:
    tot = sum(x[1] for x in c)
    cen = sum(x[0] * x[1] for x in c) / tot if tot > 0 else c[0][0]
    res.append((cen, tot, c))
  return res


def compare_yields(lib, comparisons, root, age_s, fwhm, k=1.0, exclude=None, min_yield=0.0):
  """Cluster library and ENSDF-substituted chain lines together at k*FWHM and
  return one row per cluster: centroid, library yield, ENSDF yield, members."""
  L = library_lines(lib, root, age_s, kinds=('gamma',))
  E = ensdf_lines(lib, root, age_s, comparisons, exclude)
  tagged = [(e, y, 'L', t, p) for e, y, t, p in L] + [(e, y, 'E', t, p) for e, y, t, p in E]
  rows = []
  for cen, _, members in cluster(tagged, fwhm, k):
    yl = sum(m[1] for m in members if m[2] == 'L')
    ye = sum(m[1] for m in members if m[2] == 'E')
    if max(yl, ye) < min_yield:
      continue
    def desc(src):
      out = {}
      for m in members:
        if m[2] == src:
          key = '%s %.2f' % (m[3].parent, m[0])
          out[key] = out.get(key, 0.0) + m[1]
      return '; '.join('%s=%.3g' % kv for kv in sorted(out.items(), key=lambda kv: -kv[1]))
    rows.append({'centroid': cen, 'lib': yl, 'ens': ye,
                 'ratio': (yl / ye) if ye > 0 else float('inf'),
                 'lib_members': desc('L'), 'ens_members': desc('E')})
  return rows
