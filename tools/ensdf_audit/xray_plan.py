#!/usr/bin/env python3
"""Make SandiaDecay's decay x-rays give the evaluated yield per parent decay, as an xmledit plan.

See ensdfaudit/xrays.py for the convention (an x-ray intensity is conditional on its transition; every
transition of a parent into one daughter element carries the same list, I = Y / sum(br)) and the two
references.  For each parent and daughter element (a "group": I-123's Te-123m and Te-123 branches are one
group), and each shell (K; L for Z >= 69), this script

1. takes the yield per parent decay that the library gives, sum(br_i * I_i) over the group;
2. chooses a reference yield from IAEA and ENDF, each source's value taken for the parent alone (less the
   IT x-rays of daughter isomers when its own gamma list shows it includes them), as described in decide()
   and the ensdf_audit README;
3. leaves the group alone when the library is within 5 % (K; 20 % for L) or 0.002 (L: 0.003) per decay of
   the reference, so lines that were reviewed against data keep their values; never lets a single,
   uncorroborated source more than halve a physically possible library value (an incomplete evaluation is
   likelier, e.g. Cm-239's EC at 0.05 K x-rays per decay) unless the library's own EC K-capture fractions and
   K conversion coefficients back it; and, for a group with no usable reference, removes x-rays that copy a
   daughter isomer's IT x-rays, or, if the transitions' branch ratios sum to 0.5-2 but not 1, reads the list
   as the 2019 per-parent copy and divides it by that sum, recording the per-parent value in an
   "xray-basis:" transition comment, which later runs keep;
4. otherwise rewrites the shell on every transition of the group: the existing lines (or, for a group with
   none, the element's most common line set in the library) with K-alpha1, K-alpha2, K'b1 and K'b2 set to
   the reference's group values (sub-lines keep their split), all divided by sum(br) of the group.

Parents whose x-rays were set from measurements in earlier reviews (PROTECTED) are reported, never
rewritten; nor are the K x-rays of the transitions listed in config/xray_k_reviewed.txt (resolved Th/Pa/U
K sub-lines with evaluated group totals; their L x-rays follow the rules above).

Usage:
  xray_plan.py fetch <sandia.decay.xml> <iaea snapshot dir>
  xray_plan.py <sandia.decay.xml> <iaea snapshot dir> <ENDF-B-VIII.0_decay.zip> <plan.json>
               [--report groups.tsv] [--apply out.xml]
The IAEA snapshot holds one decay_rads x-ray CSV per (Z,A), x_<A><symbol>.csv, from
https://nds.iaea.org/relnsd/v1/data?fields=decay_rads&nuclides=<A><symbol>&rad_types=x ; the ENDF zip is
https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_decay.zip ; `fetch` also gets the gamma CSV,
g_<A><symbol>.csv (rad_types=g), of every parent that feeds an IT isomer.  Running the script on its own
output gives an empty plan.
"""

import collections
import csv
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ensdfaudit import sdxml, xmledit, xrays  # noqa: E402

TOL = {'K': (0.05, 0.002), 'L': (0.20, 0.003)}   # (relative, absolute per decay) agreement with the reference
REF_AGREE = (0.15, 0.003)                          # IAEA vs ENDF
SPREAD = {'K': 1.0, 'L': 1.5}   # where IAEA and ENDF disagree, a library value within this factor of
                                # their range is kept (L only: RADLIST/IAEA L yields are unreliable)
L_MIN_Z = 69                                       # L lines reach 10 keV from Tm (Z = 69)

# x-ray values set from measurements or reviewed evaluations; reported, never rewritten.
PROTECTED = {
  'Th234': 'Pa K x-rays x2.45 from LANL micro-calorimeter spectra (SandiaDecay bc24b62)',
  'Th231': 'Pa L x-rays scaled to 2017Le03 measured group totals (SandiaDecay 2790041)',
  'Eu152': 'EC branch products reviewed as transition-conditional (enrich_cascade_data identity check)',
}
# Parents whose protection covers only some daughter elements (Eu-152: the EC branch's Sm, not the beta- branch's Gd).
PROTECTED_ELEMENTS = {'Eu152': {62}}
XRAY_BASIS = 'xray-basis:'   # transition comment holding a group's per-parent yield read from the 2019 copy
# Transitions whose K x-rays were restructured to resolved Th/Pa/U sub-lines (SandiaDecay 00f6f22).
with open(os.path.join(HERE, 'config', 'xray_k_reviewed.txt')) as _f:
  K_REVIEWED = {tuple(ln.split()) for ln in _f if ln.strip() and not ln.startswith('#')}
# The 2026-10 U-238/U-235 chain reviews checked every decay's lines (L x-ray totals against DDEP).
for _cfg in ('u238_chain.json', 'u_lowE.json'):
  with open(os.path.join(HERE, 'config', _cfg)) as _f:
    for _t in json.load(_f)['transitions']:
      PROTECTED.setdefault(_t['parent'], 'reviewed with the U-chain decay data (config/%s)' % _cfg)


def basis_mark(elem, shell, value):
  return '%s %s %s x-rays per parent decay %.6g' % (XRAY_BASIS, elem, shell, value)


def read_basis(members, elem, shell):
  """The per-parent value an earlier run recorded for this group, or None."""
  pat = re.compile(r'%s %s %s x-rays per parent decay ([0-9.eE+-]+)' % (re.escape(XRAY_BASIS), elem, shell))
  for t in members:
    for _, c in t.comments:
      m = pat.search(c)
      if m:
        return float(m.group(1))
  return None


def close(a, b, tol):
  return abs(a - b) <= max(tol[0] * max(abs(a), abs(b)), tol[1])


def fmt(v):
  return '%.4G' % v


class Library:
  def __init__(self, path):
    self.lib = sdxml.Library(path)
    self.nuc = {}
    for s, a in self.lib.nuclides.items():
      hl = a.get('halfLife')
      self.nuc[s] = dict(z=int(a['atomicNumber']), a=int(a['massNumber']), iso=int(a.get('isomerNumber', 0)),
                         hl=float('inf') if hl in (None, 'INF') else float(hl))
    self.sym = {}
    self.kalpha = {}
    cur = None
    for ln in self.lib.lines:
      s = ln.strip()
      if s.startswith('<element '):
        a = sdxml.attrs(s)
        self.sym[int(a['atomicNumber'])] = a['symbol']
        cur = None if s.endswith('/>') else int(a['atomicNumber'])
      elif s.startswith('</element'):
        cur = None
      elif cur is not None and s.startswith('<xray ') and float(sdxml.attrs(s)['relintensity']) == 1.0:
        self.kalpha[cur] = float(sdxml.attrs(s)['energy'])
    self.by_parent = collections.OrderedDict()
    for t in self.lib.transitions:
      self.by_parent.setdefault(t.parent, []).append(t)
    self.templates = {'K': self._templates('K'), 'L': self._templates('L')}

  def ka(self, z):
    return self.kalpha.get(z, 0.0102 * (z - 1) ** 2)

  def dz(self, t):
    return self.nuc[t.child]['z'] if t.child in self.nuc else None

  def groups(self, p):
    out = collections.OrderedDict()
    for t in self.by_parent.get(p, []):
      dz = self.dz(t)
      if dz is not None:
        out.setdefault(dz, []).append(t)
    return out

  def _templates(self, shell):
    """Element Z -> the most common list of [assignment, energy, weight, extra] among its decays."""
    seen = collections.defaultdict(collections.Counter)
    example = {}
    for t in self.lib.transitions:
      dz = self.dz(t)
      xs = lines_of(t, shell)
      if dz is None or not xs:
        continue
      key = tuple((x.a['assignment'], x.a['energy']) for x in xs)
      seen[dz][key] += 1
      example.setdefault((dz, key), xs)
    out = {}
    for dz, c in seen.items():
      key = c.most_common(1)[0][0]
      out[dz] = example[(dz, key)]
    return out


def lines_of(t, shell):
  return [x for x in t.xrays if xmledit.shell_of(x.a.get('assignment')) == shell]


def extra_attrs(x):
  return {k: v for k, v in x.a.items() if k not in ('energy', 'intensity', 'assignment')}


# --------------------------------------------------------------------------- references
def emitting_its(L, c):
  """The IT transitions of isomer c that carry radiation.  An IT with no products is an exit added so the isomer's
  atoms reach the ground state while its parent's transitions keep its de-excitation lines (Ir-187m, I-133m2,
  Sb-129m2; 2026-12-05): its radiation is part of the parent's, so there is no isomer share to take off."""
  return [ct for ct in L.by_parent.get(c, []) if ct.mode == 'it' and ct.products]


def snapshot_files(L):
  """[(z, a, 'x' | 'g')]: the IAEA CSVs `fetch` downloads for the parents of `L` (x-rays of every parent,
  gammas of every parent that feeds an IT isomer)."""
  todo = [(z, a, 'x') for z, a in sorted({(L.nuc[p]['z'], L.nuc[p]['a']) for p in L.by_parent if p in L.nuc})]
  feeds_isomer = set()
  for p, ts in L.by_parent.items():
    for t in ts:
      c = t.child
      if (p in L.nuc and c in L.nuc and L.nuc[c]['iso'] > 0
          and emitting_its(L, c)):
        feeds_isomer.add((L.nuc[p]['z'], L.nuc[p]['a']))
  return todo + [(z, a, 'g') for z, a in sorted(feeds_isomer)]


ENDF_MIN_FILES = 3000   # ENDF/B-VIII.0's decay sublibrary has 3,821 files


class References:
  def __init__(self, L, iaea_dir, endf_zip):
    self.L = L
    self.iaea_dir = iaea_dir
    # Fail closed: a missing CSV reads as "IAEA has no data", and a group without references falls to the
    # no-reference rules, which would rewrite groups an earlier run set from the references.
    missing = [n for n in ('%s_%d%s.csv' % (rad, a, L.sym.get(z, '?').lower()) for z, a, rad in snapshot_files(L))
               if not os.path.exists(os.path.join(iaea_dir, n))]
    if missing:
      raise SystemExit('%s lacks %d of the IAEA CSVs for this XML (e.g. %s); run "xray_plan.py fetch" first'
                       % (iaea_dir, len(missing), ', '.join(missing[:3])))
    self.endf = xrays.load_endf(endf_zip)
    if len(self.endf) < ENDF_MIN_FILES:
      raise SystemExit('%s holds %d ENDF decay files; expected the ENDF/B-VIII.0 decay sublibrary (3,821)'
                       % (endf_zip, len(self.endf)))
    self._ia = {}
    self.f10 = self._l10_fractions()

  def others(self, p):
    """[(isomer number, half-life)] of the library's other states of p's (Z, A), for one-to-one level matching."""
    if not hasattr(self, '_sib'):
      self._sib = collections.defaultdict(list)
      for s, v in self.L.nuc.items():
        self._sib[(v['z'], v['a'])].append(s)
    n = self.L.nuc[p]
    return [(self.L.nuc[s]['iso'], self.L.nuc[s]['hl']) for s in self._sib[(n['z'], n['a'])] if s != p]

  def iaea(self, p):
    """{dz: yields} per decay of p, {} if IAEA lists no x-rays for p's level, None if not in the snapshot."""
    if p in self._ia:
      return self._ia[p]
    n = self.L.nuc[p]
    rows = xrays.iaea_rows(self.iaea_dir, n['z'], n['a'], self.L.sym.get(n['z'], '?'))
    out = None
    if rows is not None:
      rs = xrays.iaea_match(rows, n['iso'], n['hl'], self.others(p)) if rows else None
      out = dict(xrays.iaea_yields(rs)) if rs else None
    self._ia[p] = out
    return out

  def endf_of(self, p):
    n = self.L.nuc[p]
    v = xrays.endf_match(self.endf, n['z'], n['a'], n['iso'], n['hl'], self.others(p))
    y = xrays.endf_yields(v, self.L.ka) if v else None
    return dict(y) if y else None

  def _l10_fractions(self):
    """Daughter Z -> median over ENDF files of (L >= 10 keV) / (all L), for IAEA's aggregated L line."""
    fr = collections.defaultdict(list)
    for v in self.endf.values():
      y = xrays.endf_yields(v, self.L.ka)
      for dz, g in (y or {}).items():
        if g['L'] > 1e-4:
          fr[dz].append(g['L10'] / g['L'])
    return {dz: sorted(f)[len(f) // 2] for dz, f in fr.items()}

  def isomer_it(self, p, dz):
    """The x-rays of element dz, per decay of p, from the IT of the daughter isomers p feeds ("the isomer share"):
    IAEA's, or, for an isomer IAEA gives none for (Ag-109m: ENSDF has no separate dataset, its x-rays are in
    Cd-109's), the library's own IT x-rays (L10: library L lines, already >= 10 keV).  'isomers' lists
    (isomer, br, strongest IT photon (E, I per IT decay) or None) for the gamma-list test."""
    out = dict(KA1=0.0, KA2=0.0, KpB1=0.0, KpB2=0.0, K=0.0, L=0.0, L10=0.0, isomers=[])
    for t in self.L.by_parent.get(p, []):
      c = t.child
      if c not in self.L.nuc or self.L.nuc[c]['iso'] == 0 or self.L.nuc[c]['z'] != dz:
        continue
      its = emitting_its(self.L, c)
      if not its:
        continue
      # The isomer's strongest IT photon that p's own decay does not also emit within 0.5 keV: Te-125m's
      # 35.5 keV line is also one of Sb-125's, so it cannot show whether a dataset includes Te-125m.
      own = [g.energy for pt in self.L.by_parent.get(p, []) for g in pt.gammas
             if (pt.br or 0.0) * g.intensity > 1e-5]
      best = None
      for ct in its:
        for g in ct.gammas:
          if g.a.get('e0Verified') == '1' or any(abs(g.energy - e) < 0.5 for e in own):
            continue
          v = (ct.br or 0.0) * g.intensity
          if best is None or v > best[1]:
            best = (g.energy, v)
      out['isomers'].append((c, t.br or 0.0, best if best and best[1] > 0.0 else None))
      y = self.iaea(c)
      if y and dz in y:
        for k in ('KA1', 'KA2', 'KpB1', 'KpB2', 'K', 'L'):
          out[k] += (t.br or 0.0) * y[dz].get(k, 0.0)
        continue
      for ct in its:
        w = (t.br or 0.0) * (ct.br or 0.0)
        for x in ct.xrays:
          a = x.a.get('assignment', '')
          g = xrays.K_GROUP_OF.get(a)
          if g:
            out[g] += w * x.intensity
            out['K'] += w * x.intensity
          elif a.startswith('L'):
            out['L10'] += w * x.intensity
    return out

  def endf_has(self, sym):
    """Does ENDF have a decay file for this nuclide (state)?"""
    n = self.L.nuc[sym]
    return xrays.endf_match(self.endf, n['z'], n['a'], n['iso'], n['hl'], self.others(sym)) is not None

  def gamma_lines(self, p, source):
    """[(E keV, I per decay of p)] of a source's dataset for p, or None when it is not known."""
    n = self.L.nuc[p]
    if source == 'iaea':
      rows = xrays.iaea_gamma_rows(self.iaea_dir, n['z'], n['a'], self.L.sym.get(n['z'], '?'))
      if rows is None:
        return None
      rows = (xrays.iaea_match(rows, n['iso'], n['hl'], self.others(p)) or []) if rows else []
      # A line ENSDF lists without an intensity is kept with intensity None: present, amount unknown.
      return [(xrays._fnum(r.get('energy'), -1.0),
               None if xrays._fnum(r.get('intensity')) is None else xrays._fnum(r.get('intensity')) / 100.0)
              for r in rows]
    v = xrays.endf_match(self.endf, n['z'], n['a'], n['iso'], n['hl'], self.others(p))
    return None if (v is None or v.get('g') is None) else v['g']


def lists_isomers(lines, isomers):
  """Does a dataset with gamma `lines` include the daughter isomers' IT radiation?  For each isomer, the lines
  within 1 keV of its strongest IT photon that p's own decay does not also emit (library and ENSDF energies
  differ by up to ~0.8 keV: Sn-132m 374.3 / 375.1 keV) are summed and compared with br * the photon's
  intensity: under 0.3x, not listed (unless a line there has no intensity given, Ir-189m's 258.3 keV in IAEA:
  then it cannot be told); 0.3-3x, listed; over 3x, something else is there too (Sn-104's 93.2 keV next to
  In-104m's 93.5 keV), so it cannot be told.  True / False, or None when it cannot be told."""
  if lines is None or not isomers:
    return None
  votes = []
  for iso, br, best in isomers:
    if best is None or br * best[1] < 1e-5:
      continue
    near = [i for e, i in lines if abs(e - best[0]) < 1.0]
    have = sum(i for i in near if i is not None)
    want = br * best[1]
    if have < 0.3 * want:
      votes.append(None if any(i is None for i in near) else False)
    else:
      votes.append(True if have <= 3.0 * want else None)
  if not votes:
    return None
  return True if all(v is True for v in votes) else (False if all(v is False for v in votes) else None)


def candidates(R, p, dz, shell):
  """Reference yields per decay of p for element dz and `shell`: {name: (value, target)}, names 'iaea' and 'endf'
  and, where p feeds daughter isomers with IT x-rays, 'iaea-isomer' and 'endf-isomer' (the source less the isomer
  share).  A K target is a dict of the four K groups (or {'K': total} for ENDF); an L target is the value.  Also
  returns the isomer share and whether each source's gamma list shows it includes the isomers (True/False/None)."""
  ia, en = R.iaea(p), R.endf_of(p)
  # A source counts only if it lists x-rays of this element for p: IAEA and ENDF often have x-rays for one
  # decay mode of a parent and none for another it certainly has (Hg-193m's EC to Au in IAEA).
  iy = None if ia is None else ia.get(dz)
  ey = None if en is None else en.get(dz)
  iso = R.isomer_it(p, dz)
  out = collections.OrderedDict()
  if shell == 'K':
    vs = iso['K']
    if iy is not None:
      out['iaea'] = (iy['K'], dict({g: iy[g] for g in xrays.K_GROUPS}, KB_only=iy.get('KB_only', False)))
      if vs > 0.0:
        t = {g: max(iy[g] - iso[g], 0.0) for g in xrays.K_GROUPS}
        out['iaea-isomer'] = (sum(t.values()), dict(t, KB_only=iy.get('KB_only', False)))
    if ey is not None:
      out['endf'] = (ey['K'], {'K': ey['K']})
      if vs > 0.0:
        v = max(ey['K'] - vs, 0.0)
        out['endf-isomer'] = (v, {'K': v})
  else:
    # IAEA gives one aggregated L line; take the part above 10 keV as ENDF splits it for this parent, else
    # as ENDF does on average for this element.
    f10 = (ey['L10'] / ey['L']) if (ey and ey['L'] > 1e-4) else R.f10.get(dz, 1.0 if dz >= 81 else None)
    if f10 is None:
      # No ENDF L file for this element: IAEA's aggregated L line cannot be cut at 10 keV (from Tl, L-alpha is
      # above it; Hg's half is below), so it is not used.
      iy, f10 = None, 0.0
    vs = iso['L'] * f10 + iso['L10']
    if iy is not None:
      out['iaea'] = (iy['L'] * f10, iy['L'] * f10)
      if vs > 0.0:
        v = max(iy['L'] * f10 - vs, 0.0)
        out['iaea-isomer'] = (v, v)
    if ey is not None:
      out['endf'] = (ey['L10'], ey['L10'])
      if vs > 0.0:
        v = max(ey['L10'] - vs, 0.0)
        out['endf-isomer'] = (v, v)
  inc = {}
  if vs > 0.0:
    for s in ('iaea', 'endf'):
      if s in out:
        inc[s] = lists_isomers(R.gamma_lines(p, s), iso['isomers'])
    if 'endf' in out and inc.get('endf') is None and iso['isomers']:
      # ENDF keeps a daughter isomer apart only if it has a file for it; without one (Po-205m, 0.6 ms, under
      # At-205) the parent's file includes the isomer's de-excitation.
      sep = [R.endf_has(c) for c, br, best in iso['isomers']]
      inc['endf'] = False if all(sep) else (True if not any(sep) else None)
  return out, vs, inc


def decide(S, cands, shell, modes, share, B, inc, est=None):
  """(candidate name to set, or None to leave the library alone, source label).

  Each source's value for p alone is its value less the isomer share when its own gamma list for p shows the
  daughter isomers' IT lines (`inc`; IAEA's Cs-137 lists Ba-137m's 661.7 keV, ENDF's Bi-207 lists Pb-207m's
  1063.7 keV), else its value as given; when that cannot be told, both readings are candidates.
  - IAEA and ENDF agreeing (15 %, or 0.003 per decay; the readings the evidence allows): that is the reference.
  - One source only: that one (both readings if it cannot be told whether it includes the isomers).
  - They disagree: the reading of each nearest the other are both candidates; the library is left alone if it
    matches one or lies between them (or, for L, within SPREAD of their range: RADLIST/IAEA L yields omit the
    conversion of lines without RI); if the branches sum to other than 1 and the library's value read as one
    per-parent copy (value / sum(br)) falls in that range, it is kept as that; otherwise it is moved to the
    nearest candidate (absolute); for K, to the IAEA reading instead when the library's own atomic data back it
    (`est`: omega_K x (EC K captures + K conversions), when complete, within 15 %) and not the ENDF one (Hg-203:
    IAEA 0.124, ENDF 0.162, estimate 0.125, DDEP 0.129).  Only that direction counts: the library's gamma
    intensities and conversion coefficients mostly share ENDF's evaluation, so the estimate reproduces ENDF
    (Cs-136: 0.0762 both) whether or not ENDF is right (NuDat 2018 and IAEA give 0.099).  A shell the library lacks takes the larger candidate for an EC/b+ group (the
    usual disagreement is an evaluation without EC K capture, e.g. Gd-144: IAEA 0.004, ENDF 0.42), else the
    IAEA reading for K, the ENDF one for L (whose lines carry the 10 keV cut).
  The library is "matched" within TOL."""
  tol = TOL[shell]
  if not cands:
    return None, 'none'

  def readings(base):
    if base not in cands:
      return []
    if base + '-isomer' not in cands:
      return [base]
    flag = inc.get(base)
    return [base + '-isomer'] if flag is True else ([base] if flag is False else [base, base + '-isomer'])

  ia_opts, en_opts = readings('iaea'), readings('endf')
  if ia_opts and en_opts:
    pairs = [(a, e) for a in ia_opts for e in en_opts if close(cands[a][0], cands[e][0], REF_AGREE)]
    if pairs:
      # The closest pair, unless pairs are within a quarter of the isomer share of each other (Sn-104's raw and
      # isomer-less readings agree equally well): then the one needing fewer subtractions the evidence does not
      # require.
      dist = lambda ae: abs(cands[ae[0]][0] - cands[ae[1]][0])
      unforced = lambda ae: sum(n.endswith('-isomer') and inc.get(n.split('-')[0]) is not True for n in ae)
      dmin = min(dist(ae) for ae in pairs)
      near = [ae for ae in pairs if dist(ae) <= dmin + 0.25 * share]
      a, e = min(near, key=lambda ae: (unforced(ae), dist(ae)))
      names, src = [a], '%s~%s' % (a, e)
      lo2, hi2 = sorted((cands[a][0], cands[e][0]))
      if S > 0.0 and (close(S, cands[e][0], tol) or lo2 <= S <= hi2):
        return None, src     # the library matches the other agreeing source, or lies between them (Ba-133)
    else:
      a, e = min(((a, e) for a in ia_opts for e in en_opts), key=lambda ae: abs(cands[ae[0]][0] - cands[ae[1]][0]))
      names, src = [a, e], 'disagree'
  else:
    names = ia_opts or en_opts
    base = 'iaea' if ia_opts else 'endf'
    flag = inc.get(base)
    src = base + ('' if base + '-isomer' not in cands else
                  '(isomer listed)' if flag is True else '(isomer not listed)' if flag is False else '(isomer?)')
  if S <= 0.0 and len(names) > 1:
    names = [n for n in names]      # nothing to keep: go straight to choosing what to add (below)
  elif any(close(S, cands[n][0], tol) for n in names):
    return None, src
  if len(names) == 1:
    return names[0], src
  lo, hi = min(cands[n][0] for n in names), max(cands[n][0] for n in names)
  if S > 0.0 and lo <= S <= hi:
    return None, src
  if S > 0.0 and abs(B - 1.0) > 0.05:
    # The 2019 import copied a per-parent value onto each transition; read that way, is it right?
    c = S / B
    if lo <= c <= hi or any(close(c, cands[n][0], tol) for n in names):
      cands['library/sum(br)'] = (c, {'K': c} if shell == 'K' else c)
      return 'library/sum(br)', src
  if lo / SPREAD[shell] <= S <= hi * SPREAD[shell]:
    return None, src
  if est and shell == 'K':
    best = min(names, key=lambda n: abs(math.log(max(cands[n][0], 1e-12) / est)))
    if (best.startswith('iaea') and close(cands[best][0], est, REF_AGREE)
        and not any(close(cands[n][0], est, REF_AGREE) for n in names if n.startswith('endf'))):
      return best, src + '+estimate'
  if S > 0.0:
    return min(names, key=lambda n: abs(cands[n][0] - S)), src
  if any(n.endswith('-isomer') for n in names) and all(n.endswith('-isomer') or n + '-isomer' in names
                                                       for n in names):
    # It cannot be told whether the source includes the daughter isomers: a value at least the isomer share
    # most likely does (Po-205m2: IAEA 0.674, Po-205m share 0.633), so add the parent's own part only.
    base = [n for n in names if not n.endswith('-isomer')]
    if base and cands[base[0]][0] >= 0.9 * share:
      return base[0] + '-isomer', src
  if shell == 'K' and ({'ec', 'b+'} & set(modes)):
    return max(names, key=lambda n: cands[n][0]), src
  pref = [n for n in names if n.startswith('endf')] if shell == 'L' else [n for n in names if n.startswith('iaea')]
  return (pref or names)[0], src


# --------------------------------------------------------------------------- new line lists
def k_new_lines(pattern, template, target, B):
  """[[assignment, energy, intensity, extra], ...] per transition for K `target` (per parent decay)."""
  def groups_of(xs):
    g = collections.OrderedDict((k, []) for k in xrays.K_GROUPS)
    for x in xs:
      k = xrays.K_GROUP_OF.get(x.a['assignment'])
      if k:
        g[k].append(x)
    return g

  pg = groups_of(pattern or template)
  tg = groups_of(template or pattern)
  weights = {k: sum(x.intensity for x in v) for k, v in pg.items()}
  if 'KA1' not in target:   # only a total: split as the pattern does
    tot = sum(weights.values())
    target = {k: target['K'] * w / tot for k, w in weights.items()}
  elif target.get('KB_only') and weights['KpB1'] + weights['KpB2'] > 0:
    kb = target['KpB1']
    s = weights['KpB1'] + weights['KpB2']
    target = dict(target, KpB1=kb * weights['KpB1'] / s, KpB2=kb * weights['KpB2'] / s)
  out = []
  for k in xrays.K_GROUPS:
    want = target.get(k, 0.0)
    xs = pg[k] if weights[k] > 0 else tg[k]
    w = sum(x.intensity for x in xs)
    if want <= 0.0:
      continue
    if w <= 0.0:   # no line of this group in the pattern or the template: the group is dropped
      continue
    for x in xs:
      v = want * x.intensity / w / B
      out.append([x.a['assignment'], x.a['energy'], fmt(v), extra_attrs(x)])
  out.sort(key=lambda n: float(n[1]))
  return out


def l_new_lines(pattern, template, target, B):
  xs = pattern or template
  w = sum(x.intensity for x in xs)
  out = [[x.a['assignment'], x.a['energy'], fmt(target * x.intensity / w / B), extra_attrs(x)]
         for x in xs if x.intensity > 0.0]
  out.sort(key=lambda n: float(n[1]))
  return out


# --------------------------------------------------------------------------- plan
def make_plan(L, R):
  ops = []
  report = []
  occ = collections.Counter()
  tr_occ = {}
  for t in L.lib.transitions:            # occurrence index among transitions with the same key
    tr_occ[id(t)] = occ[t.key]
    occ[t.key] += 1
  dup_keys = {k for k, c in occ.items() if c > 1}

  for p, ts in L.by_parent.items():
    if p not in L.nuc:
      continue
    for dz, members in L.groups(p).items():
      B = sum(t.br or 0.0 for t in members)
      for shell in ('L', 'K'):     # L first, so lines added to an empty transition come out in energy order
        if shell == 'L' and dz < L_MIN_Z:
          continue
        if shell == 'K' and L.ka(dz) * 1.12 < xrays.EMIN:   # no K line reaches 10 keV
          continue
        have = [lines_of(t, shell) for t in members]
        sd_full = sum((t.br or 0.0) * sum(x.intensity for x in xs) for t, xs in zip(members, have))
        first = next((i for i, xs in enumerate(have) if xs), None)
        # the pre-2026-12 de-dup kept only the first transition of the parent into this element
        sd_cur = (members[0].br or 0.0) * sum(x.intensity for x in have[0])
        # Read as the 2019 import wrote it (one per-parent value copied onto each transition carrying x-rays),
        # the library's per-parent yield is sd_full / Bx.
        Bx = sum((t.br or 0.0) for t, xs in zip(members, have) if xs)
        per_copy = sd_full / Bx if Bx > 0.0 else 0.0
        # A group an earlier run read as a 2019 per-parent copy keeps the per-parent value it recorded.
        elem = L.sym.get(dz, '?')
        marked = read_basis(members, elem, shell)
        # (Only for sums from 0.5 to 2: beyond that the reading would move a value by a large factor on the
        # strength of a convention alone.)
        by_convention = sd_full > 0.0 and abs(Bx - 1.0) > 0.05 and 0.5 <= Bx <= 2.0 and marked is None
        est, est_complete = (xrays.estimate_k(members, dz, 1.16 * L.ka(dz)) if shell == 'K' else (None, False))
        cands, iso_share, iso_inc = candidates(R, p, dz, shell)
        pick, src = decide(sd_full, cands, shell, {t.mode for t in members}, iso_share, Bx if Bx > 0.0 else B,
                           iso_inc, est if (est_complete and est > 0.0) else None)
        note = ''
        if marked is not None:
          cands = collections.OrderedDict([('library/sum(br)', (marked, {'K': marked} if shell == 'K' else marked))])
          pick = None if close(sd_full, marked, TOL[shell]) else 'library/sum(br)'
          src = 'xray-basis'
        if pick in ('iaea', 'endf') and src in ('iaea', 'endf', 'iaea(isomer not listed)', 'endf(isomer not listed)'):
          # One uncorroborated source would cut a physically possible library value by more than half: an
          # evaluation with an incomplete scheme (Cm-239's EC: IAEA 0.05 K x-rays per decay; K capture alone
          # gives ~0.7) is likelier than a library error, unless the branch-ratio reading explains it, or the
          # library's own EC K-capture fractions and K conversion coefficients (estimate_k) back the source.
          r = cands[pick][0]
          if (0.0 < sd_full <= 2.0 and r < 0.5 * sd_full and abs(r - sd_full) > 0.01
              and not (by_convention and close(per_copy, r, (0.2, 0.003)))):
            if est_complete and est > 0.0 and abs(math.log(est / max(r, 1e-9))) < abs(math.log(est / sd_full)):
              src += '+estimate'   # the library's own atomic data sit nearer the source than the library does
            else:
              note = ('single source (%s %.4g) would more than halve the library%s; not applied'
                      % (pick, r, ('; estimate %.3g' % est) if est_complete else ''))
              pick = None
        if (pick is None and not cands and shell == 'K' and iso_share > 0.0 and sd_full > 0.0
            and close(sd_full, iso_share, (0.10, 0.0))):
          # No reference, but the parent's own x-rays equal its daughter isomer's IT x-rays: the 2019 import's
          # copy of the isomer's lines onto the parent (As-79 -> Se-79m), counted twice in the chain.
          cands['isomer copy'] = (0.0, {'K': 0.0})
          pick, src = 'isomer copy', 'none'
          note = 'own x-rays equal the daughter isomer share %.4g (copy); removed' % iso_share
        if pick is None and note and by_convention and Bx > 1.0:
          # Guarded, but the branches carrying the copy sum to more than 1 (Cm-239: two EC branches of br 1): without
          # the old de-dup each copy now counts, so divide by the sum to keep the per-parent copy.
          cands['library/sum(br)'] = (per_copy, {'K': per_copy} if shell == 'K' else per_copy)
          pick = 'library/sum(br)'
        if pick is None and by_convention and not cands:
          cands['library/sum(br)'] = (per_copy, {'K': per_copy} if shell == 'K' else per_copy)
          pick = 'library/sum(br)'
          if not note:
            src = 'none'
        if pick is None and not note and cands and abs(Bx - 1.0) > 0.02 and marked is None:
          # Within tolerance, but the 2019 per-parent reading (value / sum(br)) is nearer the agreed reference:
          # take it (Ir-192's Pt K: 0.0874 -> 0.0919; IAEA 0.0915).
          agreed = src.split('~')[0] if '~' in src else None
          if agreed:
            r = cands[agreed][0]
            if close(per_copy, r, TOL[shell]) and abs(per_copy - r) < 0.5 * abs(sd_full - r):
              cands['library/sum(br)'] = (per_copy, {'K': per_copy} if shell == 'K' else per_copy)
              pick = 'library/sum(br)'
        if (pick in ('iaea', 'endf') and shell == 'L' and dz <= 80 and cands[pick][0] <= 0.0
            and 0.0 < sd_full < 0.5):
          # Below Hg the 10 keV cut runs through the L lines, and ENDF often groups them into one line under
          # 10 keV (Hf-182m's Ta L at 8.15 keV), so a zero reference does not show the lines are absent.
          note = 'L reference 0 from L lines grouped below 10 keV; not removed'
          pick = None
        target = cands[pick][1] if pick else None
        ref = cands[pick][0] if pick else None
        row = dict(parent=p, dz=dz, elem=L.sym.get(dz, '?'), shell=shell, n_tr=len(members),
                   modes='/'.join(sorted({t.mode for t in members})), sum_br='%.6g' % B,
                   sd_dedup='%.5g' % sd_cur, sd='%.5g' % sd_full,
                   ref='' if ref is None else '%.5g' % ref, pick=pick or '', src=src,
                   iaea='%.5g' % cands['iaea'][0] if 'iaea' in cands else '',
                   endf='%.5g' % cands['endf'][0] if 'endf' in cands else '',
                   iso_it='%.5g' % iso_share, action='', note=note)
        report.append(row)
        if not cands:
          row['action'] = 'noref'
          continue
        if pick is None:
          row['action'] = 'guarded' if note else 'ok'
          continue
        protected = PROTECTED.get(p)
        if protected and dz not in PROTECTED_ELEMENTS.get(p, {dz}):
          protected = None
        if not protected and shell == 'K' and any(t.key in K_REVIEWED for t in members):
          if (by_convention and close(per_copy, ref, REF_AGREE) and abs(per_copy - ref) < abs(sd_full - ref)):
            # The resolved sub-lines keep their pattern; only the 2019 per-parent copy's weighting by its own
            # branch ratio is undone, a uniform rescale (Np-236m's EC, br 0.5: 0.189 -> 0.378 U K x-rays per
            # decay; IAEA 0.359, ENDF 0.356).
            agreed = '%s %.4g' % (pick, ref)
            pick, ref = 'library/sum(br)', per_copy
            target = {'K': per_copy}
            cands['library/sum(br)'] = (per_copy, target)
            row.update(pick=pick, ref='%.5g' % ref,
                       note='resolved K sub-lines (config/xray_k_reviewed.txt) rescaled by 1/sum(br) only; ' + agreed)
            note = 'nearer the reference (%s) than the list as it was; sub-lines rescaled uniformly' % agreed
          else:
            protected = 'resolved Th/Pa/U K sub-lines with evaluated group totals (config/xray_k_reviewed.txt)'
        if protected:
          row['action'] = 'protected'
          row['note'] = protected
          continue
        # Lines go on every transition of the group that has products (an empty b-n transition, such as
        # Br-93 -> Kr-92, gets none), so the per-parent total is divided by those transitions' sum(br).
        writable = [bool(t.products) for t in members]
        Bw = sum((t.br or 0.0) for t, w in zip(members, writable) if w)
        if Bw <= 0.0:
          row['action'] = 'nobr'
          continue
        if ref / Bw > (2.0 if shell == 'K' else 3.0):
          # More than 2 K (3 L) x-rays per decay through a transition is not physical: the reference must be
          # per decay of that branch, not of the parent (Ir-173m's alpha branch: 0.43 per parent decay at
          # br 0.11).
          row['action'] = 'guarded'
          row['note'] = 'reference %.4g per parent decay is %.3g per decay of the branch; not applied' % (ref, ref / Bw)
          continue
        pattern = have[first] if first is not None else None
        template = L.templates[shell].get(dz)
        if pattern is None and template is None:
          row['action'] = 'notemplate'
          continue
        if ref <= 0.0:
          new = []
        elif shell == 'K':
          new = k_new_lines(pattern, template, target, Bw)
        else:
          new = l_new_lines(pattern, template, target, Bw)
        row['action'] = ('add' if pattern is None else ('remove' if not new else 'set'))
        why = ('%s %s x-rays per decay of %s: %.4g (%s; %s); library gave %.4g (%.4g with the old de-dup); '
               'sum(br) of the %d transition(s) into %s carrying them = %.6g'
               % (L.sym.get(dz, '?'), shell, p, ref, pick, src, sd_full, sd_cur, sum(writable),
                  L.sym.get(dz, '?'), Bw))
        for t, xs, w in zip(members, have, writable):
          if not w or (not xs and not new):
            continue
          op = {'op': 'set_xrays', 'tr': list(t.key), 'shell': shell,
                'old': [[x.a.get('assignment'), x.a.get('energy'), x.a.get('intensity')] for x in xs],
                'new': new, 'why': why}
          if t.key in dup_keys:
            op['tr_occurrence'] = tr_occ[id(t)]
          ops.append(op)
          if pick == 'library/sum(br)' and marked is None:
            why_basis = ('no evaluated x-rays' if src == 'none' else
                         'references disagree; this value lies between them' if src == 'disagree' else
                         'nearer the agreed reference (%s %.4g) than the list as it was'
                         % (src, cands[src.split('~')[0]][0]) if '~' in src else note or src)
            c = {'op': 'add_transition_comment', 'tr': list(t.key),
                 'text': '%s (the 2019 per-parent copy; each list is it divided by %.6g, the summed branchRatio of '
                         'the transitions into %s carrying it; xray_plan.py: %s)'
                         % (basis_mark(elem, shell, ref), Bw, elem, why_basis)}
            if t.key in dup_keys:
              c['tr_occurrence'] = tr_occ[id(t)]
            ops.append(c)
  return ops, report


def fetch(xml, outdir, delay_s=0.25):
  """Download the IAEA decay_rads x-ray CSV of every (Z, A) that is a parent in `xml` into `outdir` (files
  already there are kept), with a MANIFEST.json of URLs, sha256 and fetch times.  About 2,400 requests."""
  import datetime
  import hashlib
  import time
  import urllib.parse
  import urllib.request
  L = Library(xml)
  os.makedirs(outdir, exist_ok=True)
  mpath = os.path.join(outdir, 'MANIFEST.json')
  manifest = json.load(open(mpath)) if os.path.exists(mpath) else {}
  todo = snapshot_files(L)
  for i, (z, a, rad) in enumerate(todo):
    nuc = '%d%s' % (a, L.sym[z].lower())
    path = os.path.join(outdir, '%s_%s.csv' % (rad, nuc))
    if os.path.exists(path):
      continue
    url = xrays.IAEA_URL + '?' + urllib.parse.urlencode({'fields': 'decay_rads', 'nuclides': nuc, 'rad_types': rad})
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (SandiaDecay ensdf_audit)'})
    raw = urllib.request.urlopen(req, timeout=60).read()
    with open(path, 'wb') as f:
      f.write(raw)
    manifest[os.path.basename(path)] = {
      'url': url, 'sha256': hashlib.sha256(raw).hexdigest(),
      'fetched_utc': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}
    if i % 100 == 0:
      with open(mpath, 'w') as f:
        json.dump(manifest, f, indent=1, sort_keys=True)
      print('%d / %d %s' % (i, len(todo), nuc))
    time.sleep(delay_s)
  with open(mpath, 'w') as f:
    json.dump(manifest, f, indent=1, sort_keys=True)


def main(argv):
  args = list(argv[1:])
  if args and args[0] == 'fetch':
    if len(args) != 3:
      print(__doc__)
      return 2
    fetch(args[1], args[2])
    return 0
  report_path = apply_path = None
  if '--report' in args:
    i = args.index('--report')
    report_path = args[i + 1]
    del args[i:i + 2]
  if '--apply' in args:
    i = args.index('--apply')
    apply_path = args[i + 1]
    del args[i:i + 2]
  if len(args) != 4:
    print(__doc__)
    return 2
  xml, iaea_dir, endf_zip, plan_path = args
  L = Library(xml)
  R = References(L, iaea_dir, endf_zip)
  ops, report = make_plan(L, R)
  plan = {'description': 'Decay x-rays per parent decay to IAEA LiveChart / ENDF/B-VIII.0 (xray_plan.py)',
          'ops': ops}
  with open(plan_path, 'w') as f:
    json.dump(plan, f, indent=1)
  if report_path:
    with open(report_path, 'w', newline='') as f:
      w = csv.DictWriter(f, fieldnames=list(report[0].keys()), delimiter='\t')
      w.writeheader()
      for r in report:
        w.writerow(r)
  c = collections.Counter(r['action'] for r in report)
  print('%d groups x shells: %s; %d ops' % (len(report), dict(c), len(ops)))
  if apply_path:
    ed = xmledit.Editor(xml)
    ed.apply(plan)
    ed.write(apply_path)
    print('wrote', apply_path)
  return 0


if __name__ == '__main__':
  sys.exit(main(sys.argv))
