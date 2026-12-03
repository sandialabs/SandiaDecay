"""Decay x-ray yields: SandiaDecay against IAEA LiveChart (current ENSDF) and ENDF/B-VIII.0.

Convention (since 2026-12).  An <xray> intensity is conditional on its transition, like every other
product: x-rays per decay through that transition.  NuclideMixture weights it by the transition's
branchRatio and sums over transitions, so for a parent P and a daughter element Z

    sum over P's transitions i into element Z of  br_i * I_i  =  x-rays of element Z per decay of P.

The library does not know how the x-rays of one mode divide among the daughter isomers it splits that mode
into (I-123 -> Te-123m / Te-123), so every transition of P into element Z carries the same list,
    I = Y(P, Z) / sum_i br_i,
where Y is the evaluated yield per decay of P.  A daughter isomer's IT x-rays are on the isomer's own IT
transition, never on P's branch to it.  The 2019 import (ToRI) instead copied Y itself onto each of those
transitions (and often onto P's branch to an isomer as well as the isomer's IT), and NuclideMixture skipped
the x-rays of every transition after the first into an element.  That gave I-123, whose first transition
into Te is a 4.4e-5 branch, 4e-5 K x-rays per decay instead of 0.86, and weighted the x-rays of every
minor decay mode (Ir-192's 4.9 % EC) by its branch ratio twice.

Only lines at or above EMIN (10 keV) are in the library: K lines from Z = 31 (Ga K-beta) and L lines from
Z = 69.  References apply the same cut.

References (per parent decay, by daughter element and shell):
  IAEA   LiveChart `decay_rads` (rad_types=x): ENSDF as evaluated today.  KA1, KA2, K'b1 (KpB1), K'b2 (KpB2)
         and KB (= K'b1 + K'b2) per line, and one aggregated L line.  A parent dataset may include the
         radiation of a short-lived daughter isomer (Cs-137 lists Ba-137m's K x-rays), which the library
         files under the isomer's own IT transition.
  ENDF   ENDF/B-VIII.0 decay sublibrary, MF=8 MT=457 STYP=9: one nuclide (state) per file, x-rays by line,
         each tagged with the decay mode (RTYP) that made it; never includes a daughter isomer's decay.
"""

import collections
import csv
import io
import math
import os
import re
import zipfile

EMIN = 10.0
IAEA_URL = 'https://nds.iaea.org/relnsd/v1/data'
ENDF_DECAY_URL = 'https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_decay.zip'

# SandiaDecay K assignments by evaluated group (K'b1 = K-M2,3 (+M4,5); K'b2 = K-N, K-O, K-P).
K_GROUPS = collections.OrderedDict([
  ('KA1', ('Ka1',)),
  ('KA2', ('Ka2', 'Ka3')),
  ('KpB1', ('Kb1', 'Kb3', 'Kb5', 'Kb5I', 'Kb5II')),
  ('KpB2', ('Kb2', 'Kb4', 'Kb2a', 'Kb2b', 'KO23', 'KP23')),
])
K_GROUP_OF = {a: g for g, asg in K_GROUPS.items() for a in asg}


def shell_of(assignment):
  return (assignment or '?')[:1]


# --------------------------------------------------------------------------- ENDF
def _endf_num(s):
  s = s.strip()
  if not s:
    return 0.0
  m = re.match(r'^([+-]?[0-9.]+)([+-]\d+)$', s)
  if m:
    return float(m.group(1) + 'e' + m.group(2))
  return float(s.replace('D', 'e').replace('E', 'e'))


class _EndfReader:
  def __init__(self, lines):
    self.lines, self.i = lines, 0

  def _f(self):
    ln = self.lines[self.i]
    self.i += 1
    return [ln[k * 11:(k + 1) * 11] for k in range(6)]

  def cont(self):
    f = self._f()
    return (_endf_num(f[0]), _endf_num(f[1]), int(_endf_num(f[2])), int(_endf_num(f[3])),
            int(_endf_num(f[4])), int(_endf_num(f[5])))

  def lst(self):
    h = self.cont()
    vals = []
    while len(vals) < h[4]:
      vals += [_endf_num(x) for x in self._f()]
    return h, vals[:h[4]]

  def tab1(self):
    h = self.cont()
    vals = []
    while len(vals) < 2 * h[4]:
      vals += [_endf_num(x) for x in self._f()]
    vals = []
    while len(vals) < 2 * h[5]:
      vals += [_endf_num(x) for x in self._f()]
    return h


# RTYP's first digit is the decay mode: 1 b-, 2 EC/b+, 3 IT, 4 alpha, 5 n, 6 SF, 7 p.
_RTYP_DZ = {1: +1, 2: -1, 3: 0, 4: -2, 5: 0, 6: 0, 7: -1}


def load_endf(zip_path):
  """{(Z, A, LISO): {'hl': s, 'x': [(E_keV, I_per_decay, dz), ...], 'g': [(E_keV, I_per_decay), ...] or None}}
  for every decay file ('g': the discrete gamma lines, STYP=0; None if the file has no gamma spectrum)."""
  out = {}
  with zipfile.ZipFile(zip_path) as zf:
    for name in zf.namelist():
      if not name.endswith('.endf'):
        continue
      lines = [ln for ln in zf.read(name).decode('latin-1').split('\n')
               if len(ln) >= 75 and ln[70:72].strip() == '8' and ln[72:75].strip() == '457']
      if not lines:
        continue
      r = _EndfReader(lines)
      za, _awr, _lis, liso, nst, nsp = r.cont()
      (hl, _dhl, _, _, _, _), _ = r.lst()
      r.lst()   # spin, parity, decay modes
      z, a = int(za) // 1000, int(za) % 1000
      xs, gs = [], None
      if nst == 0:
        for _s in range(nsp):
          (_c1, styp, lcon, _, _, ner), hdr = r.lst()
          fd = hdr[0]
          if int(styp) == 0 and gs is None:
            gs = []
          for _k in range(ner if lcon != 1 else 0):
            (er, _der, _, _, _nt, _), v = r.lst()
            if int(styp) == 9 and abs(er / 1000.0 - 511.0) > 1.0:
              xs.append((er / 1000.0, v[2] * fd, z + _RTYP_DZ.get(int(v[0]), 0)))
            elif int(styp) == 0:
              gs.append((er / 1000.0, v[2] * fd))
          if lcon != 0:
            h = r.tab1()
            if h[3] != 0:
              r.lst()
      out[(z, a, liso)] = {'hl': hl, 'x': xs, 'g': gs, 'file': name.split('/')[-1]}
  return out


def _assign(states, levels, same_tol, other_tol):
  """One-to-one matching of library states to evaluated levels; the key of the level states[0] gets, or None.
  `states`: [(isomer number, half-life s)], states[0] the one asked about and the rest the library's other states
  of that (Z, A).  `levels`: [(key, kind, half-life s or None)], kind True for a ground state, False for an
  isomer, None when not known (ENSDF's 0+X levels).  Pairs go in order of |ln half-life ratio|, a level of the
  other kind only within `other_tol` and after every pair of a compatible kind; each state and level is used
  once, so a level that matches a sibling state better is not borrowed (Ba-129m's 2.16 h is within 5 % of the
  2.23 h ground state, which is the only level IAEA lists)."""
  pairs = []
  for i, (iso, hl) in enumerate(states):
    for key, kind, lhl in levels:
      compat = kind is None or kind == (iso == 0)
      if hl == float('inf'):
        d = 0.0 if (kind is not False and iso == 0) else 9.0
      elif lhl is None or lhl <= 0:
        d = 9.0          # a level without a half-life cannot be matched
      else:
        d = abs(math.log(lhl / hl))
      if d < (same_tol if compat else other_tol):
        pairs.append((d + (0.0 if compat else 1.0), i, key))
  used_s, used_l, got = set(), set(), {}
  for _c, i, key in sorted(pairs, key=lambda x: (x[0], x[1])):
    if i in used_s or key in used_l:
      continue
    used_s.add(i)
    used_l.add(key)
    got[i] = key
  return got.get(0)


def endf_match(endf, z, a, iso, hl, others=()):
  """The ENDF state of (z, a) matching a state of half-life `hl`: one of the same kind (ground state LISO 0, or
  an isomer) within |ln ratio| < 0.25; failing that, any state within 5 % (evaluations order some pairs of
  long-lived levels differently).  `others`: the library's other states of (z, a) as (isomer number, half-life),
  which keep the files they match better.  None if there is none."""
  levels = []
  for liso in range(6):
    v = endf.get((z, a, liso))
    if v:
      levels.append((liso, liso == 0, v['hl'] if v['hl'] > 0 else None))
  if hl == float('inf') or any(lv[2] is None for lv in levels):
    # (a stable state, or a file without a half-life: match by isomer number, as the evaluation numbers them)
    v = endf.get((z, a, iso))
    if hl == float('inf') or (v and v['hl'] <= 0):
      return v
  key = _assign([(iso, hl)] + list(others), levels, 0.25, 0.05)
  return None if key is None else endf[(z, a, key)]


def endf_yields(v, kalpha):
  """{dz: {'K': K >= EMIN, 'L10': L >= EMIN, 'L': all L}} per parent decay; None if the file has no x-rays.
  `kalpha(z)` gives element z's K-alpha1 energy, to tell K lines from L lines."""
  if not v or not v['x']:
    return None
  out = collections.defaultdict(lambda: {'K': 0.0, 'L10': 0.0, 'L': 0.0})
  for e, i, dz in v['x']:
    if e < 0.09 * kalpha(dz):   # M (and N) lines: ENDF lists them too, e.g. ~3 keV for Z >= 81
      continue
    if e > 0.55 * kalpha(dz):
      if e >= EMIN:
        out[dz]['K'] += i
    else:
      out[dz]['L'] += i
      if e >= EMIN:
        out[dz]['L10'] += i
  return out


# --------------------------------------------------------------------------- IAEA
def _fnum(s, d=None):
  try:
    return float(s)
  except (TypeError, ValueError):
    return d


def iaea_rows(iaea_dir, z, a, symbol):
  """Rows of the snapshot x_<A><sym>.csv; [] when IAEA has no x-ray data, None when not fetched."""
  path = os.path.join(iaea_dir, 'x_%d%s.csv' % (a, symbol.lower()))
  if not os.path.exists(path):
    return None
  with open(path, encoding='utf-8', errors='replace') as f:
    txt = f.read()
  if not txt.startswith('energy,'):
    return []
  return [r for r in csv.DictReader(io.StringIO(txt)) if r.get('type') == 'X']


def iaea_match(rows, iso, hl, others=()):
  """The rows of the parent level matching a state of half-life `hl`: a level of the same kind (0 keV for a
  ground state, excited for an isomer; half-lives alone are ambiguous: In-128 0.84 s, In-128m 0.72 s) within
  |ln ratio| < 0.3; failing that, any level within 5 % (Am-236m has no level energy).  A level at 0+X (energy
  relative to an unplaced level: ENSDF gives both Ta-178 levels so) is of either kind.  `others`: the library's
  other states of this (Z, A) as (isomer number, half-life), which keep the levels they match better (Pb-195's
  only IAEA level is Pb-195m's).  None if there is none."""
  levels = collections.OrderedDict()
  for r in rows:
    levels.setdefault((r['p_energy'], r.get('p_energy_shift', ''), r['half_life_sec']), []).append(r)
  keyed = []
  for key in levels:
    pe, shift, hls = key
    e = _fnum(pe)
    kind = None if (e is None or (shift or '').strip()) else (e == 0.0)
    keyed.append((key, kind, _fnum(hls)))
  key = _assign([(iso, hl)] + list(others), keyed, 0.3, 0.05)
  return None if key is None else levels[key]


def omega_k(z):
  """K fluorescence yield (Bambynek et al. fit: (w/(1-w))^(1/4) = 0.015 + 0.0327 Z - 0.64e-6 Z^3)."""
  q = (0.015 + 0.0327 * z - 0.64e-6 * z ** 3) ** 4
  return q / (1.0 + q)


def estimate_k(transitions, z, kbind_keV):
  """K x-rays per parent decay of element z from the library's own atomic data: omega_K * (K captures, from
  electronCapture ecK with EC + b+ normalised per transition, + K conversions, photon intensity * iccK, of
  gammas above the K binding energy).  (value, complete): complete is False if a gamma that can K-convert has
  no iccK, or an EC branch has no ecK."""
  vac, complete = 0.0, True
  for t in transitions:
    br = t.br or 0.0
    ecs, bps = t.of_kind('electronCapture'), t.of_kind('positron')
    norm = sum(p.intensity for p in ecs) + sum(p.intensity for p in bps)
    if t.mode in ('ec', 'b+', 'ecp', 'eca', 'ec2p') and not ecs:
      complete = False       # no EC records to count K captures from
    for p in ecs:
      if 'ecK' in p.a and norm > 0.0:
        vac += br * p.intensity / norm * float(p.a['ecK'])
      elif p.intensity > 0.0:
        complete = False
    for g in t.gammas:
      if g.energy <= kbind_keV or g.a.get('e0Verified') == '1':
        continue
      if 'iccK' in g.a:
        vac += br * g.intensity * float(g.a['iccK'])
      elif g.intensity * br > 1e-3:
        complete = False
  return omega_k(z) * vac, complete


def iaea_gamma_rows(iaea_dir, z, a, symbol):
  """Rows of the gamma snapshot g_<A><sym>.csv; [] when IAEA lists none, None when not fetched."""
  path = os.path.join(iaea_dir, 'g_%d%s.csv' % (a, symbol.lower()))
  if not os.path.exists(path):
    return None
  with open(path, encoding='utf-8', errors='replace') as f:
    txt = f.read()
  if not txt.startswith('energy,'):
    return []
  return list(csv.DictReader(io.StringIO(txt)))


def iaea_yields(rs):
  """{dz: {'KA1','KA2','KpB1','KpB2','K','L','L_e'}} per parent decay (K lines >= EMIN only)."""
  out = collections.defaultdict(lambda: dict(KA1=0.0, KA2=0.0, KpB1=0.0, KpB2=0.0, KB=0.0, K=0.0, L=0.0,
                                             L_e=0.0))
  for r in rs:
    g = out[int(r['d_z'])]
    i = _fnum(r['intensity'], 0.0) / 100.0
    e = _fnum(r['energy'], 0.0)
    sh = r['shell']
    if sh == 'L':
      g['L'] += i
      g['L_e'] = e
    elif e < EMIN:
      continue
    elif sh in ('KA1', 'KA2', 'KpB1', 'KpB2', 'KB'):
      g[sh] += i
  for g in out.values():
    if g['KB'] > 0.0 and g['KpB1'] + g['KpB2'] == 0.0:
      g['KpB1'] = g['KB']             # only the total was given: split it later from the library pattern
      g['KB_only'] = True
    elif g['KB'] > g['KpB1'] + g['KpB2'] + 1e-12:
      g['KpB2'] = g['KB'] - g['KpB1']
    g['K'] = g['KA1'] + g['KA2'] + g['KpB1'] + g['KpB2']
  return out
