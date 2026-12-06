"""Decay datasets from an NNDC ENSDF distribution (the ensdf_YYMMDD.zip, or its unzipped directory).

The distribution is one text file per mass chain group (ensdf.001 ...), datasets separated by blank
records.  This module finds every decay dataset and identifies its parent state and decay mode, so a
SandiaDecay transition (parent nuclide + isomer state, mode, child) can be paired with the dataset
that describes it.  Parsing of the dataset itself is ensdf.Dataset's.
"""

import glob
import math
import os
import re
import zipfile

from . import coinc, ensdf

ELEMENTS = ('n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge '
            'As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm '
            'Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U '
            'Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split()
SYM2Z = {s.upper(): z for z, s in enumerate(ELEMENTS)}

# SandiaDecay mode -> ENSDF decay-mode tokens (an EC dataset covers beta-plus too).
# 'EC+B+' titles 16 datasets (Zn-65, Br-76, Ga-65 ...).
SD_MODES = {'b-': ('B-',), 'ec': ('EC', 'B+', 'EC+B+'), 'b+': ('EC', 'B+', 'EC+B+'), 'a': ('A',), 'it': ('IT',),
            'b-n': ('B-N',)}


def nucid(text):
  """'60CO' or ' 60CO' -> (Z, A), or None."""
  m = re.match(r'^\s*(\d+)([A-Z]{1,2})\s*$', text)
  if not m or m.group(2) not in SYM2Z:
    return None
  return SYM2Z[m.group(2)], int(m.group(1))


def ensdf_texts(src):
  if os.path.isdir(src):
    for p in sorted(glob.glob(os.path.join(src, 'ensdf.*'))):
      with open(p, encoding='latin-1') as f:
        yield f.read()
  else:
    with zipfile.ZipFile(src) as z:
      for name in sorted(z.namelist()):
        if re.search(r'ensdf\.\d+$', name):
          yield z.read(name).decode('latin-1')


def _datasets(text):
  cur = []
  for ln in text.splitlines():
    if not ln.strip():
      if cur:
        yield cur
        cur = []
      continue
    cur.append(ln.rstrip('\n').ljust(80))
  if cur:
    yield cur


class DecayDataset:
  """Identification of one decay dataset; `ds` parses it on first use."""

  def __init__(self, lines):
    self.lines = lines
    self.child = nucid(lines[0][0:5])
    self.dsid = lines[0][9:39].strip().upper()
    toks = self.dsid.split()
    self.parent = nucid(toks[0]) if toks else None
    self.mode = toks[1] if len(toks) > 1 else ''
    self.parent_e, self.parent_family, self.parent_t = None, '', None
    for ln in lines[1:]:
      if ln[5] in ' 1' and ln[6] == ' ' and ln[7] == 'P':
        self.parent_e, self.parent_family = ensdf.parse_energy(ln[9:19])
        self.parent_t = coinc.half_life_seconds(ln[39:49])
        break
    self._ds = None

  @property
  def ds(self):
    if self._ds is None:
      self._ds = ensdf.Dataset(self.lines, name=self.dsid)
    return self._ds

  def __repr__(self):
    return 'DecayDataset(%s)' % self.dsid


class Index:
  """All decay datasets of a distribution, by (child Z, A)."""

  def __init__(self, src):
    self.by_child = {}
    for text in ensdf_texts(src):
      for recs in _datasets(text):
        if ' DECAY' not in recs[0][9:39].upper() or recs[0][5:8] != '   ':
          continue
        d = DecayDataset(recs)
        if d.child is None or d.parent is None:
          continue
        self.by_child.setdefault(d.child, []).append(d)

  def find(self, parent_za, child_za, sd_mode, isomer, half_life_s):
    """The dataset for a SandiaDecay transition, or None.

    The parent state is chosen by excitation (ground state vs isomer) and then by half-life; a
    candidate whose half-life differs from the library's by more than a factor 1.5 is not used."""
    modes = SD_MODES.get(sd_mode)
    if not modes:
      return None
    cands = [d for d in self.by_child.get(child_za, []) if d.parent == parent_za and d.mode in modes]
    if not cands:
      return None

    def excited(d):
      return d.parent_family != '' or (d.parent_e is not None and d.parent_e > 0.0)

    cands = [d for d in cands if excited(d) == (isomer > 0)] or ([] if isomer == 0 else cands)
    if not cands:
      return None
    if half_life_s and math.isfinite(half_life_s) and half_life_s > 0:
      scored = [(abs(math.log(d.parent_t / half_life_s)), d) for d in cands if d.parent_t]
      scored = [x for x in scored if x[0] <= math.log(1.5)]
      if scored:
        scored.sort(key=lambda x: x[0])
        best = [d for s, d in scored if s - scored[0][0] < 1e-9]
        return max(best, key=_preference)
      return None
    return max(cands, key=_preference)


def _preference(d):
  """Tie-break between datasets for one parent state: a single-source dataset over a mixed one (titles such as
  '(4.8 H+24.3 M)' or 'MIXED SOURCE', whose parent record names only one of the states; La-132, In-108,
  Sb-132, Tc-94), then a normalized one (an N record), then the most gammas."""
  m = re.search(r'\(([^)]*)\)', d.dsid)          # the first parenthesis: the half-life(s), not a J such as '(5+)'
  hl = re.sub(r'E\+\d', 'E', m.group(1)) if m is not None else ''    # an exponent ('1.2E+3 S') is not a second state
  mixed = 'MIXED' in d.dsid or ' + ' in d.dsid or '+' in hl
  normalized = any(ln[5:8] == '  N' for ln in d.lines)
  return (not mixed, normalized, sum(len(lv.gammas) for lv in d.ds.levels))
