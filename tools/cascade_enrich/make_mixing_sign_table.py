#!/usr/bin/env python3
"""Build mixing_ratio_signs.tsv: which GEANT4 multipole mixing ratios have a known sign.

GEANT4 PhotonEvaporation stores ENSDF's mixing ratio delta as a plain number, so an
unsigned ENSDF value (|delta| only, e.g. from conversion coefficients) becomes indistinguishable
from a measured positive one.  The sign decides the interference term of the gamma-gamma
angular correlation, so enrich_cascade_data reads this table to tell them apart:

  - a 'delta' row gives the signed delta to use for that GEANT4 transition;
  - an 'unsigned' row marks a negative GEANT4 delta whose sign ENSDF no longer gives;
  - a 'limit' row marks an unsigned upper limit |delta| < X (GEANT4 stores X as the value);
  - a 'pair' row gives a measured correlation (a2, a4) for one cascade pair;
  - with no row, a negative GEANT4 delta is taken as signed and a positive one as unsigned.
enrich_cascade_data averages the correlation over an unknown sign (and over |delta| < X).

Sources, in order: the CURATED lists below (signed values that ENSDF gives only in comments,
mostly gamma-gamma correlations, each with its reference); a signed adopted MR; a signed MR in an
ENSDF decay dataset of the same gamma (when all such datasets agree).  ENSDF uses the
Krane-Steffen sign convention (Phys. Rev. C 2, 724 (1970)), as does enrich_cascade_data.

Usage: make_mixing_sign_table.py <ensdf_YYMMDD.zip | unzipped dir> <PhotonEvaporation dir> <out.tsv>
The ENSDF distribution is at https://www.nndc.bnl.gov/ensdfarchivals/ .  Standard library only.
"""

import glob
import os
import re
import sys
import zipfile

ELEMENTS = ('n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge '
            'As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm '
            'Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U '
            'Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split()
SYM2Z = {s.upper(): z for z, s in enumerate(ELEMENTS)}

# Signed mixing ratios ENSDF gives only in comments (or as a measured correlation we fit).
# Key: (Z, A, level keV, gamma keV), matched to the nearest GEANT4 transition within 1 keV.
CURATED = [
  (55, 133, 80.998, 80.998, -0.151,
   'ENSDF 133Ba EC decay: -0.151(2) from gamma-gamma(theta); adopted 0.158(5) is from alpha(exp)'),
  (55, 133, 160.612, 79.614, -0.03,
   'ENSDF 133Ba EC decay: -0.03(3) from gamma-gamma(theta); adopted 0.124(15) is from alpha(exp)'),
  (55, 133, 160.612, 160.612, +1.28,
   'ENSDF 133Ba EC decay: +1.28(13) from gamma-gamma(theta); adopted 0.96(5) is from alpha(exp)'),
  (55, 133, 437.011, 53.162, -0.15,
   'ENSDF 133Ba EC decay: -0.15(+6-5) from gamma-gamma(theta); adopted 0.08(+2-3) is from alpha(exp)'),
  (84, 214, 1729.612, 1120.295, +0.18,
   'fit to the measured 1120-609 keV gamma-gamma A2=0.109(6), A4=0.011(11) (1986Ta16, ENSDF 214Bi B- decay); '
   'ENSDF |delta|=0.37(20)'),
  (84, 214, 1377.680, 768.363, +3.81,
   'sign from the measured 768-609 keV gamma-gamma A2=-0.29(6), A4=0.36(10) (1986Ta16, ENSDF 214Bi B- decay)'),
  (83, 214, 295.224, 241.998, +0.50,
   'sign from the measured 242-53 keV gamma-gamma A2=+0.194(24) (1991Be06, ENSDF 214Pb B- decay)'),
  (94, 239, 285.460, 277.599, +0.165,
   'ENSDF 243Cm A decay: +0.165(2) from gamma(theta) (1972Kr07, 1990Si12); adopted 0.23(10) from alpha(K)exp'),
  (52, 125, 35.492, 35.492, +0.027,
   'ENSDF adopted comment: +0.027(1) (1977Kr13); adopted 0.031(3) (1982Br16)'),
  (63, 153, 172.853, 69.673, +0.085,
   'ENSDF adopted comment: +0.085(6) from gamma-gamma(theta) (1971Kr19); adopted 0.136(4) from conversion data'),
  (30, 67, 887.701, 494.170, -0.14,
   'ENSDF 64Ni(a,ng) and Coulomb-excitation datasets both give -0.14; adopted 0.14(3) (1978Lo06)'),
]

# Measured correlations used directly for one pair: (Z, A, upper level keV, upper gamma keV,
# lower gamma keV, a2, a4, source).  The measured values are inconsistent with the evaluated
# |delta| of the members, so no single delta reproduces them.
CURATED_PAIRS = [
  (83, 214, 295.224, 241.998, 53.226, 0.194, -0.03,
   'measured 242-53 keV gamma-gamma A2=+0.194(24), A4=-0.03(3) (1991Be06, ENSDF 214Pb B- decay)'),
]


def num(text):
  m = re.match(r'^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?)', text)
  return float(m.group(1)) if m else None


def ensdf_files(src):
  """Yield the text of each ensdf.NNN file in a zip or directory."""
  if os.path.isdir(src):
    for p in sorted(glob.glob(os.path.join(src, 'ensdf.*'))):
      with open(p, encoding='latin-1') as f:
        yield f.read()
  else:
    with zipfile.ZipFile(src) as z:
      for name in sorted(z.namelist()):
        if re.search(r'ensdf\.\d+$', name):
          yield z.read(name).decode('latin-1')


def datasets(text):
  cur = []
  for ln in text.splitlines():
    if not ln.strip():
      if cur:
        yield cur
        cur = []
      continue
    cur.append(ln.ljust(80))
  if cur:
    yield cur


def parse_ensdf(src):
  """{(Z,A): {'adopted': [gamma...], 'decay': [(dsid, gamma)...]}}; gamma = dict(elev, eg, M, MR)."""
  out = {}
  for text in ensdf_files(src):
    for recs in datasets(text):
      m = re.match(r'^\s*(\d+)([A-Z]{1,2})\s*$', recs[0][0:5])
      if not m or m.group(2) not in SYM2Z:
        continue
      za = (SYM2Z[m.group(2)], int(m.group(1)))
      dsid = recs[0][9:39].strip().upper()
      adopted = dsid.startswith('ADOPTED LEVELS')
      decay = 'DECAY' in dsid
      if not (adopted or decay):
        continue
      gammas, elev = [], None
      for r in recs[1:]:
        if r[5] != ' ' or r[6] != ' ':
          continue                                   # continuation or comment record
        if r[7] == 'L':
          elev = num(r[9:19])
        elif r[7] == 'G':
          eg = num(r[9:19])
          if eg is not None:
            gammas.append({'elev': elev, 'eg': eg, 'M': r[31:41].strip(), 'MR': r[41:49].strip(),
                           'DMR': r[49:55].strip()})
      ent = out.setdefault(za, {'adopted': None, 'decay': []})
      if adopted and ent['adopted'] is None:
        ent['adopted'] = gammas
      elif decay:
        ent['decay'].extend((dsid, g) for g in gammas if g['MR'])
  return out


def g4_transitions(g4dir):
  """Yield (Z, A, level keV, gamma keV, code, delta) for every GEANT4 transition."""
  for p in sorted(glob.glob(os.path.join(g4dir, 'z*.a*'))):
    m = re.search(r'z(\d+)\.a(\d+)$', p)
    Z, A = int(m.group(1)), int(m.group(2))
    lev, rem = None, 0
    with open(p) as f:
      for ln in f:
        t = ln.split()
        if len(t) < 6:
          continue
        if rem <= 0 and (t[1] == '-' or t[1].startswith('+')):
          lev, rem = float(t[2]), int(t[5])
          continue
        rem -= 1
        yield Z, A, lev, float(t[1]), int(t[3]), float(t[4]), t[1], ln


def signed(mr):
  return bool(mr) and mr[0] in '+-' and num(mr) is not None


def main(ensdf_src, g4dir, out_path):
  ensdf = parse_ensdf(ensdf_src)
  mixed = [t for t in g4_transitions(g4dir) if t[4] >= 100 and t[5] != 0.0]

  def nearest(Z, A, elev, eg):
    best, bd = None, 1.0
    for t in mixed:
      if t[0] == Z and t[1] == A and abs(t[2] - elev) < 1.0 and abs(t[3] - eg) < 1.0:
        d = abs(t[2] - elev) + abs(t[3] - eg)
        if d < bd:
          best, bd = t, d
    if best is None:
      raise SystemExit('curated entry %s-%d %.3f/%.3f keV matches no GEANT4 mixed transition'
                       % (ELEMENTS[Z], A, elev, eg))
    return best

  curated = {}
  for Z, A, elev, eg, d, why in CURATED:
    t = nearest(Z, A, elev, eg)
    curated[(Z, A, t[2], t[3])] = (d, why)

  rows = []
  counts = {}
  for Z, A, elev, eg, code, g4d, egtxt, _ in mixed:
    key = (Z, A, elev, eg)
    if key in curated:
      d, why = curated[key]
      rows.append(('delta', Z, A, elev, eg, '%g' % d, 'curated: ' + why))
      counts['curated'] = counts.get('curated', 0) + 1
      continue
    ent = ensdf.get((Z, A))
    best = None
    if ent and ent['adopted']:
      bd = 1e9
      for g in ent['adopted']:
        if g['elev'] is None:
          continue
        de, dl = abs(g['eg'] - eg), abs(g['elev'] - elev)
        if de < 1.0 and dl < 2.0 and de + dl < bd:
          best, bd = g, de + dl
    if best is not None and signed(best['MR']):
      v = num(best['MR'])
      if (v > 0) == (g4d > 0):
        if g4d > 0:
          rows.append(('delta', Z, A, elev, eg, '%g' % g4d, 'ENSDF adopted MR %s' % best['MR']))
          counts['adopted'] = counts.get('adopted', 0) + 1
      else:
        rows.append(('delta', Z, A, elev, eg, '%g' % v,
                     'ENSDF adopted MR %s; GEANT4 has %g' % (best['MR'], g4d)))
        counts['adopted-sign-differs'] = counts.get('adopted-sign-differs', 0) + 1
      continue
    # Adopted value unsigned, absent or unmatched: a signed MR field in a decay dataset.
    dec = []
    if best is not None and ent:
      for dsid, g in ent['decay']:
        if abs(g['eg'] - best['eg']) > 0.6 or (g['elev'] is not None and abs(g['elev'] - best['elev']) > 3.0):
          continue
        if signed(g['MR']):
          dec.append((num(g['MR']), dsid))
    if dec and len({v > 0 for v, _ in dec}) == 1:
      rows.append(('delta', Z, A, elev, eg, '%g' % dec[0][0],
                   'ENSDF %s MR %+g; adopted MR %s' % (dec[0][1], dec[0][0], best['MR'] or '-')))
      counts['decay-field'] = counts.get('decay-field', 0) + 1
      continue
    if best is not None and best['MR'] and best['DMR'] in ('LT', 'LE') and num(best['MR']) > 0.0:
      # |delta| < X with no sign: GEANT4 stores the limit as if it were the value.
      rows.append(('limit', Z, A, elev, eg, '%g' % num(best['MR']),
                   'ENSDF adopted MR %s %s; GEANT4 has %g' % (best['MR'], best['DMR'], g4d)))
      counts['limit'] = counts.get('limit', 0) + 1
    elif g4d < 0 and best is not None and best['MR']:
      rows.append(('unsigned', Z, A, elev, eg, '%g' % abs(g4d),
                   'ENSDF adopted MR %s is unsigned; GEANT4 has %g' % (best['MR'], g4d)))
      counts['unsigned'] = counts.get('unsigned', 0) + 1

  for Z, A, elev, eg, eg2, a2, a4, why in CURATED_PAIRS:
    t = nearest(Z, A, elev, eg)
    rows.append(('pair', Z, A, t[2], t[3], '%g %g %g' % (eg2, a2, a4), 'curated: ' + why))
    counts['pair'] = counts.get('pair', 0) + 1

  rows.sort(key=lambda r: (r[1], r[2], r[3], r[4], r[0]))
  src_name = os.path.basename(os.path.normpath(ensdf_src))
  with open(out_path, 'w') as f:
    f.write('# Signs of GEANT4 PhotonEvaporation multipole mixing ratios, for enrich_cascade_data.\n'
            '# Generated by make_mixing_sign_table.py from %s and %s; edit CURATED in the\n'
            '# script, not this file.\n'
            '#\n'
            '# kind Z A level_keV gamma_keV value... source\n'
            '#   delta    value = signed delta (higher/lower multipole, Krane-Steffen sign) to use\n'
            '#   unsigned value = |delta|; the sign is unknown although GEANT4 lists it negative\n'
            '#   limit    value = X: unsigned upper limit |delta| < X\n'
            '#   pair     value = lower_gamma_keV a2 a4: measured correlation of this gamma with the\n'
            '#            lower gamma it feeds\n'
            '# Energies are GEANT4\'s. A mixed GEANT4 transition with no row is signed if its delta\n'
            '# is negative, unsigned if positive.\n'
            % (src_name, os.path.basename(os.path.normpath(g4dir))))
    for kind, Z, A, elev, eg, val, why in rows:
      f.write('%s\t%d\t%d\t%.4f\t%.4f\t%s\t%s\n' % (kind, Z, A, elev, eg, val.replace(' ', '\t'), why))
  print('wrote %d rows to %s: %s' % (len(rows), out_path, counts))


if __name__ == '__main__':
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3])
