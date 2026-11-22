"""Reader for GEANT4 PhotonEvaporation level files (z{Z}.a{A}).

The enricher writes `fl`/`tl` as indices into these files, so this maps the
library's topology back to level energies.  Level line: index, flag, energy,
half-life, J (signed by parity), number of gammas; each following gamma line:
final-level index, energy, relative intensity, multipolarity code, mixing ratio,
total ICC, then subshell fractions.
"""

import os


class G4Level:
  __slots__ = ('index', 'flag', 'energy', 'half_life', 'J', 'gammas')

  def __init__(self, index, flag, energy, half_life, J):
    self.index, self.flag, self.energy, self.half_life, self.J = index, flag, energy, half_life, J
    self.gammas = []   # (final_index, energy, rel_intensity, mult, mix, icc)

  def __repr__(self):
    return 'G4Level(%d %s %.3f J=%g)' % (self.index, self.flag, self.energy, self.J)


def load(g4dir, Z, A):
  path = os.path.join(g4dir, 'z%d.a%d' % (Z, A))
  levels = {}
  cur = None
  with open(path) as f:
    for ln in f:
      t = ln.split()
      if not t:
        continue
      # Level lines have a flag token in position 1 ('-', '+X', ...); gamma lines are numeric.
      if len(t) >= 6 and not _is_num(t[1]):
        idx = int(t[0])
        cur = G4Level(idx, t[1], float(t[2]), float(t[3]), float(t[4]))
        levels[idx] = cur
      elif cur is not None and len(t) >= 6:
        cur.gammas.append((int(t[0]), float(t[1]), float(t[2]), int(t[3]), float(t[4]), float(t[5])))
  return levels


def _is_num(s):
  try:
    float(s)
    return True
  except ValueError:
    return False
