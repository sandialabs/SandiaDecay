"""Parser for ENSDF decay datasets (80-column records).

Only what the audit needs is parsed: identification/history, parent (P),
normalization (N, PN), levels (L), gammas (G), betas (B), EC/beta+ (E), alphas
(A), their continuation records, and comments.  Field columns follow the ENSDF
manual (1-based, inclusive), e.g. a gamma's RI is cols 22-29.

Values keep the evaluator's qualifiers: an uncertainty field holding LT, GT, LE,
GE, AP, CA or SY is a qualifier, not a number, and the value is then a limit or
an approximation.
"""

import re


def field(rec, c1, c2):
  """1-based inclusive column slice, stripped."""
  return rec[c1 - 1:c2].strip()


QUALIFIERS = ('LT', 'GT', 'LE', 'GE', 'AP', 'CA', 'SY')


class Value:
  """A number with ENSDF-style uncertainty.

  `unc` is the absolute 1-sigma uncertainty (None if absent or a qualifier);
  asymmetric uncertainties keep both sides in `unc_plus`/`unc_minus`.
  """
  __slots__ = ('text', 'val', 'unc', 'unc_plus', 'unc_minus', 'qual')

  def __init__(self, text='', val=None, unc=None, qual=None, unc_plus=None, unc_minus=None):
    self.text, self.val, self.unc, self.qual = text, val, unc, qual
    self.unc_plus, self.unc_minus = unc_plus, unc_minus

  @property
  def is_number(self):
    return self.val is not None and self.qual not in ('LT', 'GT', 'LE', 'GE')

  def rel_unc(self):
    if self.val and self.unc is not None:
      return self.unc / abs(self.val)
    return None

  def __repr__(self):
    q = (' ' + self.qual) if self.qual else ''
    u = ('(%g)' % self.unc) if self.unc is not None else ''
    return 'Value(%s%s%s)' % (self.text, u, q)


_NUM = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([Ee][+-]?\d+)?$')


def _last_digit_scale(text):
  """Uncertainty digits refer to the last digits of the value: 1.06 26 -> 0.26."""
  t = text.upper()
  exp = 0
  if 'E' in t:
    t, e = t.split('E')
    exp = int(e)
  decimals = len(t.split('.')[1]) if '.' in t else 0
  return 10.0 ** (exp - decimals)


def parse_value(vtext, utext=''):
  vtext, utext = vtext.strip(), utext.strip()
  if not vtext:
    return Value()
  # Some fields carry a trailing marker such as "(" or "?"; floating levels "X+73.92"
  clean = vtext.replace('?', '')
  if not _NUM.match(clean):
    return Value(text=vtext)
  val = float(clean)
  if not utext:
    return Value(vtext, val)
  if utext.upper() in QUALIFIERS:
    return Value(vtext, val, qual=utext.upper())
  scale = _last_digit_scale(clean)
  m = re.match(r'^\+(\d+)-(\d+)$', utext)
  if m:
    up, dn = int(m.group(1)) * scale, int(m.group(2)) * scale
    return Value(vtext, val, unc=max(up, dn), unc_plus=up, unc_minus=dn)
  if utext.isdigit():
    return Value(vtext, val, unc=int(utext) * scale)
  return Value(vtext, val, qual=utext)


def parse_energy(text):
  """Level/gamma energy, allowing ENSDF floating offsets such as '73.92+X'.

  Returns (value, family) where family is '' for absolute energies or the
  symbol of the unknown offset ('X', 'Y', ...)."""
  t = text.strip().replace('?', '')
  if not t:
    return None, ''
  m = re.match(r'^([0-9.Ee+-]+?)\+([A-Z])$', t) or re.match(r'^([A-Z])\+([0-9.Ee+-]+)$', t)
  if m:
    a, b = m.groups()
    num, fam = (a, b) if a[0].isdigit() else (b, a)
    return float(num), fam
  if re.match(r'^[A-Z]$', t):
    return 0.0, t
  try:
    return float(t), ''
  except ValueError:
    return None, t


def parse_continuation(text):
  """'FL=143.4$%IG=0.028 +17-13$...' -> {'FL': '143.4', '%IG': '0.028 +17-13'}.

  Operators other than '=' (LT, GT, AP, ...) are kept with the value text."""
  out = {}
  for part in text.split('$'):
    part = part.strip()
    if not part:
      continue
    m = re.match(r'^([%A-Za-z0-9()+\-]+?)\s*(=|<|>| LT | GT | LE | GE | AP | CA )\s*(.*)$', part)
    if m:
      key, op, val = m.groups()
      op = op.strip()
      out[key.strip()] = val.strip() if op == '=' else (op + ' ' + val.strip())
    else:
      out[part] = ''
  return out


class Record:
  def __init__(self, rec):
    self.raw = rec
    self.cont = {}
    self.comments = []


class Level(Record):
  def __init__(self, rec):
    super().__init__(rec)
    self.energy, self.family = parse_energy(field(rec, 10, 19))
    self.e = parse_value(field(rec, 10, 19), field(rec, 20, 21))
    self.J = field(rec, 22, 39)
    self.T = field(rec, 40, 49)
    self.flag = rec[76]
    self.ms = field(rec, 78, 79)
    self.q = rec[79]
    self.gammas = []
    self.feed = None   # the B/E/A record feeding this level

  def __repr__(self):
    return 'Level(%s %s)' % (field(self.raw, 10, 19), self.J)


class Gamma(Record):
  def __init__(self, rec, level):
    super().__init__(rec)
    self.energy, self.family = parse_energy(field(rec, 10, 19))
    self.e = parse_value(field(rec, 10, 19), field(rec, 20, 21))
    self.ri = parse_value(field(rec, 22, 29), field(rec, 30, 31))
    self.mult = field(rec, 32, 41)
    self.mr = parse_value(field(rec, 42, 49), field(rec, 50, 55))
    self.cc = parse_value(field(rec, 56, 62), field(rec, 63, 64))
    self.ti = parse_value(field(rec, 65, 74), field(rec, 75, 76))
    self.flag = rec[76]
    self.coin = rec[77]
    self.q = rec[79]
    self.level = level           # initial level (None if unplaced)
    self.final = None            # resolved by scheme.py

  @property
  def multiply_placed(self):
    return self.flag in '*&@'

  def __repr__(self):
    return 'Gamma(%s RI=%s from %s)' % (field(self.raw, 10, 19), self.ri.text,
                                        self.level and field(self.level.raw, 10, 19))


class Feed(Record):
  """B, E or A record."""
  def __init__(self, rec, kind, level):
    super().__init__(rec)
    self.kind = kind
    self.energy, _ = parse_energy(field(rec, 10, 19))
    self.level = level
    if kind == 'B':
      self.i = parse_value(field(rec, 22, 29), field(rec, 30, 31))
      self.logft = parse_value(field(rec, 42, 49), field(rec, 50, 55))
      self.un = field(rec, 78, 79)
    elif kind == 'E':
      self.ib = parse_value(field(rec, 22, 29), field(rec, 30, 31))
      self.ie = parse_value(field(rec, 32, 39), field(rec, 40, 41))
      self.ti = parse_value(field(rec, 65, 74), field(rec, 75, 76))
      self.i = self.ti if self.ti.val is not None else self.ib
    else:
      self.i = parse_value(field(rec, 22, 29), field(rec, 30, 31))
      self.hf = parse_value(field(rec, 32, 39), field(rec, 40, 41))


class Dataset:
  def __init__(self, lines, name=''):
    self.name = name
    self.lines = lines
    self.ident = lines[0]
    self.nucid = field(lines[0], 1, 5)
    self.dsid = field(lines[0], 10, 39)
    self.history = {}
    self.parents = []
    self.norm = None        # N record fields
    self.pnorm = None       # PN record fields
    self.levels = []
    self.unplaced = []      # gammas listed before any level
    self.feeds = []
    self.comments = []      # (rtype, text) general comments
    self._parse()

  # --- normalization ------------------------------------------------------
  @property
  def NR(self):
    v = self.norm.get('NR') if self.norm else None
    return v.val if v is not None and v.val is not None else None

  @property
  def BR(self):
    v = self.norm.get('BR') if self.norm else None
    return v.val if v is not None and v.val is not None else 1.0

  @property
  def NT(self):
    v = self.norm.get('NT') if self.norm else None
    if v is not None and v.val is not None:
      return v.val
    return self.NR

  @property
  def NB(self):
    v = self.norm.get('NB') if self.norm else None
    return v.val if v is not None and v.val is not None else None

  def gammas(self, include_unplaced=True):
    out = list(self.unplaced) if include_unplaced else []
    for lv in self.levels:
      out.extend(lv.gammas)
    return out

  def _parse(self):
    last = {}     # record type -> last primary record object, for continuations
    level = None
    hist = []
    for rec in self.lines[1:]:
      if field(rec, 1, 5) != self.nucid:
        continue
      c6, c7, c8 = rec[5], rec[6], rec[7]
      if c7 in 'cCdDtT':
        txt = rec[9:].rstrip()
        target = last.get(c8.upper()) if c8.strip() else None
        # Comments attached to a record carry a field selector, e.g. "RI$..."; we
        # keep them all as text on the record or as general comments.
        if c6 in ' 1' and c8.strip() and target is not None and target is self._last_any:
          target.comments.append(txt)
        else:
          self.comments.append((c8, txt))
        continue
      if c7 == 'P' and c8 == 'N':
        self.pnorm = {'NRBR': parse_value(field(rec, 10, 19), field(rec, 20, 21)),
                      'NTBR': parse_value(field(rec, 22, 29), field(rec, 30, 31)),
                      'NBBR': parse_value(field(rec, 42, 49), field(rec, 50, 55)),
                      'NP': parse_value(field(rec, 56, 62), field(rec, 63, 64)),
                      'OPT': rec[77]}
        continue
      if c7 != ' ':
        continue
      if c6 not in ' 1':
        # Continuation record: attach FIELD=value pairs to the last primary record.
        tgt = last.get(c8)
        if c8 == 'H':
          hist.append(rec[9:].rstrip())
        elif tgt is not None:
          tgt.cont.update(parse_continuation(rec[9:]))
        continue
      if c8 == 'H':
        hist.append(rec[9:].rstrip())
      elif c8 == 'P':
        self.parents.append({'E': field(rec, 10, 19), 'J': field(rec, 22, 39),
                             'T': field(rec, 40, 49), 'QP': field(rec, 65, 74)})
      elif c8 == 'N':
        self.norm = {'NR': parse_value(field(rec, 10, 19), field(rec, 20, 21)),
                     'NT': parse_value(field(rec, 22, 29), field(rec, 30, 31)),
                     'BR': parse_value(field(rec, 32, 39), field(rec, 40, 41)),
                     'NB': parse_value(field(rec, 42, 49), field(rec, 50, 55)),
                     'NP': parse_value(field(rec, 56, 62), field(rec, 63, 64))}
      elif c8 == 'L':
        level = Level(rec)
        self.levels.append(level)
        last['L'] = level
        self._last_any = level
      elif c8 == 'G':
        g = Gamma(rec, level)
        (level.gammas if level is not None else self.unplaced).append(g)
        last['G'] = g
        self._last_any = g
      elif c8 in 'BEA':
        fd = Feed(rec, c8, level)
        self.feeds.append(fd)
        if level is not None:
          level.feed = fd
        last[c8] = fd
        self._last_any = fd
      else:
        continue
    for h in ' '.join(hist).split('$'):
      if '=' in h:
        k, v = h.split('=', 1)
        self.history[k.strip()] = v.strip()

  _last_any = None

  @property
  def citation(self):
    return '%s, %s, cutoff %s' % (self.history.get('AUT', '?'), self.history.get('CIT', '?'),
                                  self.history.get('CUT', '?'))


def load(path):
  with open(path) as f:
    lines = [ln.rstrip('\n').ljust(80) for ln in f if ln.strip()]
  return Dataset(lines, name=path)
