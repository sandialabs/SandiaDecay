"""Reader for the full (long-tag) sandia.decay.xml.

The file has one element per line, so a line scanner is both fast and lets edit
plans address exact line numbers.  Product ids are kept as strings: in this file
an id is the product's original (2019) index within its transition, and
coincidentGamma references are transition-local (SandiaDecay.cpp resolves them
against the same transition's products).
"""

import re

_ATTR = re.compile(r'(\w+)="([^"]*)"')
_TAG = re.compile(r'^\s*<(/?)(\w+)\b(.*?)(/?)>\s*$')


def attrs(text):
  return dict(_ATTR.findall(text))


class Product:
  __slots__ = ('kind', 'a', 'line', 'end_line', 'coinc', 'index')

  def __init__(self, kind, a, line, index):
    self.kind, self.a, self.line, self.index = kind, a, line, index
    self.end_line = line
    self.coinc = []          # list of attr dicts of <coincidentGamma>

  @property
  def energy(self):
    return float(self.a['energy'])

  @property
  def intensity(self):
    return float(self.a.get('intensity', 0.0))

  @property
  def id(self):
    return self.a.get('id')

  @property
  def icc(self):
    return float(self.a['iccTotal']) if 'iccTotal' in self.a else None

  @property
  def fl(self):
    return int(self.a['fl']) if 'fl' in self.a else None

  @property
  def tl(self):
    return int(self.a['tl']) if 'tl' in self.a else None

  def __repr__(self):
    return '%s(%s, I=%s, id=%s)' % (self.kind, self.a.get('energy'), self.a.get('intensity'), self.id)


class Transition:
  def __init__(self, a, line):
    self.a = a
    self.parent = a.get('parent')
    self.child = a.get('child')
    self.mode = a.get('mode')
    self.br = float(a['branchRatio']) if 'branchRatio' in a else None
    self.line = line
    self.end_line = line
    self.products = []
    self.level_feeds = []
    self.comments = []       # (line, text)

  @property
  def key(self):
    return (self.parent, self.child, self.mode)

  def of_kind(self, kind):
    return [p for p in self.products if p.kind == kind]

  @property
  def gammas(self):
    return self.of_kind('gamma')

  @property
  def xrays(self):
    return self.of_kind('xray')

  def by_id(self):
    return {p.id: p for p in self.products if p.id is not None}

  def dangling_refs(self):
    ids = set(self.by_id())
    out = {}
    for p in self.gammas:
      for c in p.coinc:
        if c['id'] not in ids:
          out[c['id']] = out.get(c['id'], 0) + 1
    return out

  def __repr__(self):
    return 'Transition(%s->%s %s br=%s)' % (self.parent, self.child, self.mode, self.br)


class Library:
  def __init__(self, path):
    self.path = path
    with open(path) as f:
      self.lines = f.read().split('\n')
    self.nuclides = {}
    self.transitions = []
    self._parse()

  def _parse(self):
    tr = None
    prod = None
    in_comment = False
    for i, ln in enumerate(self.lines):
      s = ln.strip()
      if in_comment:
        if '-->' in s:
          in_comment = False
        continue
      if s.startswith('<!--'):
        if tr is not None:
          tr.comments.append((i, s))
        if '-->' not in s:
          in_comment = True
        continue
      m = _TAG.match(ln)
      if not m:
        continue
      closing, tag, body, selfclose = m.groups()
      if tag == 'nuclide' and not closing:
        a = attrs(body)
        self.nuclides[a['symbol']] = a
      elif tag == 'transition':
        if closing:
          tr.end_line = i
          tr = None
        else:
          tr = Transition(attrs(body), i)
          self.transitions.append(tr)
          if selfclose:
            tr = None
      elif tr is None:
        continue
      elif tag in ('gamma', 'xray', 'alpha', 'beta', 'electronCapture', 'positron'):
        if closing:
          prod.end_line = i
          prod = None
        else:
          p = Product(tag, attrs(body), i, len(tr.products))
          tr.products.append(p)
          prod = None if selfclose else p
      elif tag == 'coincidentGamma' and prod is not None:
        prod.coinc.append(attrs(body))
      elif tag == 'levelFeed':
        tr.level_feeds.append(attrs(body))

  def transition(self, parent, child=None, mode=None):
    out = [t for t in self.transitions if t.parent == parent
           and (child is None or t.child == child) and (mode is None or t.mode == mode)]
    if len(out) != 1:
      raise KeyError('expected one transition %s->%s %s, found %d' % (parent, child, mode, len(out)))
    return out[0]

  def transitions_of(self, parent):
    return [t for t in self.transitions if t.parent == parent]

  def half_life(self, sym):
    hl = self.nuclides[sym].get('halfLife')
    if hl is None or hl == 'INF':
      return float('inf')
    return float(hl)
