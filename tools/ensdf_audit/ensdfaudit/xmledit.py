"""Apply a JSON edit plan to the full sandia.decay.xml, surgically and fail-closed.

Every operation names its transition (parent, child, mode) and the record it
changes by energy text (plus id or occurrence when the energy is not unique),
and asserts the value it expects to replace.  Only the targeted line(s) change;
everything else, including attribute order and formatting, is preserved.

Plan format:
  {"description": "...",
   "ops": [
     {"op": "set_intensity", "tr": ["Pa234","U234","b-"], "energy": "34.3", "old": "0.05", "new": "3.498E-05",
      "why": "..."},
     {"op": "add_gamma", "tr": [...], "energy": "926.72", "intensity": "0.0742", "id": "auto"|"none",
      "why": "..."},
     {"op": "remove_gamma", "tr": [...], "energy": "994.93", "old": "5.7E-05", "why": "..."},
     {"op": "set_energy", "tr": [...], "energy": "739.95", "new": "740.10", "why": "..."},
     {"op": "set_attr", "tr": [...], "energy": "810.0", "attr": "e0Verified", "old": null, "new": "1"},
     {"op": "set_coinc", "tr": [...], "energy": "103.77", "id_of": {"energy": "880.5", "id": "213"},
      "old": "0.67933", "new": "0.2712"}            # old/new null to add/remove the link
     {"op": "replace_coinc_list", "tr": [...], "energy": "...", "links": [["213", "0.2712"], ...],
      "old": [["213", "0.67933"], ...]}             # optional: the exact current list (id, intensity)
     {"op": "set_id", "tr": [...], "energy": "...", "occurrence": 0, "new": "57"}   # give an id-less gamma
                                                     # an id that no product uses or references
     {"op": "drop_dangling_coinc", "tr": [...]}
     {"op": "remove_transition", "tr": [...], "tr_occurrence": 1, "covered_by": 0}   # or "products": [...]
     {"op": "set_xrays", "tr": [...], "shell": "K", "old": [["Ka1", "27.472", "0.466"], ...],
      "new": [["Ka1", "27.472", "0.4661"], ...]}    # one shell's x-rays, replaced or added (xray_plan.py)
     {"op": "set_branch_ratio", "tr": [...], "old": "1", "new": "0.086", "why": "..."}
     {"op": "add_transition", "tr": ["Ir187m","Ir187","it"], "branchRatio": "1", "after": ["Ir187","Os187","ec"],
      "comment": "..."}                             # a transition with no products, placed after `after`
     {"op": "set_nuclide_attr", "nuclide": "I133m2", "attr": "halfLife", "old": "9", "new": "1.7E-07"}
   Any op may carry "tr_occurrence" to pick one of several transitions with the same key.
   ]}

A gamma is selected by "energy" (exact attribute text) and optionally "id" or
"occurrence" (0-based among equal energies).  New gammas are inserted in energy
order among the transition's gammas; a new id (when "auto") is one more than the
largest id used or referenced in the transition, so it can never collide with a
dangling reference.
"""

import json
import re

from . import sdxml

_ATTR_SUB = r'(\b%s=")([^"]*)(")'


def _set_attr_text(line, attr, value):
  pat = re.compile(_ATTR_SUB % re.escape(attr))
  if value is None:
    out, n = re.subn(r'\s+%s="[^"]*"' % re.escape(attr), '', line)
    return out, n
  if pat.search(line):
    return pat.sub(lambda m: m.group(1) + value + m.group(3), line, count=1), 1
  # insert after the intensity attribute (or energy) to keep the conventional order;
  # an id goes right after the energy, as in the rest of the file
  for anchor in (('energy',) if attr == 'id' else ('intensity', 'energy')):
    m = re.search(_ATTR_SUB % anchor, line)
    if m:
      return line[:m.end()] + ' %s="%s"' % (attr, value) + line[m.end():], 1
  raise ValueError('cannot place attribute %s in %r' % (attr, line))


class EditError(Exception):
  pass


def shell_of(assignment):
  """'K' or 'L' (the first letter of an x-ray assignment such as Ka1 or Lb2)."""
  return (assignment or '?')[:1]


class Editor:
  def __init__(self, path):
    self.lib = sdxml.Library(path)
    self.lines = list(self.lib.lines)
    self.inserts = {}     # line index -> [new lines to insert BEFORE it]
    self.deletes = set()
    self.once = set()     # (gamma line, op) for ops that may touch a gamma only once per plan
    self.opened = {}      # line of a self-closing gamma given children -> (closing tag, [child lines])
    self.log = []

  def _tr(self, key, occurrence=None):
    """The transition (parent, child, mode); `occurrence` picks one of several with that key."""
    if occurrence is None:
      return self.lib.transition(*key)
    ts = [t for t in self.lib.transitions if t.key == tuple(key)]
    if occurrence >= len(ts):
      raise EditError('%s: no transition occurrence %d (%d found)' % (key, occurrence, len(ts)))
    return ts[occurrence]

  def _gamma(self, tr, op):
    cands = [g for g in tr.gammas if g.a['energy'] == op['energy']]
    if 'id' in op and op['id'] not in (None, 'auto', 'none'):
      cands = [g for g in cands if g.id == op['id']]
    if 'occurrence' in op:
      cands = cands[op['occurrence']:op['occurrence'] + 1]
    if len(cands) != 1:
      raise EditError('%s %s: %d gammas match energy=%s %s' % (op['op'], tr, len(cands), op['energy'],
                                                              {k: op[k] for k in ('id', 'occurrence') if k in op}))
    # Every op is checked against the file as parsed, so a record an earlier op removed must not be
    # selected again (its old value would pass the check).
    self._check(cands[0].line not in self.deletes, '%s %s %s: the record was removed by an earlier op' % (
      op['op'], tr, op['energy']))
    for k, v in (op.get('expect') or {}).items():   # pin the record, e.g. by its enriched fl/tl
      self._check(cands[0].a.get(k) == v, '%s %s %s: expected %s="%s", found %r' % (
        op['op'], tr, op['energy'], k, v, cands[0].a.get(k)))
    return cands[0]

  def _check(self, cond, msg):
    if not cond:
      raise EditError(msg)

  def _append_children(self, g, new):
    """Add child lines to gamma g.  A self-closing gamma is opened once; its children and closing tag are
    written right after its own line, so nothing another op inserts before the next record ends up
    inside it."""
    if g.end_line != g.line:
      self.inserts.setdefault(g.end_line, []).extend(new)
      return
    if g.line not in self.opened:
      indent = re.match(r'^(\s*)', self.lines[g.line]).group(1)
      self.lines[g.line] = re.sub(r'\s*/>\s*$', '>', self.lines[g.line])
      self.opened[g.line] = (indent + '</gamma>', [])
    self.opened[g.line][1].extend(new)

  def _partner_ok(self, tr, pid):
    """A link id must name a gamma of the transition (or one an earlier set_id gave), not a removed one."""
    ids = {p.id for p in tr.gammas if p.id is not None} | getattr(tr, '_new_ids', set())
    return pid in ids and pid not in getattr(tr, '_removed_ids', set())

  def _once(self, g, op):
    """Fail if this op already touched gamma g in this plan (its checks saw the original file)."""
    self._check((g.line, op['op']) not in self.once, '%s %s: a second %s on the same gamma' % (
      op['op'], op['energy'], op['op']))
    self.once.add((g.line, op['op']))

  def apply(self, plan):
    for op in plan['ops']:
      getattr(self, 'op_' + op['op'])(op)
      self.log.append(op)

  # --- operations ----------------------------------------------------------
  def op_set_intensity(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self._once(g, op)
    self._check(g.a.get('intensity') == op['old'],
                'set_intensity %s %s: expected %s, found %s' % (tr, op['energy'], op['old'], g.a.get('intensity')))
    self.lines[g.line], n = _set_attr_text(self.lines[g.line], 'intensity', op['new'])
    self._check(n == 1, 'intensity attribute not found')

  def op_set_energy(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self.lines[g.line], n = _set_attr_text(self.lines[g.line], 'energy', op['new'])
    self._check(n == 1, 'energy attribute not found')

  def op_set_attr(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self._check(g.a.get(op['attr']) == op.get('old'),
                'set_attr %s %s %s: expected %r, found %r' % (tr, op['energy'], op['attr'], op.get('old'),
                                                            g.a.get(op['attr'])))
    self.lines[g.line], _ = _set_attr_text(self.lines[g.line], op['attr'], op['new'])

  def op_remove_gamma(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self._check(g.a.get('intensity') == op['old'], 'remove_gamma: intensity mismatch')
    self._check(not any(l == g.line for l, _ in self.once) and g.line not in self.opened
                and not any(i in self.inserts for i in range(g.line, g.end_line + 1)),
                'remove_gamma %s %s: an earlier op of this plan edited it' % (tr, op['energy']))
    if g.id is not None:
      tr._removed_ids = getattr(tr, '_removed_ids', set()) | {g.id}
    refs = [h for h in tr.gammas for c in h.coinc if g.id is not None and c['id'] == g.id]
    self._check(not refs or op.get('remove_incoming'),
                'remove_gamma %s %s: referenced by %d coincidence links (set remove_incoming)' % (
                  tr, op['energy'], len(refs)))
    for i in range(g.line, g.end_line + 1):
      self.deletes.add(i)
    if refs:
      self._drop_links_to(tr, {g.id})

  def _drop_links_to(self, tr, ids):
    for h in tr.gammas:
      for k, c in enumerate(h.coinc):
        if c['id'] in ids:
          ln = self._coinc_line(h, k)
          self.deletes.add(ln)

  def _coinc_line(self, h, k):
    # coincidentGamma lines follow the gamma's opening line in order
    seen = -1
    for i in range(h.line + 1, h.end_line):
      if '<coincidentGamma' in self.lines[i]:
        seen += 1
        if seen == k:
          return i
    raise EditError('coincidence line %d of %s not found' % (k, h))

  def _next_id(self, tr):
    used = set()
    for g in tr.products:
      if g.id is not None:
        used.add(int(g.id))
      for c in g.coinc:
        used.add(int(c['id']))
    used |= {int(x) for x in getattr(tr, '_new_ids', set())}
    nid = max(used) + 1 if used else 0
    tr._new_ids = getattr(tr, '_new_ids', set()) | {nid}
    return str(nid)

  def op_add_gamma(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    e = float(op['energy'])
    self._check(not any(g.a['energy'] == op['energy'] and op.get('allow_same_energy') is not True
                        for g in tr.gammas) or op.get('allow_same_energy'),
                'add_gamma %s: a gamma at %s keV already exists' % (tr, op['energy']))
    attrs = 'energy="%s"' % op['energy']
    if op.get('id', 'none') == 'auto':
      op['assigned_id'] = self._next_id(tr)
      attrs += ' id="%s"' % op['assigned_id']
    elif op.get('id') not in (None, 'none'):
      op['assigned_id'] = op['id']
      attrs += ' id="%s"' % op['id']
    attrs += ' intensity="%s"' % op['intensity']
    links = op.get('links') or []
    for pid, _ in links:
      self._check(self._partner_ok(tr, pid), 'add_gamma %s: link id %s names no gamma' % (op['energy'], pid))
    indent = re.match(r'^(\s*)', self.lines[tr.gammas[0].line]).group(1) if tr.gammas else '\t\t'
    if links:
      new = [indent + '<gamma %s>' % attrs]
      new += [indent + '\t<coincidentGamma id="%s" intensity="%s"/>' % (i, p) for i, p in links]
      new += [indent + '</gamma>']
    else:
      new = [indent + '<gamma %s/>' % attrs]
    # insert before the first gamma with a larger energy (or after the last gamma)
    after = [g for g in tr.gammas if g.energy > e]
    if after:
      pos = after[0].line
    else:
      last = tr.gammas[-1]
      pos = last.end_line + 1
    self.inserts.setdefault(pos, []).extend(new)

  def op_set_coinc(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    target = op['id_of']
    tid = target['id'] if target.get('id') else self._gamma(tr, target).id
    self._check(tid is not None, 'set_coinc: partner has no id')
    self._check(op.get('new') is None or self._partner_ok(tr, tid),
                'set_coinc %s: partner id %s names no gamma' % (op['energy'], tid))
    k = [i for i, c in enumerate(g.coinc) if c['id'] == tid]
    if op.get('old') is None:
      self._check(not k, 'set_coinc: link %s->%s already exists' % (op['energy'], tid))
      indent = re.match(r'^(\s*)', self.lines[g.line]).group(1) + '\t'
      self._append_children(g, [indent + '<coincidentGamma id="%s" intensity="%s"/>' % (tid, op['new'])])
      return
    self._check(len(k) == 1, 'set_coinc %s: %d links to id %s' % (op['energy'], len(k), tid))
    self._check(g.coinc[k[0]]['intensity'] == op['old'],
                'set_coinc %s->%s: expected %s found %s' % (op['energy'], tid, op['old'], g.coinc[k[0]]['intensity']))
    ln = self._coinc_line(g, k[0])
    if op['new'] is None:
      self.deletes.add(ln)
    else:
      self.lines[ln], _ = _set_attr_text(self.lines[ln], 'intensity', op['new'])
      if op.get('drop_angular'):
        self.lines[ln], _ = _set_attr_text(self.lines[ln], 'a2', None)
        self.lines[ln], _ = _set_attr_text(self.lines[ln], 'a4', None)

  def op_replace_coinc_list(self, op):
    """Replace a gamma's whole coincidence list.  a2/a4 are dropped: the enricher
    regenerates them for adjacent matched pairs."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self._once(g, op)
    if op.get('old_count') is not None:
      self._check(len(g.coinc) == op['old_count'], 'replace_coinc_list %s: expected %d links, found %d' % (
        op['energy'], op['old_count'], len(g.coinc)))
    if op.get('old') is not None:
      have = [[c['id'], c['intensity']] for c in g.coinc]
      self._check(have == [list(x) for x in op['old']], 'replace_coinc_list %s %s: current list differs from "old"' % (
        tr, op['energy']))
    for pid, _ in op['links']:
      self._check(self._partner_ok(tr, pid), 'replace_coinc_list %s %s: link id %s names no gamma' % (
        tr, op['energy'], pid))
    for k in range(len(g.coinc)):
      self.deletes.add(self._coinc_line(g, k))
    indent = re.match(r'^(\s*)', self.lines[g.line]).group(1)
    newl = [indent + '\t<coincidentGamma id="%s" intensity="%s"/>' % (i, p) for i, p in op['links']]
    if not newl:
      if g.end_line != g.line:
        self._check(g.end_line not in self.inserts, 'replace_coinc_list %s %s: an earlier op added children' % (
          tr, op['energy']))
        self.lines[g.line] = re.sub(r'>\s*$', '/>', self.lines[g.line])
        self.deletes.add(g.end_line)
      return
    self._append_children(g, newl)

  def op_set_id(self, op):
    """Give an id-less gamma the id `new`, which no product of the transition may use or reference
    (including ids set earlier in this plan)."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    g = self._gamma(tr, op)
    self._once(g, op)
    self._check(g.id is None, 'set_id %s %s: gamma already has id %s' % (tr, op['energy'], g.id))
    used = {p.id for p in tr.products if p.id is not None}
    for p in tr.products:
      used |= {c['id'] for c in p.coinc}
    used |= getattr(tr, '_new_ids', set())
    self._check(op['new'] not in used and str(op['new']) not in {str(x) for x in used},
                'set_id %s %s: id %s is already used or referenced' % (tr, op['energy'], op['new']))
    self.lines[g.line], n = _set_attr_text(self.lines[g.line], 'id', op['new'])
    self._check(n == 1, 'set_id: could not place the id attribute')
    tr._new_ids = getattr(tr, '_new_ids', set()) | {str(op['new'])}

  def op_remove_transition(self, op):
    """Remove a duplicated <transition> (`tr_occurrence` picks it among those with its key).  Fail-closed:
    `covered_by` names another occurrence that must hold every product of the removed one (same kind,
    energy and intensity text), or `products` lists the removed one's products exactly
    ([kind, energy, intensity], in order)."""
    self._check(op.get('tr_occurrence') is not None, 'remove_transition: tr_occurrence is required')
    tr = self._tr(op['tr'], op['tr_occurrence'])
    sig = lambda t: [[p.kind, p.a.get('energy'), p.a.get('intensity')] for p in t.products]
    if op.get('covered_by') is not None:
      keep = self._tr(op['tr'], op['covered_by'])
      self._check(keep is not tr, 'remove_transition: covered_by names the removed transition')
      have = sig(keep)
      for x in sig(tr):
        self._check(x in have, 'remove_transition %s: product %s is not in occurrence %d' % (tr, x, op['covered_by']))
        have.remove(x)
    else:
      self._check(sig(tr) == [list(x) for x in op['products']],
                  'remove_transition %s: products differ from the plan' % (tr,))
    self._check((tr.line, 'set_branch_ratio') not in self.once,
                'remove_transition %s: the plan also sets its branch ratio' % (tr,))
    for i in range(tr.line, tr.end_line + 1):
      self.deletes.add(i)

  def op_replace_products(self, op):
    """Replace every product of `kind` (e.g. "beta") in a transition with `new` (a list of attribute dicts,
    written in order where the first old one was).  `old` must list the current ones exactly (their attribute
    dicts, in order)."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    cur = tr.of_kind(op['kind'])
    self._check(cur, 'replace_products %s: no %s products' % (tr, op['kind']))
    self._check([p.a for p in cur] == op['old'], 'replace_products %s: current %s products differ from "old"' % (
      tr, op['kind']))
    self._check(all(p.end_line == p.line for p in cur), 'replace_products: a %s has children' % op['kind'])
    indent = re.match(r'^(\s*)', self.lines[cur[0].line]).group(1)
    for p in cur:
      self.deletes.add(p.line)
    self.inserts.setdefault(cur[0].line, []).extend(
      '%s<%s %s/>' % (indent, op['kind'], ' '.join('%s="%s"' % kv for kv in a.items())) for a in op['new'])

  def _xrays(self, tr, prefix):
    return [x for x in tr.xrays if (x.a.get('assignment') or '').startswith(prefix)]

  def op_scale_xrays(self, op):
    """Scale every x-ray whose assignment starts with `prefix` ('K' or 'L') so the
    group total becomes `new_total`; `old_total` is asserted (relative 1e-6)."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    xs = self._xrays(tr, op['prefix'])
    self._check(xs, 'scale_xrays %s: no %s x-rays' % (tr, op['prefix']))
    tot = sum(x.intensity for x in xs)
    self._check(abs(tot - float(op['old_total'])) <= 1e-6 * max(tot, 1e-30) + 1e-12,
                'scale_xrays %s %s: expected total %s, found %.10g' % (tr, op['prefix'], op['old_total'], tot))
    f = float(op['new_total']) / tot
    for x in xs:
      self.lines[x.line], _ = _set_attr_text(self.lines[x.line], 'intensity', '%.4G' % (x.intensity * f))

  def op_scale_xray_group(self, op):
    """Scale the x-rays with the listed `assignments` (each present exactly once) so their total becomes
    `new_total`; `old_total` is asserted (relative 1e-4).  Used to restore an evaluated group total
    (e.g. K'b1 = Kb3+Kb1+Kb5) while keeping the sub-line split."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    byasg = {}
    for x in tr.xrays:
      byasg.setdefault(x.a.get('assignment'), []).append(x)
    xs = []
    for a in op['assignments']:
      self._check(len(byasg.get(a, [])) == 1, 'scale_xray_group %s: %d x-rays with assignment %s' % (
        tr, len(byasg.get(a, [])), a))
      xs.append(byasg[a][0])
    tot = sum(x.intensity for x in xs)
    self._check(abs(tot - float(op['old_total'])) <= 1e-4 * max(tot, 1e-30),
                'scale_xray_group %s %s: expected total %s, found %.10g' % (tr, op['assignments'], op['old_total'], tot))
    f = float(op['new_total']) / tot
    for x in xs:
      self.lines[x.line], _ = _set_attr_text(self.lines[x.line], 'intensity', '%.5G' % (x.intensity * f))

  def op_set_xray_pattern(self, op):
    """Set the K x-rays from a relative pattern {assignment: intensity relative to Ka1}
    times `ka1`; every listed assignment must exist exactly once."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    xs = {x.a.get('assignment'): x for x in self._xrays(tr, 'K')}
    for a, rel in op['pattern'].items():
      self._check(a in xs, 'set_xray_pattern %s: no %s x-ray' % (tr, a))
      self.lines[xs[a].line], _ = _set_attr_text(self.lines[xs[a].line], 'intensity',
                                                  '%.4G' % (float(op['ka1']) * rel))

  def op_restructure_k_xrays(self, op):
    """Replace a transition's K x-rays with `new` ([[assignment, energy, intensity], ...], strings), written where
    its first K x-ray was.  `old` ({assignment: intensity}) must list every current K x-ray (assignments unique),
    each intensity asserted to 1e-4 relative; used to split merged lines and re-place energies while keeping the
    evaluated group totals."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    xs = self._xrays(tr, 'K')
    have = {x.a.get('assignment'): x for x in xs}
    self._check(xs and (len(have) == len(xs)) and (set(have) == set(op['old'])),
                'restructure_k_xrays %s: K x-rays %s, expected %s' % (tr, sorted(have), sorted(op['old'])))
    for a, v in op['old'].items():
      self._check(abs(have[a].intensity - float(v)) <= 1e-4 * float(v),
                  'restructure_k_xrays %s %s: expected %s, found %.10g' % (tr, a, v, have[a].intensity))
      self._check(have[a].end_line == have[a].line, 'restructure_k_xrays %s %s: x-ray has children' % (tr, a))
    first = min(x.line for x in xs)
    indent = re.match(r'^(\s*)', self.lines[first]).group(1)
    for x in xs:
      self.deletes.add(x.line)
    self.inserts.setdefault(first, []).extend(
      '%s<xray energy="%s" intensity="%s" assignment="%s"/>' % (indent, e, i, a) for a, e, i in op['new'])

  def op_set_xrays(self, op):
    """Replace a transition's x-rays of one shell (`shell`: 'K' or 'L', by assignment) with `new`
    ([[assignment, energy, intensity], ...] or [..., {extra attributes}], strings; empty to remove them).
    `old` must list the current ones exactly, in file order, as [assignment, energy, intensity] attribute
    text (empty when the shell has none).  New lines go where the first old one was; with none, before the
    transition's first x-ray of higher energy, else after its last product.  Used by xray_plan.py."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    xs = [x for x in tr.xrays if shell_of(x.a.get('assignment')) == op['shell']]
    have = [[x.a.get('assignment'), x.a.get('energy'), x.a.get('intensity')] for x in xs]
    self._check(have == [list(o) for o in op['old']],
                'set_xrays %s %s: current %s, expected %s' % (tr, op['shell'], have, op['old']))
    for x in xs:
      self._check(x.line not in self.deletes, 'set_xrays %s %s: x-ray removed by an earlier op' % (tr, op['shell']))
      self._check(x.end_line == x.line, 'set_xrays %s %s: x-ray has children' % (tr, op['shell']))
    key = (tr.line, op['shell'])
    self._check(key not in self.once, 'set_xrays %s %s: applied twice' % (tr, op['shell']))
    self.once.add(key)
    if xs:
      at = xs[0].line
      indent = re.match(r'^(\s*)', self.lines[at]).group(1)
    else:
      self._check(tr.products, 'set_xrays %s: transition has no products' % tr)
      emin = min((float(n[1]) for n in op['new']), default=0.0)
      later = [x for x in tr.xrays if x.energy > emin]
      at = later[0].line if later else tr.products[-1].end_line + 1
      indent = re.match(r'^(\s*)', self.lines[tr.products[-1].line]).group(1)
    new_lines = []
    for n in op['new']:
      extra = n[3] if len(n) > 3 else {}
      attrs = [('energy', n[1]), ('intensity', n[2]), ('assignment', n[0])] + list(extra.items())
      new_lines.append('%s<xray %s/>' % (indent, ' '.join('%s="%s"' % kv for kv in attrs)))
    for x in xs:
      self.deletes.add(x.line)
    self.inserts.setdefault(at, []).extend(new_lines)

  def op_set_element_k_xrays(self, op):
    """Replace the fluorescence K x-rays (energy >= `kmin` keV) of the `symbol` element block with `new`
    ([[energy, relintensity], ...], strings); the current ones must equal `old` (same form) exactly."""
    start = [i for i, l in enumerate(self.lines) if re.search(r'<element [^>]*symbol="%s"' % op['symbol'], l)]
    self._check(len(start) == 1, 'set_element_k_xrays: %d %s element blocks' % (len(start), op['symbol']))
    end = next(i for i in range(start[0], len(self.lines)) if '</element>' in self.lines[i])
    ks = []
    for i in range(start[0] + 1, end):
      if '<xray ' in self.lines[i]:
        a = dict(re.findall(r'(\w+)="([^"]*)"', self.lines[i]))
        if float(a['energy']) >= float(op['kmin']):
          ks.append((i, [a['energy'], a['relintensity']]))
    self._check([k for i, k in ks] == op['old'],
                'set_element_k_xrays %s: found %s, expected %s' % (op['symbol'], [k for i, k in ks], op['old']))
    indent = re.match(r'^(\s*)', self.lines[ks[0][0]]).group(1)
    for i, k in ks:
      self.deletes.add(i)
    self.inserts.setdefault(ks[0][0], []).extend(
      '%s<xray energy="%s" relintensity="%s"/>' % (indent, e, r) for e, r in op['new'])

  def op_set_branch_ratio(self, op):
    """Set a transition's branchRatio attribute; `old` must equal its current text.  Its products are
    untouched: they stay conditional on the transition (rescale them with set_intensity where the old
    ratio had been folded into them)."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    self._check(tr.a.get('branchRatio') == op['old'], 'set_branch_ratio %s: expected %s, found %s' % (
      tr, op['old'], tr.a.get('branchRatio')))
    try:
      ok = 0.0 <= float(op['new']) <= 1.0
    except ValueError:
      ok = False
    self._check(ok, 'set_branch_ratio %s: new value %r is not a number in [0, 1]' % (tr, op['new']))
    self._check(tr.line not in self.deletes, 'set_branch_ratio %s: the transition was removed by an earlier op' % tr)
    key = (tr.line, 'set_branch_ratio')
    self._check(key not in self.once, 'set_branch_ratio %s: applied twice' % tr)
    self.once.add(key)
    self.lines[tr.line], n = _set_attr_text(self.lines[tr.line], 'branchRatio', op['new'])
    self._check(n == 1, 'branchRatio attribute not found')

  def op_add_transition(self, op):
    """Add a <transition> with no products, e.g. the IT exit of an isomer whose de-excitation lines its parent's
    transitions already carry, so the isomer's atoms reach the ground state instead of piling up.  Fail-closed: parent
    and child must be nuclides, no transition with this key may exist (in the file or earlier in the plan), and
    branchRatio must be a number in [0, 1].  The new element goes right after the transition `after` names
    ([parent, child, mode]; the file is not kept in nuclide order, so the plan says where).  An optional `comment`
    becomes its only child."""
    parent, child, mode = op['tr']
    for s in (parent, child):
      self._check(s in self.lib.nuclides, 'add_transition %s: no nuclide %s' % (op['tr'], s))
    key = (parent, child, mode)
    self._check(not any(t.key == key for t in self.lib.transitions) and key not in getattr(self, '_added', set()),
                'add_transition %s: the transition already exists' % (op['tr'],))
    try:
      ok = 0.0 <= float(op['branchRatio']) <= 1.0
    except (TypeError, ValueError):
      ok = False
    self._check(ok, 'add_transition %s: branchRatio %r is not a number in [0, 1]' % (op['tr'], op.get('branchRatio')))
    anchor = self._tr(op['after'], op.get('after_occurrence'))
    self._check(anchor.line not in self.deletes, 'add_transition %s: the anchor was removed' % (op['tr'],))
    self._added = getattr(self, '_added', set()) | {key}
    indent = re.match(r'^(\s*)', self.lines[anchor.line]).group(1)
    head = '%s<transition branchRatio="%s" child="%s" mode="%s" parent="%s"' % (indent, op['branchRatio'], child, mode,
                                                                              parent)
    if op.get('comment'):
      new = [head + '>', '%s\t<!-- %s -->' % (indent, op['comment'].replace('--', '- -')), indent + '</transition>']
    else:
      new = [head + '/>']
    self.inserts.setdefault(anchor.end_line + 1, []).extend(new)

  def op_set_nuclide_attr(self, op):
    """Change an existing attribute of a <nuclide> element (e.g. halfLife, in seconds); `old` must equal its
    current text."""
    sym, attr = op['nuclide'], op['attr']
    a = self.lib.nuclides.get(sym)
    self._check(a is not None, 'set_nuclide_attr: no nuclide %s' % sym)
    self._check(op.get('old') is not None and a.get(attr) == op['old'],
                'set_nuclide_attr %s %s: expected %r, found %r' % (sym, attr, op.get('old'), a.get(attr)))
    if attr == 'halfLife':
      try:
        ok = float(op['new']) > 0.0
      except (TypeError, ValueError):
        ok = False
      self._check(ok, 'set_nuclide_attr %s: halfLife %r is not a positive number' % (sym, op['new']))
    pat = re.compile(r'<nuclide\b[^>]*\bsymbol="%s"' % re.escape(sym))
    hits = [i for i, ln in enumerate(self.lines) if pat.search(ln)]
    self._check(len(hits) == 1, 'set_nuclide_attr %s: %d nuclide lines match' % (sym, len(hits)))
    once = (hits[0], 'set_nuclide_attr:' + attr)
    self._check(once not in self.once, 'set_nuclide_attr %s %s: applied twice' % (sym, attr))
    self.once.add(once)
    self.lines[hits[0]], n = _set_attr_text(self.lines[hits[0]], attr, op['new'])
    self._check(n == 1, 'set_nuclide_attr %s: attribute %s not found' % (sym, attr))

  def op_add_transition_comment(self, op):
    """Insert an XML comment as the transition's first child (survives the enricher,
    which only strips its own cascade-match/cascade-feed/intensity-fix comments)."""
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    text = op['text'].replace('--', '- -')
    indent = re.match(r'^(\s*)', self.lines[tr.line]).group(1) + '\t'
    self.inserts.setdefault(tr.line + 1, []).append('%s<!-- %s -->' % (indent, text))

  def op_drop_dangling_coinc(self, op):
    tr = self._tr(op['tr'], op.get('tr_occurrence'))
    ids = set(tr.dangling_refs())
    if 'ids' in op:
      self._check(set(op['ids']) == ids, 'drop_dangling_coinc %s: expected %s found %s' % (tr, op['ids'], sorted(ids)))
    self._drop_links_to(tr, ids)

  # -------------------------------------------------------------------------
  def text(self):
    out = []
    for i, ln in enumerate(self.lines):
      out.extend(self.inserts.get(i, []))
      if i not in self.deletes:
        out.append(ln)
        if i in self.opened:
          closing, children = self.opened[i]
          out.extend(children)
          out.append(closing)
    out.extend(self.inserts.get(len(self.lines), []))
    return '\n'.join(out)

  def write(self, path):
    with open(path, 'w') as f:
      f.write(self.text())


def apply_plans(xml_in, plan_paths, xml_out):
  ed = Editor(xml_in)
  for p in plan_paths:
    with open(p) as f:
      ed.apply(json.load(f))
  ed.write(xml_out)
  return ed
