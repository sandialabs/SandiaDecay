"""Unit tests for ensdf_audit (stdlib unittest).  Run:  python3 -m unittest discover -s tests"""
import csv
import math
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import collections
import tempfile
import xml.etree.ElementTree as ET

from ensdfaudit import ensdf, scheme, coinc, fetch, g4, placement, sdxml, xmledit, xrays, zipindex  # noqa: E402
import coinc_plan  # noqa: E402

SNAP = os.path.join(os.path.dirname(HERE), 'snapshots')


def rec(text):
  return text.ljust(80)


class ValueParsing(unittest.TestCase):
  def test_uncertainty_in_last_digits(self):
    v = ensdf.parse_value('1.06', '26')
    self.assertAlmostEqual(v.val, 1.06)
    self.assertAlmostEqual(v.unc, 0.26)
    v = ensdf.parse_value('0.000843', '8')
    self.assertAlmostEqual(v.unc, 8e-6)

  def test_asymmetric_and_qualifiers(self):
    v = ensdf.parse_value('0.028', '+17-13')
    self.assertAlmostEqual(v.unc_plus, 0.017)
    self.assertAlmostEqual(v.unc_minus, 0.013)
    v = ensdf.parse_value('0.0005', 'LT')
    self.assertEqual(v.qual, 'LT')
    self.assertFalse(v.is_number)
    self.assertTrue(ensdf.parse_value('6.0', 'AP').is_number)

  def test_floating_level(self):
    self.assertEqual(ensdf.parse_energy('73.92+X'), (73.92, 'X'))
    self.assertEqual(ensdf.parse_energy('1023.787'), (1023.787, ''))

  def test_html_extraction_unescapes_flags(self):
    lines = fetch.extract_ensdf_records('<html><pre>\n234U   G 193.4     8  0.85   17 [E1]                    0.106518            &amp;\n</pre></html>')
    self.assertEqual(lines[0][76], '&')
    self.assertEqual(len(lines[0]), 80)


TOY = [
  rec('TOY      PARENT B- DECAY'),
  rec('TOY    N 1.0          1.0      1.0'),
  rec('TOY    L 0.0          0+'),
  rec('TOY    L 100.0        2+'),
  rec('TOY    G 100.0        10.0          E2                     1.0'),
  rec('TOY    L 300.0        2+'),
  rec('TOY    G 200.0        30.0          E2                     0.0'),
  rec('TOY    G 300.0        10.0          E2                     0.0'),
  rec('TOY    L 500.0        3+'),
  rec('TOY    G 200.0        20.0          E2                     0.0'),
]


class ToyScheme(unittest.TestCase):
  def setUp(self):
    self.ds = ensdf.Dataset(TOY, 'toy')
    self.s = scheme.Scheme(self.ds, 100)
    self.eng = coinc.Engine(self.s)
    P = {round(p.energy, 1) if p.ei != 500.0 else 'top': p for p in self.s.placements}
    self.g100, self.g200, self.g300, self.top = P[100.0], P[200.0], P[300.0], P['top']

  def test_placements_and_intensities(self):
    self.assertEqual((self.g200.ei, self.g200.ef), (300.0, 100.0))
    self.assertEqual((self.top.ei, self.top.ef), (500.0, 300.0))
    self.assertAlmostEqual(self.g100.photon, 0.10)
    self.assertAlmostEqual(self.g100.transition, 0.20)   # alpha = 1

  def test_following_conditionals(self):
    # 300 keV level: branching 200 (0.30) vs 300 (0.10) -> b(200)=0.75; then 100 keV photon fraction 0.5
    self.assertAlmostEqual(self.eng.following(self.top, self.g200), 0.75)
    self.assertAlmostEqual(self.eng.following(self.top, self.g100), 0.75 * 0.5)
    self.assertAlmostEqual(self.eng.following(self.g200, self.g100), 0.5)
    self.assertEqual(self.eng.conditional(self.g200, self.g300)[1], 'exclusive')

  def test_bayes_symmetry(self):
    P = self.eng.gamma_balance_populations()
    W = lambda p: P[id(p.lvl_i)] * self.eng.g(p)
    for i, j in ((self.top, self.g100), (self.g200, self.g100), (self.top, self.g200)):
      self.assertAlmostEqual(W(i) * self.eng.following(i, j), W(j) * self.eng.preceding(j, i, P))


class PureE0(unittest.TestCase):
  """Which ENSDF E0 lines are photon-free (ensdf_pure_e0), from the RI field and the level spins."""

  @staticmethod
  def p(mult, ri, ri_unc, j_i, j_f):
    from types import SimpleNamespace as NS
    return NS(g=NS(mult=mult, ri=ensdf.parse_value(ri, ri_unc)), lvl_i=NS(J=j_i), lvl_f=NS(J=j_f))

  def test_photon_free(self):
    self.assertTrue(placement.ensdf_pure_e0(self.p('E0', '', '', '2+', '2+')))         # RI blank
    self.assertTrue(placement.ensdf_pure_e0(self.p('[E0]', '', '', '0+', '0+')))
    self.assertTrue(placement.ensdf_pure_e0(self.p('E0', '0.2', 'LE', '3(+)', '3(+)')))  # Pa-228 178.14 keV
    self.assertTrue(placement.ensdf_pure_e0(self.p('E0', '0.0003', 'LT', '0+', '0+')))   # U-232 831 keV
    self.assertTrue(placement.ensdf_pure_e0(self.p('E0', '0.023', '3', '0+', '0+')))     # I-118 957 keV

  def test_photon_kept(self):
    self.assertFalse(placement.ensdf_pure_e0(self.p('E0', '0.5', '1', '2+', '2+')))     # measured RI, J != 0
    self.assertFalse(placement.ensdf_pure_e0(self.p('E0', '0.5', '1', '(0+)', '0+')))   # tentative J = 0
    self.assertFalse(placement.ensdf_pure_e0(self.p('E0+M1+E2', '', '', '2+', '2+')))
    self.assertFalse(placement.ensdf_pure_e0(self.p('E2', '', '', '2+', '0+')))


class LibGamma:
  """A library gamma as placement.place sees it."""
  def __init__(self, energy, intensity):
    self.energy, self.intensity, self.a = energy, intensity, {'energy': str(energy)}


def g4_levels(levels, edges, spins=None, icc=None):
  """levels: [(index, flag, keV)]; edges: [(from, to, gamma keV)]; spins {index: signed J} (default
  unknown, 99); icc {(from, to): total ICC}."""
  spins, icc = spins or {}, icc or {}
  out = {i: g4.G4Level(i, flag, e, 0.0, spins.get(i, 99.0)) for i, flag, e in levels}
  for a, b, eg in edges:
    out[a].gammas.append((b, eg, 100.0, 4, 0.0, icc.get((a, b), 0.0)))
  return out


class Placement(unittest.TestCase):
  def setUp(self):
    self.sch = scheme.Scheme(ensdf.Dataset(TOY, 'toy'), 100)
    # Library records in TOY's order of intensity: the 0.3 one is 300->100, the 0.2 one 500->300.
    self.lib = [LibGamma(100.0, 0.1), LibGamma(200.0, 0.3), LibGamma(300.0, 0.1), LibGamma(200.0, 0.2)]

  def edges(self, results):
    return [[(a, b) for a, b, e in r.edges] for r in results]

  def test_selects_the_edge_of_the_placement_not_a_decoy(self):
    # GEANT4 also has a 200 keV edge 600 -> 400 that this decay does not populate.
    lv = g4_levels([(0, '-', 0.0), (1, '-', 100.0), (2, '-', 300.0), (3, '-', 500.0), (4, '-', 400.0),
                    (5, '-', 600.0)],
                   [(1, 0, 100.0), (2, 1, 200.0), (2, 0, 300.0), (3, 2, 200.0), (5, 4, 200.0)])
    res = placement.place(self.lib, self.sch, lv)
    self.assertEqual([r.status for r in res], ['edges'] * 4)
    self.assertEqual(self.edges(res), [[(1, 0)], [(2, 1)], [(2, 0)], [(3, 2)]])

  def test_floating_band_at_an_offset(self):
    # GEANT4 has the excited levels as a floating band ("+X") 2.6 keV below ENSDF's.
    lv = g4_levels([(0, '-', 0.0), (1, '+X', 97.4), (2, '+X', 297.4), (3, '+X', 497.4)],
                   [(1, 0, 100.0), (2, 1, 200.0), (3, 2, 200.0)])
    res = placement.place(self.lib, self.sch, lv)
    self.assertEqual(self.edges(res), [[(1, 0)], [(2, 1)], [], [(3, 2)]])
    self.assertEqual(res[2].status, 'no-g4-edge')     # GEANT4 lacks 300 -> 0

  def test_no_consistent_edge_is_reported(self):
    lv = g4_levels([(0, '-', 0.0), (1, '-', 100.0), (2, '-', 300.0), (4, '-', 400.0), (5, '-', 600.0)],
                   [(1, 0, 100.0), (2, 1, 200.0), (2, 0, 300.0), (5, 4, 200.0)])
    res = placement.place(self.lib, self.sch, lv)
    self.assertEqual(res[3].status, 'no-g4-edge')     # ENSDF: 500 -> 300; GEANT4's 200 keV edges are elsewhere
    self.assertEqual(self.edges(res)[1], [(2, 1)])

  def test_spin_parity_conflict_excludes_a_level(self):
    # GEANT4 has two levels near ENSDF's 300 keV 2+: a 5- at 300.2 keV with the 200 keV edge, and the 2+.
    lv = g4_levels([(0, '-', 0.0), (1, '-', 100.0), (2, '-', 300.2), (6, '-', 300.0), (3, '-', 500.0)],
                   [(1, 0, 100.0), (2, 1, 200.2), (6, 1, 200.0), (3, 2, 199.8), (3, 6, 200.0)],
                   spins={1: 2.0, 2: -5.0, 6: 2.0, 3: 3.0})
    self.assertEqual(self.edges(placement.place(self.lib, self.sch, lv)), [[(1, 0)], [(6, 1)], [], [(3, 6)]])

  def test_photon_line_never_on_an_e0_edge(self):
    # GEANT4's only 300 keV edge out of the 300 keV level is a photon-free E0 (ICC sentinel).
    lv = g4_levels([(0, '-', 0.0), (1, '-', 100.0), (2, '-', 300.0), (3, '-', 500.0)],
                   [(1, 0, 100.0), (2, 1, 200.0), (2, 0, 300.0), (3, 2, 200.0)], icc={(2, 0): 1e20})
    res = placement.place(self.lib, self.sch, lv)
    self.assertEqual(res[2].status, 'no-g4-edge')

  def test_named_final_level_picks_the_nearest_of_near_degenerate_levels(self):
    # The evaluator says FL=100.0; GEANT4 routes the 200 keV gamma to its 99.65 keV level instead.
    toy = [rec('TOYFL    PARENT B- DECAY'), rec('TOYFL  N 1.0          1.0      1.0'), rec('TOYFL  L 0.0'),
           rec('TOYFL  L 99.6'), rec('TOYFL  L 100.0'), rec('TOYFL  L 300.0'), rec('TOYFL  G 200.0        30.0'),
           rec('TOYFL2 G FL=100.0')]
    sch = scheme.Scheme(ensdf.Dataset(toy, 'toyfl'), 100)
    lv = g4_levels([(0, '-', 0.0), (1, '-', 99.65), (2, '-', 100.0), (3, '-', 300.0)], [(3, 1, 200.35)])
    self.assertEqual(placement.place([LibGamma(200.0, 0.3)], sch, lv)[0].status, 'no-g4-edge')
    sch = scheme.Scheme(ensdf.Dataset(toy[:-1], 'toyfl'), 100)    # without FL= the GEANT4 edge is fine
    self.assertEqual(self.edges(placement.place([LibGamma(200.0, 0.3)], sch, lv)), [[(3, 1)]])

  def test_intensity_compared_per_parent_decay(self):
    # The same records in a transition with branch ratio 0.5 carry twice the conditional intensity.
    lib = [LibGamma(g.energy, 2.0 * g.intensity) for g in self.lib]
    lv = g4_levels([(0, '-', 0.0), (1, '-', 100.0), (2, '-', 300.0), (3, '-', 500.0)],
                   [(1, 0, 100.0), (2, 1, 200.0), (2, 0, 300.0), (3, 2, 200.0)])
    self.assertEqual(self.edges(placement.place(lib, self.sch, lv, 0.5))[1], [(2, 1)])


TOY_XML = """<?xml version="1.0"?>
<document xmlns="sandia.decay.xsd">
	<nuclide atomicMass="100" atomicNumber="50" halfLife="100" isomerNumber="0" massNumber="100" symbol="Par100"/>
	<nuclide atomicMass="100" atomicNumber="51" halfLife="INF" isomerNumber="0" massNumber="100" symbol="Toy100"/>
	<transition branchRatio="1" child="Toy100" mode="b-" parent="Par100">
		<gamma energy="100.0" id="0" intensity="0.1" iccTotal="1"/>
		<gamma energy="200.0" id="1" intensity="0.3"/>
		<gamma energy="300.0" id="2" intensity="0.1"/>
		<gamma energy="200.0" intensity="0.2">
			<coincidentGamma id="0" intensity="0.01"/>
			<coincidentGamma id="7" intensity="0.5"/>
		</gamma>
		<gamma energy="150.0" intensity="0.05">
			<coincidentGamma id="0" intensity="0.2"/>
			<coincidentGamma id="1" intensity="1.5"/>
		</gamma>
	</transition>
</document>"""


class CoincPlan(unittest.TestCase):
  def setUp(self):
    self.dir = tempfile.TemporaryDirectory()
    self.xml = os.path.join(self.dir.name, 'toy.xml')
    with open(self.xml, 'w') as f:
      f.write(TOY_XML)

  def tearDown(self):
    self.dir.cleanup()

  def test_regenerates_evaluable_links_and_keeps_the_rest(self):
    lib = sdxml.Library(self.xml)
    tr = lib.transitions[0]
    ops, report, counts = [], [], {}
    import collections
    counts = collections.Counter()
    coinc_plan.plan_transition(tr, scheme.Scheme(ensdf.Dataset(TOY, 'toy'), 100), None, ops, report, counts)
    ed = xmledit.Editor(self.xml)
    ed.apply({'ops': ops})
    out = os.path.join(self.dir.name, 'out.xml')
    ed.write(out)
    g = {(x.a['energy'], x.intensity): x for x in sdxml.Library(out).transitions[0].gammas}
    links = lambda e, i: {c['id']: float(c['intensity']) for c in g[(e, i)].coinc}
    # 300 -> 100: the 100 keV level emits a photon half the time (alpha = 1).
    self.assertEqual(links('200.0', 0.3), {'0': 0.5})
    # 500 -> 300: the 300 keV level goes 3:1 to 200 vs 300 keV; the link to id 7 (no product) is dropped.
    top = links('200.0', 0.2)
    self.assertAlmostEqual(top['0'], 0.375, places=6)
    self.assertAlmostEqual(top['1'], 0.75, places=6)
    self.assertAlmostEqual(top['2'], 0.25, places=6)
    self.assertNotIn('7', top)
    # A line ENSDF does not place keeps its list, less a link above 1.
    self.assertEqual(links('150.0', 0.05), {'0': 0.2})
    # Nothing references the top line, so it needs no id; regenerating again changes nothing.
    ops2 = []
    coinc_plan.plan_transition(sdxml.Library(out).transitions[0], scheme.Scheme(ensdf.Dataset(TOY, 'toy'), 100),
                               None, ops2, [], collections.Counter())
    self.assertEqual(ops2, [])

  def test_impossible_link_is_recomputed_from_the_level_scheme(self):
    # 150 keV is not in the ENSDF dataset, so its links are kept, but 1.5 is not a probability.  The
    # enricher placed it into the 300 keV level (G4 index 2), which emits 200 keV (0.3) and 300 keV (0.1).
    xml = TOY_XML.replace('<gamma energy="200.0" id="1" intensity="0.3"/>',
                          '<gamma energy="200.0" id="1" intensity="0.3" fl="2" tl="1"/>').replace(
      '<gamma energy="300.0" id="2" intensity="0.1"/>', '<gamma energy="300.0" id="2" intensity="0.1" fl="2" tl="0"/>').replace(
      '<gamma energy="150.0" intensity="0.05">', '<gamma energy="150.0" intensity="0.05" fl="4" tl="2">')
    with open(self.xml, 'w') as f:
      f.write(xml)
    tr = sdxml.Library(self.xml).transitions[0]
    ops = []
    coinc_plan.plan_transition(tr, scheme.Scheme(ensdf.Dataset(TOY, 'toy'), 100), None, ops, [],
                               collections.Counter())
    links = [o for o in ops if o['op'] == 'replace_coinc_list' and o['energy'] == '150.0'][0]['links']
    self.assertEqual(links[0], ['0', '0.2'])                 # kept as it was
    self.assertEqual(links[1][0], '1')
    self.assertAlmostEqual(float(links[1][1]), 0.75, places=6)

  def test_split_transition_uses_one_intensity_scale(self):
    # The transition carries half the decay mode, so its intensities are twice the per-mode ones; the
    # 300 keV line is not in the library and keeps ENSDF's flux.  The 300 keV level must still branch
    # 3:1 to 200 vs 300 keV.
    xml = TOY_XML.replace('branchRatio="1"', 'branchRatio="0.5"').replace(
      '<gamma energy="100.0" id="0" intensity="0.1"', '<gamma energy="100.0" id="0" intensity="0.2"').replace(
      '<gamma energy="200.0" id="1" intensity="0.3"/>', '<gamma energy="200.0" id="1" intensity="0.6"/>').replace(
      '<gamma energy="300.0" id="2" intensity="0.1"/>\n', '').replace(
      '<gamma energy="200.0" intensity="0.2">', '<gamma energy="200.0" intensity="0.4">')
    with open(self.xml, 'w') as f:
      f.write(xml)
    tr = sdxml.Library(self.xml).transitions[0]
    ops = []
    coinc_plan.plan_transition(tr, scheme.Scheme(ensdf.Dataset(TOY, 'toy'), 100), None, ops, [],
                               collections.Counter())
    top = {i: float(p) for i, p in [o for o in ops if o['op'] == 'replace_coinc_list'
                                    and o['energy'] == '200.0' and o.get('occurrence') == 1][0]['links']}
    self.assertAlmostEqual(top['1'], 0.75, places=6)
    self.assertAlmostEqual(top['0'], 0.375, places=6)

  def test_set_id_and_list_assertion_fail_closed(self):
    tr = ['Par100', 'Toy100', 'b-']
    ed = xmledit.Editor(self.xml)
    with self.assertRaises(xmledit.EditError):     # id 7 is referenced (dangling)
      ed.apply({'ops': [{'op': 'set_id', 'tr': tr, 'energy': '300.0', 'new': '7'}]})
    ed = xmledit.Editor(self.xml)
    with self.assertRaises(xmledit.EditError):     # the current list is not what the plan expects
      ed.apply({'ops': [{'op': 'replace_coinc_list', 'tr': tr, 'energy': '200.0', 'occurrence': 1,
                         'links': [], 'old': [['0', '0.02'], ['7', '0.5']]}]})
    with self.assertRaises(xmledit.EditError):     # a second set_id on the same gamma
      xmledit.Editor(self.xml).apply({'ops': [{'op': 'set_id', 'tr': tr, 'energy': '150.0', 'new': '8'},
                                              {'op': 'set_id', 'tr': tr, 'energy': '150.0', 'new': '9'}]})
    with self.assertRaises(xmledit.EditError):     # an op on a gamma an earlier op removed
      xmledit.Editor(self.xml).apply({'ops': [
        {'op': 'remove_gamma', 'tr': tr, 'energy': '150.0', 'old': '0.05'},
        {'op': 'set_intensity', 'tr': tr, 'energy': '150.0', 'old': '0.05', 'new': '0.06'}]})
    ed = xmledit.Editor(self.xml)
    ed.apply({'ops': [{'op': 'set_id', 'tr': tr, 'energy': '150.0', 'new': '8'}]})
    out = os.path.join(self.dir.name, 'out.xml')
    ed.write(out)
    self.assertEqual([x.id for x in sdxml.Library(out).transitions[0].gammas], ['0', '1', '2', None, '8'])


class RemoveTransition(unittest.TestCase):
  XML = """<?xml version="1.0"?>
<document xmlns="sandia.decay.xsd">
	<transition branchRatio="1" child="B" mode="a" parent="A">
		<alpha energy="5000" intensity="1"/>
		<gamma energy="100" intensity="0.5"/>
	</transition>
	<transition branchRatio="1" child="B" mode="a" parent="A">
		<gamma energy="100" intensity="0.5"/>
	</transition>
	<transition branchRatio="1" child="B" mode="a" parent="A">
		<gamma energy="200" intensity="0.5"/>
	</transition>
</document>"""

  def test_only_a_covered_or_asserted_copy_is_removed(self):
    with tempfile.TemporaryDirectory() as tmp:
      path = os.path.join(tmp, 'x.xml')
      with open(path, 'w') as f:
        f.write(self.XML)
      tr = ['A', 'B', 'a']
      with self.assertRaises(xmledit.EditError):     # 200 keV is not in the first copy
        xmledit.Editor(path).apply({'ops': [{'op': 'remove_transition', 'tr': tr, 'tr_occurrence': 2,
                                             'covered_by': 0}]})
      with self.assertRaises(xmledit.EditError):     # the asserted products differ
        xmledit.Editor(path).apply({'ops': [{'op': 'remove_transition', 'tr': tr, 'tr_occurrence': 2,
                                             'products': [['gamma', '200', '0.4']]}]})
      ed = xmledit.Editor(path)
      ed.apply({'ops': [{'op': 'remove_transition', 'tr': tr, 'tr_occurrence': 1, 'covered_by': 0},
                        {'op': 'remove_transition', 'tr': tr, 'tr_occurrence': 2,
                         'products': [['gamma', '200', '0.5']]}]})
      ed.write(path)
      lib = sdxml.Library(path)
      self.assertEqual(len(lib.transitions), 1)
      self.assertEqual(len(lib.transitions[0].products), 2)


class XmleditChildren(unittest.TestCase):
  def test_self_closing_gamma_gets_one_closing_tag_and_no_nesting(self):
    with tempfile.TemporaryDirectory() as tmp:
      path = os.path.join(tmp, 'x.xml')
      with open(path, 'w') as f:
        f.write(TOY_XML)
      tr = ['Par100', 'Toy100', 'b-']
      ed = xmledit.Editor(path)
      ed.apply({'ops': [
        {'op': 'set_coinc', 'tr': tr, 'energy': '200.0', 'id': '1', 'id_of': {'id': '0'}, 'old': None, 'new': '0.5'},
        {'op': 'set_coinc', 'tr': tr, 'energy': '200.0', 'id': '1', 'id_of': {'id': '2'}, 'old': None, 'new': '0.1'},
        {'op': 'add_gamma', 'tr': tr, 'energy': '250.0', 'intensity': '0.01'}]})
      ed.write(path)
      ET.parse(path)                                  # well formed
      gs = sdxml.Library(path).transitions[0].gammas
      self.assertEqual([g.a['energy'] for g in gs], ['100.0', '200.0', '250.0', '300.0', '200.0', '150.0'])
      self.assertEqual([c['id'] for c in gs[1].coinc], ['0', '2'])
      with self.assertRaises(xmledit.EditError):     # a link to an id that names no gamma
        xmledit.Editor(path).apply({'ops': [{'op': 'replace_coinc_list', 'tr': tr, 'energy': '300.0',
                                             'links': [['42', '0.5']]}]})


class SetXrays(unittest.TestCase):
  XML = """<?xml version="1.0"?>
<document xmlns="sandia.decay.xsd">
	<transition branchRatio="0.9" child="B" mode="ec" parent="A">
		<electronCapture energy="0" intensity="1"/>
		<gamma energy="100" intensity="0.5"/>
		<xray energy="11.0" intensity="0.02" assignment="La1"/>
		<xray energy="60.0" intensity="0.2" assignment="Ka2"/>
		<xray energy="61.0" intensity="0.3" assignment="Ka1"/>
	</transition>
	<transition branchRatio="0.1" child="B" mode="b+" parent="A">
		<positron energy="500" intensity="1"/>
	</transition>
	<transition branchRatio="0.001" child="C" mode="b-n" parent="A">
	</transition>
</document>"""

  def _xml(self, tmp):
    path = os.path.join(tmp, 'x.xml')
    with open(path, 'w') as f:
      f.write(self.XML)
    return path

  def test_replaces_one_shell_and_inserts_by_energy(self):
    with tempfile.TemporaryDirectory() as tmp:
      path = self._xml(tmp)
      ed = xmledit.Editor(path)
      ed.apply({'ops': [
        {'op': 'set_xrays', 'tr': ['A', 'B', 'ec'], 'shell': 'K',
         'old': [['Ka2', '60.0', '0.2'], ['Ka1', '61.0', '0.3']],
         'new': [['Ka2', '60.0', '0.25'], ['Ka1', '61.0', '0.35'], ['Kb1', '69.0', '0.1']]},
        {'op': 'set_xrays', 'tr': ['A', 'B', 'b+'], 'shell': 'K', 'old': [],
         'new': [['Ka2', '60.0', '0.25'], ['Ka1', '61.0', '0.35'], ['Kb1', '69.0', '0.1']]}]})
      ed.write(path)
      ET.parse(path)                                  # well formed
      lib = sdxml.Library(path)
      ec, bp = lib.transition('A', 'B', 'ec'), lib.transition('A', 'B', 'b+')
      self.assertEqual([(x.a['assignment'], x.a['intensity']) for x in ec.xrays],
                       [('La1', '0.02'), ('Ka2', '0.25'), ('Ka1', '0.35'), ('Kb1', '0.1')])   # L untouched
      self.assertEqual([x.a['assignment'] for x in bp.xrays], ['Ka2', 'Ka1', 'Kb1'])
      self.assertEqual(len(bp.products), 4)           # positron + 3 x-rays

  def test_fail_closed(self):
    with tempfile.TemporaryDirectory() as tmp:
      path = self._xml(tmp)
      ok = {'op': 'set_xrays', 'tr': ['A', 'B', 'ec'], 'shell': 'K',
            'old': [['Ka2', '60.0', '0.2'], ['Ka1', '61.0', '0.3']], 'new': []}
      with self.assertRaises(xmledit.EditError):     # the current list is not what the plan expects
        xmledit.Editor(path).apply({'ops': [dict(ok, old=[['Ka1', '61.0', '0.3']])]})
      with self.assertRaises(xmledit.EditError):     # applied twice
        xmledit.Editor(path).apply({'ops': [ok, ok]})
      with self.assertRaises(xmledit.EditError):     # a transition with no products takes no lines
        xmledit.Editor(path).apply({'ops': [{'op': 'set_xrays', 'tr': ['A', 'C', 'b-n'], 'shell': 'K', 'old': [],
                                             'new': [['Ka1', '61.0', '0.3']]}]})
      ed = xmledit.Editor(path)                       # removing a shell
      ed.apply({'ops': [ok]})
      ed.write(path)
      self.assertEqual([x.a['assignment'] for x in sdxml.Library(path).transition('A', 'B', 'ec').xrays], ['La1'])


class LevelMatching(unittest.TestCase):
  @staticmethod
  def rows(*levels):
    return [{'p_energy': e, 'p_energy_shift': sh, 'half_life_sec': hl, 'tag': tag} for e, sh, hl, tag in levels]

  def test_a_level_is_not_borrowed_from_a_sibling_state(self):
    # IAEA lists only Ba-129's ground state (2.23 h); Ba-129m (2.16 h) is within 5 % of it but must not take it.
    rs = self.rows(('0', '', '8028', 'gs'))
    self.assertEqual(xrays.iaea_match(rs, 0, 8028.0, [(1, 7776.0)])[0]['tag'], 'gs')
    self.assertIsNone(xrays.iaea_match(rs, 1, 7776.0, [(0, 8028.0)]))
    # Without the sibling, the old 5 % fallback still applies.
    self.assertEqual(xrays.iaea_match(rs, 1, 7776.0)[0]['tag'], 'gs')

  def test_shifted_levels_are_of_either_kind(self):
    # Tb-154: IAEA lists 0+X (9.97 h) and 0+Y (22.7 h) only; the 21.5 h ground state gets neither, since
    # Tb-154m2 (22.7 h) matches 0+Y exactly and 0+X is 2x off.
    rs = self.rows(('0', 'X', '35902.8', 'x'), ('0', 'Y', '81720', 'y'))
    sib = {0: (0, 77400.0), 1: (1, 33840.0), 2: (2, 81720.0)}
    get = lambda i: xrays.iaea_match(rs, sib[i][0], sib[i][1], [v for k, v in sib.items() if k != i])
    self.assertIsNone(get(0))
    self.assertEqual(get(1)[0]['tag'], 'x')
    self.assertEqual(get(2)[0]['tag'], 'y')

  def test_same_kind_preferred_over_half_life(self):
    # In-128 (0.84 s) and In-128m (0.72 s): kinds decide, not the nearer half-life.
    rs = self.rows(('0', '', '0.84', 'gs'), ('340', '', '0.72', 'm'))
    self.assertEqual(xrays.iaea_match(rs, 0, 0.80, [(1, 0.75)])[0]['tag'], 'gs')
    self.assertEqual(xrays.iaea_match(rs, 1, 0.75, [(0, 0.80)])[0]['tag'], 'm')

  def test_endf_file_kept_by_the_state_it_matches(self):
    endf = {(56, 129, 0): {'hl': 8028.0, 'tag': 'gs'}}
    self.assertEqual(xrays.endf_match(endf, 56, 129, 0, 8028.0, [(1, 7776.0)])['tag'], 'gs')
    self.assertIsNone(xrays.endf_match(endf, 56, 129, 1, 7776.0, [(0, 8028.0)]))


class ZipIndex(unittest.TestCase):
  def test_parent_state_and_mode(self):
    d = zipindex.DecayDataset([rec(' 99TC    99MO B- DECAY (65.924 H)'),
                               rec(' 99MO  P 0.0         1/2+              65.924 H  6')])
    self.assertEqual((d.child, d.parent, d.mode), ((43, 99), (42, 99), 'B-'))
    self.assertEqual(d.parent_e, 0.0)
    self.assertAlmostEqual(d.parent_t, 65.924 * 3600)

  def test_find_chooses_ground_or_isomer_by_half_life(self):
    with tempfile.TemporaryDirectory() as tmp:
      with open(os.path.join(tmp, 'ensdf.234'), 'w') as f:
        for e, t in (('0.0', '6.70 H'), ('76.5', '1.159 M')):
          f.write(rec('234U     234PA B- DECAY (%s)' % t) + '\n')
          f.write(rec('234PA  P %-10s                      %s' % (e, t)) + '\n')
          f.write(rec('234U   L 0.0') + '\n\n')
      idx = zipindex.Index(tmp)
      self.assertEqual(idx.find((91, 234), (92, 234), 'b-', 1, 69.54).dsid, '234PA B- DECAY (1.159 M)')
      self.assertEqual(idx.find((91, 234), (92, 234), 'b-', 0, 24120.0).dsid, '234PA B- DECAY (6.70 H)')
      self.assertIsNone(idx.find((91, 234), (92, 234), 'b-', 0, 1.0))       # no state with that half-life


@unittest.skipUnless(os.path.exists(os.path.join(SNAP, '214PO__214bi_bM_decay.ens')), 'snapshots not fetched')
class AgainstIaea(unittest.TestCase):
  def test_bi214_intensities_match_iaea_csv(self):
    """The parser's absolute intensities equal the IAEA serving of the same 2021 evaluation
    (IAEA rounds to the uncertainty and reports LT limits as values; both are skipped)."""
    ds = ensdf.load(os.path.join(SNAP, '214PO__214bi_bM_decay.ens'))
    s = scheme.Scheme(ds, 214)
    ours = {}
    for p in s.all():
      if p.photon is not None:
        ours.setdefault(round(p.energy, 2), []).append(p.photon * ds.BR * 100)
    n = bad = 0
    with open(os.path.join(SNAP, 'iaea_214bi_g.csv')) as f:
      rows = list(csv.DictReader(f))
    for r in rows:
      if r['decay'] != 'B-' or not r['intensity']:
        continue
      e, v = round(float(r['energy']), 2), float(r['intensity'])
      if e not in ours:
        continue
      n += 1
      if not any(abs(x - v) <= 0.06 * v + 1e-6 for x in ours[e]):
        bad += 1
    self.assertGreater(n, 250)
    self.assertLessEqual(bad, 2)


if __name__ == '__main__':
  unittest.main()
