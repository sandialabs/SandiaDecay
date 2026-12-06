# ensdf_audit

Audits `sandia.decay.xml` against ENSDF for a decay chain, line by line, and applies reviewed edits safely.  It is
stdlib-only Python (3.9+).  It was written for the 2026-10 review of the U-238 chain (`config/u238_chain.json`), but
works for any chain described by a config file.

## Why

SandiaDecay's data come from a 2019 import plus years of hand edits.  Most of those edits fixed real problems, but
some introduced new ones:
- lines filed under the wrong chain member;
- merged multiplets;
- double counts;
- transition flux stored as photon intensity;
- coincidence lists that no longer match the gammas.

This tool finds those problems and explains them, so each change can be judged on its own.  It does not adopt ENSDF
wholesale.  Check every proposed change against measured spectra where possible; the 2026-10 review found many
evaluated weak lines absent in data.

## Subcommands

```
python3 ensdf_audit.py fetch [--refresh]           # download ENSDF datasets (NuDat3) + IAEA CSVs into snapshots/
python3 ensdf_audit.py compare [--nuclide Pa234]   # per-line comparison and forensic class, printed
python3 ensdf_audit.py report --out DIR [--rois rois.tsv] [--ages 20 1 5e6]
```

`report` writes three kinds of table:
- `lines.tsv`: every library line and every ENSDF line, matched, with its class, tags and notes;
- `transitions.tsv`: the evaluation, NR, line counts, dataset-wide factor and dangling coincidence references;
- `chain_<age>y_<hpge|czt>.tsv`: chain yields per root decay, library vs ENSDF-substituted, clustered at detector
  resolution.  This is what a fit like RelActCalcAuto sees.

## Modules (`ensdfaudit/`)

| Module | Purpose |
|---|---|
| `fetch` | NuDat3 and IAEA download; extracts the 80-column records; checks the DSID; keeps a sha256 manifest |
| `ensdf` | Parses N/PN/L/G/B/E/A records, continuations and comments; ENSDF value and uncertainty handling |
| `scheme` | Absolute intensities per decay of the branch (RI·NR/100, %IG/BR, TI·NT); final-level placement; level balance; derived photon yields for no-RI lines |
| `sdxml` | Line-based reader of the full XML; ids; dangling references |
| `g4` | GEANT4 PhotonEvaporation level files, to map the enricher's fl/tl to level energies |
| `match` | Assigns library gammas to ENSDF placements (energy, level, intensity), solving each candidate cluster exactly |
| `forensic` | Classes OK/NORM/RI/FLUX/DUP/PLACE/MERGED/MISSING/MISATTR/SPLIT/DROPPED/UNSUPPORTED/NOEVAL, and cross-nuclide search |
| `chain` | Decimal-precision Bateman over the decay graph (matches `NuclideMixture` to 1e-7) and clustering |
| `coinc` | P(partner \| gamma) from a level scheme (following or preceding, ICC-aware, indirect cascades, optional isomer window); `regenerate()` reproduces the library's list convention |
| `xmledit` | JSON edit plans applied as surgical, fail-closed text edits |
| `report` | TSV output |
| `zipindex` | Every decay dataset of an NNDC ENSDF distribution (`ensdf_YYMMDD.zip`), and the one for a SandiaDecay transition (parent state by excitation and half-life, mode, child) |
| `placement` | GEANT4 edges consistent with each library gamma's ENSDF placement, for `tools/cascade_enrich/make_ensdf_placement_table.py` |
| `xrays` | Decay x-ray convention; IAEA `decay_rads` and ENDF/B-VIII.0 (MF8 MT457 STYP=9) x-ray yields by daughter element and shell, for `xray_plan.py` |

## Regenerating coincidence lists (`coinc_plan.py`)

```
python3 coinc_plan.py ensdf_YYMMDD.zip ../../sandia.decay.xml plan.json [--parents FILE|all] \
    [--report links.tsv] [--evaluable gammas.tsv] [--apply out.xml]
```

Rebuilds the `<coincidentGamma>` lists of the transitions of the parents in `--parents` (default
`config/common_nuclides.txt`; the 2026-11-20 regeneration used `all`: 2,435 transitions, the other 94 with
gammas have no decay dataset) from their ENSDF decay datasets, read from a distribution zip (no
download), with `coinc.regenerate()`: ENSDF topology and conversion coefficients, the library's photon
intensities.  It writes a `replace_coinc_list` op (asserting the current list) for every gamma whose list
changes by more than 0.5 %, and a `set_id` op for each new partner without an id.  Library intensities are
per decay through the SandiaDecay transition and ENSDF's per decay through the decay mode; evaluated lines
the library lacks keep ENSDF's flux, so the library's are scaled by branch ratio / ENSDF BR first (they
differ where SandiaDecay splits a mode by child isomer: Cs-136 -> Ba-136m 166.6 -> 176.6 keV is 0.143,
not 0.58).  A link is only
recomputed when ENSDF places both gammas (not uncertain, ambiguous or E0); every other link, and the whole list of a
gamma ENSDF does not place, keeps its current value, unless it is broken, in every transition, with or without
a dataset: a partner id that names no product, or a link to or from a verified E0 record (no photon), is
dropped; a value above 1 is recomputed from the enricher's level scheme (fl/tl, library intensities,
conversion coefficients; Ir-186 146.2 -> 137.2 keV was 74, now 0.34), or dropped when the two gammas are not
both placed in one cascade.  The new lists carry no `a2`/`a4`, so run
`enrich_cascade_data` on the result.  Running it again on its own output gives an empty plan.  `--evaluable`
lists the gammas whose links it recomputes (energy text and occurrence per transition), so a later step that
judges links on the enricher's edges can leave ENSDF's alone: a line ENSDF places twice (Br-76 1568.25 and
1568.63 keV in one record) gets one edge but links from both placements.

The 2019 lists it replaced were often off, mostly through conversion: Th-228 131.6 -> 84.4 keV was
5.4e-5 where the 84.4 keV level gives 1/(1+alpha) = 0.045; Lu-177 208.4 -> 112.9 keV 0.032 vs 0.31;
Eu-152 1408 -> 121.8 keV 0.17 vs 0.46; Am-241 43.4 -> 59.5 keV 3.6e-6 vs 0.36.  Others were missing
(Hf-181's 133 keV line, Ag-110m 446.8 keV).

## Decay x-rays (`xray_plan.py`)

```
python3 xray_plan.py fetch ../../sandia.decay.xml SNAPDIR             # IAEA decay_rads x-ray CSVs (~2,400)
python3 xray_plan.py ../../sandia.decay.xml SNAPDIR ENDF-B-VIII.0_decay.zip plan.json \
    [--report groups.tsv] [--apply out.xml]
```

**Convention.**
- An `<xray>` intensity is conditional on its transition, like every product: NuclideMixture weights it by
  `branchRatio` and sums over transitions.
- Every transition of a parent into one daughter element carries the same list. Its values are the evaluated
  x-rays per parent decay, divided by the summed `branchRatio` of those transitions. So, summed over the
  transitions, br × I is the yield per parent decay.
- Only lines at or above 10 keV are listed: K lines from Z = 31, L lines from Z = 69.
- A daughter isomer's IT x-rays belong on the isomer's own IT transition, never on the parent's branch to it.

The 2019 import (ToRI) instead copied the per-parent values onto each transition into the element. NuclideMixture
then skipped every transition after the first into an element. Removing that skip (2026-12) and putting this
script's plan in place go together. The ToRI copies under-counted three kinds of parent:
- those whose first transition into an element was a small branch (I-123 gave 4e-5 Te K x-rays per decay instead
  of 0.86);
- those with a second decay mode (each x-ray copy was weighted by its own branch ratio again);
- EC parents with no x-rays at all (Cs-131).

They also repeated daughter isomers' IT x-rays on the parent (Mo-99, Sn-113, Cd-115, Os-191).

**References**, per parent decay, by daughter element and shell:
- IAEA LiveChart `decay_rads` (current ENSDF):
  - gives K-alpha1, K-alpha2, K'b1 and K'b2 by line, and one aggregated L line;
  - may include a short-lived daughter isomer's x-rays (Cs-137 lists Ba-137m's).
- ENDF/B-VIII.0 decay data (`ENDF-B-VIII.0_decay.zip` from NNDC):
  - one file per state, lines tagged by decay mode;
  - never includes a daughter isomer's decay.

**How each group is set.**
1. **Each source's value for the parent alone.**
   - IAEA and ENDF parent datasets sometimes include a short-lived daughter isomer's IT radiation: IAEA's Cs-137
     includes Ba-137m, and ENDF lumps Pb-207m (0.8 s) into Bi-207.
   - So a source's value counts as "with the isomer" when its own gamma list for the parent (IAEA `g_*.csv`, or
     ENDF STYP=0) shows the isomer's IT line. The test uses the isomer's strongest IT photon that the parent's own
     decay does not also emit (Te-125m's 35.5 keV line is also Sb-125's), looks within 1 keV (library and ENSDF
     energies differ by up to 0.8 keV), and requires 0.3–3× the expected intensity. A line listed without
     intensity, or a much stronger one, cannot tell. When IAEA lists it, IAEA's value includes the isomer.
   - When ENDF's gamma list cannot tell, ENDF counts as including a daughter isomer it has no decay file for
     (Po-205m under At-205).
   - Each source including the isomer has the isomer share subtracted. When it cannot be told, both readings are
     candidates: the closer agreeing pair wins, and near-ties go to the reading with fewer unevidenced
     subtractions (Sn-104). If the group is empty, the parent-only reading is used whenever the source's value is
     at least the share (Po-205m2).
   - A parent matches a level of the same kind, ground state or isomer, by half-life: half-lives alone are
     ambiguous (In-128 0.84 s, In-128m 0.72 s). A level at 0+X (energy unknown relative to the ground state;
     ENSDF gives both Ta-178 levels so) is of either kind. Failing that, any level within 5 %. Matching is
     one-to-one over the library's states of the nuclide, so a state never takes a level that matches a sibling
     better. The IAEA files list only some states: Ba-129m (2.16 h) would otherwise take the 2.23 h ground
     state's data, and Pb-195 its isomer's. ENDF files are matched the same way. ENDF M lines are not L.
2. **The reference.**
   - IAEA and ENDF agreeing (15 %), in the readings the evidence allows, gives the reference.
   - A library value that matches the other agreeing source, or lies between the two, is kept (Ba-133: IAEA 1.147,
     ENDF 1.222, library 1.214).
   - One source alone gives the reference.
   - When they disagree, the library keeps its value if it matches either source or lies between them. Failing
     that, where the transitions' `branchRatio` sum is not 1, the value read as a 2019 per-parent copy
     (value / sum) is taken if it matches or lies between them. Failing that, for L only, the library value is
     kept within 1.5x of their range (RADLIST/IAEA L yields omit the conversion of lines without RI). Otherwise it
     moves to the nearest. For K, it moves to the IAEA reading instead when the library's own atomic data
     (rule 4's estimate) back IAEA within 15 % and not ENDF (Hg-203: IAEA 0.124, ENDF 0.162, estimate 0.125,
     DDEP 0.129). The estimate only counts in that direction: the library's gamma intensities and conversion
     coefficients mostly share ENDF's evaluation, so it reproduces ENDF whether or not ENDF is right (Cs-136:
     0.0762 both; NuDat 2018 and IAEA give 0.099).
   - An empty group with disagreeing sources takes the larger for an EC group (Tc-97m's EC: IAEA 0.001, ENDF 0.026).
3. **Tolerance.** A group within 5 % (K) or 20 % (L) of its reference, or within 0.002 K (0.003 L) x-rays per
   decay, is left alone, so reviewed lines keep their values. The exception: where the transitions' `branchRatio` sum is not 1 and the list read as a 2019
   per-parent copy (value / sum) is clearly nearer the agreed reference, that reading is taken (Ir-192's Pt K).
4. **Single source.** One uncorroborated source is not allowed to more than halve a physically possible library
   value (≤ 2 per decay), unless one of two things backs it:
   - the branch-ratio reading, or
   - the library's own atomic data: omega_K × (EC K captures + gamma K conversions), from `ecK` and `iccK`.

   The single source is applied when the estimate sits nearer it than the library. Otherwise the row is
   reported as `guarded`; if its transitions' branch ratios sum to more than 1.05 (up to 2), the list is still
   divided by that sum, since without the old de-dup each copy now counts (Cm-239: two EC branches of br 1). The usual cause is an
   incomplete evaluation: Cm-239's EC gives 0.05 K x-rays per decay in IAEA, where K capture alone gives about 0.7.
   Any reference above 2 K (3 L) x-rays per decay of a transition is also `guarded`: Ir-173m's α branch would
   carry 3.8.
5. **No reference.**
   - If the group's K x-rays match its daughter isomer's IT share within 10 %, they are the 2019 copy of the
     isomer's lines and are removed (As-79 / Se-79m).
   - Otherwise, a group with a `branchRatio` sum from 0.5 to 2 (but not 1) is read as the 2019 per-parent copy and
     divided by that sum. Referenced groups of this kind supported that reading 59 to 10.
6. **Recording a value.** Whenever the library value / sum(br) is taken (rules 2 to 5), the per-parent value
   is recorded in an `xray-basis:` transition comment. Later runs keep that value, so a later branch-ratio change
   renormalises the lists to it.
7. **Writing the lines.**
   - Up to Hg (Z <= 80) the 10 keV cut runs through the L lines and ENDF often groups them under 10 keV. So a zero L
     reference from a source as given never removes plausible (< 0.5 per decay) L lines there. A zero after
     subtracting an isomer share does remove them (Os-191 / Ir-191m).
   - Lines go only on transitions that have products. An empty β-n transition gets none, and the others carry
     the per-parent value divided by their branch ratios.

The rules are in the `decide()` docstring and `make_plan()`. Parents reviewed against measurements are reported but
never rewritten:
- the U-238 and U-235 chain configs;
- Th-234 and Th-231;
- Eu-152's EC branch (Sm); its beta- branch's Gd K x-rays are not protected;
- the K x-rays (not the L) of the 45 transitions in `config/xray_k_reviewed.txt`, whose resolved Th/Pa/U K sub-lines
  keep their group totals. One change is allowed: where the group is a 2019 per-parent copy weighted by its own
  branch ratio, and value / sum(br) matches the reference within 15 %, every sub-line is scaled by 1 / sum(br)
  (Np-236m's EC, br 0.5: 0.189 -> 0.378 U K x-rays per decay; IAEA 0.359).

Protected groups keep their values even where IAEA and ENDF agree on another, so they are listed for review in the
report (`action` protected), e.g. Pa-233 U K 0.371 (DDEP 0.308, IAEA 0.306, ENDF 0.351).

The script stops if the IAEA snapshot lacks any CSV that `fetch` would download for the XML, or the ENDF zip is
not the full decay sublibrary: a missing file would otherwise read as "no data" and send referenced groups to the
no-reference rules. Running the script on its own output gives an empty plan. After any change to transitions or
branch ratios, run it again on the result. (Hf-181's duplicate Ta-181m branch was removed by an xmledit plan applied before this script,
2026-12-02.) After applying, follow the steps below: enrich, minimize, `ctest`. `test/xray_yield_tests.cpp` pins the
emission rule and the headline yields.

## Edit plans (`xmledit`)

A plan is a JSON list of operations:
- on gammas: `set_intensity`, `set_energy`, `set_attr`, `add_gamma`, `remove_gamma`;
- on coincidences: `set_coinc`, `replace_coinc_list`, `drop_dangling_coinc`, `set_id` (give an id-less gamma
  an id that no product uses or references).  Link ids must name a gamma of the transition;
- on the products of one kind (e.g. all betas): `replace_products`, asserting the current list exactly;
- on transitions: `set_branch_ratio` (the old text asserted, the new one in [0, 1]; products stay conditional on the
  transition, so rescale the gammas, particle records and x-rays where the old ratio was folded into them);
  `remove_transition` (one of several with the same parent, child and mode; it must be covered by another copy, or
  its products asserted; never one the plan also re-ratios).  Any op takes `tr_occurrence` to pick one of them;
- on x-rays: `scale_xrays`, `set_xray_pattern`, `set_xrays` (one shell's lines, replaced or added);
- comments: `add_transition_comment`.

Each operation names its transition and record, asserts the value it replaces, and carries a `why`.  Every
check runs against the file as parsed, so a plan may not touch a record an earlier op removed, nor apply
`set_id`, `replace_coinc_list` or `set_intensity` twice to one gamma.  Children added to a self-closing gamma
are written with it, so later inserts cannot end up inside it.  An
`expect` dict of attribute values (e.g. the enriched `fl`/`tl`) pins which of several same-energy records an
operation touches.  After applying a
plan:
1. run `tools/cascade_enrich/enrich_cascade_data` twice, to confirm idempotence;
2. regenerate the minimized files with `minimize_xml_file`:
   `--shrink-coinc --limit-coinc-precision --shrink-tag-names` and `--remove-id-attrib --remove-coinc --shrink-tag-names`.
   Never hand-edit the min files: their ids are product indices;
3. run `ctest`.

## Conventions worth knowing

**Coincidence lists.**
- A list holds the following-direction P(partner | this gamma).
- It is ICC-aware and includes indirect cascades.
- Isomers are treated as prompt (the U-234 1421 keV, 33.5 µs level).
- The threshold is about 1e-6.

**Multiply placed gammas (col 77).**
- `@`: the intensity is already divided between the placements.
- `&`: undivided; count the photopeak once.
- `*` (A=234): the weak component has no RI.

**ENSDF values that are easy to misread.**
- A blank RI with a large alpha (e.g. Pa-234m 43.5 keV) means the photon yield must come from the level balance.  A
  "photon intensity" equal to the level's transition flux is a FLUX error.
- RADLIST/IAEA L x-ray yields omit the conversion of lines that have no RI.  Check them against the L-vacancy budget.
