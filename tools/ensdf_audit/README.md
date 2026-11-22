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

## Regenerating coincidence lists (`coinc_plan.py`)

```
python3 coinc_plan.py ensdf_YYMMDD.zip ../../sandia.decay.xml plan.json [--parents FILE|all] \
    [--report links.tsv] [--apply out.xml]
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
`enrich_cascade_data` on the result.  Running it again on its own output gives an empty plan.

The 2019 lists it replaced were often off, mostly through conversion: Th-228 131.6 -> 84.4 keV was
5.4e-5 where the 84.4 keV level gives 1/(1+alpha) = 0.045; Lu-177 208.4 -> 112.9 keV 0.032 vs 0.31;
Eu-152 1408 -> 121.8 keV 0.17 vs 0.46; Am-241 43.4 -> 59.5 keV 3.6e-6 vs 0.36.  Others were missing
(Hf-181's 133 keV line, Ag-110m 446.8 keV).

## Edit plans (`xmledit`)

A plan is a JSON list of operations:
- on gammas: `set_intensity`, `set_energy`, `set_attr`, `add_gamma`, `remove_gamma`;
- on coincidences: `set_coinc`, `replace_coinc_list`, `drop_dangling_coinc`, `set_id` (give an id-less gamma
  an id that no product uses or references).  Link ids must name a gamma of the transition;
- on the products of one kind (e.g. all betas): `replace_products`, asserting the current list exactly;
- on transitions: `remove_transition` (one of several with the same parent, child and mode; it must be
  covered by another copy, or its products asserted).  Any op takes `tr_occurrence` to pick one of them;
- on x-rays: `scale_xrays`, `set_xray_pattern`;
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
