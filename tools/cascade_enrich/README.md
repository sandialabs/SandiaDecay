# cascade_enrich

Adds the "cascade detail" to `sandia.decay.xml`: per-gamma internal-conversion coefficients and level
topology, electron-capture shell fractions, and gamma-gamma angular correlations (`a2`/`a4` on
`<coincidentGamma>`). The field glossary at the top of `sandia.decay.xml` says what each attribute means.
Apart from the few reviewed corrections in its source (already applied to the committed file), it
changes no energy, intensity or branch ratio.

## Regenerating

```bash
# 1. Only when ENSDF or GEANT4 data change, or CURATED in the script is edited:
python3 make_mixing_sign_table.py ensdf_YYMMDD.zip $G4LEVELGAMMADATA mixing_ratio_signs.tsv
# ... and also when a gamma line of sandia.decay.xml changes (the enricher fails on a stale row):
python3 make_ensdf_placement_table.py ensdf_YYMMDD.zip $G4LEVELGAMMADATA sandia.decay.xml ensdf_placements.tsv

# 2. Enrich (idempotent: running it on its own output must reproduce the file)
enrich_cascade_data sandia.decay.xml out.xml $G4LEVELGAMMADATA $G4RADIOACTIVEDATA \
    [mixing_ratio_signs.tsv] [ensdf_placements.tsv]

# 3. Minimized files (never hand-edit these; InterSpec ships sandia.decay.min.xml as data/sandia.decay.xml)
minimize_xml_file --shrink-coinc --limit-coinc-precision --shrink-tag-names out.xml sandia.decay.min.xml
minimize_xml_file --remove-id-attrib --remove-coinc --shrink-tag-names out.xml sandia.decay.nocoinc.min.xml
```

ENSDF distributions are at <https://www.nndc.bnl.gov/ensdfarchivals/>; the tables were made from
`ensdf_261105.zip` (5-Nov-2026). The data come from GEANT4 11.4.0 (PhotonEvaporation 6.1.2,
RadioactiveDecay 6.1.2).

The gamma-gamma coincidence lists themselves (`<coincidentGamma intensity>`) are not made here: they are
edited with `../ensdf_audit/coinc_plan.py`, which regenerates them from ENSDF decay datasets as a
fail-closed edit plan (see that README). Run the enricher on its output to add `a2`/`a4`.

## Level placement (`fl`/`tl`)

Each gamma is matched to a GEANT4 PhotonEvaporation edge by `StructureMatch`: energy, plus the
coincidence graph (coincident gammas should share a level). GEANT4's level scheme is the adopted levels of
every reaction, so in a dense scheme that can pick an edge the decay does not populate: Sb-122's 564 keV
line came from a 2972 keV level, Ra-225's 40.0 keV line sat on a 145 -> 105 keV edge, V-48's 2421 keV
line on a 6986 keV level.

`ensdf_placements.tsv` (`make_ensdf_placement_table.py`, using `../ensdf_audit/ensdfaudit/placement.py`)
fixes this from the ENSDF decay dataset of each transition:

- library gammas are assigned to the dataset's placements by energy, then by intensity per parent decay;
- each placement's levels are mapped to GEANT4 levels through the edges that share its gamma energy, so a
  dataset whose level energies differ from GEANT4's adopted ones still maps (the 2026 Th-234 evaluation
  puts Pa-234m at 76.5 keV, GEANT4 at 73.92+X; GEANT4 floating bands sit at one offset);
- a photon line never goes on a GEANT4 photon-free E0 edge (ICC >= 1e4 above 100 keV or with code 1, as
  CeeLo decides E0): Rh-104m's 1793.2 keV E2 line sat on the 0+ -> 0+ edge; an edge whose level spin/parity
  contradicts a firm ENSDF assignment loses to one that agrees; and where the dataset names the final level
  (`FL=`), only the nearest of GEANT4's near-degenerate levels counts (Sn-104's 148.1 keV line feeds
  In-104's 93.48 keV isomer, which GEANT4 has no 148.1 keV edge into, so it is rejected);
- a `select` row lists the GEANT4 edges consistent with the placement: the enricher keeps the matcher's
  edge if it is one of them, otherwise takes the first. A `reject` row (ENSDF places the line where
  GEANT4 has no acceptable edge) leaves the gamma without topology; its audit reason is
  `ensdf-conflict`;
- an edge claimed by an ENSDF-placed gamma is taken from a matcher-only one; ENSDF-placed gammas that
  still share an edge are all rejected, as the matcher does;
- an `e0` row is a select row for a line the decay dataset lists as a pure E0 transition that emits no
  photon (RI blank, an upper limit, or between two J = 0 levels: I-118 957 keV gives RI = TI), on
  GEANT4's photon-free E0 edge. The enricher marks it `e0Verified`: SandiaDecay keeps its
  intensity as level flux (CeeLo uses it) but emits no photon. Before, SandiaDecay emitted 204 such
  "photons", e.g. Pa-230 634.9 keV at 0.27 per decay, Nb-98 734.6 keV 0.26, Tl-184 375.2 keV 0.17;
- where GEANT4 lists one edge twice, as a pure and as a mixed multipole (Ne-22 3181.66 keV), the mixed
  copy is used, so its multipolarity and sign-table row apply.

Uncertain (`?`), unobserved (`S`) or ambiguous (two final levels fit) placements, unplaced lines and
lines ENSDF lacks get no row. Every other placed gamma gets one, even when its edge looks certain:
without a row it would count as matcher-only and could lose its edge to a near-duplicate record (K-46
lists 1345.00 and 1347 keV, from two ENSDF datasets). The table has ~80,000 rows (6 MB). A row names its
gamma by energy text, occurrence and intensity text; the enricher fails if any no longer matches.

## Angular correlations

`a2`/`a4` are computed only for adjacent gammas (one feeds the level the other leaves), with the F-coefficient
formalism (`AngularCorrelation`):

- Level spins and multipolarities come from GEANT4. A mixed code is written in ENSDF's text order (dominant
  multipole first, e.g. `403` = E2+M1), but ENSDF's mixing ratio is always delta = <higher L>/<lower L>, so a
  nonzero delta always mixes the lower order with the higher one. A mixed code with no delta is taken as its
  dominant multipole; for E0+M1+E2 codes delta is the E2/M1 ratio of the photon part.
- delta uses the Krane-Steffen sign convention (Phys. Rev. C 2, 724 (1970)), as ENSDF does. delta is then
  defined the same way for both emissions, so the interference term changes sign for the first gamma of the
  cascade. `test_angular` checks this against measured correlations (Zn-66, Gd-152, Co-60, Ba-133).
- GEANT4 writes ENSDF's unsigned mixing ratios (|delta| only, e.g. from conversion coefficients) as positive,
  and an upper limit as if it were the value. `mixing_ratio_signs.tsv` records which signs ENSDF gives: in
  the adopted gammas, in a decay dataset, or (the `CURATED` list in `make_mixing_sign_table.py`) only in a
  comment, usually from a gamma-gamma measurement. Where ENSDF gives no sign, `a2`/`a4` are the average over
  both signs, and over |delta| < X for an upper limit; that is the expected correlation given what is known.
- A measured correlation can replace the computed one for a pair (`pair` rows), where the measurement
  disagrees with the evaluated mixing ratios.

GEANT4's own correlated-gamma sampling (`G4GammaTransition::SampleDirection`) decodes mixed codes as
L = first-listed and so treats e.g. an E2+M1 transition with delta = 9 as mostly M1; do not use it as a
reference for such transitions.
