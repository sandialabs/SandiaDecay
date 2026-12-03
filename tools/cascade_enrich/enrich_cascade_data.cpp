/* SandiaDecay cascade-detail enrichment tool.
 *
 * Reads sandia.decay.xml and, using the GEANT4 11.4.0 PhotonEvaporation and
 * RadioactiveDecay level data, injects the extra per-transition / per-particle
 * data needed for high-fidelity true-coincidence-summing:
 *
 *   <gamma ... iccTotal= iccK= iccL1= iccL2= iccL3= fl= tl= e0Verified=>
 *                                                           IC + level topology
 *                                                           + reviewed E0 provenance
 *   <coincidentGamma ... a2= a4=>                    gamma-gamma angular correlation
 *   <electronCapture ... ecK= ecL= lvl=>             EC shell fractions (K, L) + fed level
 *   <positron ... lvl=>                              beta-plus fed level
 *
 * a2/a4 are computed from the nuclear spin sequence + multipole mixing via the
 * F-coefficient (Racah) formalism (see AngularCorrelation), with the mixing
 * ratios' signs taken from mixing_ratio_signs.tsv (make_mixing_sign_table.py):
 * GEANT4 writes ENSDF's unsigned mixing ratios as positive, so where ENSDF gives
 * no sign the correlation is averaged over both signs. All injected
 * attributes are optional; a database without them parses identically (the
 * CeeLo adapter / InterSpec fall back to the transition-group x-ray model and
 * isotropic emission).
 *
 * The tool is IDEMPOTENT: strip_cascade_detail() first removes any prior cascade
 * attributes + glossary/cascade-match comments, so the committed sandia.decay.xml
 * is the single source of truth and re-running on the tool's own output is a
 * fixed point (verify with a double-run diff).
 *
 * Each gamma is matched to a GEANT4 edge by StructureMatch (energy plus the
 * coincidence graph); ensdf_placements.tsv (make_ensdf_placement_table.py), from
 * ENSDF decay-dataset placements, then confirms that edge, replaces it with one
 * consistent with the placement, or vetoes it (see PlacementTable).
 *
 * A per-transition "cascade-match:" audit comment records SandiaDecay gammas the
 * structure-aware matcher (StructureMatch) could not map to a GEANT4 transition,
 * bucketed by a per-transition detection threshold (real gap / below-threshold /
 * I=0 / SD-duplicate), plus the GEANT4 branches SandiaDecay lacks.
 *
 * Usage: enrich_cascade_data <in.xml> <out.xml> [photonEvapDir] [radDecayDir]
 *                            [mixingSignTable] [placementTable]
 *   dirs default to $G4LEVELGAMMADATA / $G4RADIOACTIVEDATA; the tables default to
 *   mixing_ratio_signs.tsv and ensdf_placements.tsv in this source directory.
 */

#include "AngularCorrelation.h"
#include "G4LevelData.h"
#include "G4RadDecayData.h"
#include "StructureMatch.h"

#include <set>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"
#include "rapidxml/rapidxml_print.hpp"

using namespace cascade_enrich;
using rapidxml::xml_node;
using rapidxml::xml_attribute;

namespace {

// Space-only gate (NOT a correctness guard): the 10 keV x-ray cut is enforced
// downstream by the per-subshell L fluorescence table (sub-10-keV lines removed
// -> empty subshells for light elements) and by the engine skipping <10 keV
// lines, so no sub-10-keV L x-ray can ever be emitted regardless of this gate.
// Its only purpose is to avoid writing dead iccL1/L2/L3 + ecL attributes onto
// the many low-Z IC gammas whose L x-rays are all cut. It is set to the element
// table's actual onset (Z=69, Tm: the lowest Z keeping any L line >= 10 keV after
// the cut -- the L1->N Lgamma line) so it can never over-cut data the energy cut
// would keep. Regenerate the onset from tools/extract_g4_xs --fluor-l if the cut
// changes.
constexpr int kLxrayMinZ = 69;

// Reviewed primary-evaluation provenance for pure electric-monopole
// transitions. This table is deliberately independent of GEANT4's advisory
// multipole code. Each entry must identify the Sandia transition and its
// already-accepted G4 topology tightly enough to fail closed if either data set
// drifts. Additions require a primary evaluated source and a regression test.
struct VerifiedE0Override {
  const char* parent;
  const char* child;
  const char* mode;
  double branch_ratio;
  double sandia_energy_keV;
  double g4_energy_keV;
  int from_level;
  int to_level;
  double min_alpha_total;
};

constexpr VerifiedE0Override kVerifiedE0Overrides[] = {
  // NNDC ENSDF, O-16 Adopted Levels, Gammas, 1993Ti07 (full evaluation by
  // J. H. Kelley et al., evaluated Dec 1992, literature cutoff 31-Dec-1992):
  // the 6049.4-keV 0+ level to 0.0-keV 0+ ground-state transition is listed as
  // 6048.2(10) [E0], I(gamma+ce)=100.
  // https://www.nndc.bnl.gov/ensnds/16/O/adopted.pdf
  {"N16", "O16", "b-", 1.0, 6048.2, 6049.4, 1, 0, 0.0},
  // NNDC ENSDF, Eu-152 beta-minus decay to Gd-152 (NDS 111, 2013):
  // the 615.415-keV 0+ level has a pure 615.41-keV E0 transition to the
  // 0+ ground state, I(gamma+ce)=0.0376(12), with no photon observed.  The
  // ordinary energy matcher otherwise selects an unrelated exactly-615.4-keV
  // high-level E2 edge (149->107) instead of the physical 615.386-keV 2->0
  // sentinel.  Parent-state identity excludes Eu152m's separate 615.44 line.
  // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=152eu+bM+decay+%2813.517+y%29&nucleus=152GD
  {"Eu152", "Gd152", "b-", 0.279, 615.4, 615.386, 2, 0, 1.0e4},
  // NNDC ENSDF 234Pa beta-minus decay (6.70 h), S. Ota, NDS 207, 351 (2026),
  // cutoff 1-Dec-2023: the 809.93-keV 0+ level of U-234 has an 810.0(7)-keV E0
  // branch to the 0+ ground state with no photon; total Ice = 0.19(6)%. The
  // SandiaDecay record's 0.0019 is that transition intensity, so it is kept as
  // level flux and suppressed at emission.
  // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=234pa+bM+decay+%286.70+h%29&nucleus=234U
  {"Pa234", "U234", "b-", 1.0, 810.0, 809.907, 7, 0, 1.0e4},
  // NNDC ENSDF 234U alpha decay, C. Morse, NDS 197, 259 (2024), cutoff
  // 26-Sep-2023: the 634.9-keV 0+ level of Th-230 decays to the 0+ ground state
  // by a 634.9-keV E0 transition (no photon).
  // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=234u+a+decay&nucleus=230TH
  {"U234", "Th230", "a", 1.0, 634.9, 634.919, 7, 0, 1.0e4},
};

const VerifiedE0Override* verified_e0_identity(
    const char* parent, const char* child, const char* mode, double branch_ratio,
    double sandia_energy_keV) {
  constexpr double kSandiaEnergyToleranceKeV = 0.05;
  constexpr double kBranchTolerance = 1e-12;
  for (const VerifiedE0Override& item : kVerifiedE0Overrides) {
    if (std::string(parent) == item.parent && std::string(child) == item.child &&
        std::string(mode) == item.mode &&
        std::fabs(branch_ratio - item.branch_ratio) <= kBranchTolerance &&
        std::fabs(sandia_energy_keV - item.sandia_energy_keV) <=
            kSandiaEnergyToleranceKeV)
      return &item;
  }
  return nullptr;
}

bool matches_verified_e0_edge(const VerifiedE0Override& item,
                              const G4Transition& g4) {
  constexpr double kG4EnergyToleranceKeV = 0.05;
  if (std::fabs(g4.gamma_keV - item.g4_energy_keV) >
          kG4EnergyToleranceKeV ||
      g4.from_level != item.from_level || g4.to_level != item.to_level ||
      g4.multipole_code != 1)
    return false;
  if (item.min_alpha_total <= 0.0)
    return true;
  if (!g4.has_icc || !std::isfinite(g4.alpha_total) ||
      g4.alpha_total < item.min_alpha_total)
    return false;
  double shell_sum = 0.0;
  for (double shell : g4.icc_shell) {
    if (!std::isfinite(shell) || shell < 0.0)
      return false;
    shell_sum += shell;
  }
  return g4.icc_shell[0] > 0.0 && shell_sum > 0.999 && shell_sum < 1.001;
}

// Reviewed correction for a demonstrable percent-vs-fraction transcription in
// the base SandiaDecay gamma intensity. Like the E0 table above, every field is
// part of the identity gate: a changed parent branch, photon energy, G4 edge or
// ICC fails closed instead of modifying an unrelated line.
struct GammaIntensityOverride {
  const char* parent;
  const char* child;
  const char* mode;
  double branch_ratio;
  double sandia_energy_keV;
  double original_intensity;
  double corrected_intensity;
  double g4_energy_keV;
  double g4_icc_total;
  int from_level;
  int to_level;
};

constexpr GammaIntensityOverride kGammaIntensityOverrides[] = {
  // NNDC ENSDF 235U alpha decay evaluation, NDS 185, 560 (2022), evaluated
  // Aug-2022 with literature cutoff 31-Aug-2022. The 205.3098-keV Th-231 level
  // lists G 19.55(5), %IG=0.583(11), [M1], alpha=114.7(19). `%IG` is percent per
  // parent decay, hence the transition-conditional fraction is 0.00583, not
  // 0.61. The photon energy remains the existing SandiaDecay 19.59 keV.
  // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=235u+a+decay+%287.04eP8+y%29&nucleus=231TH
  // The value used is 0.00533 (2026-10-07 level-scheme audit): ENSDF's 0.583 %
  // comes from the 205.3-keV level's balance, and with it the 185.7-keV level
  // receives 0.796 transitions per decay but emits only 0.769, so a cascade
  // walk emits 185.71/143.76 keV 3.6 % above their listed intensities.  The
  // 185.7-keV level's own balance (185.71 + 143.76 keV out, 3.09 % alpha feed,
  // 51.21 + 202.11 keV in) gives a 19.55-keV total intensity of 0.617 per decay,
  // i.e. 0.617/(1+114.7) = 0.00533.  The photon itself is unmeasured.
  {"U235", "Th231", "a", 1.0, 19.59, 0.61, 0.00533,
   19.5941, 114.7, 5, 4},
  // Same evaluation (NNDC ENSDF 235U alpha decay, NDS 185, 560 (2022), cutoff
  // 31-Aug-2022). The 452.189-keV Th-231 level lists G 64.45(5), %IG=0.0017(14),
  // [M1+E2], alpha=52, to the 387.824-keV level. Per parent decay that is
  // 1.7e-5(1.4e-5); SandiaDecay carried 0.0065, a factor 382 high, unchanged
  // since the 2019 InterSpec import and with no recorded provenance. The
  // conversion coefficient already agreed exactly (52), and the G4 edge
  // (level 30 -> 26, 64.364 keV) matches the ENSDF level pair to 0.004 keV, so
  // only the photon intensity was wrong.
  //
  // The stated ENSDF uncertainty is 82% of the value, so this is a weakly
  // determined line -- but the correction is a factor 382, far outside it.
  // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=235u+a+decay+%287.04eP8+y%29&nucleus=231TH
  {"U235", "Th231", "a", 1.0, 64.35, 0.0065, 1.7e-5,
   64.364, 52.0, 30, 26},
};

// REVIEWED REMOVAL, applied directly to the delivered XML (2026-08-03).
//
// This one is recorded here rather than mechanised. A removal cannot use the
// override table's "fires exactly once" gate, because the delivered XML is both
// this tool's input and its output: once the record is gone, a regeneration
// finds nothing to remove. Deleting it from the delivered file is sufficient --
// enrichment is idempotent on that file, and the intensity is data this tool
// never generates. Re-enriching an OLDER base (e.g. the upstream sandialabs
// file) would reintroduce it; that is a Stage-6 concern, where the ENSDF join
// replaces energy-proximity matching altogether and can drop unsupported
// records systematically instead of one at a time.
//
// Four U235 -> Th231 records total were found unsupported. 64.35 keV is an
// intensity correction and lives in the table above; the other three are
// deletions, recorded here:
//
// 26.55 keV, intensity 0.0054, alpha 192, occurrence 1.042/decay.
//   - NNDC ENSDF 235U alpha decay (NDS 185, 560 (2022), cutoff 31-Aug-2022)
//     lists NO gamma at 26.55 keV; below 45 keV it has only 19.55, 31.6, 34.7,
//     41.1 and 42.02 (plus an unplaced 15.784).
//   - The record carried intensity 0.0054 with alpha=192, i.e. an occurrence of
//     1.042 per decay: one record consuming an entire decay's worth of flux,
//     which by itself rejected the whole U-235 level scheme.
//   - It was matched to the G4 edge level 11 -> 6 (247.5867 -> 221.3966 keV),
//     whose energy is 26.19 keV -- 0.36 keV from the Sandia energy, a loose
//     match. That nuclear transition is real and heavily converted (alpha=192,
//     so only 1 photon per 193 transitions); what is unsupported is a
//     detectable PHOTON line at this energy and intensity.
//   - Microcalorimeter spectra examined by the maintainer show no evidence of
//     this line. The value is unchanged since the 2019 InterSpec import with no
//     recorded provenance.
//   If the topology edge is ever needed, it should return as a 26.19 keV record
//   with an evaluated intensity -- not as this line.
//
// 38.90 keV, intensity 0.0011, alpha 59.5, occurrence 0.0665/decay.
//   - ENSDF lists no gamma at this energy in the 235U alpha decay at all.
//   - GEANT4 has the corresponding edge (level 44 -> 40, 593.6173 -> 554.6503,
//     38.967 keV, alpha 59.5), so the transition exists; the photon intensity
//     does not come from any evaluation. Its iccL1/L2/L3 were all zero while
//     iccTotal was 59.5, which cannot be right at Z=90 and is a further sign
//     the record was not evaluated.
//   - Microcalorimeter spectra show no such line.
//
// 41.40 keV, intensity 0.0003, alpha 51, occurrence 0.0156/decay.
//   - Corresponds to ENSDF 41.100 keV (277.60 -> 236.893, cc=51.0), whose
//     intensity field is BLANK -- unmeasured, which is NOT the same as an
//     evaluated zero. GEANT4 independently carries the edge (level 14 -> 8,
//     40.701 keV) with relative intensity 0.
//   - Both are consistent with no observable photon, and microcalorimeter
//     spectra show none where one would be expected. SandiaDecay's 3e-4 has no
//     traceable source.
//
// Together these four moved the branch's level-scheme feed sum from 2.37344 to
// 1.00130 -- i.e. to within 0.13% of the exact physical bound of 1, which is
// itself strong evidence that they were the defective records and that the
// remaining ~50 are mutually consistent. The branch is now ACCEPTED and uses
// the exact level walk instead of the bounded pairwise fallback.

const GammaIntensityOverride* gamma_intensity_override(
    const char* parent, const char* child, const char* mode, double branch_ratio,
    double sandia_energy_keV, const G4Transition& g4) {
  constexpr double kSandiaEnergyToleranceKeV = 0.005;
  constexpr double kG4EnergyToleranceKeV = 0.005;
  constexpr double kIccTolerance = 1.0e-6;
  constexpr double kBranchTolerance = 1.0e-12;
  for (const GammaIntensityOverride& item : kGammaIntensityOverrides) {
    if (std::string(parent) == item.parent && std::string(child) == item.child &&
        std::string(mode) == item.mode &&
        std::fabs(branch_ratio - item.branch_ratio) <= kBranchTolerance &&
        std::fabs(sandia_energy_keV - item.sandia_energy_keV) <=
            kSandiaEnergyToleranceKeV &&
        std::fabs(g4.gamma_keV - item.g4_energy_keV) <= kG4EnergyToleranceKeV &&
        std::fabs(g4.alpha_total - item.g4_icc_total) <= kIccTolerance &&
        g4.from_level == item.from_level && g4.to_level == item.to_level)
      return &item;
  }
  return nullptr;
}

// Reviewed unplaced photon lines: measured photons that no evaluation places in
// a level scheme. The structure matcher would map such a record onto the
// nearest GEANT4 edge, and when that edge already belongs to a placed line it
// rejects both as a collision - stripping the placed line's level, ICC and
// angular data. A record listed here is kept out of the matcher and emitted as
// an isolated, isotropic photon with no level, ICC or coincidence data. Every
// field is an identity gate, so an edited energy or intensity falls back to the
// ordinary matcher instead of silently exempting a different line.
struct ReviewedUnplacedGamma {
  const char* parent;
  const char* child;
  const char* mode;
  double branch_ratio;
  double sandia_energy_keV;
  double intensity;
};

constexpr ReviewedUnplacedGamma kReviewedUnplacedGammas[] = {
  // 183.02(1) keV, 6.4E-04 per decay (2026-10 U low-energy data review).  LANL
  // micro-calorimeter spectra of 8 certified U3O8 standards (1.9-93 % U-235)
  // resolve the evaluated U-235 "182.504 keV" line into 182.51(1) keV and this
  // line at a constant 0.181(4) of it; IAEA IDB planar HPGe sums give
  // 0.187(2) from the unresolved peak's shape.  ENSDF/DDEP's 0.411(15)/0.39(5) %
  // is the Ge-unresolved sum (Ge energies 182.60-182.72 keV are the pair's
  // centroid).  It is not pile-up, a Sn escape or a detector satellite.  No
  // level pair 183.02 keV apart exists in the Th-231 or Pa-231 adopted
  // schemes, and U-235 and Th-231 are always in equilibrium in these samples,
  // so the parent is not determined; it is filed under Th-231 beta- decay.
  // GEANT4's nearest edges are U-235 182.52 and Th-231 183.489 keV, each
  // already owned by a placed line.
  {"Th231", "Pa231", "b-", 1.0, 183.02, 6.4e-4},
};

const ReviewedUnplacedGamma* reviewed_unplaced_gamma(
    const char* parent, const char* child, const char* mode, double branch_ratio,
    double sandia_energy_keV, double intensity) {
  constexpr double kSandiaEnergyToleranceKeV = 0.005;
  constexpr double kIntensityTolerance = 1.0e-12;
  constexpr double kBranchTolerance = 1.0e-12;
  for (const ReviewedUnplacedGamma& item : kReviewedUnplacedGammas) {
    if (std::string(parent) == item.parent && std::string(child) == item.child &&
        std::string(mode) == item.mode &&
        std::fabs(branch_ratio - item.branch_ratio) <= kBranchTolerance &&
        std::fabs(sandia_energy_keV - item.sandia_energy_keV) <=
            kSandiaEnergyToleranceKeV &&
        std::fabs(intensity - item.intensity) <= kIntensityTolerance)
      return &item;
  }
  return nullptr;
}

std::string env_or(const char* var, const std::string& fallback) {
  const char* v = std::getenv(var);
  return (v && v[0]) ? std::string(v) : fallback;
}

double attr_double(xml_node<char>* node, const char* name, bool& present) {
  xml_attribute<char>* a = node->first_attribute(name);
  present = (a != nullptr);
  return present ? std::atof(a->value()) : 0.0;
}

// Append (or overwrite) a double attribute, allocating strings in the document.
void set_attr(rapidxml::xml_document<char>& doc, xml_node<char>* node,
              const char* name, double value) {
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%.6G", value);
  const char* val = doc.allocate_string(buf);
  xml_attribute<char>* existing = node->first_attribute(name);
  if (existing) {
    existing->value(val);
  } else {
    node->append_attribute(doc.allocate_attribute(doc.allocate_string(name), val));
  }
}

void set_attr_precise(rapidxml::xml_document<char>& doc, xml_node<char>* node,
                      const char* name, double value) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.10G", value);
  const char* val = doc.allocate_string(buf);
  xml_attribute<char>* existing = node->first_attribute(name);
  if (existing)
    existing->value(val);
  else
    node->append_attribute(doc.allocate_attribute(doc.allocate_string(name), val));
}

void set_attr_int(rapidxml::xml_document<char>& doc, xml_node<char>* node,
                  const char* name, int value) {
  char buf[16];
  std::snprintf(buf, sizeof(buf), "%d", value);
  const char* val = doc.allocate_string(buf);
  if (node->first_attribute(name))
    node->first_attribute(name)->value(val);
  else
    node->append_attribute(doc.allocate_attribute(doc.allocate_string(name), val));
}

void set_attr_string(rapidxml::xml_document<char>& doc, xml_node<char>* node,
                     const char* name, const char* value) {
  const char* val = doc.allocate_string(value);
  if (node->first_attribute(name))
    node->first_attribute(name)->value(val);
  else
    node->append_attribute(
        doc.allocate_attribute(doc.allocate_string(name), val));
}

// Remove an attribute by name if present.
void del_attr(xml_node<char>* node, const char* name) {
  if (xml_attribute<char>* a = node->first_attribute(name))
    node->remove_attribute(a);
}

// Remove every cascade-detail artifact this tool emits, so the enricher is
// IDEMPOTENT: running it on an already-enriched file yields the same result as
// running on the clean base. Attributes must be REMOVED (not merely overwritten):
// if a gamma matched on a previous run (got fl/tl) but is not accepted this run,
// an overwrite-only pass would leave stale fl/tl that silently mis-route cascade
// flux. Both comment kinds are also removed (root glossary + per-transition
// "cascade-match:" notes) so they are not duplicated. The attribute list must
// stay in sync with the set_attr/set_attr_int calls below and with
// minimize_xml_file.cpp's remove_cascade_detail_attribs().
void strip_cascade_detail(rapidxml::xml_document<char>& /*doc*/, xml_node<char>* root) {
  // Root-level glossary comment(s).
  std::vector<xml_node<char>*> root_comments;
  for (xml_node<char>* c = root->first_node(); c; c = c->next_sibling())
    if (c->type() == rapidxml::node_comment &&
        std::string(c->value(), c->value_size())
            .find("field glossary and cascade-match audit legend") != std::string::npos)
      root_comments.push_back(c);
  for (xml_node<char>* c : root_comments) root->remove_node(c);

  // Per-transition cascade attributes + per-transition cascade-match comments.
  for (xml_node<char>* tr = root->first_node("transition"); tr;
       tr = tr->next_sibling("transition")) {
    std::vector<xml_node<char>*> old_feeds;
    for (xml_node<char>* f = tr->first_node("levelFeed"); f;
         f = f->next_sibling("levelFeed"))
      old_feeds.push_back(f);
    for (xml_node<char>* f : old_feeds) tr->remove_node(f);
    for (xml_node<char>* g = tr->first_node("gamma"); g;
         g = g->next_sibling("gamma")) {
      for (const char* a : {"fl", "tl", "iccTotal", "iccK", "iccL1", "iccL2",
                            "iccL3", "mult", "delta", "e0Verified"})
        del_attr(g, a);
      for (xml_node<char>* cg = g->first_node("coincidentGamma"); cg;
           cg = cg->next_sibling("coincidentGamma")) {
        del_attr(cg, "a2");
        del_attr(cg, "a4");
      }
    }
    for (xml_node<char>* e = tr->first_node("electronCapture"); e;
         e = e->next_sibling("electronCapture"))
      for (const char* a : {"ecK", "ecL", "ecM", "ecN", "lvl"})
        del_attr(e, a);
    for (xml_node<char>* p = tr->first_node("positron"); p;
         p = p->next_sibling("positron"))
      del_attr(p, "lvl");
    std::vector<xml_node<char>*> tr_comments;
    for (xml_node<char>* c = tr->first_node(); c; c = c->next_sibling())
      if (c->type() == rapidxml::node_comment) {
        const std::string text(c->value(), c->value_size());
        if (text.find("cascade-match:") != std::string::npos ||
            text.find("cascade-feed:") != std::string::npos ||
            text.find("intensity-fix:") != std::string::npos)
          tr_comments.push_back(c);
      }
    for (xml_node<char>* c : tr_comments) tr->remove_node(c);
  }
}

// Human-readable header comment: what the abbreviated attributes mean and how to
// read the per-transition "cascade-match:" audit comments. Aimed at readers who
// are not nuclear-data experts. NOTE: XML comments may not contain a double
// hyphen, so this text uses "=" rule lines and only single hyphens.
const char* const kHeaderDoc =
"\n"
"==============================================================================\n"
" SandiaDecay database - field glossary and cascade-match audit legend\n"
"==============================================================================\n"
" Most attributes below are standard nuclear-decay quantities. The fields marked\n"
" [C] are \"cascade detail\", added from GEANT4 11.4.0 evaluated nuclear data\n"
" (PhotonEvaporation 6.1.2 and RadioactiveDecay 6.1.2, both derived from ENSDF)\n"
" to support true-coincidence (cascade) summing and the atomic x-ray emitted\n"
" after internal conversion or electron capture. An attribute is OMITTED (not\n"
" set to zero) when it is unknown or does not apply.\n"
"\n"
" Nuclide / transition:\n"
"   atomicNumber    Z (proton number).       massNumber   A (nucleon number).\n"
"   isomerNumber    0 = ground state, 1 = first metastable isomer, ...\n"
"   halfLife        half-life in seconds (\"INF\" = stable).\n"
"   branchRatio     fraction of parent decays that take this transition.\n"
"   productIntensityBasis  optional closed-enum provenance for reviewed\n"
"                   EC/beta-plus/x-ray product-intensity vectors.\n"
"                   transitionConditional means each\n"
"                   intensity is conditional on this transition, as required\n"
"                   by the SandiaDecay API; multiply by branchRatio once.\n"
"   mode            decay mode (e.g. b-, b+, ec, alpha, it).\n"
"   levelFeed       [C] complete daughter-level population law for an alpha or\n"
"                   beta-minus transition. lvl is the exact PhotonEvaporation\n"
"                   level index and probability is conditional on this decay\n"
"                   transition; q is the RDM final Q (the beta endpoint, but\n"
"                   total decay Q rather than emitted-alpha kinetic energy), and\n"
"                   forbiddenness carries the evaluated beta-spectrum shape\n"
"                   (absent = allowed). Entries include ground level 0 and sum\n"
"                   to one.\n"
"                   The entire list is omitted on any identity/closure failure.\n"
"\n"
" Emitted-particle energy / intensity (on beta, positron, electronCapture,\n"
" alpha, gamma, xray):\n"
"   energy          keV.\n"
"   intensity       emission probability conditional on this decay transition;\n"
"                   multiply by branchRatio for probability per parent decay.\n"
"                   An xray list is the same on every transition (with other\n"
"                   products) of a parent into one daughter element: the\n"
"                   evaluated x-rays per parent decay divided by those\n"
"                   transitions' summed branchRatio (lines >= 10 keV;\n"
"                   tools/ensdf_audit/xray_plan.py).\n"
"   relintensity    (xray) intensity relative to that atom's strongest x-ray.\n"
"   logFT           log10 of the beta/EC comparative half-life (ft); a smaller\n"
"                   value means a more allowed (faster) beta/EC branch.\n"
"   forbiddenness   beta/EC forbiddenness class (\"\" = allowed, \"1U\" = first\n"
"                   forbidden unique, ...).\n"
"\n"
" [C] on <gamma> (internal conversion, IC, competes with gamma emission):\n"
"   iccTotal        total IC coefficient alpha = (IC electrons)/(emitted gammas).\n"
"   iccK            partial IC coefficient for a K-shell conversion.\n"
"   iccL1,iccL2,iccL3   partial IC coefficients for the L1/L2/L3 subshells,\n"
"                   written only for progeny whose L x-rays exceed 10 keV\n"
"                   (Z >= 69).\n"
"   mult            Advisory GEANT4 multipolarity code copied verbatim: 1..9 =\n"
"                   E0,E1,M1,E2,M2,E3,M3,E4,M4; 100*Nx+Ny = mixed. It is not\n"
"                   primary-evaluation provenance: PhotonEvaporation contains\n"
"                   mult=\"1\" candidates with zero or finite iccTotal attached\n"
"                   to tabulated gamma lines (for example Ac-232 373.3 keV and\n"
"                   Rb-78 189.54 keV). Do not use mult=\"1\" alone to suppress a\n"
"                   photon or synthesize an electron. GEANT4 itself chooses\n"
"                   gamma versus conversion from iccTotal. A pure-E0 decision\n"
"                   needs the energy-aware ICC-sentinel convention or separately\n"
"                   sourced evaluated provenance; this enricher supplies neither\n"
"                   claim through mult.\n"
"   delta           GEANT4's multipole mixing ratio <higher L>/<lower L>, written\n"
"                   when nonzero. A positive value may be an unsigned (|delta|)\n"
"                   ENSDF value; a2/a4 below use the signs ENSDF actually gives.\n"
"   e0Verified      1 only for a pure-E0 transition verified against a reviewed\n"
"                   primary nuclear-data evaluation. It is independent of mult\n"
"                   and absent otherwise. Curated records are O-16 6048.2 keV\n"
"                   [E0] (NNDC ENSDF 1993Ti07), Gd-152 615.4 keV [E0]\n"
"                   following Eu-152 beta-minus decay (NDS 111, 2013), U-234\n"
"                   810.0 keV [E0] following Pa-234 beta-minus decay (NDS 207,\n"
"                   2026) and Th-230 634.9 keV [E0] following U-234 alpha\n"
"                   decay (NDS 197, 2024). It is also set where the ENSDF decay\n"
"                   dataset (NNDC distribution of 5-Nov-2026) lists the line as a\n"
"                   pure E0 transition with no photon (RI blank, an upper limit,\n"
"                   or between two J = 0 levels) and it sits on GEANT4's\n"
"                   photon-free E0 edge; its intensity is then the\n"
"                   transition intensity, and no photon is emitted.\n"
"   fl, tl          \"from level\" and \"to level\": indices of the nuclear levels\n"
"                   (in the GEANT4 progeny level scheme) that this gamma\n"
"                   connects. Together they give the cascade topology, i.e. which\n"
"                   gammas follow one another within a decay. Where the ENSDF\n"
"                   decay dataset places the line (NNDC ENSDF distribution of\n"
"                   5-Nov-2026), the edge is one consistent with that placement;\n"
"                   otherwise it is matched by energy and coincidence structure.\n"
"\n"
" [C] on <electronCapture> and <positron>:\n"
"   ecK, ecL        fraction of electron captures from the K / L atomic shell.\n"
"   lvl             index of the progeny level fed by this individual EC or\n"
"                   beta-plus branch. A positron is matched by endpoint + 2*m_e\n"
"                   to a real per-level GEANT4 BetaPlus Q record. Summary records\n"
"                   never supply lvl because they do not identify a level.\n"
"\n"
" [C] on <coincidentGamma> (\"id\" = the partner gamma emitted in the same decay):\n"
"   a2, a4          gamma-gamma angular-correlation coefficients in\n"
"                   W(theta) = 1 + a2*P2(cos theta) + a4*P4(cos theta). Non-zero\n"
"                   means the two gammas prefer a correlated relative angle, used\n"
"                   when summing coincident gammas; a2 = a4 = 0 means isotropic.\n"
"                   Computed for adjacent gammas from the GEANT4 level spins and\n"
"                   multipolarities, with ENSDF mixing ratios in the\n"
"                   Krane-Steffen sign convention (the sign from ENSDF, not from\n"
"                   GEANT4, which writes unsigned values as positive; measured\n"
"                   gamma-gamma values where ENSDF gives them only in comments),\n"
"                   or taken from a measured correlation. Where ENSDF gives no\n"
"                   sign, a2/a4 are the average over both signs, and over\n"
"                   |delta| < X for an upper limit. Absent when a spin is unknown.\n"
"\n"
"==============================================================================\n"
" Per-transition \"cascade-match:\" audit comments.\n"
" The cascade detail above was produced by adding information from GEANT4 to the\n"
" existing SandiaDecay data: each SandiaDecay transition's gammas were matched to\n"
" the GEANT4 level scheme of the progeny nuclide. That matching is not always\n"
" complete, and the leftover cases fall into two kinds: GEANT4 had a transition\n"
" that no SandiaDecay gamma accounted for, or SandiaDecay had a gamma that GEANT4\n"
" had no matching transition for. Where either happened, a note is recorded on\n"
" the <transition> element. These notes do not change the values SandiaDecay\n"
" returns; they are kept for tracking and to guide possible future improvements.\n"
" A note may contain any of these sections:\n"
"\n"
"   SD-unmatched-above-threshold[keV]: E(I=i,reason)\n"
"       A SandiaDecay gamma (energy E keV, transition-conditional intensity i)\n"
"       ABOVE this transition's detection threshold T (see below) that was NOT\n"
"       matched to a GEANT4 nuclear transition, so it carries no cascade detail\n"
"       (no iccX / fl / tl / a2 / a4). It is still emitted normally; it is just\n"
"       treated as an isolated, isotropic gamma by the cascade model. These are\n"
"       the genuine, potentially-detectable gaps. reason is one of:\n"
"         absent    no GEANT4 transition within 3 keV of E (often a SandiaDecay\n"
"                   line, for example an x-ray, that GEANT4 does not model as a\n"
"                   nuclear transition; it is NOT force-matched).\n"
"         neartol   a GEANT4 transition lies within 3 keV but the structure-aware\n"
"                   matcher rejected it (ambiguous or inconsistent levels).\n"
"         edge-collision\n"
"                   two or more otherwise-accepted SandiaDecay records selected\n"
"                   the same GEANT4 edge. All owners were rejected: one G4 edge\n"
"                   is not evidence that either Sandia record is a duplicate.\n"
"         ensdf-conflict\n"
"                   the ENSDF decay dataset places the line between levels that\n"
"                   GEANT4 has no edge for at this energy; the GEANT4 edges near\n"
"                   E belong to other levels.\n"
"         annih511  the 511 keV annihilation line (not a nuclear transition).\n"
"         reviewed-unplaced\n"
"                   a measured line with no level placement in any evaluation,\n"
"                   listed in the reviewed table and kept out of matching so it\n"
"                   cannot collide with a placed line on a nearby GEANT4 edge.\n"
"\n"
"   N SD gammas below detectable threshold T=t/decay: E E ...\n"
"       Unmatched gammas whose intensity is below the per-transition detection\n"
"       threshold T = max(1e-5/decay, 0.1% of the strongest gamma in the\n"
"       transition). These are too weak to detect in practice, so they are noted\n"
"       as a collapsed list rather than flagged as real gaps.\n"
"\n"
"   N SD gammas with I=0 (not emitted, suppressed)\n"
"       Unmatched gammas carrying zero intensity (not emitted at all); counted\n"
"       only, not listed.\n"
"\n"
"   G4-listed-not-in-SD[keV]: E(rI=r)\n"
"       A GEANT4 transition (energy E keV, RELATIVE intensity r on GEANT4's\n"
"       per-level 0 to 100 scale) on a level that SandiaDecay does populate, but\n"
"       which no SandiaDecay gamma claimed: a branch GEANT4 lists that SandiaDecay\n"
"       does not have as a gamma. Only branches with rI >= 5 are shown. This flags\n"
"       a SandiaDecay data gap (documented only; no gamma is added).\n"
"\n"
"   (no G4 level file for progeny)\n"
"       GEANT4 has no level file for this progeny, so no cascade detail could be\n"
"       derived for the transition.\n"
"\n"
" Each explicit list is truncated at 25 entries (\"...\"). These audit comments\n"
" appear only in this human-readable file; they are removed from the .min files.\n"
" A \"cascade-feed: omitted(reason)\" comment records why an alpha/beta-minus\n"
" transition has no levelFeed law. An \"intensity-fix:\" comment records a\n"
" narrowly gated primary-evaluation correction applied by this enricher.\n"
"==============================================================================\n";

// Insert kHeaderDoc as the first node of the document root, so the file opens
// with the glossary. Idempotency is provided by strip_cascade_detail(), which is
// called first to remove any prior glossary/cascade-match comments and cascade
// attributes, so re-running the tool on its own output is a fixed point.
// XML forbids "--" inside a comment. rapidxml (and so SandiaDecay) reads one anyway,
// but strict parsers then reject the whole file, so fail rather than write one.
void check_comments_well_formed(const xml_node<char>* node) {
  for (const xml_node<char>* c = node->first_node(); c; c = c->next_sibling()) {
    if (c->type() == rapidxml::node_comment) {
      const std::string text(c->value(), c->value_size());
      if (text.find("--") != std::string::npos || (!text.empty() && text.back() == '-'))
        throw std::runtime_error("XML comment contains '--' (or ends in '-'): " +
                                 text.substr(0, 120));
    } else if (c->type() == rapidxml::node_element) {
      check_comments_well_formed(c);
    }
  }
}

void insert_header_doc(rapidxml::xml_document<char>& doc, xml_node<char>* root) {
  if (std::string(kHeaderDoc).find("--") != std::string::npos)
    throw std::runtime_error("Generated XML comment contains forbidden '--'");
  xml_node<char>* c = doc.allocate_node(rapidxml::node_comment, nullptr,
                                        doc.allocate_string(kHeaderDoc));
  root->insert_node(root->first_node(), c);
}

long zakey(int Z, int A) { return (static_cast<long>(Z) << 16) | A; }

std::uint64_t za_isomer_key(int Z, int A, int isomer) {
  return (static_cast<std::uint64_t>(static_cast<unsigned>(Z)) << 32) |
         (static_cast<std::uint64_t>(static_cast<unsigned>(A)) << 16) |
         static_cast<unsigned short>(isomer);
}

struct NuclideAddress {
  int Z = 0;
  int A = 0;
  int isomer = 0;
  double atomic_mass = 0.0;
  double half_life_s = 0.0;
};

// Index of the level in `s` nearest `ex_keV` (within tol), else -1.
int level_index_for_energy(const G4LevelScheme& s, double ex_keV, double tol = 1.5) {
  int best = -1;
  double bd = tol;
  for (const G4Level& l : s.levels) {
    const double d = std::fabs(l.excitation_keV - ex_keV);
    if (d <= bd) { bd = d; best = l.index; }
  }
  return best;
}

// Exact identity resolver for transition-level decay feeds. A floating-level
// flag is not an annotation: it distinguishes physically different levels that
// can have identical excitation energies (Pa-234 has both '-' and '+X' at
// 73.92 keV). Therefore no nearest-energy fallback is permitted here.
int exact_level_index(const G4LevelScheme& s, double ex_keV,
                      const std::string& floating_flag,
                      double tol = 0.01) {
  int found = -1;
  for (const G4Level& l : s.levels) {
    if (l.floating_flag != floating_flag ||
        std::fabs(l.excitation_keV - ex_keV) > tol)
      continue;
    if (found >= 0)
      return -1;  // ambiguous exact identity: fail closed
    found = l.index;
  }
  return found;
}

// Nearest G4 transition to energy e (any distance); for documenting misses.
const G4Transition* nearest_g4(const G4LevelScheme& s, double e, double& gap) {
  const G4Transition* best = nullptr;
  double bd = 1e18;
  for (const G4Transition& t : s.transitions) {
    const double d = std::fabs(t.gamma_keV - e);
    if (d < bd) { bd = d; best = &t; }
  }
  gap = best ? (e - best->gamma_keV) : 0.0;
  return best;
}

int level_twoJ(const G4LevelScheme& s, int idx, bool& known) {
  const G4Level* l = s.level(idx);
  if (!l || !l->j_known) { known = false; return -1; }
  known = true;
  return l->twoJ;
}

// Signs of GEANT4 mixing ratios, from mixing_ratio_signs.tsv (written by
// make_mixing_sign_table.py from ENSDF). GEANT4 cannot tell an unsigned ENSDF
// delta (|delta| only, e.g. from conversion coefficients) from a positive one,
// nor an upper limit from a value, so a positive GEANT4 delta has a known sign
// only when the table lists it; a negative one is signed unless the table says
// otherwise. Rows can also give a measured correlation for one cascade pair.
// Energies are GEANT4's own.
struct MixingSignTable {
  enum class Kind { Signed, Unsigned, Limit };
  struct Delta { double level_keV, gamma_keV; Kind kind; double value; };
  struct Pair { double level_keV, gamma_keV, lower_gamma_keV, a2, a4; };
  struct Rows { std::vector<Delta> deltas; std::vector<Pair> pairs; };
  std::map<long, Rows> by_za;   // keyed by zakey(Z, A)
};

constexpr double kTableEnergyTol = 0.01;  // keV; the table is written from the same G4 files

MixingSignTable load_mixing_sign_table(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("Cannot open mixing-ratio sign table '" + path + "'");
  MixingSignTable t;
  std::string line;
  size_t nrows = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream is(line);
    std::string kind;
    int Z = 0, A = 0;
    double level = 0.0, gamma = 0.0;
    if (!(is >> kind >> Z >> A >> level >> gamma))
      throw std::runtime_error("Malformed mixing-ratio sign table line: " + line);
    MixingSignTable::Rows& rows = t.by_za[zakey(Z, A)];
    double v1 = 0.0, v2 = 0.0, v3 = 0.0;
    if (kind == "delta" || kind == "unsigned" || kind == "limit") {
      if (!(is >> v1) || (kind == "delta" && v1 == 0.0) || (kind != "delta" && v1 <= 0.0))
        throw std::runtime_error("Bad mixing-ratio sign table line: " + line);
      const MixingSignTable::Kind k = (kind == "delta") ? MixingSignTable::Kind::Signed
          : (kind == "unsigned") ? MixingSignTable::Kind::Unsigned
                                 : MixingSignTable::Kind::Limit;
      rows.deltas.push_back({level, gamma, k, v1});
    } else if (kind == "pair") {
      if (!(is >> v1 >> v2 >> v3))
        throw std::runtime_error("Bad mixing-ratio sign table line: " + line);
      rows.pairs.push_back({level, gamma, v1, v2, v3});
    } else {
      throw std::runtime_error("Unknown mixing-ratio sign table row kind: " + line);
    }
    ++nrows;
  }
  if (nrows == 0)
    throw std::runtime_error("Empty mixing-ratio sign table '" + path + "'");
  return t;
}

bool same_edge(double level_a, double gamma_a, double level_b, double gamma_b) {
  return std::fabs(level_a - level_b) < kTableEnergyTol &&
         std::fabs(gamma_a - gamma_b) < kTableEnergyTol;
}

// The mixing ratio to correlate with (after correlation_multipoles) and whether
// its sign is known. A pure transition (delta == 0) has nothing to resolve.
// For an upper limit |delta| < X, delta becomes the magnitude whose sign-averaged
// A_k equals the average over delta uniform in [-X, X]: the mean M(L') fraction
// <d^2/(1+d^2)> = 1 - atan(X)/X = w, i.e. d^2 = w/(1-w).
void resolve_mixing_sign(const MixingSignTable& t, int Z, int A, double level_keV,
                         const G4Transition& tr, double& delta, bool& sign_known) {
  sign_known = true;
  if (delta == 0.0)
    return;
  sign_known = (delta < 0.0);
  const auto it = t.by_za.find(zakey(Z, A));
  if (it == t.by_za.end())
    return;
  for (const MixingSignTable::Delta& d : it->second.deltas) {
    if (!same_edge(d.level_keV, d.gamma_keV, level_keV, tr.gamma_keV))
      continue;
    switch (d.kind) {
      case MixingSignTable::Kind::Signed:
        sign_known = true;
        delta = d.value;
        break;
      case MixingSignTable::Kind::Unsigned:
        sign_known = false;
        break;
      case MixingSignTable::Kind::Limit: {
        const double w = 1.0 - std::atan(d.value) / d.value;
        sign_known = false;
        delta = std::sqrt(w / (1.0 - w));
        break;
      }
    }
    return;
  }
}

const MixingSignTable::Pair* measured_pair(const MixingSignTable& t, int Z, int A,
                                           double upper_level_keV,
                                           double upper_gamma_keV,
                                           double lower_gamma_keV) {
  const auto it = t.by_za.find(zakey(Z, A));
  if (it == t.by_za.end())
    return nullptr;
  for (const MixingSignTable::Pair& p : it->second.pairs)
    if (same_edge(p.level_keV, p.gamma_keV, upper_level_keV, upper_gamma_keV) &&
        std::fabs(p.lower_gamma_keV - lower_gamma_keV) < kTableEnergyTol)
      return &p;
  return nullptr;
}

// Fail closed if a table row names no transition of a loaded GEANT4 scheme (e.g.
// after a GEANT4 data update); a stale row would otherwise silently do nothing.
void check_sign_table_rows(const MixingSignTable& t,
                           const std::map<long, G4LevelScheme>& schemes) {
  for (const auto& za : t.by_za) {
    const auto sit = schemes.find(za.first);
    if (sit == schemes.end() || !sit->second.loaded)
      continue;
    const G4LevelScheme& s = sit->second;
    // A delta row only acts on a transition with a nonzero GEANT4 delta
    // (resolve_mixing_sign returns early otherwise).
    auto has_edge = [&s](double level_keV, double gamma_keV, bool mixed) {
      for (const G4Transition& tr : s.transitions) {
        const G4Level* l = s.level(tr.from_level);
        if (l && same_edge(l->excitation_keV, tr.gamma_keV, level_keV, gamma_keV) &&
            (!mixed || tr.mixing_delta != 0.0))
          return true;
      }
      return false;
    };
    for (const MixingSignTable::Delta& d : za.second.deltas)
      if (!has_edge(d.level_keV, d.gamma_keV, true))
        throw std::runtime_error("Mixing-ratio sign table row (Z=" + std::to_string(s.Z) +
                                 ", A=" + std::to_string(s.A) + ", " +
                                 std::to_string(d.gamma_keV) +
                                 " keV) matches no mixed GEANT4 transition");
    for (const MixingSignTable::Pair& p : za.second.pairs)
      if (!has_edge(p.level_keV, p.gamma_keV, false))
        throw std::runtime_error("Mixing-ratio sign table pair (Z=" + std::to_string(s.Z) +
                                 ", A=" + std::to_string(s.A) + ", " +
                                 std::to_string(p.gamma_keV) +
                                 " keV) matches no GEANT4 transition");
  }
}

// GEANT4 edges allowed by ENSDF decay-dataset placements, from ensdf_placements.tsv
// (make_ensdf_placement_table.py). GEANT4's level scheme is the adopted levels of
// every reaction, so the energy + coincidence matcher can pick an edge this decay
// does not populate; the decay dataset places the line in the decay itself. A
// `select` row lists the GEANT4 edges consistent with that placement, best first:
// the matcher's edge is kept when it is one of them, otherwise the first is used.
// A `reject` row means ENSDF places the gamma where GEANT4 has no edge the matcher
// could accept, so it gets no topology rather than a wrong one. Rows name a gamma
// by its energy attribute text and its occurrence among the transition's gammas
// with that text, and carry its intensity text, which must still match.
struct PlacementTable {
  struct Edge { int from_level, to_level; double gamma_keV; };
  struct Row {
    std::string energy;
    int occurrence = 0;
    std::string intensity;
    bool reject = false;
    bool e0 = false;        // a pure-E0 line (an `e0` row): mark it e0Verified
    std::vector<Edge> edges;
    bool used = false;
  };
  std::map<std::string, std::vector<Row>> by_transition;  // keyed by transition_key()
};

// `occurrence` counts earlier <transition>s with the same parent, child and mode.
std::string transition_key(const std::string& parent, const std::string& child,
                           const std::string& mode, int occurrence) {
  return parent + '\t' + child + '\t' + mode + '\t' + std::to_string(occurrence);
}

PlacementTable load_placement_table(const std::string& path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("Cannot open ENSDF placement table '" + path + "'");
  PlacementTable t;
  std::string line;
  size_t nrows = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::vector<std::string> f;
    std::istringstream is(line);
    for (std::string s; std::getline(is, s, '\t');)
      f.push_back(s);
    if (f.size() < 9 || (f[0] != "select" && f[0] != "reject" && f[0] != "e0"))
      throw std::runtime_error("Malformed ENSDF placement table line: " + line);
    PlacementTable::Row row;
    row.energy = f[5];
    row.occurrence = std::atoi(f[6].c_str());
    row.intensity = f[7];
    row.reject = (f[0] == "reject");
    row.e0 = (f[0] == "e0");
    if (!row.reject) {
      std::istringstream es(f[8]);
      for (std::string e; std::getline(es, e, ',');) {
        PlacementTable::Edge edge{};
        if (std::sscanf(e.c_str(), "%d:%d:%lf", &edge.from_level, &edge.to_level,
                        &edge.gamma_keV) != 3)
          throw std::runtime_error("Bad edge in ENSDF placement table line: " + line);
        row.edges.push_back(edge);
      }
      if (row.edges.empty())
        throw std::runtime_error("ENSDF placement select row lists no edge: " + line);
    } else if (f[8] != "-") {
      throw std::runtime_error("ENSDF placement reject row lists edges: " + line);
    }
    std::vector<PlacementTable::Row>& rows =
        t.by_transition[transition_key(f[1], f[2], f[3], std::atoi(f[4].c_str()))];
    for (const PlacementTable::Row& other : rows)
      if (other.energy == row.energy && other.occurrence == row.occurrence)
        throw std::runtime_error("Duplicate ENSDF placement table row: " + line);
    rows.push_back(row);
    ++nrows;
  }
  if (nrows == 0)
    throw std::runtime_error("Empty ENSDF placement table '" + path + "'");
  return t;
}

// The GEANT4 transition a table edge names; fails closed if GEANT4 has none (the
// table was written from other data). GEANT4 sometimes lists one edge twice, as a
// pure and as a mixed multipole (Ne-22 3181.66 keV, Cd-108 2415.55 keV); the copy
// with the mixing ratio is taken, so its multipolarity and sign-table row apply.
int placement_edge_index(const G4LevelScheme& s, const PlacementTable::Edge& e,
                         const std::string& where) {
  int found = -1;
  for (std::size_t t = 0; t < s.transitions.size(); ++t) {
    const G4Transition& g = s.transitions[t];
    if (g.from_level == e.from_level && g.to_level == e.to_level &&
        std::fabs(g.gamma_keV - e.gamma_keV) < kTableEnergyTol &&
        (found < 0 || (s.transitions[found].mixing_delta == 0.0 && g.mixing_delta != 0.0)))
      found = static_cast<int>(t);
  }
  if (found >= 0)
    return found;
  throw std::runtime_error("ENSDF placement table edge " + std::to_string(e.from_level) +
                           "->" + std::to_string(e.to_level) + " (" + where +
                           ") is not a GEANT4 transition; regenerate the table");
}

} // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0]
              << " <in.xml> <out.xml> [photonEvapDir] [radDecayDir] [mixingSignTable]"
                 " [placementTable]\n";
    return 1;
  }
  const std::string in_path = argv[1];
  const std::string out_path = argv[2];
  const std::string photoneva = (argc > 3)
      ? argv[3]
      : env_or("G4LEVELGAMMADATA",
               "/Users/wcjohns/install/GEANT4-11.4.0/share/Geant4/data/PhotonEvaporation6.1.2");
  const std::string raddecay = (argc > 4)
      ? argv[4]
      : env_or("G4RADIOACTIVEDATA",
               "/Users/wcjohns/install/GEANT4-11.4.0/share/Geant4/data/RadioactiveDecay6.1.2");
  const std::string sign_table_path = (argc > 5)
      ? argv[5]
      : std::string(CASCADE_ENRICH_SOURCE_DIR) + "/mixing_ratio_signs.tsv";
  const std::string placement_table_path = (argc > 6)
      ? argv[6]
      : std::string(CASCADE_ENRICH_SOURCE_DIR) + "/ensdf_placements.tsv";

  {
    std::ifstream test(out_path);
    if (test.is_open()) {
      std::cerr << "Output file '" << out_path << "' exists - not overwriting.\n";
      return 1;
    }
  }

  try {
    const MixingSignTable sign_table = load_mixing_sign_table(sign_table_path);
    PlacementTable placement_table = load_placement_table(placement_table_path);

    rapidxml::file<char> xmlfile(in_path.c_str());
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_full>(xmlfile.data());

    xml_node<char>* root = doc.first_node();
    if (root && root->first_attribute("version"))
      root = root->next_sibling();
    if (!root) { std::cerr << "No document root.\n"; return 1; }

    // Idempotency: strip any prior cascade attributes + glossary/cascade-match
    // comments so re-running the tool on its own output is a fixed point (and no
    // stale fl/tl survive a match that is no longer accepted this run).
    strip_cascade_detail(doc, root);

    // Prepend the human-readable field glossary / cascade-match legend.
    insert_header_doc(doc, root);

    // Symbol -> (Z,A,isomer) from <nuclide> elements. RadioactiveDecay stores
    // a separate P block for each parent state, so dropping isomerNumber here
    // silently assigns ground-state EC/beta-plus data to metastable parents.
    std::map<std::string, NuclideAddress> sym_to_nuclide;
    for (xml_node<char>* n = root->first_node("nuclide"); n;
         n = n->next_sibling("nuclide")) {
      xml_attribute<char>* sa = n->first_attribute("symbol");
      xml_attribute<char>* za = n->first_attribute("atomicNumber");
      xml_attribute<char>* ma = n->first_attribute("massNumber");
      xml_attribute<char>* ia = n->first_attribute("isomerNumber");
      xml_attribute<char>* aa = n->first_attribute("atomicMass");
      xml_attribute<char>* ha = n->first_attribute("halfLife");
      if (sa && za && ma) {
        NuclideAddress a;
        a.Z = std::atoi(za->value());
        a.A = std::atoi(ma->value());
        a.isomer = ia ? std::atoi(ia->value()) : 0;
        a.atomic_mass = aa ? std::atof(aa->value()) : 0.0;
        a.half_life_s = ha ? std::atof(ha->value()) : 0.0;
        sym_to_nuclide[sa->value()] = a;
      }
    }

    std::map<long, double> ground_atomic_mass;
    std::map<long, double> ground_half_life;
    for (const auto& entry : sym_to_nuclide) {
      const NuclideAddress& a = entry.second;
      if (a.isomer == 0) {
        if (std::isfinite(a.atomic_mass) && a.atomic_mass > 0.0)
          ground_atomic_mass[zakey(a.Z, a.A)] = a.atomic_mass;
        if (std::isfinite(a.half_life_s) && a.half_life_s > 0.0)
          ground_half_life[zakey(a.Z, a.A)] = a.half_life_s;
      }
    }

    std::map<long, G4LevelScheme> level_cache;
    auto get_scheme = [&](int Z, int A) -> const G4LevelScheme& {
      const long k = zakey(Z, A);
      auto it = level_cache.find(k);
      if (it == level_cache.end())
        it = level_cache.emplace(k, load_photon_evaporation(Z, A, photoneva)).first;
      return it->second;
    };
    std::map<std::uint64_t, G4ECData> ec_cache;
    auto get_ec = [&](const NuclideAddress& a) -> const G4ECData& {
      const std::uint64_t k = za_isomer_key(a.Z, a.A, a.isomer);
      auto it = ec_cache.find(k);
      if (it == ec_cache.end()) {
        ParentStateHint hint;
        hint.isomer = a.isomer;
        hint.half_life_s = a.half_life_s;
        if (a.isomer == 0)
          hint.excitation_keV = 0.0;
        if (std::isfinite(a.half_life_s) && a.half_life_s > 0.0) {
          for (const auto& sibling_entry : sym_to_nuclide) {
            const NuclideAddress& sibling = sibling_entry.second;
            if (sibling.Z == a.Z && sibling.A == a.A &&
                sibling.isomer != a.isomer && std::isfinite(sibling.half_life_s) &&
                sibling.half_life_s > 0.0 &&
                std::fabs(std::log(sibling.half_life_s / a.half_life_s)) <=
                    std::log(1.05)) {
              hint.half_life_identity_unique = false;
              break;
            }
          }
        }
        const auto gh = ground_half_life.find(zakey(a.Z, a.A));
        if (gh != ground_half_life.end())
          hint.ground_half_life_s = gh->second;
        const auto gm = ground_atomic_mass.find(zakey(a.Z, a.A));
        if (a.isomer > 0 && gm != ground_atomic_mass.end() &&
            std::isfinite(a.atomic_mass) && a.atomic_mass > gm->second) {
          constexpr double kAtomicMassUnitKeV = 931494.10242;
          hint.excitation_keV = (a.atomic_mass - gm->second) * kAtomicMassUnitKeV;
        }
        it = ec_cache.emplace(k, load_ec_shell_fractions(a.Z, a.A, raddecay, hint)).first;
      }
      return it->second;
    };

    // A RadioactiveDecay P block describes the complete feed law for one decay
    // mode. It can be attached directly only when SandiaDecay has exactly one
    // transition of that mode from the parent. Multiple child/isomer
    // transitions require a separately proven terminal-basin partition; this
    // tool deliberately omits them rather than guessing.
    std::map<std::pair<std::string, std::string>, int> same_mode_count;
    for (xml_node<char>* tr = root->first_node("transition"); tr;
         tr = tr->next_sibling("transition")) {
      xml_attribute<char>* pa = tr->first_attribute("parent");
      xml_attribute<char>* ma = tr->first_attribute("mode");
      xml_attribute<char>* ca = tr->first_attribute("child");
      if (!pa || !ma || !ca) continue;
      const std::string mode = ma->value();
      if (mode == "a" || mode == "b-")
        ++same_mode_count[{pa->value(), mode}];
    }

    long n_trans = 0, n_gamma = 0, n_accepted = 0, n_collision_rejected = 0,
         n_reviewed_unplaced = 0,
         n_struct_changed = 0,
         n_struct_used = 0, n_ambiguous = 0, n_coinc = 0, n_coinc_a2a4 = 0,
         n_coinc_measured = 0, n_coinc_sign_averaged = 0,
         n_icc = 0, n_ec = 0, n_ec_shell = 0, n_ec_level = 0,
         n_ec_summary = 0, n_ec_q_ambiguous = 0,
         n_positron = 0, n_positron_level = 0,
         n_positron_q_ambiguous = 0,
         n_ec_parent_missing = 0, n_positron_parent_missing = 0,
         n_parent_block_missing = 0, n_doc = 0, n_mult = 0,
         n_e0_verified = 0, n_e0_parent_branch = 0, n_n16_e0_verified = 0,
         n_eu152_e0_parent_branch = 0, n_eu152_e0_verified = 0,
         n_pa234_e0_parent_branch = 0, n_pa234_e0_verified = 0,
         n_u234_e0_parent_branch = 0, n_u234_e0_verified = 0,
         n_eu152_weak_parent_branch = 0, n_eu152_weak_converted = 0,
         n_intensity_fixed = 0, n_u235_alpha_feed_fixed = 0,
         n_u235_parent_branch = 0,
         n_th234_gamma_normalized = 0, n_th234_parent_branch = 0,
         n_u238_alpha_feed_fixed = 0, n_u238_parent_branch = 0,
         n_level_feed_transitions = 0, n_level_feed_records = 0,
         n_level_feed_omitted = 0,
         n_ensdf_rows = 0, n_ensdf_confirmed = 0, n_ensdf_changed = 0, n_e0_ensdf = 0,
         n_ensdf_added = 0, n_ensdf_vetoed = 0, n_ensdf_collision = 0;
    std::map<std::string, long> level_feed_omit_reasons;
    std::map<std::string, int> same_key_seen;   // <transition>s per parent/child/mode so far

    for (xml_node<char>* tr = root->first_node("transition"); tr;
         tr = tr->next_sibling("transition")) {
      ++n_trans;
      xml_attribute<char>* pa = tr->first_attribute("parent");
      xml_attribute<char>* ca = tr->first_attribute("child");
      if (!pa || !ca) continue;
      xml_attribute<char>* ma = tr->first_attribute("mode");
      bool hbr = false;
      const double branch_ratio = attr_double(tr, "branchRatio", hbr);
      const char* mode = ma ? ma->value() : "";
      const std::string placement_key = transition_key(
          pa->value(), ca->value(), mode,
          same_key_seen[transition_key(pa->value(), ca->value(), mode, 0)]++);
      const bool n16_o16_branch = std::string(pa->value()) == "N16" &&
          std::string(ca->value()) == "O16";
      if (n16_o16_branch)
        ++n_e0_parent_branch;
      const bool eu152_gd_branch = std::string(pa->value()) == "Eu152" &&
          std::string(ca->value()) == "Gd152" && std::string(mode) == "b-";
      if (eu152_gd_branch)
        ++n_eu152_e0_parent_branch;
      const bool pa234_u234_branch = std::string(pa->value()) == "Pa234" &&
          std::string(ca->value()) == "U234" && std::string(mode) == "b-";
      if (pa234_u234_branch)
        ++n_pa234_e0_parent_branch;
      const bool u234_th230_branch = std::string(pa->value()) == "U234" &&
          std::string(ca->value()) == "Th230" && std::string(mode) == "a";
      if (u234_th230_branch)
        ++n_u234_e0_parent_branch;
      const bool eu152_sm_branch = std::string(pa->value()) == "Eu152" &&
          std::string(ca->value()) == "Sm152" && std::string(mode) == "ec";
      if (eu152_sm_branch)
        ++n_eu152_weak_parent_branch;
      const bool u235_alpha_branch = std::string(pa->value()) == "U235" &&
          std::string(ca->value()) == "Th231" && std::string(mode) == "a";
      if (u235_alpha_branch)
        ++n_u235_parent_branch;
      if (std::string(pa->value()) == "Th234" &&
          std::string(ca->value()) == "Pa234m" && std::string(mode) == "b-")
        ++n_th234_parent_branch;
      const bool u238_alpha_branch = std::string(pa->value()) == "U238" &&
          std::string(ca->value()) == "Th234" && std::string(mode) == "a";
      if (u238_alpha_branch)
        ++n_u238_parent_branch;
      auto cit = sym_to_nuclide.find(ca->value());
      if (cit == sym_to_nuclide.end()) continue;
      const int daughter_Z = cit->second.Z;
      const G4LevelScheme& scheme = get_scheme(cit->second.Z, cit->second.A);

      // Collect gammas (node, energy, intensity) and gamma-id -> index.
      struct GNode { xml_node<char>* node; double energy; double intensity; };
      std::vector<GNode> gs;
      std::map<std::string, int> id_to_idx;
      for (xml_node<char>* g = tr->first_node("gamma"); g;
           g = g->next_sibling("gamma")) {
        bool he; const double E = attr_double(g, "energy", he);
        if (!he) continue;
        bool hi; const double I = attr_double(g, "intensity", hi);
        xml_attribute<char>* ida = g->first_attribute("id");
        if (ida && ida->value_size())
          id_to_idx[ida->value()] = static_cast<int>(gs.size());
        gs.push_back({g, E, hi ? I : 0.0});
      }
      const std::size_t ng = gs.size();
      n_gamma += static_cast<long>(ng);

      // SandiaDecay's public U-235 alpha products predate the Aug-2022 ENSDF
      // evaluation and are not a coherent daughter-level vector. Replace the
      // entire vector only after both it and the independently parsed RDM feed
      // law have passed exact identity gates. The target is deliberately the
      // G4-topology-backed normalized projection of ENSDF, not the complete
      // ENSDF alpha table; the provenance comment below records the three
      // tentative/unmapped rows that cannot be represented by that feed law.
      std::vector<xml_node<char>*> u235_alpha_nodes;
      xml_node<char>* u235_alpha_insert_before = nullptr;
      if (u235_alpha_branch) {
        if (!hbr || std::fabs(branch_ratio - 1.0) > 1.0e-12)
          throw std::runtime_error(
              "Reviewed U235->Th231 alpha projection saw unexpected branch ratio");
        constexpr double legacy_energy[] = {
            4044.656, 4148.7, 4150.0, 4214.7, 4219.0, 4271.0, 4293.01,
            4295.0, 4353.787, 4361.618, 4366.1, 4397.8, 4400.9, 4403.275,
            4414.0, 4435.0, 4437.819, 4457.302, 4502.0, 4556.0, 4596.4};
        constexpr double legacy_probability[] = {
            0.00001, 0.0002, 0.009, 0.057, 0.009, 0.004, 0.00017,
            0.00009, 0.00033, 0.001, 0.17, 0.55, 0.044, 0.0021,
            0.021, 0.007, 0.0024, 0.0031, 0.017, 0.042, 0.05};
        constexpr double legacy_hindrance[] = {
            83.0, 34.0, 3.6, 2.0, 15.0, 83.0, 696.0, 6400.0, 3000.0,
            430.0, 11.0, 6.1, 20.0, 447.0, 226.0, 1000.0, 733.0,
            806.0, 1340.0, 1370.0, 2340.0};
        constexpr double current_energy[] = {
            3976.0, 4080.6, 4152.5, 4216.0, 4219.0, 4248.0, 4266.2,
            4273.0, 4282.6, 4323.0, 4323.2, 4357.0, 4364.6, 4377.0,
            4395.7, 4415.1, 4438.3, 4502.9, 4556.5, 4597.7};
        constexpr double current_probability[] = {
            0.00006915006016, 0.0001718901495, 0.002933902552,
            0.06025905243, 0.001215101057, 0.0006915006016,
            0.002272101977, 0.0003259902836, 0.001086600945,
            0.001649701435, 0.03536503077, 0.002074501805,
            0.1871001628, 0.003457503008, 0.5708804967,
            0.03052502656, 0.002420202106, 0.012645011,
            0.03773603283, 0.047121041};
        constexpr double current_hindrance[] = {
            12.0, 41.8, 11.5, 1.94, 117.0, 320.0, 150.0, 1200.0,
            410.0, 580.0, 26.0, 870.0, 10.4, 740.0, 6.02, 160.0,
            3100.0, 1850.0, 1570.0, 2550.0};
        constexpr std::size_t n_legacy =
            sizeof(legacy_energy) / sizeof(legacy_energy[0]);
        constexpr std::size_t n_current =
            sizeof(current_energy) / sizeof(current_energy[0]);
        for (xml_node<char>* alpha = tr->first_node("alpha"); alpha;
             alpha = alpha->next_sibling("alpha"))
          u235_alpha_nodes.push_back(alpha);
        if (!u235_alpha_nodes.empty())
          u235_alpha_insert_before = u235_alpha_nodes.back()->next_sibling();
        bool all_legacy = u235_alpha_nodes.size() == n_legacy;
        bool all_current = u235_alpha_nodes.size() == n_current;
        for (std::size_t i = 0; i < u235_alpha_nodes.size(); ++i) {
          bool have_energy = false, have_probability = false,
               have_hindrance = false;
          const double energy =
              attr_double(u235_alpha_nodes[i], "energy", have_energy);
          const double probability =
              attr_double(u235_alpha_nodes[i], "intensity", have_probability);
          const double hindrance =
              attr_double(u235_alpha_nodes[i], "hindrance", have_hindrance);
          if (!have_energy || !have_probability || !have_hindrance)
            throw std::runtime_error(
                "Reviewed U235->Th231 alpha projection saw missing attributes");
          if (all_legacy)
            all_legacy =
                std::fabs(energy - legacy_energy[i]) <= 1.0e-9 &&
                std::fabs(probability - legacy_probability[i]) <= 1.0e-12 &&
                std::fabs(hindrance - legacy_hindrance[i]) <= 1.0e-9;
          if (all_current)
            all_current =
                std::fabs(energy - current_energy[i]) <= 1.0e-9 &&
                std::fabs(probability - current_probability[i]) <= 1.0e-10 &&
                std::fabs(hindrance - current_hindrance[i]) <= 1.0e-9;
        }
        if (!all_legacy && !all_current)
          throw std::runtime_error(
              "Reviewed U235->Th231 alpha projection saw mixed or unexpected product vector");
      }

      // The legacy U-238 alpha vector and the old RDM daughter-feed law come
      // from the same superseded evaluation. Validate the entire particle
      // vector now, but delay mutation until the independent RDM topology/Q/feed
      // vector has also passed its exact identity gate below. This prevents an
      // output containing only half of the reviewed correction.
      std::vector<xml_node<char>*> u238_alpha_nodes;
      if (u238_alpha_branch) {
        if (!hbr || std::fabs(branch_ratio - 1.0) > 1.0e-12)
          throw std::runtime_error(
              "Reviewed U238->Th234 alpha correction saw unexpected branch ratio");
        constexpr double energies[] = {4038.0, 4151.0, 4198.0};
        constexpr double old_intensities[] = {0.00078, 0.209, 0.79};
        constexpr double corrected_intensities[] = {0.00068, 0.2292, 0.77012};
        constexpr double old_hindrances[] = {40.0, 1.4, 1.0};
        constexpr double corrected_hindrances[] = {45.0, 1.4, 1.0};
        bool all_old = true;
        bool all_corrected = true;
        bool all_old_hindrance = true;
        bool all_corrected_hindrance = true;
        std::size_t index = 0;
        for (xml_node<char>* alpha = tr->first_node("alpha"); alpha;
             alpha = alpha->next_sibling("alpha"), ++index) {
          if (index >= 3)
            throw std::runtime_error(
                "Reviewed U238->Th234 alpha correction saw extra alpha products");
          bool have_energy = false, have_intensity = false, have_hindrance = false;
          const double energy = attr_double(alpha, "energy", have_energy);
          const double intensity = attr_double(alpha, "intensity", have_intensity);
          const double hindrance = attr_double(alpha, "hindrance", have_hindrance);
          if (!have_energy || !have_intensity || !have_hindrance ||
              std::fabs(energy - energies[index]) > 1.0e-9)
            throw std::runtime_error(
                "Reviewed U238->Th234 alpha correction saw unexpected energy vector");
          all_old = all_old &&
              std::fabs(intensity - old_intensities[index]) <= 1.0e-12;
          all_corrected = all_corrected &&
              std::fabs(intensity - corrected_intensities[index]) <= 1.0e-12;
          all_old_hindrance = all_old_hindrance &&
              std::fabs(hindrance - old_hindrances[index]) <= 1.0e-12;
          all_corrected_hindrance = all_corrected_hindrance &&
              std::fabs(hindrance - corrected_hindrances[index]) <= 1.0e-12;
          u238_alpha_nodes.push_back(alpha);
        }
        if (index != 3)
          throw std::runtime_error(
              "Reviewed U238->Th234 alpha correction saw missing alpha products");
        if (!all_old && !all_corrected)
          throw std::runtime_error(
              "Reviewed U238->Th234 alpha correction saw mixed or unexpected intensities");
        if (!all_old_hindrance && !all_corrected_hindrance)
          throw std::runtime_error(
              "Reviewed U238->Th234 alpha correction saw mixed or unexpected hindrances");
        if (!(all_old && all_old_hindrance) &&
            !(all_corrected && all_corrected_hindrance))
          throw std::runtime_error(
              "Reviewed U238->Th234 alpha correction saw incoherent intensity/hindrance state");
      }

      bool transition_th234_normalized = false;
      bool th234_data_reviewed = false;
      if (std::string(pa->value()) == "Th234" &&
          std::string(ca->value()) == "Pa234m" && std::string(mode) == "b-" &&
          hbr && std::fabs(branch_ratio - 1.0) <= 1.0e-12) {
        // NNDC ENSDF 234Th beta-minus evaluation, NDS 207 (2026), evaluated
        // through Dec-2023: NR=0.0050(4), normalized from
        // %Ig(63.29+62.86)=3.72(7). The Sandia vector uses the superseded
        // NR=0.0066 normalization, uniformly high by 33/25. Require the complete
        // ordered 13-gamma identity before scaling ONLY gamma intensities.
        // https://www.nndc.bnl.gov/nudat3/getdecaydataset.jsp?dsid=234th+b-+decay&nucleus=234PA
        constexpr double energies[] = {
            62.86, 73.92, 83.3, 87.02, 92.38, 92.80, 103.35,
            103.71, 108.0, 112.8, 132.9, 184.8, 63.29};
        constexpr double old_intensities[] = {
            0.0002112, 0.0, 0.000792, 0.0001914, 0.028116,
            0.027715, 0.00004158, 0.0, 0.0001056, 0.002772,
            0.0, 0.000132, 0.0485};
        // The 2026-10-05/06 data review moved the 92.38/92.80 keV doublet to
        // 92.362/92.787 keV and 103.35 keV to 103.59 keV (micro-calorimeter;
        // see the transition's data-review comments).  Each gamma must carry
        // either its original or its reviewed energy.
        constexpr double reviewed_energies[] = {
            62.86, 73.92, 83.3, 87.02, 92.362, 92.787, 103.59,
            103.71, 108.0, 112.8, 132.9, 184.8, 63.29};
        constexpr std::size_t n_expected =
            sizeof(energies) / sizeof(energies[0]);
        static_assert(sizeof(reviewed_energies) == sizeof(energies),
                      "Th234 reviewed energy vector must match the original");
        // The 2026-10-05 data review then raised 92.38, 92.80 and 112.8 keV by
        // x1.16(4) from measured spectra of certified U3O8 standards (the
        // evaluations take these from 1978Ch06 relative intensities), and the
        // 2026-10-06 review lowered the unplaced 108.0 keV line to 1.0e-5; the
        // others keep the 25/33 value.  Data written between the two reviews
        // still has 108.0 keV at its 25/33 value, which is also accepted.
        const auto reviewed = [&](std::size_t i, double intensity) -> bool {
          const double corrected = old_intensities[i] * 25.0 / 33.0;
          const auto is = [&](double v) { return std::fabs(intensity - v) <= 1.0e-10; };
          if (i == 4) return is(0.02471);    // 92.38 (92.362) keV
          if (i == 5) return is(0.02436);    // 92.80 (92.787) keV
          if (i == 9) return is(0.002436);   // 112.8 keV
          if (i == 8) return is(1.0e-5) || is(corrected);   // 108.0 keV
          return is(corrected);
        };
        if (ng != n_expected)
          throw std::runtime_error(
              "Reviewed Th234 gamma normalization saw unexpected gamma count");
        for (std::size_t i = 0; i < n_expected; ++i) {
          if (std::fabs(gs[i].energy - energies[i]) > 1.0e-9 &&
              std::fabs(gs[i].energy - reviewed_energies[i]) > 1.0e-9)
            throw std::runtime_error(
                "Reviewed Th234 gamma normalization saw unexpected energy vector");
        }
        bool all_old = true;
        bool all_corrected = true;
        bool all_reviewed = true;
        for (std::size_t i = 0; i < n_expected; ++i) {
          const double corrected = old_intensities[i] * 25.0 / 33.0;
          if (old_intensities[i] != 0.0) {
            all_old = all_old &&
                std::fabs(gs[i].intensity - old_intensities[i]) <= 1.0e-12;
            all_corrected = all_corrected &&
                std::fabs(gs[i].intensity - corrected) <= 1.0e-10;
            all_reviewed = all_reviewed && reviewed(i, gs[i].intensity);
          }
        }
        if (!all_old && !all_corrected && !all_reviewed)
          throw std::runtime_error(
              "Reviewed Th234 gamma normalization saw mixed or unknown intensity vector");
        th234_data_reviewed = all_reviewed;
        if (all_old) {
          for (std::size_t i = 0; i < n_expected; ++i) {
            const double corrected = old_intensities[i] * 25.0 / 33.0;
            set_attr_precise(doc, gs[i].node, "intensity", corrected);
            gs[i].intensity = corrected;
          }
        }
        transition_th234_normalized = true;
        ++n_th234_gamma_normalized;
      }

      // Resolve coincidence partners (by id) and run the structure-aware match.
      std::vector<SdGamma> sg(ng);
      for (std::size_t i = 0; i < ng; ++i) {
        sg[i].energy = gs[i].energy;
        sg[i].reviewed_unplaced =
            hbr && ca && reviewed_unplaced_gamma(pa->value(), ca->value(), mode,
                                                 branch_ratio, gs[i].energy,
                                                 gs[i].intensity);
        if (sg[i].reviewed_unplaced) ++n_reviewed_unplaced;
        for (xml_node<char>* cg = gs[i].node->first_node("coincidentGamma"); cg;
             cg = cg->next_sibling("coincidentGamma")) {
          xml_attribute<char>* ida = cg->first_attribute("id");
          if (!ida) continue;
          auto it = id_to_idx.find(ida->value());
          if (it != id_to_idx.end()) sg[i].partners.push_back(it->second);
        }
      }
      // The conservative structure-aware matcher is trusted as-is. A Jul 2026
      // verification pass over the common field/calibration nuclides + progeny
      // (checked vs the GEANT4 z{Z}.a{A} level files) confirmed every unmatched
      // above-threshold gamma is a genuine SandiaDecay-vs-GEANT4 data difference
      // (line absent from the G4 scheme / ambiguous), not a matcher
      // error, so the ordinary structure matcher has no per-line overrides.
      // The reviewed primary-evaluation identity exceptions below are separate
      // physical-provenance corrections and may deliberately select an exact
      // edge independently of the general matcher result.
      const std::vector<GammaMatch> mm = match_gammas(scheme, sg);

      // ENSDF decay-dataset placements (see PlacementTable) select or veto the
      // matcher's edge. pick[i] is the chosen GEANT4 transition (-1 none);
      // by_ensdf[i] marks a gamma whose pick ENSDF made or confirmed.
      enum class PickWhy { Matcher, EnsdfVeto, EnsdfCollision };
      std::vector<int> pick(ng, -1);
      std::vector<PickWhy> pick_why(ng, PickWhy::Matcher);
      std::vector<char> by_ensdf(ng, 0);
      std::vector<char> ensdf_e0(ng, 0);
      std::vector<std::vector<int>> ensdf_edges(ng);
      {
        const auto rows_it = placement_table.by_transition.find(placement_key);
        std::map<std::string, int> occurrence;
        for (std::size_t i = 0; i < ng; ++i) {
          pick[i] = mm[i].accepted ? mm[i].g4 : -1;
          xml_attribute<char>* ea = gs[i].node->first_attribute("energy");
          const std::string etext(ea->value(), ea->value_size());
          const int occ = occurrence[etext]++;
          if (rows_it == placement_table.by_transition.end())
            continue;
          PlacementTable::Row* row = nullptr;
          for (PlacementTable::Row& r : rows_it->second)
            if (r.energy == etext && r.occurrence == occ)
              row = &r;
          if (!row)
            continue;
          row->used = true;
          xml_attribute<char>* ia = gs[i].node->first_attribute("intensity");
          if (!ia || row->intensity != std::string(ia->value(), ia->value_size()))
            throw std::runtime_error("ENSDF placement table row (" + placement_key + ", " +
                                     etext + " keV) was written for intensity " +
                                     row->intensity + "; regenerate the table");
          // Reviewed identities (unplaced lines, verified E0 edges) take precedence.
          if (sg[i].reviewed_unplaced ||
              (hbr && verified_e0_identity(pa->value(), ca->value(), mode,
                                           branch_ratio, gs[i].energy)))
            continue;
          ++n_ensdf_rows;
          by_ensdf[i] = 1;
          ensdf_e0[i] = row->e0;
          if (row->reject) {
            if (pick[i] >= 0) ++n_ensdf_vetoed;
            pick[i] = -1;
            pick_why[i] = PickWhy::EnsdfVeto;
            by_ensdf[i] = 0;
            continue;
          }
          const std::string where = std::string(pa->value()) + " " + etext + " keV";
          for (const PlacementTable::Edge& e : row->edges)
            ensdf_edges[i].push_back(placement_edge_index(scheme, e, where));
          int confirmed = -1;     // the table's edge between the matcher's two levels
          if (pick[i] >= 0) {
            const G4Transition& m = scheme.transitions[pick[i]];
            for (int t : ensdf_edges[i])
              if (confirmed < 0 && scheme.transitions[t].from_level == m.from_level &&
                  scheme.transitions[t].to_level == m.to_level)
                confirmed = t;
          }
          if (confirmed >= 0) {
            pick[i] = confirmed;  // the same levels; the table's copy if GEANT4 lists two
            ++n_ensdf_confirmed;
          } else {
            ++(pick[i] >= 0 ? n_ensdf_changed : n_ensdf_added);
            pick[i] = ensdf_edges[i].front();
          }
        }

        // One edge, one gamma. An ENSDF-placed gamma wins an edge from a
        // matcher-only one; ENSDF-placed gammas sharing an edge first move to
        // another of their consistent edges that is free, and any edge still
        // shared is rejected for all of them, as the matcher does (one GEANT4
        // edge is no evidence that either record is a duplicate).
        auto owners = [&]() {
          std::map<int, std::vector<std::size_t>> m;
          for (std::size_t i = 0; i < ng; ++i)
            if (pick[i] >= 0) m[pick[i]].push_back(i);
          return m;
        };
        auto drop = [&](std::size_t i) {
          pick[i] = -1;
          pick_why[i] = PickWhy::EnsdfCollision;
          by_ensdf[i] = 0;
          ++n_ensdf_collision;
        };
        for (bool moved = true; moved;) {
          moved = false;
          for (const auto& own : owners()) {
            const std::vector<std::size_t>& who = own.second;
            if (who.size() < 2) continue;
            std::size_t n_by_ensdf = 0;
            for (std::size_t i : who) n_by_ensdf += by_ensdf[i];
            if (n_by_ensdf == 0) continue;   // cannot happen: the matcher is injective
            for (std::size_t i : who)
              if (!by_ensdf[i]) drop(i);
            if (n_by_ensdf < 2) continue;
            const std::map<int, std::vector<std::size_t>> taken = owners();
            for (std::size_t i : who) {
              for (int t : ensdf_edges[i]) {
                if (t != own.first && !taken.count(t)) {
                  pick[i] = t;
                  moved = true;
                  break;
                }
              }
              if (moved) break;
            }
            if (moved) break;
          }
        }
        for (const auto& own : owners())
          if (own.second.size() > 1)
            for (std::size_t i : own.second) drop(i);

        // GEANT4 sometimes lists one edge twice, as a pure and as a mixed multipole
        // (Ne-22 3181.66 keV); take the copy with the mixing ratio when it is free.
        const std::map<int, std::vector<std::size_t>> taken = owners();
        for (std::size_t i = 0; i < ng; ++i) {
          if (pick[i] < 0 || scheme.transitions[pick[i]].mixing_delta != 0.0) continue;
          const G4Transition& p0 = scheme.transitions[pick[i]];
          for (std::size_t t = 0; t < scheme.transitions.size(); ++t) {
            const G4Transition& q = scheme.transitions[t];
            if (q.from_level == p0.from_level && q.to_level == p0.to_level &&
                q.mixing_delta != 0.0 && std::fabs(q.gamma_keV - p0.gamma_keV) < kTableEnergyTol &&
                !taken.count(static_cast<int>(t))) {
              pick[i] = static_cast<int>(t);
              break;
            }
          }
        }
      }

      std::vector<int> from_lvl(ng, -1), to_lvl(ng, -1);
      std::vector<const G4Transition*> gtr(ng, nullptr);
      std::set<int> populated;
      bool transition_intensity_fixed = false;
      for (std::size_t i = 0; i < ng; ++i) {
        if (mm[i].collision_rejected) ++n_collision_rejected;
        if (mm[i].ambiguous) ++n_ambiguous;
        const VerifiedE0Override* e0_override = hbr
            ? verified_e0_identity(pa->value(), ca->value(), mode,
                                   branch_ratio, gs[i].energy)
            : nullptr;
        int matched_index = pick[i];
        if (e0_override) {
          matched_index = -1;
          for (std::size_t candidate = 0;
               candidate < scheme.transitions.size(); ++candidate) {
            if (!matches_verified_e0_edge(*e0_override,
                                          scheme.transitions[candidate]))
              continue;
            if (matched_index >= 0)
              throw std::runtime_error(
                  "Reviewed pure-E0 override matched multiple G4 edges");
            matched_index = static_cast<int>(candidate);
          }
          if (matched_index < 0)
            throw std::runtime_error(
                "Reviewed pure-E0 override did not find its exact G4 edge");
        }
        if (matched_index < 0) continue;
        ++n_accepted;
        if (mm[i].accepted && matched_index == mm[i].g4) {
          if (mm[i].structure_changed) ++n_struct_changed;
          if (mm[i].structure_used) ++n_struct_used;
        }
        gtr[i] = &scheme.transitions[matched_index];
        for (std::size_t previous = 0; previous < i; ++previous)
          if (gtr[previous] == gtr[i])
            throw std::runtime_error(
                "Reviewed pure-E0 override collided with another accepted gamma");
        from_lvl[i] = gtr[i]->from_level;
        to_lvl[i] = gtr[i]->to_level;
        populated.insert(gtr[i]->from_level);
        populated.insert(gtr[i]->to_level);
        if (hbr) {
          const GammaIntensityOverride* fix = gamma_intensity_override(
              pa->value(), ca->value(), mode, branch_ratio, gs[i].energy, *gtr[i]);
          if (fix) {
            constexpr double kIntensityIdentityTolerance = 1.0e-10;
            const bool original = std::fabs(gs[i].intensity - fix->original_intensity) <=
                                  kIntensityIdentityTolerance;
            const bool already_fixed =
                std::fabs(gs[i].intensity - fix->corrected_intensity) <=
                kIntensityIdentityTolerance;
            if (!original && !already_fixed)
              throw std::runtime_error(
                  "Reviewed U235 19.59-keV intensity correction saw unexpected input intensity");
            set_attr_precise(doc, gs[i].node, "intensity", fix->corrected_intensity);
            gs[i].intensity = fix->corrected_intensity;
            transition_intensity_fixed = true;
            ++n_intensity_fixed;
          }
        }
        // Internal-conversion coefficients (raw inputs for the vacancy-level
        // x-ray model). Written only when nonzero, on IC-active gammas.
        // K is written for all Z (K x-rays are >10 keV for every EC/IC-relevant
        // progeny). L is written per-subshell (iccL1/iccL2/iccL3) ONLY for
        // progeny whose L x-rays clear the 10 keV file cut (Z >= kLxrayMinZ);
        // below that the L x-rays are sub-10 keV and are not modelled, so the
        // (space-costly) per-subshell L coefficients are omitted entirely.
        if (gtr[i]->alpha_total > 0.0) {
          set_attr(doc, gs[i].node, "iccTotal", gtr[i]->alpha_total);
          set_attr(doc, gs[i].node, "iccK", gtr[i]->alpha_K());
          if (daughter_Z >= kLxrayMinZ) {
            set_attr(doc, gs[i].node, "iccL1", gtr[i]->alpha_Lsub(1));
            set_attr(doc, gs[i].node, "iccL2", gtr[i]->alpha_Lsub(2));
            set_attr(doc, gs[i].node, "iccL3", gtr[i]->alpha_Lsub(3));
          }
          ++n_icc;
        }
        // Copy GEANT4's multipolarity and mixing ratio as advisory metadata for
        // consumers such as angular-correlation calculations. The code is not
        // primary-evaluation provenance. In particular, PhotonEvaporation code 1
        // occurs on zero- and finite-ICC records that SandiaDecay tabulates as
        // measured gamma lines (Ac-232 373.3 keV and Rb-78 189.54 keV are concrete
        // zero-ICC examples). GEANT4 itself selects photon versus conversion from
        // alpha, not this code. A consumer must therefore not treat mult == 1 by
        // itself as a photon veto or as permission to synthesize an electron.
        // Parsed by SandiaDecay as RadParticle::multipole / mixing_ratio.
        if (gtr[i]->multipole_code != 0) {
          set_attr_int(doc, gs[i].node, "mult", gtr[i]->multipole_code);
          if (gtr[i]->mixing_delta != 0.0)
            set_attr(doc, gs[i].node, "delta", gtr[i]->mixing_delta);
          ++n_mult;
        }
        // Unlike `mult`, this flag is authoritative provenance. It comes from the
        // reviewed primary-evaluation table above, or from an ENSDF decay-dataset
        // placement of a pure E0 line on GEANT4's E0 edge (an `e0` table row), and
        // is attached once the level topology is confirmed.
        if (e0_override) {
          set_attr_int(doc, gs[i].node, "e0Verified", 1);
          ++n_e0_verified;
          if (n16_o16_branch) ++n_n16_e0_verified;
          if (eu152_gd_branch) ++n_eu152_e0_verified;
          if (pa234_u234_branch) ++n_pa234_e0_verified;
          if (u234_th230_branch) ++n_u234_e0_verified;
        } else if (ensdf_e0[i] && by_ensdf[i]) {
          // ENSDF lists it as a pure E0 transition (no photon); the table only
          // offers GEANT4's photon-free edges for it, so the edge must be one.
          if (!(gtr[i]->alpha_total >= 1.0e4))
            throw std::runtime_error("ENSDF placement e0 row (" + placement_key +
                                     ") landed on a GEANT4 edge without the E0 sentinel");
          set_attr_int(doc, gs[i].node, "e0Verified", 1);
          ++n_e0_verified;
          ++n_e0_ensdf;
        }
        // Level-scheme topology (G4 level indices) for the level-path cascade
        // realization: which progeny levels this gamma connects.
        set_attr_int(doc, gs[i].node, "fl", gtr[i]->from_level);
        set_attr_int(doc, gs[i].node, "tl", gtr[i]->to_level);
      }

      if (transition_intensity_fixed) {
        const std::string txt =
            " intensity-fix: U235->Th231 19.59-keV gamma intensity "
            "0.61 -> 0.00533; NNDC ENSDF NDS 185 (2022), evaluated Aug-2022, "
            "alpha=114.7(19), %IG=0.583(11) from the 205.3-keV level balance; "
            "0.00533 = TI from the 185.7-keV level balance/(1+alpha) "
            "(2026-10-07 level-scheme audit); energy unchanged. ";
        tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                          doc.allocate_string(txt.c_str())));
      }
      if (transition_th234_normalized) {
        const std::string txt =
            std::string(" intensity-fix: Th234->Pa234m 13-gamma vector scaled by 25/33; "
            "NNDC ENSDF NDS 207 (2026), evaluated through Dec-2023, "
            "NR 0.0050(4) replaces 0.0066; gamma energies, beta intensities and "
            "coincident conditional intensities unchanged")
            + (th234_data_reviewed ? "; 92.38, 92.80 and 112.8 keV then x1.16 (2026-10-05) "
                                     "and 108.0 keV set to 1.0e-5 (2026-10-06) by the data "
                                     "review (see those comments). "
                                   : ". ");
        tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                          doc.allocate_string(txt.c_str())));
      }

      // a2/a4 on <coincidentGamma> for accepted, adjacent gamma pairs (lean: only
      // the derived angular-correlation coefficients are written).
      for (std::size_t i = 0; i < ng; ++i) {
        if (!gtr[i]) continue;
        for (xml_node<char>* cg = gs[i].node->first_node("coincidentGamma"); cg;
             cg = cg->next_sibling("coincidentGamma")) {
          ++n_coinc;
          xml_attribute<char>* ida = cg->first_attribute("id");
          if (!ida) continue;
          auto it = id_to_idx.find(ida->value());
          if (it == id_to_idx.end()) continue;
          const int j = it->second;
          if (j < 0 || !gtr[j]) continue;

          // Order the pair as cascade: `up` feeds the level `lo` leaves.
          const G4Transition* up = nullptr;
          const G4Transition* lo = nullptr;
          if (to_lvl[i] == from_lvl[j]) {
            up = gtr[i];
            lo = gtr[j];
          } else if (to_lvl[j] == from_lvl[i]) {
            up = gtr[j];
            lo = gtr[i];
          }
          if (!up) continue;
          bool k1 = false, k2 = false, k3 = false;
          const int twoJ_up = level_twoJ(scheme, up->from_level, k1);
          const int twoJ_inter = level_twoJ(scheme, up->to_level, k2);
          const int twoJ_low = level_twoJ(scheme, lo->to_level, k3);
          if (!(k1 && k2 && k3)) continue;
          const G4Level* up_level = scheme.level(up->from_level);
          const G4Level* lo_level = scheme.level(lo->from_level);
          if (!up_level || !lo_level) continue;

          if (const MixingSignTable::Pair* m = measured_pair(
                  sign_table, scheme.Z, scheme.A, up_level->excitation_keV,
                  up->gamma_keV, lo->gamma_keV)) {
            set_attr(doc, cg, "a2", m->a2);
            set_attr(doc, cg, "a4", m->a4);
            ++n_coinc_a2a4;
            ++n_coinc_measured;
            continue;
          }

          int Lu = 0, Lup = 0, Ll = 0, Llp = 0;
          double du = up->mixing_delta, dl = lo->mixing_delta;
          if (!correlation_multipoles(up->multipole_code, du, Lu, Lup) ||
              !correlation_multipoles(lo->multipole_code, dl, Ll, Llp))
            continue;
          bool su = true, sl = true;
          resolve_mixing_sign(sign_table, scheme.Z, scheme.A,
                              up_level->excitation_keV, *up, du, su);
          resolve_mixing_sign(sign_table, scheme.Z, scheme.A,
                              lo_level->excitation_keV, *lo, dl, sl);

          // An unknown sign leaves the interference term unknown; the expected
          // correlation is the average over the equally likely signs (a_k is
          // linear in each transition's A_k, so this drops the cross terms).
          AngularCorrCoeffs c;
          int n_choices = 0;
          for (const double fu : {1.0, -1.0}) {
            for (const double fl : {1.0, -1.0}) {
              if ((fu < 0.0 && su) || (fl < 0.0 && sl)) continue;
              const AngularCorrCoeffs alt = angular_correlation(
                  twoJ_up, Lu, Lup, fu * du, twoJ_inter, Ll, Llp, fl * dl, twoJ_low);
              if (!alt.valid) continue;
              c.a2 += alt.a2;
              c.a4 += alt.a4;
              ++n_choices;
            }
          }
          if (n_choices == 0) continue;
          c.a2 /= n_choices;
          c.a4 /= n_choices;
          if (n_choices > 1) ++n_coinc_sign_averaged;
          set_attr(doc, cg, "a2", c.a2);
          set_attr(doc, cg, "a4", c.a4);
          ++n_coinc_a2a4;
        }
      }

      // Documentation comment. Three parts:
      //  (1) SD gammas with no accepted G4 match, bucketed by a per-transition
      //      DETECTION THRESHOLD T = max(1e-5/decay, 0.1% of the strongest gamma):
      //        - I >= T   : a real cascade gap, listed explicitly with its reason;
      //        - 0 < I < T: undetectable, collapsed to a count + energy list;
      //        - I <= 0   : not emitted, just counted.
      //  (2) Curated-override provenance (matches / confirmed no-matches / INVALID).
      //  (3) G4 transitions on populated levels that no SD gamma claims (doc-only:
      //      SD simply lacks the line; adding it is out of scope).
      double I_max = 0.0;
      for (std::size_t i = 0; i < ng; ++i) I_max = std::max(I_max, gs[i].intensity);
      const double T = std::max(1e-5, 1e-3 * I_max);

      std::string doc_sd_above;      // I >= T, real gaps
      std::vector<double> below_T;   // 0 < I < T
      int n_zero = 0;                // I <= 0
      int nd_above = 0;
      for (std::size_t i = 0; i < ng; ++i) {
        if (gtr[i]) continue;
        const double I = gs[i].intensity;
        if (I <= 0.0) { ++n_zero; continue; }
        if (I < T) { below_T.push_back(gs[i].energy); continue; }
        if (nd_above < 25) {
          const char* reason;
          if (sg[i].reviewed_unplaced) {
            reason = "reviewed-unplaced";
          } else if (pick_why[i] == PickWhy::EnsdfVeto) {
            reason = "ensdf-conflict";
          } else if (mm[i].collision_rejected ||
                     pick_why[i] == PickWhy::EnsdfCollision) {
            reason = "edge-collision";
          } else if (std::fabs(gs[i].energy - 510.999) < 1.0) {
            reason = "annih511";
          } else {
            double gap = 0.0;
            const G4Transition* nt =
                scheme.loaded ? nearest_g4(scheme, gs[i].energy, gap) : nullptr;
            reason = (nt && std::fabs(gap) <= 3.0) ? "neartol" : "absent";
          }
          char b[96];
          std::snprintf(b, sizeof(b), " %.2f(I=%.3g,%s)", gs[i].energy, I, reason);
          doc_sd_above += b;
        } else if (nd_above == 25) {
          doc_sd_above += " ...";
        }
        ++nd_above;
      }

      std::string doc_g4;
      if (scheme.loaded) {
        int ng4 = 0;
        for (const G4Transition& t : scheme.transitions) {
          if (t.rel_intensity < 5.0 || !populated.count(t.from_level)) continue;
          bool claimed = false;
          for (std::size_t i = 0; i < ng; ++i)
            if (gtr[i] == &t) { claimed = true; break; }
          if (claimed) continue;
          if (ng4++ >= 25) { doc_g4 += " ..."; break; }
          char b[64];
          std::snprintf(b, sizeof(b), " %.2f(rI=%.3g)", t.gamma_keV, t.rel_intensity);
          doc_g4 += b;
        }
      }

      const bool have_note = !doc_sd_above.empty() || !doc_g4.empty() ||
                             !below_T.empty() || n_zero > 0 || !scheme.loaded;
      if (have_note) {
        std::string txt = " cascade-match:";
        if (!scheme.loaded) txt += " (no G4 level file for progeny)";
        if (!doc_sd_above.empty())
          txt += " SD-unmatched-above-threshold[keV]:" + doc_sd_above + ";";
        if (!below_T.empty()) {
          char h[96];
          std::snprintf(h, sizeof(h),
              " %zu SD gammas below detectable threshold T=%.3g/decay:",
              below_T.size(), T);
          txt += h;
          int shown = 0;
          for (double e : below_T) {
            if (shown++ >= 25) { txt += " ..."; break; }
            char b[24]; std::snprintf(b, sizeof(b), " %.1f", e); txt += b;
          }
          txt += ";";
        }
        if (n_zero > 0) {
          char b[72];
          std::snprintf(b, sizeof(b),
              " %d SD gammas with I=0 (not emitted, suppressed);", n_zero);
          txt += b;
        }
        if (!doc_g4.empty()) txt += " G4-listed-not-in-SD[keV]:" + doc_g4 + ";";
        txt += " ";
        if (txt.find("--") != std::string::npos)
          throw std::runtime_error("Generated cascade-match comment contains forbidden '--'");
        tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                          doc.allocate_string(txt.c_str())));
        ++n_doc;
      }

      // Independent alpha/beta-minus daughter-level population metadata. These
      // RadioactiveDecay records are the categorical feed law; Sandia particle
      // endpoints are not used because evaluated XML commonly splits,
      // duplicates or aggregates them. Delivery is deliberately all-or-nothing.
      const std::string mode_string(mode);
      if (mode_string == "a" || mode_string == "b-") {
        struct PendingLevelFeed {
          int level = -1;
          double intensity_percent = 0.0;
          double q_keV = 0.0;
          std::string forbiddenness;
        };
        std::string feed_omit;
        std::vector<PendingLevelFeed> pending_feeds;
        auto parent_it = sym_to_nuclide.find(pa->value());
        const auto count_it = same_mode_count.find({pa->value(), mode_string});
        if (count_it == same_mode_count.end() || count_it->second != 1) {
          // Terminal-basin partitioning of one P-block among multiple Sandia
          // transitions is not yet proven. Omit rather than assigning the same
          // complete feed law to two children.
          feed_omit = "multiple-same-mode-transitions";
        } else if (parent_it == sym_to_nuclide.end()) {
          feed_omit = "missing-parent-nuclide";
        } else if (!scheme.loaded) {
          feed_omit = "missing-progeny-level-file";
        } else {
          const NuclideAddress& parent_address = parent_it->second;
          const NuclideAddress& child_address = cit->second;
          const bool za_ok = mode_string == "a"
              ? (child_address.Z == parent_address.Z - 2 &&
                 child_address.A == parent_address.A - 4)
              : (child_address.Z == parent_address.Z + 1 &&
                 child_address.A == parent_address.A);
          if (!za_ok) {
            feed_omit = "daughter-ZA-mismatch";
          } else {
            const G4ECData& decay = get_ec(parent_address);
            const bool physical_selection = decay.loaded &&
                decay.selection_method != ParentBlockSelectionMethod::None &&
                decay.selection_method != ParentBlockSelectionMethod::OrdinalFallback;
            if (!physical_selection) {
              feed_omit = "parent-block-not-physically-identified";
            } else {
              const DecayModeLevelFeeds& feeds =
                  mode_string == "a" ? decay.alpha : decay.beta_minus;
              if (feeds.summary_count != 1 ||
                  !std::isfinite(feeds.branch_fraction) ||
                  feeds.branch_fraction <= 0.0) {
                feed_omit = "missing-or-duplicate-mode-summary";
              } else if (!hbr || !std::isfinite(branch_ratio) ||
                         std::fabs(branch_ratio - feeds.branch_fraction) > 5.0e-5) {
                feed_omit = "mode-branch-closure";
              } else if (feeds.records.empty()) {
                feed_omit = "no-level-records";
              } else {
                double record_percent_sum = 0.0;
                int positive_records = 0;
                for (const DaughterLevelFeedRecord& record : feeds.records) {
                  if (!std::isfinite(record.daughter_ex_keV) ||
                      !std::isfinite(record.intensity_percent) ||
                      record.intensity_percent < 0.0) {
                    feed_omit = "invalid-level-record";
                    break;
                  }
                  if (record.intensity_percent == 0.0)
                    continue;
                  if (!std::isfinite(record.q_keV) || record.q_keV <= 0.0) {
                    feed_omit = "invalid-level-endpoint";
                    break;
                  }
                  std::string forbiddenness;
                  if (record.forbiddenness.empty()) {
                    forbiddenness.clear(); // untagged RDM record is Allowed
                  } else if (record.forbiddenness == "firstForbidden") {
                    forbiddenness = "1";
                  } else if (record.forbiddenness == "secondForbidden") {
                    forbiddenness = "2";
                  } else if (record.forbiddenness == "uniqueFirstForbidden") {
                    forbiddenness = "1u";
                  } else if (record.forbiddenness == "uniqueSecondForbidden") {
                    forbiddenness = "2u";
                  } else if (record.forbiddenness == "uniqueThirdForbidden") {
                    forbiddenness = "3u";
                  } else {
                    feed_omit = "unknown-beta-shape-token";
                    break;
                  }
                  ++positive_records;
                  record_percent_sum += record.intensity_percent;
                  const int level = exact_level_index(
                      scheme, record.daughter_ex_keV, record.floating_flag);
                  if (level < 0) {
                    feed_omit = "unmapped-or-ambiguous-level-record";
                    break;
                  }
                  auto same = std::find_if(
                      pending_feeds.begin(), pending_feeds.end(),
                      [&](const PendingLevelFeed& p) { return p.level == level; });
                  if (same == pending_feeds.end()) {
                    pending_feeds.push_back(
                        {level, record.intensity_percent, record.q_keV,
                         forbiddenness});
                  } else {
                    // Preserve one metadata outcome per positive RDM record.
                    // A many-record-to-one-level collapse is not proven to be a
                    // duplicate and would erase endpoint/shape identity.
                    feed_omit = "multiple-records-map-to-level";
                    break;
                  }
                }
                if (feed_omit.empty() && positive_records == 0)
                  feed_omit = "no-positive-level-records";
                if (feed_omit.empty() &&
                    std::fabs(record_percent_sum -
                              100.0 * feeds.branch_fraction) > 0.001)
                  feed_omit = "record-sum-closure";
                if (feed_omit.empty()) {
                  // Header/record closure has already proved no material mass is
                  // missing. Normalize by the record sum solely to absorb the
                  // last few rounded decimal places and serialize an exact
                  // transition-conditional probability law.
                  for (PendingLevelFeed& entry : pending_feeds)
                    entry.intensity_percent /= record_percent_sum;
                }
              }
            }
          }
        }

        if (u235_alpha_branch) {
          if (!feed_omit.empty() || pending_feeds.size() != 20 ||
              u235_alpha_nodes.empty())
            throw std::runtime_error(
                "Reviewed U235->Th231 alpha projection could not establish exact feed law");
          std::sort(pending_feeds.begin(), pending_feeds.end(),
                    [](const PendingLevelFeed& a, const PendingLevelFeed& b) {
                      return a.level < b.level;
                    });
          constexpr int levels[] = {
              0, 1, 2, 3, 4, 5, 6, 8, 10, 13,
              14, 16, 17, 18, 21, 22, 26, 30, 37, 49};
          constexpr double q_keV[] = {
              4678.1, 4636.148, 4581.971, 4515.99, 4492.384,
              4472.79, 4456.703, 4441.201, 4437.221, 4402.675,
              4400.5, 4361.019, 4353.187, 4347.5, 4326.589,
              4300.527, 4290.272, 4225.908, 4147.87, 4044.054};
          constexpr double probability[] = {
              0.047121041, 0.03773603283, 0.012645011,
              0.002420202106, 0.03052502656, 0.5708804967,
              0.003457503008, 0.1871001628, 0.002074501805,
              0.001649701435, 0.03536503077, 0.001086600945,
              0.0003259902836, 0.002272101977, 0.0006915006016,
              0.001215101057, 0.06025905243, 0.002933902552,
              0.0001718901495, 0.00006915006016};
          for (std::size_t i = 0; i < 20; ++i) {
            const PendingLevelFeed& feed = pending_feeds[i];
            if (feed.level != levels[i] ||
                std::fabs(feed.q_keV - q_keV[i]) > 1.0e-9 ||
                std::fabs(feed.intensity_percent - probability[i]) > 1.0e-10 ||
                !feed.forbiddenness.empty())
              throw std::runtime_error(
                  "Reviewed U235->Th231 alpha projection saw unexpected level/Q/feed vector");
          }

          constexpr double alpha_energy[] = {
              3976.0, 4080.6, 4152.5, 4216.0, 4219.0, 4248.0, 4266.2,
              4273.0, 4282.6, 4323.0, 4323.2, 4357.0, 4364.6, 4377.0,
              4395.7, 4415.1, 4438.3, 4502.9, 4556.5, 4597.7};
          constexpr double alpha_probability[] = {
              0.00006915006016, 0.0001718901495, 0.002933902552,
              0.06025905243, 0.001215101057, 0.0006915006016,
              0.002272101977, 0.0003259902836, 0.001086600945,
              0.001649701435, 0.03536503077, 0.002074501805,
              0.1871001628, 0.003457503008, 0.5708804967,
              0.03052502656, 0.002420202106, 0.012645011,
              0.03773603283, 0.047121041};
          constexpr double alpha_hindrance[] = {
              12.0, 41.8, 11.5, 1.94, 117.0, 320.0, 150.0, 1200.0,
              410.0, 580.0, 26.0, 870.0, 10.4, 740.0, 6.02, 160.0,
              3100.0, 1850.0, 1570.0, 2550.0};
          constexpr int alpha_level[] = {
              49, 37, 30, 26, 22, 21, 18, 17, 16, 13,
              14, 10, 8, 6, 5, 4, 3, 2, 1, 0};
          for (std::size_t i = 0; i < 20; ++i) {
            const int* level_it = std::find(levels, levels + 20, alpha_level[i]);
            if (level_it == levels + 20 ||
                std::fabs(alpha_probability[i] -
                          probability[level_it - levels]) > 1.0e-15)
              throw std::runtime_error(
                  "Reviewed U235->Th231 alpha projection has inconsistent product/feed constants");
          }

          // No mutation occurs until the complete public-product and feed-law
          // identities above have both passed. Preserve the particle block's
          // position relative to gamma/x-ray products while replacing it whole.
          for (xml_node<char>* alpha : u235_alpha_nodes)
            tr->remove_node(alpha);
          for (std::size_t i = 0; i < 20; ++i) {
            xml_node<char>* alpha = doc.allocate_node(
                rapidxml::node_element, doc.allocate_string("alpha"));
            set_attr_precise(doc, alpha, "energy", alpha_energy[i]);
            set_attr_precise(doc, alpha, "hindrance", alpha_hindrance[i]);
            set_attr_precise(doc, alpha, "intensity", alpha_probability[i]);
            if (u235_alpha_insert_before)
              tr->insert_node(u235_alpha_insert_before, alpha);
            else
              tr->append_node(alpha);
          }
          for (std::size_t i = 0; i < 20; ++i)
            pending_feeds[i].intensity_percent = probability[i];

          const std::string text =
              " intensity-fix: U235->Th231 alpha products and level feeds are "
              "the G4-topology-backed normalized projection of Aug-2022 ENSDF "
              "(NDS 185, 2022); 20 represented probabilities sum to one; "
              "emitted alpha energies and hindrances updated; omitted "
              "unmapped/tentative ENSDF rows 4042 keV (~0.007%, no G4 level), "
              "4212 keV (0.0131%, no RDM feed), and 4296 keV (0.00915%, no "
              "RDM feed); RDM level/Q topology and gamma products unchanged. ";
          tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                            doc.allocate_string(text.c_str())));
          ++n_u235_alpha_feed_fixed;
        }

        if (u238_alpha_branch) {
          if (!feed_omit.empty() || pending_feeds.size() != 3 ||
              u238_alpha_nodes.size() != 3)
            throw std::runtime_error(
                "Reviewed U238->Th234 alpha correction could not establish exact feed law");
          std::sort(pending_feeds.begin(), pending_feeds.end(),
                    [](const PendingLevelFeed& a, const PendingLevelFeed& b) {
                      return a.level < b.level;
                    });
          constexpr int levels[] = {0, 1, 2};
          constexpr double q_keV[] = {4269.9, 4220.35, 4106.85};
          constexpr double old_raw_percent[] = {79.017, 20.905, 0.078017};
          constexpr double corrected_probability[] = {0.77012, 0.2292, 0.00068};
          constexpr double old_percent_sum = 100.000017;
          bool all_old = true;
          bool all_corrected = true;
          for (std::size_t i = 0; i < 3; ++i) {
            const PendingLevelFeed& feed = pending_feeds[i];
            if (feed.level != levels[i] ||
                std::fabs(feed.q_keV - q_keV[i]) > 1.0e-9 ||
                !feed.forbiddenness.empty())
              throw std::runtime_error(
                  "Reviewed U238->Th234 alpha correction saw unexpected level/Q topology");
            all_old = all_old &&
                std::fabs(feed.intensity_percent -
                          old_raw_percent[i] / old_percent_sum) <= 1.0e-10;
            all_corrected = all_corrected &&
                std::fabs(feed.intensity_percent - corrected_probability[i]) <= 1.0e-10;
          }
          if (!all_old && !all_corrected)
            throw std::runtime_error(
                "Reviewed U238->Th234 alpha correction saw mixed or unexpected feed probabilities");

          constexpr double corrected_alpha_by_xml_order[] =
              {0.00068, 0.2292, 0.77012};
          constexpr double corrected_hindrance_by_xml_order[] =
              {45.0, 1.4, 1.0};
          for (std::size_t i = 0; i < 3; ++i) {
            set_attr_precise(doc, u238_alpha_nodes[i], "intensity",
                             corrected_alpha_by_xml_order[i]);
            set_attr_precise(doc, u238_alpha_nodes[i], "hindrance",
                             corrected_hindrance_by_xml_order[i]);
            pending_feeds[i].intensity_percent = corrected_probability[i];
          }
          const std::string text =
              " intensity-fix: U238->Th234 alpha/feed probabilities "
              "[ground,49.55,163.05] -> [0.77012,0.2292,0.00068]; "
              "4038-keV alpha hindrance 40 -> 45; NNDC ENSDF NDS 207 "
              "(2026), cutoff 1-Dec-2023; alpha energies and RDM level/Q "
              "topology unchanged. ";
          tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                            doc.allocate_string(text.c_str())));
          ++n_u238_alpha_feed_fixed;
        }

        if (feed_omit.empty() && !pending_feeds.empty()) {
          std::sort(pending_feeds.begin(), pending_feeds.end(),
                    [](const PendingLevelFeed& a, const PendingLevelFeed& b) {
                      return a.level < b.level;
                    });
          for (const PendingLevelFeed& entry : pending_feeds) {
            xml_node<char>* feed = doc.allocate_node(
                rapidxml::node_element, doc.allocate_string("levelFeed"));
            set_attr_int(doc, feed, "lvl", entry.level);
            set_attr_precise(doc, feed, "probability", entry.intensity_percent);
            set_attr_precise(doc, feed, "q", entry.q_keV);
            if (!entry.forbiddenness.empty())
              feed->append_attribute(doc.allocate_attribute(
                  doc.allocate_string("forbiddenness"),
                  doc.allocate_string(entry.forbiddenness.c_str())));
            tr->append_node(feed);
            ++n_level_feed_records;
          }
          ++n_level_feed_transitions;
        } else {
          if (feed_omit.empty()) feed_omit = "empty-feed-law";
          const std::string text = " cascade-feed: omitted(" + feed_omit + "). ";
          tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                            doc.allocate_string(text.c_str())));
          ++n_level_feed_omitted;
          ++level_feed_omit_reasons[feed_omit];
        }
      }

      // The legacy Eu-152 EC product vector is exceptional: its EC, positron
      // and Sm K-x-ray intensities are absolute fractions of all parent decays and
      // close to the 0.721 transition branch ratio.  SandiaDecay's public
      // contract, and every consumer, instead treats RadParticle::intensity as
      // conditional on this Transition and multiplies by branchRatio.  Convert
      // this reviewed vector once at the data boundary.  Every node's type,
      // energy and original value is identity-gated; the explicit basis marker
      // makes an enriched rerun idempotent without a magnitude heuristic.
      if (eu152_sm_branch) {
        if (!hbr || std::fabs(branch_ratio - 0.721) > 1.0e-12)
          throw std::runtime_error(
              "Reviewed Eu152->Sm152 product-intensity correction saw unexpected branch ratio");
        struct WeakProductIdentity {
          const char* element;
          double energy_keV;
          double parent_absolute_mass;
        };
        constexpr WeakProductIdentity expected[] = {
            {"electronCapture", 105.2,       0.00066},
            {"electronCapture", 117.268,     0.00047},
            {"electronCapture", 144.06,      0.000423},
            {"electronCapture", 224.411,     0.00923},
            {"electronCapture", 261.52,      0.000211},
            {"electronCapture", 294.868,     0.02085},
            {"electronCapture", 344.506,     0.2492},
            {"electronCapture", 502.556,     0.00859},
            {"electronCapture", 581.543,     0.00658},
            {"electronCapture", 640.445,     0.1741},
            {"electronCapture", 788.417,     0.2173},
            {"electronCapture", 833.186,     0.00076},
            {"electronCapture", 851.334,     0.00237},
            {"electronCapture", 1063.847,    0.013},
            {"electronCapture", 1507.8205,   0.009},
            {"electronCapture", 1752.5183,   0.0074},
            {"positron",        485.822664,  0.000028},
            {"positron",        730.520464,  0.00011},
            {"xray",            39.097,      0.0000536},
            {"xray",            39.522,      0.211},
            {"xray",            40.118,      0.383},
            {"xray",            45.294,      0.0374},
            {"xray",            45.414,      0.0724},
            {"xray",            45.741,      0.00107},
            {"xray",            46.578,      0.0239},
            {"xray",            46.705,      0.0091},
        };
        std::vector<xml_node<char>*> weak_nodes;
        for (xml_node<char>* e = tr->first_node("electronCapture"); e;
             e = e->next_sibling("electronCapture"))
          weak_nodes.push_back(e);
        for (xml_node<char>* p = tr->first_node("positron"); p;
             p = p->next_sibling("positron"))
          weak_nodes.push_back(p);
        for (xml_node<char>* x = tr->first_node("xray"); x;
             x = x->next_sibling("xray"))
          weak_nodes.push_back(x);
        if (weak_nodes.size() != sizeof(expected) / sizeof(expected[0]))
          throw std::runtime_error(
              "Reviewed Eu152->Sm152 product-intensity correction saw unexpected product count");

        xml_attribute<char>* basis = tr->first_attribute("productIntensityBasis");
        xml_attribute<char>* legacy_weak_basis =
            tr->first_attribute("weakIntensityBasis");
        if (basis && std::string(basis->value(), basis->value_size()) !=
                         "transitionConditional")
          throw std::runtime_error(
              "Reviewed Eu152->Sm152 product-intensity correction saw unknown basis");
        bool all_parent_absolute = true;
        bool all_transition_conditional = true;
        bool migrated_weak_only = legacy_weak_basis && !basis &&
            std::string(legacy_weak_basis->value(),
                        legacy_weak_basis->value_size()) ==
                "transitionConditional";
        for (std::size_t i = 0; i < weak_nodes.size(); ++i) {
          const WeakProductIdentity& id = expected[i];
          if (std::string(weak_nodes[i]->name(), weak_nodes[i]->name_size()) !=
              id.element)
            throw std::runtime_error(
                "Reviewed Eu152->Sm152 product-intensity correction saw unexpected product type");
          bool has_energy = false, has_intensity = false;
          const double energy = attr_double(weak_nodes[i], "energy", has_energy);
          const double intensity =
              attr_double(weak_nodes[i], "intensity", has_intensity);
          if (!has_energy || !has_intensity ||
              std::fabs(energy - id.energy_keV) > 1.0e-7)
            throw std::runtime_error(
                "Reviewed Eu152->Sm152 product-intensity correction saw unexpected product identity");
          all_parent_absolute = all_parent_absolute &&
              std::fabs(intensity - id.parent_absolute_mass) <= 1.0e-12;
          all_transition_conditional = all_transition_conditional &&
              std::fabs(intensity - id.parent_absolute_mass / branch_ratio) <=
                  5.0e-10;
          if (migrated_weak_only) {
            const bool weak_product = i < 18;
            const double migrated_expected = weak_product
                ? id.parent_absolute_mass / branch_ratio
                : id.parent_absolute_mass;
            migrated_weak_only =
                std::fabs(intensity - migrated_expected) <= 5.0e-10;
          }
        }
        if ((!basis && !all_parent_absolute) ||
            (basis && !all_transition_conditional)) {
          if (!migrated_weak_only)
            throw std::runtime_error(
                "Reviewed Eu152->Sm152 product-intensity correction saw mixed or unexpected values");
        }
        if (legacy_weak_basis && !migrated_weak_only)
          throw std::runtime_error(
              "Reviewed Eu152->Sm152 product-intensity correction saw unexpected legacy basis");
        for (std::size_t i = 0; i < weak_nodes.size(); ++i)
          set_attr_precise(doc, weak_nodes[i], "intensity",
                           expected[i].parent_absolute_mass / branch_ratio);
        del_attr(tr, "weakIntensityBasis");
        set_attr_string(doc, tr, "productIntensityBasis", "transitionConditional");
        const std::string text =
            " intensity-fix: Eu152->Sm152 EC, beta-plus and Sm K-x-ray products converted "
            "from parent-absolute masses to transition-conditional intensities "
            "by dividing by branchRatio=0.721; represented conditional mass "
            "0.999004; the residual Other outcome is retained; product energies, "
            "x-ray assignments, logFT values and RDM level/shell metadata unchanged. ";
        tr->append_node(doc.allocate_node(rapidxml::node_comment, nullptr,
                                          doc.allocate_string(text.c_str())));
        ++n_eu152_weak_converted;
      }

      // electronCapture shell fractions (raw input for the vacancy-level x-ray
      // model), matched by EC Q-value to the parent's RadioactiveDecay data.
      auto pit = sym_to_nuclide.find(pa->value());
      if (pit != sym_to_nuclide.end()) {
        long transition_ec = 0, transition_positron = 0;
        for (xml_node<char>* e = tr->first_node("electronCapture"); e;
             e = e->next_sibling("electronCapture"))
          ++transition_ec;
        for (xml_node<char>* p = tr->first_node("positron"); p;
             p = p->next_sibling("positron"))
          ++transition_positron;
        n_ec += transition_ec;
        n_positron += transition_positron;

        if (!transition_ec && !transition_positron)
          continue;

        const G4ECData& ec = get_ec(pit->second);
        if (ec.loaded) {
          for (xml_node<char>* e = tr->first_node("electronCapture"); e;
               e = e->next_sibling("electronCapture")) {
            bool he; const double q = attr_double(e, "energy", he);
            // Keep level identity separate from the summary fallback. Summary
            // shell fractions are useful for vacancy yields, but their
            // daughter_ex_keV == 0 is not evidence of ground-state feeding.
            bool q_ambiguous = false;
            const ECShellFractions* exact = he
                ? ec.for_q(q, 5.0, &q_ambiguous) : nullptr;
            if (q_ambiguous) ++n_ec_q_ambiguous;
            const ECShellFractions* f = exact ? exact
                                               : (ec.has_summary ? &ec.summary : nullptr);
            if (!f) continue;
            // K vacancy fraction for all Z (K x-rays > 10 keV everywhere this
            // matters). L only for progeny whose L x-rays clear the 10 keV cut;
            // M/N x-rays are sub-10 keV for every element and are never modelled,
            // so ecM/ecN are dropped entirely.
            set_attr(doc, e, "ecK", f->fK);
            if (daughter_Z >= kLxrayMinZ)
              set_attr(doc, e, "ecL", f->fL);
            // Progeny level fed by this EC branch (index in the progeny scheme),
            // for the level-path cascade realization.
            const int lvl = (exact && scheme.loaded)
                ? level_index_for_energy(scheme, exact->daughter_ex_keV) : -1;
            if (lvl >= 0) {
              set_attr_int(doc, e, "lvl", lvl);
              ++n_ec_level;
            }
            if (!exact) ++n_ec_summary;
            ++n_ec_shell;
          }

          // SandiaDecay positron energy is the kinetic endpoint. GEANT4's
          // per-level BetaPlus Q includes the two electron rest masses, so use
          // endpoint + 2*m_e and only a real 5-token BetaPlus record. A summary
          // BetaPlus probability cannot identify a daughter level.
          constexpr double kTwoElectronMassKeV = 2.0 * 510.99895;
          for (xml_node<char>* p = tr->first_node("positron"); p;
               p = p->next_sibling("positron")) {
            bool he; const double endpoint = attr_double(p, "energy", he);
            bool q_ambiguous = false;
            const BetaPlusRecord* b = he
                ? ec.beta_plus_for_q(endpoint + kTwoElectronMassKeV, 5.0,
                                     &q_ambiguous)
                : nullptr;
            if (q_ambiguous) ++n_positron_q_ambiguous;
            const int lvl = (b && scheme.loaded)
                ? level_index_for_energy(scheme, b->daughter_ex_keV) : -1;
            if (lvl >= 0) {
              set_attr_int(doc, p, "lvl", lvl);
              ++n_positron_level;
            }
          }
        } else if (transition_ec || transition_positron) {
          ++n_parent_block_missing;
          n_ec_parent_missing += transition_ec;
          n_positron_parent_missing += transition_positron;
        }
      }
    }

    // If the canonical parent branch was present, data drift must not silently
    // drop or duplicate reviewed provenance. Validate before creating output.
    if (n_e0_parent_branch &&
        (n_e0_parent_branch != 1 || n_n16_e0_verified != 1))
      throw std::runtime_error(
          "Reviewed N16->O16 E0 override did not match exactly once");
    if (n_eu152_e0_parent_branch &&
        (n_eu152_e0_parent_branch != 1 || n_eu152_e0_verified != 1))
      throw std::runtime_error(
          "Reviewed Eu152->Gd152 E0 override did not match exactly once");
    check_sign_table_rows(sign_table, level_cache);
    for (const auto& tr_rows : placement_table.by_transition)
      for (const PlacementTable::Row& row : tr_rows.second)
        if (!row.used)
          throw std::runtime_error("ENSDF placement table row (" + tr_rows.first + ", " +
                                   row.energy + " keV) names no gamma; regenerate the table");
    if (n_pa234_e0_parent_branch &&
        (n_pa234_e0_parent_branch != 1 || n_pa234_e0_verified != 1))
      throw std::runtime_error(
          "Reviewed Pa234->U234 810.0-keV E0 override did not match exactly once");
    if (n_u234_e0_parent_branch &&
        (n_u234_e0_parent_branch != 1 || n_u234_e0_verified != 1))
      throw std::runtime_error(
          "Reviewed U234->Th230 634.9-keV E0 override did not match exactly once");
    if (n_eu152_weak_parent_branch &&
        (n_eu152_weak_parent_branch != 1 || n_eu152_weak_converted != 1))
      throw std::runtime_error(
          "Reviewed Eu152->Sm152 product-intensity correction did not match exactly once");
    if (n_u235_parent_branch &&
        (n_u235_parent_branch != 1 || n_intensity_fixed != 2 ||
         n_u235_alpha_feed_fixed != 1))
      throw std::runtime_error(
          "Reviewed U235->Th231 gamma (19.59, 64.35) and alpha/feed corrections "
          "did not each match exactly once");
    if (n_th234_parent_branch &&
        (n_th234_parent_branch != 1 || n_th234_gamma_normalized != 1))
      throw std::runtime_error(
          "Reviewed Th234->Pa234m gamma normalization did not match exactly once");
    if (n_u238_parent_branch &&
        (n_u238_parent_branch != 1 || n_u238_alpha_feed_fixed != 1))
      throw std::runtime_error(
          "Reviewed U238->Th234 alpha/feed correction did not match exactly once");

    check_comments_well_formed(&doc);

    std::ofstream out(out_path, std::ios::out | std::ios::binary);
    if (!out) { std::cerr << "Cannot open output.\n"; return 1; }
    rapidxml::print<char>(out, doc, 0);

    const double pct = n_gamma ? 100.0 * n_accepted / n_gamma : 0.0;
    long n_sel_ground = 0, n_sel_mass = 0, n_sel_half = 0, n_sel_drift = 0,
         n_sel_ordinal = 0, n_sel_none = 0, n_sel_nonordinal = 0;
    for (const auto& entry : ec_cache) {
      const G4ECData& ec = entry.second;
      switch (ec.selection_method) {
        case ParentBlockSelectionMethod::GroundExcitation: ++n_sel_ground; break;
        case ParentBlockSelectionMethod::MassExcitation: ++n_sel_mass; break;
        case ParentBlockSelectionMethod::HalfLife: ++n_sel_half; break;
        case ParentBlockSelectionMethod::SingleBlockHalfLifeDrift: ++n_sel_drift; break;
        case ParentBlockSelectionMethod::OrdinalFallback: ++n_sel_ordinal; break;
        case ParentBlockSelectionMethod::None: ++n_sel_none; break;
      }
      if (ec.loaded && ec.parent_block != ec.parent_isomer)
        ++n_sel_nonordinal;
    }
    std::printf("Enriched %ld transitions (%ld documented with miss comments):\n",
                n_trans, n_doc);
    std::printf("  gammas: %ld; accepted G4 matches: %ld (%.1f%%)\n",
                n_gamma, n_accepted, pct);
    std::printf("  ambiguous (2+ within tol): %ld; structure changed the pick: %ld; "
                "accepted via structure only: %ld\n",
                n_ambiguous, n_struct_changed, n_struct_used);
    std::printf("  records rejected by accepted-edge collisions: %ld\n",
                n_collision_rejected);
    std::printf("  ENSDF placements: %ld gammas with a row; matcher edge confirmed %ld, "
                "changed %ld, added %ld; vetoed %ld; dropped in edge collisions %ld\n",
                n_ensdf_rows, n_ensdf_confirmed, n_ensdf_changed, n_ensdf_added,
                n_ensdf_vetoed, n_ensdf_collision);
    std::printf("  reviewed unplaced records kept out of matching: %ld\n",
                n_reviewed_unplaced);
    std::printf("  coincidences scanned: %ld; got a2/a4: %ld\n", n_coinc, n_coinc_a2a4);
    std::printf("    measured (table): %ld; averaged over an unknown mixing sign: %ld\n",
                n_coinc_measured, n_coinc_sign_averaged);
    std::printf("  gammas with ICC written: %ld\n", n_icc);
    std::printf("  electronCapture shell fractions: %ld/%ld; exact fed levels: %ld; "
                "summary-only shell fallbacks: %ld; ambiguous Q matches suppressed: %ld\n",
                n_ec_shell, n_ec, n_ec_level, n_ec_summary, n_ec_q_ambiguous);
    std::printf("  positron exact fed levels: %ld/%ld; ambiguous Q matches suppressed: %ld\n",
                n_positron_level, n_positron, n_positron_q_ambiguous);
    std::printf("  relevant requested parent blocks missing: %ld transitions "
                "(%ld EC, %ld positron records)\n",
                n_parent_block_missing, n_ec_parent_missing, n_positron_parent_missing);
    std::printf("  relevant parent-state selection: ground-excitation=%ld "
                "mass-excitation=%ld half-life=%ld single-block-drift=%ld "
                "ordinal-fallback=%ld no-match=%ld; nonordinal blocks=%ld\n",
                n_sel_ground, n_sel_mass, n_sel_half, n_sel_drift, n_sel_ordinal,
                n_sel_none, n_sel_nonordinal);
    std::printf("  gammas with multipolarity written: %ld; verified E0: %ld (%ld from ENSDF "
                "pure-E0 placements)\n", n_mult, n_e0_verified, n_e0_ensdf);
    std::printf("  reviewed gamma-intensity corrections: %ld\n", n_intensity_fixed);
    std::printf("  reviewed Eu152 product-intensity conversions: %ld\n",
                n_eu152_weak_converted);
    std::printf("  reviewed U235 alpha/feed vector corrections: %ld\n",
                n_u235_alpha_feed_fixed);
    std::printf("  reviewed Th234 gamma-vector normalizations: %ld\n",
                n_th234_gamma_normalized);
    std::printf("  reviewed U238 alpha/feed vector corrections: %ld\n",
                n_u238_alpha_feed_fixed);
    std::printf("  exact alpha/beta-minus feed laws: %ld transitions, %ld level records; "
                "omitted: %ld\n",
                n_level_feed_transitions, n_level_feed_records,
                n_level_feed_omitted);
    for (const auto& reason : level_feed_omit_reasons)
      std::printf("    feed omitted %-38s %ld\n", reason.first.c_str(), reason.second);
    std::printf("Wrote %s\n", out_path.c_str());
  } catch (std::exception& e) {
    std::fprintf(stderr, "Error: %s\n", e.what());
    return 1;
  }
  return 0;
}
