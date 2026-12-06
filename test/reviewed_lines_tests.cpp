// Regression tests for individually reviewed decay lines (2026-10) that are not part of the U-235 / U-238 reviews;
// each value is checked against ENSDF and DDEP, see the commit messages.  Run once per delivered XML variant.
//
// Usage: reviewed_lines_tests <sandia.decay[.min|.nocoinc.min].xml>

#include "SandiaDecay.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void check(bool value, const std::string& message) {
  std::cout << (value ? "ok: " : "FAIL: ") << message << "\n";
  if (!value) ++g_failures;
}

bool near(double value, double expected, double rel_tol) {
  return std::fabs(value - expected) <= rel_tol * std::fabs(expected);
}

const SandiaDecay::Transition* find_transition(const SandiaDecay::SandiaDecayDataBase& db,
                                               const std::string& parent, const std::string& child,
                                               SandiaDecay::DecayMode mode) {
  const SandiaDecay::Nuclide* p = db.nuclide(parent);
  if (!p) return nullptr;
  for (const SandiaDecay::Transition* tr : p->decaysToChildren)
    if (tr->child && tr->child->symbol == child && tr->mode == mode)
      return tr;
  return nullptr;
}

// Sum of intensities of particles of `type` with energy in [lo_keV, hi_keV].
double sum_in(const SandiaDecay::Transition* tr, SandiaDecay::ProductType type, double lo_keV, double hi_keV,
              int* count = nullptr) {
  double s = 0.0;
  int n = 0;
  for (const SandiaDecay::RadParticle& p : tr->products)
    if (p.type == type && p.energy >= lo_keV && p.energy <= hi_keV) {
      s += p.intensity;
      ++n;
    }
  if (count) *count = n;
  return s;
}

// Probability that one decay of `from` eventually makes `to`: branch ratios multiplied along every decay path.
double reach_probability(const SandiaDecay::Nuclide* from, const std::string& to, int depth = 0) {
  if (!from || depth > 30) return 0.0;
  double p = 0.0;
  for (const SandiaDecay::Transition* tr : from->decaysToChildren)
    if (tr->child)
      p += tr->branchRatio * (tr->child->symbol == to ? 1.0 : reach_probability(tr->child, to, depth + 1));
  return p;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: " << argv[0] << " <sandia.decay.xml>\n";
    return 2;
  }
  const std::string file = argv[1];

  try {
    SandiaDecay::SandiaDecayDataBase db(file);

    // --- Sr-89 / Y-89m (2026-10-19): ENSDF NDS 114, 1 (2013) and DDEP (2004): 909 keV is emitted only by the
    //     Y-89m IT, 0.00956(6) per 100 Sr-89 decays; beta- to Y-89m 0.00964 %. ---
    const SandiaDecay::Transition* sr_gs = find_transition(db, "Sr89", "Y89", SandiaDecay::BetaDecay);
    const SandiaDecay::Transition* sr_m = find_transition(db, "Sr89", "Y89m", SandiaDecay::BetaDecay);
    const SandiaDecay::Transition* y_it = find_transition(db, "Y89m", "Y89", SandiaDecay::IsometricTransitionDecay);
    check(sr_gs && sr_m && y_it, "Sr89 -> Y89, Sr89 -> Y89m and Y89m -> Y89 transitions exist");
    if (sr_gs && sr_m && y_it) {
      int n = 0;
      check(sum_in(sr_gs, SandiaDecay::GammaParticle, 0.0, 1.0E6, &n) == 0.0 && n == 0,
            "Sr89 -> Y89 ground-state feed emits no gamma");
      check(sum_in(sr_m, SandiaDecay::GammaParticle, 0.0, 1.0E6, &n) == 0.0 && n == 0,
            "Sr89 -> Y89m feed emits no gamma");
      check(near(sr_m->branchRatio, 9.64E-05, 1e-6), "Sr89 -> Y89m branch ratio 9.64E-05");
      check(near(sum_in(y_it, SandiaDecay::GammaParticle, 908.9, 909.0, &n), 0.9916, 1e-6) && n == 1,
            "Y89m IT: 908.96 keV gamma 0.9916 per decay");

      // Full chain: per Sr-89 decay, with Y-89m (16 s) in secular equilibrium.
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideByActivity(db.nuclide("Sr89"), 1.0);
      double i909 = 0.0;
      for (const SandiaDecay::EnergyRatePair& g : mix.gammas(3600.0, SandiaDecay::NuclideMixture::OrderByEnergy, true))
        if (std::fabs(g.energy - 908.96) < 0.5) i909 += g.numPerSecond;
      i909 /= mix.activity(3600.0, db.nuclide("Sr89"));
      check(near(i909, 9.56E-05, 0.01), "Sr89 chain: 909 keV yield 9.56E-05 per Sr-89 decay (+-1 %), got "
                                            + std::to_string(i909));
    }

    // --- Hf-181 (2026-12-02): ENSDF NDS 106, 367 (2005), NuDat3, Laraweb: 133.02 keV 43.3 %, 482.18 keV 80.5 % and
    //     Ta K x-rays 31 % per decay.  A second branch, Hf181 -> Ta181m (br 0.993), duplicated Hf181 -> Ta181 (which
    //     already lists the 615.2 keV, 18 us level's de-excitation), so with Ta181m's IT the lines came out 2.2x. ---
    const SandiaDecay::Nuclide* hf181 = db.nuclide("Hf181");
    check(hf181 != nullptr, "Hf181 exists");
    if (hf181) {
      double br_sum = 0.0;
      bool feeds_ta181m = false;
      for (const SandiaDecay::Transition* tr : hf181->decaysToChildren) {
        br_sum += tr->branchRatio;
        feeds_ta181m = feeds_ta181m || (tr->child && tr->child->symbol == "Ta181m");
      }
      check(!feeds_ta181m, "Hf181 has no branch to Ta181m");
      check(near(br_sum, 1.0, 1e-9), "Hf181 branch ratios sum to 1, got " + std::to_string(br_sum));

      // Per Hf-181 decay at an age where any short-lived daughter would be in equilibrium.
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideByActivity(hf181, 1.0);
      const double age = 3600.0;
      const double act = mix.activity(age, hf181);
      double i133 = 0.0, i482 = 0.0, ta_k = 0.0;
      for (const SandiaDecay::EnergyRatePair& g : mix.gammas(age, SandiaDecay::NuclideMixture::OrderByEnergy, false)) {
        if (std::fabs(g.energy - 133.02) < 0.3) i133 += g.numPerSecond / act;
        if (std::fabs(g.energy - 482.18) < 0.3) i482 += g.numPerSecond / act;
      }
      for (const SandiaDecay::EnergyRatePair& x : mix.xrays(age, SandiaDecay::NuclideMixture::OrderByEnergy))
        if (x.energy > 55.0 && x.energy < 68.0) ta_k += x.numPerSecond / act;
      check(near(i133, 0.433, 0.02), "Hf181: 133.02 keV 0.433 per decay (+-2 %), got " + std::to_string(i133));
      check(near(i482, 0.805, 0.02), "Hf181: 482.18 keV 0.805 per decay (+-2 %), got " + std::to_string(i482));
      check(near(ta_k, 0.31, 0.05), "Hf181: Ta K x-rays 0.31 per decay (+-5 %), got " + std::to_string(ta_k));
    }

    // --- Gamma over-counts (2026-12-02): per parent decay, with daughters grown in for `age` seconds, against ENSDF
    //     (ensdf_261105) and NuDat3 / ENDF/B-VIII.0.  Each line was double counted (or worse) before: a branch ratio
    //     that took the whole decay mode, a duplicate record from the 2019 import (same transition, or copied into
    //     the branch to a daughter isomer), a spectrum on a relative scale, or another nuclide's line.  Revised
    //     2026-12-04 after review: lines split between isomer branches stay whole (Cd-102), records already per
    //     decay in a relative-scale spectrum are not rescaled (Al-30, W-187), Ta-177 follows current ENSDF.
    //     Revised 2026-12-05 after a second review: K-46's second ENSDF data set, In-131m2's older copy branch, and
    //     copies whose energy text differs (Pa-231 19 keV, Cf-247, Kr-76, Sb-129, Dy-155).  Revised 2026-12-05
    //     after a third review: Cf-247 42.0 / 29.9 keV photon yields (they held gamma+ce totals), K-46 adopted
    //     energies, Ce-148's unfed Pr-148m branch.  Cf-247 then reviewed in full: all lines on the current ENSDF
    //     normalization, EC records, one alpha mode, Bk L x-rays.  Fourth review: copies in a second isomer branch
    //     (Pt-187, Xe-120) or one transition (Nd-133, At-205), Bi-203's annihilation record, I-133m and Eu-150 to
    //     ENSDF, Sb-129m's spurious second B- branch; Am-241's nine alpha records listed twice.  Fifth review:
    //     Br-76 3045 / 3370 / 1060 / 1158.2 keV to the ENSDF energies (they had been matched to other ENSDF lines);
    //     coincidences of a line ENSDF also places uncertainly, with no measured intensity, follow only the measured
    //     placement (At-205 384.61, Ir-188 1307.64 keV); Bi-203's phantom EC branch to Pb-203m2 removed; La-132's
    //     816.6 keV (no RI in its decay data set) takes its Adopted Levels share in coincidences. ---
    struct LinePin {
      const char* parent;
      double age_s, energy_keV, expected, rel_tol;
      const char* note;
      double window_keV = 0.3;  // lines within +- this of energy_keV are summed
    };
    const LinePin pins[] = {
      {"Hg197m", 60.0, 279.01, 0.0610, 0.03, "via Au-197m; EC branch 0.086, was 1 (was 0.706)"},
      {"Zr97", 3600.0, 743.36, 0.9309, 0.02, "Nb-97m IT only; Nb-97 also listed it at 1.0 (was 1.371)"},
      {"Nb97", 1.0, 743.36, 0.0, 0.0, "the Nb-97m IT line is not a Nb-97 B- line (was 1.0)"},
      {"Nb97", 1.0, 657.94, 0.9823, 0.02, "unchanged"},
      {"Ag105", 1.0, 344.52, 0.414, 0.03, "duplicate record (was 0.828)"},
      {"W187", 1.0, 685.81, 0.332, 0.03, "relative scale (was 1.0)"},
      {"W187", 1.0, 479.53, 0.266, 0.03, "relative scale (was 0.80)"},
      {"Sn126", 1.0, 87.57, 0.370, 0.03, "copy in the Sb-126m branch (was 0.492)"},
      {"Pa231", 1.0, 27.36, 0.103, 0.05, "duplicate record (was 0.206)"},
      {"U239", 1.0, 43.53, 0.0407, 0.10, "near-duplicate record, ENSDF 0.044 (was 0.081)"},
      {"Lu172", 1.0, 203.43, 0.0502, 0.03, "near-duplicate record (was 0.100)"},
      {"Hf172", 1.0, 23.93, 0.2034, 0.03, "near-duplicate record (was 0.410)"},
      {"Tb161", 1.0, 57.19, 0.0179, 0.05, "duplicate record (was 0.036)"},
      {"Bi205", 60.0, 703.45, 0.311, 0.03, "duplicate record (was 0.599); Pb-205m 703.2 keV kept out", 0.15},
      {"Bi205", 60.0, 987.66, 0.161, 0.03, "with Pb-205m IT, stored at relative scale (was 0.323)"},
      {"Sb116m", 1.0, 407.35, 0.388, 0.03, "stored as 1.0"},
      {"Sb116m", 1.0, 99.80, 0.283, 0.03, "stored as 1.0"},
      {"Ta177", 1.0, 112.95, 0.1155, 0.03, "spectrum x1.93 high (was 0.223); current ENSDF, ENDF/B-VIII.0 0.072"},
      {"Sn119m", 1.0, 25.27, 0.0, 0.0, "the Sn K-alpha1 x-ray was also stored as a gamma (was 0.143)"},
      {"Sn119m", 1.0, 23.87, 0.165, 0.03, "unchanged"},
      {"La132", 1.0, 464.55, 0.760, 0.03, "unchanged"},
      {"Cd102", 1.0, 675.65, 0.042, 0.03, "split between the Ag-102m and Ag-102 branches; both halves kept"},
      {"Cd102", 1.0, 120.47, 0.0276, 0.03, "split between the Ag-102m and Ag-102 branches; both halves kept"},
      {"Ag111m", 1.0, 245.4, 0.00528, 0.03, "B- branch 0.007, lines were per parent decay"},
      {"Al30", 1.0, 2235.23, 0.650, 0.03, "relative scale (was 1.0)"},
      {"Al30", 1.0, 4809.93, 0.0213, 0.05, "already per decay, not rescaled"},
      {"W187", 1.0, 582.0, 0.00109, 0.05, "already per decay, not rescaled (ENSDF 0.00131; /3.01 gives 0.00036)"},
      {"Sm140", 1.0, 225.4, 0.098, 0.03, "lines per parent decay kept across the branch-ratio fix"},
      {"Au191", 1.0, 586.44, 0.150, 0.08, "lines per parent decay kept (ENDF 0.150, ENSDF 0.140)"},
      {"Te133m", 1.0e-4, 912.67, 0.4425, 0.05, "lines per parent decay kept across the branch-ratio fix (at 1e-4 s, so "
                                             "I-133m's IT line, now at its ENSDF 912.671 keV, has not grown in)"},
      {"Ta170", 1.0, 987.5, 0.106, 0.15, "ENSDF doublet 987.04 + 988.04 keV, both records kept (ENDF 0.092)", 1.2},
      {"Ba124", 1.0, 397.8, 0.00235, 0.03, "the record with the ENSDF value kept (was 0.00355)"},
      {"Sr83", 1.0, 944.56, 0.00117, 0.20, "one of three copies kept (was 0.00414)"},
      {"Eu152", 1.0, 440.9, 0.000133, 0.05, "441.1 keV copy of the line total removed (was 0.000267)", 0.4},
      {"Pb205m", 1.0e-4, 1013.7, 0.00407, 0.05, "weak line off the relative scale (was 0.015)"},
      {"K46", 1.0, 1346.0, 1.0, 0.03, "data set #2's 1347 keV copy removed (was 1.9); adopted energy (was 1345)"},
      {"K46", 1.0, 2274.0, 0.051, 0.03, "data set #2's 2274 keV copy removed (was 0.132); adopted energy (was 2285)"},
      {"K46", 1.0, 1228.7, 0.064, 0.03, "adopted energy (was 1235)"},
      {"In131m2", 1.0e-4, 284.6, 0.36, 0.03, "older copy branch to Sn-131m removed (was 0.806)", 0.4},
      {"Pa231", 1.0, 19.0, 0.00374, 0.03, "copy written 19.00 removed (was 0.00748; DDEP 0.0037)", 0.1},
      {"Cf247", 1.0, 42.0, 0.001809, 0.01, "ENSDF photons; 0.198 was gamma+ce, and a copy doubled it (was 0.396)", 0.2},
      {"Cf247", 1.0, 29.9, 0.002401, 0.01, "ENSDF photons (was 0.88, the gamma+ce total)", 0.2},
      {"Cf247", 1.0, 294.1, 0.01019, 0.01, "ENSDF NR 0.0104, IAEA 1.02 % (was 0.0098, the older NR 0.0100)"},
      {"Cf247", 1.0, 447.8, 0.005718, 0.01, "ENSDF NR 0.0104, IAEA 0.57 % (was 0.0055)"},
      {"Cf247", 1.0, 417.9, 0.003535, 0.01, "multiply placed, counted once, IAEA 0.35 % (was 0.0068)"},
      {"Cf247", 1.0, 407.0, 0.001975, 0.01, "ENSDF NR 0.0104, IAEA 0.20 % (was 0.0019)"},
      {"Ce148", 1.0e-4, 187.9, 0.0154, 0.05, "unfed Pr-148m branch removed (was 0.031)", 0.3},
      {"Kr76", 1.0, 582.5, 0.0114, 0.03, "unplaced copy removed (was 0.0225; ENSDF 0.0102, ENDF 0.0113)"},
      {"Sb129", 1.0, 876.2, 0.026, 0.03, "copy written 876.20 removed (was 0.0517)"},
      {"Dy155", 1.0, 743.9, 0.001368, 0.03, "copy on a placement ENSDF gives no photon removed (was 0.00274)", 0.1},
      {"Pt187", 1.0, 480.5, 0.0107, 0.03, "Ir-187m branch copy of 480.41 keV removed (was 0.0221)"},
      {"Pt187", 1.0, 511.7, 0.01328, 0.02, "Ir-187m branch copy removed (was 0.0142)", 0.1},
      {"Xe120", 1.0, 317.2, 0.002024, 0.02, "I-120m branch copy removed (was 0.00405)", 0.1},
      {"Nd133", 1.0, 629.5, 0.007378, 0.02, "unplaced 629.6 keV copy removed (was 0.0148)"},
      {"At205", 1.0, 384.61, 0.01752, 0.02, "second record removed, ENDF value kept (was 0.0400)", 0.2},
      {"Bi203", 1.0, 511.0, 0.0, 0.0, "annihilation stored as a gamma removed (was 0.0031)", 0.2},
      {"I133m", 1.0e-4, 74.05, 0.0407, 0.01, "ENSDF (was 73 keV 0.038)", 0.1},
      {"I133m", 1.0e-4, 647.51, 0.9957, 0.005, "ENSDF (was 647 keV 1.0)", 0.1},
      {"I133m", 1.0e-4, 912.671, 0.9981, 0.005, "ENSDF (was 912 keV 1.0)", 0.1},
      {"Eu150", 1.0, 1045.873, 0.00904, 0.01, "ENSDF I 9.5 for both placements together (was 0.00088)", 0.1},
      {"Eu150", 1.0, 464.11, 0.004568, 0.01, "ENSDF 4.0 + 0.8 from two levels (was 0.0020)", 0.1},
      {"Br76", 1.0, 3045.51, 0.000222, 0.01, "ENSDF energy (was 3045, ENDF)", 0.2},
      {"Br76", 1.0, 3371.00, 0.000888, 0.01, "ENSDF energy (was 3370, ENDF)", 0.2},
      {"Br76", 1.0, 3045.0, 0.0, 0.0, "no line left at ENDF's 3045 keV", 0.2},
      {"Br76", 1.0, 3370.0, 0.0, 0.0, "no line left at ENDF's 3370 keV", 0.2},
      {"Br76", 1.0, 1060.87, 0.000444, 0.01, "ENSDF 1060.87 keV 4.21e-4 (was 1060, matched to 1060.51 keV 4.5e-5)", 0.2},
      {"Br76", 1.0, 1158.68, 0.00148, 0.01, "ENSDF 1158.68 keV 1.54e-3 (was 1158.2, matched to 1158.27 keV 3.1e-4)", 0.2},
      {"Bi203", 3600.0, 838.5, 0.0, 0.0, "Pb-203m2 IT line: Bi-203 does not feed Pb-203m2 (was 0.086)"},
      {"Bi203", 3600.0, 381.7, 0.0129, 0.02, "copy in the Pb-203m2 branch gone; IAEA 0.0128 (was 0.0140)"},
      {"Bi203", 3600.0, 498.5, 0.0066, 0.02, "copy in the Pb-203m2 branch gone; IAEA 0.0065 (was 0.00717)"},
      {"Br76", 1.0, 1060.0, 0.0, 0.0, "no line left at 1060 keV", 0.2},
      {"Br76", 1.0, 1158.2, 0.0, 0.0, "no line left at 1158.2 keV", 0.2},
    };
    for (const LinePin& pin : pins) {
      const SandiaDecay::Nuclide* nuc = db.nuclide(pin.parent);
      check(nuc != nullptr, std::string(pin.parent) + " exists");
      if (!nuc) continue;
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideByActivity(nuc, 1.0);
      double y = 0.0;
      for (const SandiaDecay::EnergyRatePair& g : mix.gammas(pin.age_s, SandiaDecay::NuclideMixture::OrderByEnergy, false))
        if (std::fabs(g.energy - pin.energy_keV) <= pin.window_keV) y += g.numPerSecond;
      y /= mix.activity(pin.age_s, nuc);
      const bool ok = (pin.expected == 0.0) ? (y < 1.0E-6) : near(y, pin.expected, pin.rel_tol);
      check(ok, std::string(pin.parent) + " " + std::to_string(pin.energy_keV) + " keV: expected "
                  + std::to_string(pin.expected) + " per decay, got " + std::to_string(y) + " (" + pin.note + ")");
    }

    // La-132 carried 201 relative-scale records next to its normalized lines (about 20 photons per decay).
    const SandiaDecay::Transition* la132 = find_transition(db, "La132", "Ba132", SandiaDecay::ElectronCaptureDecay);
    check(la132 != nullptr, "La132 -> Ba132 exists");
    if (la132) {
      const double tot = la132->branchRatio * sum_in(la132, SandiaDecay::GammaParticle, 15.0, 1.0E4);
      check(tot > 1.7 && tot < 2.1, "La132: total gamma yield ~1.9 per decay (ENDF 1.90), got " + std::to_string(tot));
    }

    // Every parent whose branch ratios were fixed on 2026-12-02 (a decay mode split by child isomer, a mode that
    // took the whole decay, a phantom or copy branch): the branch ratios over all its decay modes sum to one.
    const char* br_parents[] = {"Hg197m", "Pt197m", "Pb197m", "Ag102m", "Ag111m", "Au191", "Pt187", "Bi203",
                                "Sn129m", "At205", "Am244", "W178", "Nd133", "Bi200", "Yb161", "Mn58m", "Te133m",
                                "Sm140", "Xe120", "Tb153", "Hf182m", "Eu150m", "Cf243", "Ag106", "Ag104m",
                                "In131m2", "Ce148", "Nd152", "I133m2", "Sb129m2", "Ir187m", "Cf247", "Sb129m"};
    for (const char* sym : br_parents) {
      const SandiaDecay::Nuclide* nuc = db.nuclide(sym);
      check(nuc != nullptr, std::string(sym) + " exists");
      if (!nuc) continue;
      double sum = 0.0;
      for (const SandiaDecay::Transition* tr : nuc->decaysToChildren)
        sum += tr->branchRatio;
      check(sum <= 1.0 + 2.0E-3 && sum >= 1.0 - 2.0E-3, std::string(sym) + ": branch ratios sum to 1, got "
                                                          + std::to_string(sum));
    }

    // Particle records per parent decay (sum over transitions of branchRatio x intensity) where the branch ratios
    // changed: they are conditional on their transition, so they follow the mode fractions (2026-12-04; Ag-102m's
    // positrons, and so its 511 keV annihilation line, had dropped to half).  Since 2026-12-05 the positrons per parent
    // decay are kept across a branch-ratio fix (the EC records take up the difference), as the gammas are.
    struct ParticlePin {
      const char* parent;
      SandiaDecay::ProductType type, type2;
      double expected, rel_tol;
      const char* note;
    };
    using PT = SandiaDecay::ProductType;
    const ParticlePin ppins[] = {
      {"Ag102m", PT::PositronParticle, PT::PositronParticle, 0.356, 0.01, "IAEA 0.356"},
      {"Ag106", PT::PositronParticle, PT::PositronParticle, 0.591, 0.01, "IAEA 0.591"},
      {"Au191", PT::PositronParticle, PT::PositronParticle, 0.00266, 0.03, "kept (IAEA 0.00279, ENDF 0.00254)"},
      {"Au191", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.01, "EC+B+ 100 % (was 1.14)"},
      {"Pt187", PT::PositronParticle, PT::PositronParticle, 0.0601, 0.02, "IAEA 0.0601"},
      {"Pt187", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.002, "EC+B+ 100 % (1.043 on 2026-12-05)"},
      {"Xe120", PT::PositronParticle, PT::PositronParticle, 0.0338, 0.02, "IAEA 0.0338"},
      {"Xe120", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.002, "EC+B+ 100 % (1.024 on 2026-12-05)"},
      {"Ag106", PT::PositronParticle, PT::CaptureElectronParticle, 0.99, 0.002, "EC+B+ 99 %"},
      {"Bi203", PT::PositronParticle, PT::PositronParticle, 0.00295, 0.01, "ENSDF, IAEA 0.00295 (was 0.00273)"},
      {"Bi203", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.002, "EC+B+ 100 % (was 1.06)"},
      {"Nd133", PT::PositronParticle, PT::PositronParticle, 0.754, 0.01,
       "ENSDF normalized: IB + IE = 125.7 %, IAEA shows the raw 0.948 (was 1.17)"},
      {"Nd133", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.002, "EC+B+ 100 % (was 1.57)"},
      {"At205", PT::PositronParticle, PT::PositronParticle, 0.0751, 0.01, "ENSDF IB x BR, IAEA 0.0757 (was 0.0987)"},
      {"Ce148", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002, "B- 100 % (was 1.68)"},
      {"Nd152", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002, "B- 100 % (was 1.63)"},
      {"Bi200", PT::PositronParticle, PT::CaptureElectronParticle, 1.0, 0.01, "EC+B+ 100 % (was 1.29)"},
      {"In131m2", PT::BetaParticle, PT::BetaParticle, 1.0, 0.01, "B- 100 % (was 2.2)"},
      {"Ag102m", PT::PositronParticle, PT::CaptureElectronParticle, 0.51, 0.002, "EC+B+ 51 %"},
      {"Hg197m", PT::CaptureElectronParticle, PT::CaptureElectronParticle, 0.086, 0.03, "EC 8.6 %"},
      {"Pt197m", PT::BetaParticle, PT::BetaParticle, 0.033, 0.03, "B- 3.3 %"},
      {"Pb197m", PT::PositronParticle, PT::PositronParticle, 0.0218, 0.05, "IAEA, ENDF 0.0218"},
      {"Pb197m", PT::PositronParticle, PT::CaptureElectronParticle, 0.81, 0.03, "EC+B+ 81 %"},
      {"Eu150m", PT::BetaParticle, PT::BetaParticle, 0.89, 0.03, "B- 89 %"},
      {"Hf182m", PT::BetaParticle, PT::BetaParticle, 0.54, 0.03, "B- 54 %"},
      {"Sn129m", PT::BetaParticle, PT::BetaParticle, 1.0, 0.03, "B- 100 % (was 1.54)"},
      {"Te133m", PT::BetaParticle, PT::BetaParticle, 0.835, 0.03, "B- 83.5 % (was 1.47)"},
      {"At205", PT::PositronParticle, PT::CaptureElectronParticle, 0.90, 0.03, "EC+B+ 90 %"},
      {"Mn58m", PT::BetaParticle, PT::BetaParticle, 0.90, 0.03, "B- 90 %"},
      {"Cf247", PT::CaptureElectronParticle, PT::CaptureElectronParticle, 0.99965, 0.0005,
       "ENSDF IE x NB per EC decay (was 1.003)"},
      {"Cf247", PT::AlphaParticle, PT::AlphaParticle, 0.00035, 0.002, "one alpha mode, 0.035 % (was 0.0007)"},
      {"Am241", PT::AlphaParticle, PT::AlphaParticle, 0.998, 0.002,
       "nine alpha records were listed twice (was 1.995); ENSDF 100 %"},
      // Particle records listed twice in one transition (2026-12-05; scratch manual_plan.py PDUP): the second copy
      // removed, so the kind sums to about one per decay of the branch again.
      {"At216m", PT::AlphaParticle, PT::AlphaParticle, 1.0, 0.002, "one record listed twice (was 2); ENSDF 1"},
      {"Ac225", PT::AlphaParticle, PT::AlphaParticle, 0.99805, 0.002,
       "13 records listed twice (was 1.988); ENSDF 0.998"},
      {"At216", PT::AlphaParticle, PT::AlphaParticle, 1.00445, 0.002,
       "one record listed twice (was 1.979); ENSDF 1.013"},
      {"At198", PT::AlphaParticle, PT::AlphaParticle, 0.973298, 0.002,
       "one record listed twice (was 1.943) x branch 0.97; ENSDF 1.002"},
      {"Po196", PT::AlphaParticle, PT::AlphaParticle, 0.94, 0.002,
       "one record listed twice (was 1.88) x branch 0.94; ENSDF 1"},
      {"Po194", PT::AlphaParticle, PT::AlphaParticle, 0.929535, 0.002,
       "one record listed twice (was 1.857) x branch 0.93; ENSDF 0.9995"},
      {"Ac214", PT::AlphaParticle, PT::AlphaParticle, 0.93, 0.002,
       "two records listed twice (was 1.823) x branch 0.93; ENSDF 0.9841"},
      {"Bi189m", PT::AlphaParticle, PT::AlphaParticle, 0.83, 0.002,
       "one record listed twice (was 1.56) x branch 0.83; ENSDF 1"},
      {"Pu238", PT::AlphaParticle, PT::AlphaParticle, 0.999981, 0.002, "one record listed twice (was 1.709); ENSDF 1"},
      {"Er153", PT::AlphaParticle, PT::AlphaParticle, 0.53, 0.002,
       "one record listed twice (was 1.06) x branch 0.53; ENSDF 1"},
      {"Ac216m", PT::AlphaParticle, PT::AlphaParticle, 1.0, 0.002, "one record listed twice (was 1.462); ENSDF 1"},
      {"Ra221", PT::AlphaParticle, PT::AlphaParticle, 1.0425, 0.002,
       "two records listed twice (was 1.377); ENSDF 1.012"},
      {"Pa233", PT::BetaParticle, PT::BetaParticle, 1.0176, 0.002, "six records listed twice (was 2.035); ENSDF 1.019"},
      {"Pa235", PT::BetaParticle, PT::BetaParticle, 1.0004, 0.002, "two records listed twice (was 2); ENSDF 1"},
      {"Th235", PT::BetaParticle, PT::BetaParticle, 0.997, 0.002, "one record listed twice (was 1.927); ENSDF 0.997"},
      {"Es255", PT::BetaParticle, PT::BetaParticle, 0.92, 0.002,
       "one record listed twice (was 1.84) x branch 0.92; ENSDF 1"},
      {"Np242", PT::BetaParticle, PT::BetaParticle, 0.9977, 0.002,
       "one record listed twice (was 1.828); ENSDF lists its 88 % twice"},
      {"Dy165", PT::BetaParticle, PT::BetaParticle, 1.0033, 0.002, "one record listed twice (was 1.833); ENSDF 1.001"},
      {"Ag120", PT::BetaParticle, PT::BetaParticle, 0.8, 0.002,
       "three records listed twice (was 1.6); ENSDF 80 %, three levels"},
      {"Rh108", PT::BetaParticle, PT::BetaParticle, 1.003, 0.002, "two records listed twice (was 1.793); ENSDF 1.003"},
      {"Bi214", PT::BetaParticle, PT::BetaParticle, 0.998587, 0.002,
       "12 records listed twice (was 1.765) x branch 0.9998; ENSDF 1"},
      {"Au203", PT::BetaParticle, PT::BetaParticle, 0.997, 0.002, "one record listed twice (was 1.717); ENSDF 0.995"},
      {"In122", PT::BetaParticle, PT::BetaParticle, 0.9965, 0.002, "one record listed twice (was 1.686); ENSDF 0.9965"},
      {"Cl42", PT::BetaParticle, PT::BetaParticle, 0.62, 0.002,
       "three records listed twice (was 1.24); ENSDF 62 %, three levels"},
      {"Rb90", PT::BetaParticle, PT::BetaParticle, 1.00257, 0.002,
       "three records listed twice (was 1.62); ENSDF 1.003"},
      {"Pr146", PT::BetaParticle, PT::BetaParticle, 1.008, 0.002,
       "seven records listed twice (was 1.612); ENSDF 1.049"},
      {"Sr95", PT::BetaParticle, PT::BetaParticle, 0.99584, 0.002, "one record listed twice (was 1.553); ENSDF 0.9958"},
      {"Eu157", PT::BetaParticle, PT::BetaParticle, 1.01, 0.002, "one record listed twice (was 1.49); ENSDF 1.02"},
      {"Er175", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002,
       "one record listed twice (was 1.35); ENSDF gives no feedings"},
      {"Tc103", PT::BetaParticle, PT::BetaParticle, 1.00945, 0.002, "one record listed twice (was 1.349); ENSDF 1.009"},
      {"Sr99", PT::BetaParticle, PT::BetaParticle, 0.9943, 0.002,
       "three records listed twice (was 1.311); ENSDF 0.9943"},
      {"Se83m", PT::BetaParticle, PT::BetaParticle, 1.01309, 0.002, "one record listed twice (was 1.323); ENSDF 1.014"},
      {"F23", PT::BetaParticle, PT::BetaParticle, 1.099, 0.002, "one record listed twice (was 1.399); ENSDF 1.114"},
      {"Ba143", PT::BetaParticle, PT::BetaParticle, 1.0207, 0.002, "11 records listed twice (was 1.27); ENSDF 1.021"},
      {"La144", PT::BetaParticle, PT::BetaParticle, 1.0089, 0.002,
       "three records listed twice (was 1.238); ENSDF 1.009"},
      {"Fr227", PT::BetaParticle, PT::BetaParticle, 1.0075, 0.002, "one record listed twice (was 1.208); ENSDF 0.9818"},
      {"Pa237", PT::BetaParticle, PT::BetaParticle, 1.0005, 0.002, "one record listed twice (was 1.191); ENSDF 1"},
      {"Y98", PT::BetaParticle, PT::BetaParticle, 1.009, 0.002, "one record listed twice (was 1.189); ENSDF 1.047"},
      {"Sb130", PT::BetaParticle, PT::BetaParticle, 0.961, 0.002, "one record listed twice (was 1.141); ENSDF 0.961"},
      {"Ho172", PT::BetaParticle, PT::BetaParticle, 0.8, 0.002, "one record listed twice (was 0.95); ENSDF 80 %"},
      {"Pu245", PT::BetaParticle, PT::BetaParticle, 1.0037, 0.002, "one record listed twice (was 1.124); ENSDF 0.969"},
      {"Zr103", PT::BetaParticle, PT::BetaParticle, 0.1, 0.002,
       "one record listed twice (was 0.2); ENSDF 10 %, ground state only"},
      {"Pb214", PT::BetaParticle, PT::BetaParticle, 1.01405, 0.002, "one record listed twice (was 1.077); ENSDF 1.001"},
      {"Co60", PT::BetaParticle, PT::BetaParticle, 1.0, 2e-4, "one record listed twice (was 1.0012); ENSDF 1"},
      {"Cs134", PT::BetaParticle, PT::BetaParticle, 1.00009, 2e-4, "one record listed twice (was 1.0008); ENSDF 1"},
      // Records listed twice in an older evaluation (2026-12-05; manual_plan.py PFIX): rebuilt from the ENSDF data
      // set, a sum over one brought to one (upper limits fill only the room the measured feedings leave below one, as
      // Ba-146; measured feedings over 1.03 scaled, as V-54 and Pr-149); Hs-265 and Hs-265m only lose the copy.
      {"Pa222", PT::AlphaParticle, PT::AlphaParticle, 1.01, 0.002, "rebuilt from ENSDF (was 1, copies); ENSDF 1.01"},
      {"Db258", PT::AlphaParticle, PT::AlphaParticle, 0.67, 0.002,
       "rebuilt from ENSDF (was 0.328: 9166 keV, 59 %, missing) x branch 0.67"},
      {"Pb183m", PT::AlphaParticle, PT::AlphaParticle, 1.001, 0.002,
       "rebuilt from ENSDF (was 1.226: copy, 6786 keV 20 %); ENSDF 1.001"},
      {"Hs265", PT::AlphaParticle, PT::AlphaParticle, 0.9, 0.002, "one record listed twice (was 1.8); no ENSDF I"},
      {"Hs265m", PT::AlphaParticle, PT::AlphaParticle, 0.63, 0.002, "one record listed twice (was 1.26); no ENSDF I"},
      {"Cl41", PT::BetaParticle, PT::BetaParticle, 0.9, 0.002, "rebuilt from ENSDF (was 1.6); ENSDF 90 %"},
      {"Ba146", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002,
       "rebuilt from ENSDF (was 1.192); ENSDF 1.099, its ten limits scaled to one"},
      {"Pr149", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002, "rebuilt from ENSDF (was 1.245); ENSDF 1.054 scaled"},
      {"Se83", PT::BetaParticle, PT::BetaParticle, 1.0243, 0.002,
       "rebuilt from ENSDF (was 1.192); ENSDF 1.025, its 0.0005 limit set to 0"},
      {"Ce146", PT::BetaParticle, PT::BetaParticle, 1.02689, 0.002, "rebuilt from ENSDF (was 1.169); ENSDF 1.027"},
      {"V54", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002, "rebuilt from ENSDF (was 1.102); ENSDF 1.135 scaled"},
      // More records listed twice (third pass, after review): PDUP rows not pinned before.
      {"Cf251", PT::AlphaParticle, PT::AlphaParticle, 1.0187, 0.002,
       "one record listed twice (was 1.045); ENSDF 1.019"},
      {"Cf249", PT::AlphaParticle, PT::AlphaParticle, 0.997839, 0.002, "two records listed twice (was 1.036); ENSDF 1"},
      {"Cm243", PT::AlphaParticle, PT::AlphaParticle, 1.00364, 0.002,
       "one record listed twice (was 1.019) x branch 0.9971; ENSDF 1.007"},
      {"At210", PT::AlphaParticle, PT::AlphaParticle, 0.00175018, 0.002,
       "one record listed twice (was 0.002284) x branch 0.00175; ENSDF 1"},
      {"Bk245", PT::AlphaParticle, PT::AlphaParticle, 0.00120036, 0.002,
       "three records listed twice (was 0.001584) x branch 0.0012; ENSDF 1"},
      {"Bk249", PT::AlphaParticle, PT::AlphaParticle, 1.4384e-05, 0.002,
       "one record listed twice (was 1.508e-05) x branch 1.45e-05; ENSDF 1"},
      {"U231", PT::AlphaParticle, PT::AlphaParticle, 4.096e-05, 0.002,
       "one record listed twice (was 4.124e-05) x branch 4e-05; ENSDF 1.023"},
      {"Np239", PT::BetaParticle, PT::BetaParticle, 0.976231, 0.002,
       "one record listed twice (was 0.9962); ENSDF 0.9973"},
      {"Pu246", PT::BetaParticle, PT::BetaParticle, 1.04, 0.002, "one record listed twice (was 1.06); ENSDF 1.01"},
      {"Br82", PT::BetaParticle, PT::BetaParticle, 1.01689, 0.002,
       "two records listed twice (was 1.033), the copy without 1u kept; ENSDF 1.03"},
      {"Tc105", PT::BetaParticle, PT::BetaParticle, 1.0505, 0.002, "one record listed twice (was 1.141); ENSDF 1.061"},
      {"Sb130m", PT::BetaParticle, PT::BetaParticle, 0.919, 0.002, "two records listed twice (was 1.009); ENSDF 0.919"},
      {"Ac233", PT::BetaParticle, PT::BetaParticle, 1, 0.002, "one record listed twice (was 1.05); ENSDF 1"},
      {"Er171", PT::BetaParticle, PT::BetaParticle, 1.00106, 0.002, "one record listed twice (was 1.024); ENSDF 0.997"},
      {"Bk250", PT::BetaParticle, PT::BetaParticle, 1.00119, 0.002,
       "two records listed twice (was 1.099); ENSDF 1.001"},
      {"Ir186", PT::PositronParticle, PT::PositronParticle, 0.053158, 0.002,
       "one record listed twice (was 0.06316); ENSDF 0.05208"},
      {"Tb151", PT::PositronParticle, PT::PositronParticle, 0.0113839, 0.002,
       "one record listed twice (was 0.01338); ENSDF 0.01138"},
      // Older evaluations with groups listed twice (third pass): rebuilt from ENSDF (manual_plan.py PFIX3).
      {"Ac232", PT::BetaParticle, PT::BetaParticle, 1.006, 0.002, "rebuilt from ENSDF (was 1.156); ENSDF 1.006"},
      {"Au200", PT::BetaParticle, PT::BetaParticle, 1.00162, 0.002, "rebuilt from ENSDF (was 1.792); ENSDF 1.002"},
      {"Au202", PT::BetaParticle, PT::BetaParticle, 1.00661, 0.002, "rebuilt from ENSDF (was 1.912); ENSDF 1.007"},
      {"Ba147", PT::BetaParticle, PT::BetaParticle, 0.9979, 0.002, "rebuilt from ENSDF (was 1.358); ENSDF 0.9979"},
      {"Bi218", PT::BetaParticle, PT::BetaParticle, 1, 0.002,
       "rebuilt from ENSDF (was 1.92); ENSDF 1.032, its two limits scaled to one"},
      {"Ca47", PT::BetaParticle, PT::BetaParticle, 1.00037, 0.002, "rebuilt from ENSDF (was 1.191); ENSDF 1"},
      {"Fr228", PT::BetaParticle, PT::BetaParticle, 0.9893, 0.002, "rebuilt from ENSDF (was 1.114); ENSDF 0.9893"},
      {"In122m", PT::BetaParticle, PT::BetaParticle, 0.9677, 0.002, "rebuilt from ENSDF (was 1.084); ENSDF 0.9677"},
      {"La143", PT::BetaParticle, PT::BetaParticle, 0.9975, 0.002, "rebuilt from ENSDF (was 2.159); ENSDF 0.9975"},
      {"La147", PT::BetaParticle, PT::BetaParticle, 1.004, 0.002, "rebuilt from ENSDF (was 1.582); ENSDF 1.004"},
      {"Nd155", PT::BetaParticle, PT::BetaParticle, 0.99526, 0.002, "rebuilt from ENSDF (was 1.272); ENSDF 0.9953"},
      {"Pa236", PT::BetaParticle, PT::BetaParticle, 1.0061, 0.002, "rebuilt from ENSDF (was 1.113); ENSDF 1.006"},
      {"Rb90m", PT::BetaParticle, PT::BetaParticle, 0.969106, 0.002,
       "rebuilt from ENSDF (was 1.154) x branch 0.974; ENSDF 0.995"},
      {"Rn221", PT::BetaParticle, PT::BetaParticle, 0.788599, 0.002,
       "rebuilt from ENSDF (was 0.8686) x branch 0.78; ENSDF 1.011"},
      {"Ru108", PT::BetaParticle, PT::BetaParticle, 1, 0.002,
       "rebuilt from ENSDF (was 1.74); ENSDF 1.1, its limit scaled to one"},
      {"Ru112", PT::BetaParticle, PT::BetaParticle, 1, 0.002, "rebuilt from ENSDF (was 1.153); ENSDF 1"},
      {"At212", PT::AlphaParticle, PT::AlphaParticle, 0.99993, 0.002, "rebuilt from ENSDF (was 1.982); ENSDF 0.9999"},
      {"Bh261", PT::AlphaParticle, PT::AlphaParticle, 0.38, 0.002,
       "rebuilt from ENSDF (was 0.684) x branch 0.38; ENSDF 1"},
      {"Es255", PT::AlphaParticle, PT::AlphaParticle, 0.08, 0.002,
       "rebuilt from ENSDF (was 0.1502) x branch 0.08; ENSDF 1"},
      {"Po205", PT::AlphaParticle, PT::AlphaParticle, 0.0004, 0.002,
       "rebuilt from ENSDF (was 0.0008) x branch 0.0004; ENSDF 1"},
      {"U225", PT::AlphaParticle, PT::AlphaParticle, 1, 0.002, "rebuilt from ENSDF (was 1.73); ENSDF 1"},
      {"U233", PT::AlphaParticle, PT::AlphaParticle, 1.00217, 0.002, "rebuilt from ENSDF (was 1.842); ENSDF 1.002"},
      // U-chain parents, first held for their own reviews (added 2026-12-05 on request): Np-237's two identical alpha
      // copies removed (4708.3 / 4712.3 keV kept, two ENSDF groups); Pa-234 rebuilt from ENSDF's 2026 evaluation.
      {"Np237", PT::AlphaParticle, PT::AlphaParticle, 1.01895, 0.002,
       "two records listed twice (was 1.048); ENSDF 1.019"},
      {"Pa234", PT::BetaParticle, PT::BetaParticle, 1.0, 0.002,
       "rebuilt from ENSDF (was 1.137); ENSDF 1.335: limits set to 0, measured 1.082 scaled"},
      {"Xe122", PT::CaptureElectronParticle, PT::PositronParticle, 1.0022, 0.002,
       "two EC records at an older Q removed (was 1.837); ENSDF 1.002"},
      {"At214m2", PT::AlphaParticle, PT::AlphaParticle, 0.998148, 0.002,
       "per-parent copy of 8782 keV removed (was 1.982) x branch 0.9918; ENSDF 1"},
    };
    for (const ParticlePin& pin : ppins) {
      const SandiaDecay::Nuclide* nuc = db.nuclide(pin.parent);
      check(nuc != nullptr, std::string(pin.parent) + " exists");
      if (!nuc) continue;
      double y = 0.0;
      for (const SandiaDecay::Transition* tr : nuc->decaysToChildren)
        for (const SandiaDecay::RadParticle& p : tr->products)
          if (p.type == pin.type || p.type == pin.type2) y += tr->branchRatio * p.intensity;
      check(near(y, pin.expected, pin.rel_tol), std::string(pin.parent) + " particles per decay: expected "
              + std::to_string(pin.expected) + ", got " + std::to_string(y) + " (" + pin.note + ")");
    }

    // Isomer children without decay data held their atoms forever, so the daughters lost production once the branch
    // ratios summed to one (2026-12-05): their IT exits carry no products (the de-excitation lines are in the parent
    // decay); tolerances 1e-6 as branch ratios are floats.  Sn-129m -> Sb-129 is below one because Sb-129m (made 0.14 per decay) mostly decays by B- (85 %).
    struct ReachPin {
      const char* from;
      const char* to;
      double expected, tol;
      const char* note;
    };
    const ReachPin rpins[] = {
      {"Te133m", "I133", 1.0, 1e-3, "via I-133m2 (was 0.909)"},
      {"Te133m", "Xe133", 1.0, 1e-3, "fission-product chain, Xe-133m included (was 0.909)"},
      {"Pt187", "Ir187", 1.0, 1e-3, "via Ir-187m (was 0.936)"},
      {"Sn129m", "Sb129", 0.880, 0.01, "via Sb-129m2 (was 0.855)"},
      {"I133m2", "I133", 1.0, 1e-6, "IT exit"},
      {"Sb129m2", "Sb129m", 0.88, 1e-6, "IT exit (ENSDF 9.76 keV share)"},
      {"Ir187m", "Ir187", 1.0, 1e-6, "IT exit"},
      {"Cf247", "Cm243", 0.00035, 1e-8, "alpha to Cm-243 only (ENSDF, ENDF RFS 0)"},
      {"Cf247", "Cm243m", 0.0, 1e-12, "the copy of the alpha branch to Cm-243m is gone (was 0.00035)"},
      {"Sn129m", "I129", 1.0, 1e-3, "Sb-129m's second B- branch, to Te-129, removed (was 1.12)"},
      {"Sb129m", "I129", 1.0, 1e-6, "B- 0.85 via Te-129m, IT 0.15 via Sb-129 (was 1.85)"},
      {"Bi203", "Pb203m2", 0.0, 1e-12, "no EC branch to the 2949 keV 29/2- isomer (was 0.086)"},
    };
    for (const ReachPin& pin : rpins) {
      const double y = reach_probability(db.nuclide(pin.from), pin.to);
      check(std::fabs(y - pin.expected) <= pin.tol, std::string(pin.from) + " makes " + pin.to + " "
              + std::to_string(pin.expected) + " per decay, got " + std::to_string(y) + " (" + pin.note + ")");
    }
    // Cf-247's Bk x-rays per decay: L 0.906 (IAEA, from ENSDF's conversion data; the library had 0.624, ENDF 0.475,
    // which counts the 29.9 / 42 keV conversion as photons); K unchanged at 0.683 (IAEA 0.667, ENDF 0.665).
    // Eu-150: 1045.873 keV is ENSDF's undivided '&' line, half at each of its two placements; 464.11 keV is divided
    // ('@') 4.0 : 0.8 between its two placements.  The totals are pinned above; this pins the split.
    const SandiaDecay::Transition* eu150 = find_transition(db, "Eu150", "Sm150", SandiaDecay::ElectronCaptureDecay);
    check(eu150 != nullptr, "Eu150 -> Sm150 exists");
    if (eu150) {
      std::vector<double> l1046, l464;
      for (const SandiaDecay::RadParticle& p : eu150->products) {
        if (p.type != SandiaDecay::GammaParticle) continue;
        if (std::fabs(p.energy - 1045.873) < 0.001) l1046.push_back(p.intensity);
        if (std::fabs(p.energy - 464.11) < 0.001) l464.push_back(p.intensity);
      }
      std::sort(l1046.begin(), l1046.end());
      std::sort(l464.begin(), l464.end());
      check(l1046.size() == 2 && near(l1046[0], 0.0045201, 1e-4) && near(l1046[1], 0.0045201, 1e-4),
            "Eu150 1045.873 keV: two records of 0.0045201 (half the ENSDF '&' line each)");
      check(l464.size() == 2 && near(l464[0], 0.00076128, 1e-4) && near(l464[1], 0.0038064, 1e-4),
            "Eu150 464.11 keV: records 0.00076128 and 0.0038064 (ENSDF RI 0.8 and 4.0)");
    }

    // Am-241: each alpha record once (the nine strongest were listed twice); 5485.56 keV at 0.845 (ENSDF 84.8 %).
    const SandiaDecay::Transition* am241 = find_transition(db, "Am241", "Np237", SandiaDecay::AlphaDecay);
    check(am241 != nullptr, "Am241 -> Np237 exists");
    if (am241) {
      std::map<std::pair<double, double>, int> seen;
      double a5486 = 0.0;
      size_t nalpha = 0;
      for (const SandiaDecay::RadParticle& p : am241->products) {
        if (p.type != SandiaDecay::AlphaParticle) continue;
        ++nalpha;
        ++seen[std::make_pair(static_cast<double>(p.energy), static_cast<double>(p.intensity))];
        if (std::fabs(p.energy - 5485.56) < 0.05) a5486 += p.intensity;
      }
      int ndup = 0;
      for (const auto& kv : seen) ndup += kv.second - 1;
      check(nalpha == 23 && ndup == 0, "Am241 alpha records: expected 23 with no duplicates, got "
              + std::to_string(nalpha) + " with " + std::to_string(ndup) + " duplicates");
      check(near(a5486, 0.845, 0.001), "Am241 5485.56 keV alpha 0.845 per decay (was 1.69), got "
              + std::to_string(a5486));
    }

    // Single particle records corrected (2026-12-05, third pass): Am-242m's 4251.67 keV alpha is ENSDF's 5251.67 keV
    // group (HF 6300); Br-82's 1272.07 keV and Sr-95's 5404.20 keV betas are not unique forbidden in ENSDF (Br-82's
    // 998.589 keV is).
    struct RecordPin {
      const char* parent;
      const char* child;
      SandiaDecay::DecayMode mode;
      SandiaDecay::ProductType type;
      double energy, intensity;
      int forbiddenness;  // SandiaDecay::ForbiddennessType, or -1 to not check it
      const char* note;
    };
    const RecordPin recpins[] = {
      {"Am242m", "Np238", SandiaDecay::AlphaDecay, PT::AlphaParticle, 5251.67, 0.0004, -1, "was 4251.67 keV"},
      {"Am242m", "Np238", SandiaDecay::AlphaDecay, PT::AlphaParticle, 4251.67, 0.0, -1, "1000 keV low; gone"},
      {"Br82", "Kr82", SandiaDecay::BetaDecay, PT::BetaParticle, 1272.07, 0.009, SandiaDecay::NoForbiddenness,
       "the copy without 1u kept"},
      {"Br82", "Kr82", SandiaDecay::BetaDecay, PT::BetaParticle, 998.589, 0.001, SandiaDecay::FirstUniqueForbidden,
       "ENSDF 1U"},
      {"Sr95", "Y95", SandiaDecay::BetaDecay, PT::BetaParticle, 5404.20, 0.089, SandiaDecay::NoForbiddenness,
       "1u removed"},
    };
    for (const RecordPin& pin : recpins) {
      const SandiaDecay::Transition* tr = find_transition(db, pin.parent, pin.child, pin.mode);
      check(tr != nullptr, std::string(pin.parent) + " -> " + pin.child + " exists");
      if (!tr) continue;
      double y = 0.0;
      int nrec = 0;
      bool forb_ok = true;
      for (const SandiaDecay::RadParticle& p : tr->products) {
        if (p.type != pin.type || std::fabs(p.energy - pin.energy) > 0.005) continue;
        ++nrec;
        y += p.intensity;
        if (pin.forbiddenness >= 0 && static_cast<int>(p.forbiddenness) != pin.forbiddenness) forb_ok = false;
      }
      const std::string what = std::string(pin.parent) + " " + std::to_string(pin.energy) + " keV (" + pin.note + ")";
      if (pin.intensity == 0.0) {
        check(nrec == 0, what + ": expected no record, got " + std::to_string(nrec));
      } else {
        check(nrec == 1 && near(y, pin.intensity, 1e-4) && forb_ok,
              what + ": expected one record of " + std::to_string(pin.intensity) + ", got " + std::to_string(nrec)
                + " summing to " + std::to_string(y) + (forb_ok ? "" : ", forbiddenness differs"));
      }
    }

    const SandiaDecay::Transition* cf247 = find_transition(db, "Cf247", "Bk247", SandiaDecay::ElectronCaptureDecay);
    check(cf247 != nullptr, "Cf247 -> Bk247 exists");
    if (cf247) {
      const double lx = cf247->branchRatio * sum_in(cf247, SandiaDecay::XrayParticle, 10.0, 30.0);
      const double kx = cf247->branchRatio * sum_in(cf247, SandiaDecay::XrayParticle, 100.0, 140.0);
      check(near(lx, 0.906, 0.01), "Cf247 Bk L x-rays 0.906 per decay (was 0.624), got " + std::to_string(lx));
      check(near(kx, 0.6824, 0.01), "Cf247 Bk K x-rays 0.682 per decay (unchanged), got " + std::to_string(kx));
    }
    // Coincidences (not in the .nocoinc file): a line ENSDF places twice, once uncertainly ('?') with no measured
    // intensity, follows only its measured placement.  At-205 384.61 keV is 384.34 -> 0 keV, so nothing follows it
    // (it had six links of the uncertain 1167.81 -> 783 keV placement); Ir-188 1307.64 keV is 1462.5 -> 155.03 keV,
    // followed only by 155.05 keV (links of the unobserved 2098.98 -> 789.96 keV placement, 0.686 to 634.91 keV, gone).
    const SandiaDecay::Transition* co60 = find_transition(db, "Co60", "Ni60", SandiaDecay::BetaDecay);
    bool has_coinc = false;
    if (co60)
      for (const SandiaDecay::RadParticle& p : co60->products)
        has_coinc = has_coinc || !p.coincidences.empty();
    if (has_coinc) {
      auto links_of = [](const SandiaDecay::Transition* tr, double energy) {
        std::vector<std::pair<double, double>> out;  // (partner energy, P)
        int n = 0;
        for (const SandiaDecay::RadParticle& p : tr->products) {
          if (p.type != SandiaDecay::GammaParticle || std::fabs(p.energy - energy) > 0.005) continue;
          ++n;
          for (const SandiaDecay::CoincidenceData& c : p.coincidences)
            out.emplace_back(tr->products[c.first].energy, c.second);
        }
        if (n != 1) out.assign(1, std::make_pair(-1.0, static_cast<double>(n)));  // not exactly one record
        return out;
      };
      const SandiaDecay::Transition* at205 = find_transition(db, "At205", "Po205", SandiaDecay::ElectronCaptureDecay);
      check(at205 && links_of(at205, 384.61).empty(), "At205 384.61 keV: no coincidences (ground-state transition)");
      const SandiaDecay::Transition* ir188 = find_transition(db, "Ir188", "Os188", SandiaDecay::ElectronCaptureDecay);
      const auto l1308 = ir188 ? links_of(ir188, 1307.64) : std::vector<std::pair<double, double>>{};
      check(l1308.size() == 1 && std::fabs(l1308[0].first - 155.05) < 0.05 && near(l1308[0].second, 0.5525, 0.01),
            "Ir188 1307.64 keV: one coincidence, 155.05 keV at 0.5525");
      const SandiaDecay::Transition* br76 = find_transition(db, "Br76", "Se76", SandiaDecay::ElectronCaptureDecay);
      // La-132: the 1944.4 keV level decays 100 : 7 : 4 by 816.6 / 912.50 / 1479.7 keV (Adopted Levels), so
      // 430.13 keV (2374.51 -> 1944.4) is followed by 912.50 keV about 7.8 % of the time (was 0.783).
      const SandiaDecay::Transition* la132c = find_transition(db, "La132", "Ba132", SandiaDecay::ElectronCaptureDecay);
      double p912 = -1.0;
      for (const auto& l : la132c ? links_of(la132c, 430.13) : std::vector<std::pair<double, double>>{})
        if (std::fabs(l.first - 912.50) < 0.01) p912 = l.second;
      check(near(p912, 0.0776, 0.03), "La132 430.13 keV is followed by 912.50 keV at 0.0776, got " + std::to_string(p912));
      for (double e : {3045.51, 3371.00}) {
        double p559 = 0.0;
        for (const auto& l : br76 ? links_of(br76, e) : std::vector<std::pair<double, double>>{})
          if (std::fabs(l.first - 559.1) < 0.1) p559 += l.second;
        check(p559 > 0.95, "Br76 " + std::to_string(e) + " keV is followed by 559.1 keV (P > 0.95), got "
                             + std::to_string(p559));
      }
      // Au-192 780.4 and 560.5 keV (ENSDF does not place them) were listed twice; the copy kept is the one whose links
      // fit below Q(EC) = 3516 keV.  The removed lists needed a start level of 3671 / 3716 keV and held "probabilities"
      // up to 4.3 and 7.3.  The kept records are followed by 316.51 keV at 0.106 and 0.179.
      const SandiaDecay::Transition* au192 = find_transition(db, "Au192", "Pt192", SandiaDecay::ElectronCaptureDecay);
      for (const auto& pin : {std::make_pair(780.4, 0.105869), std::make_pair(560.5, 0.178778)}) {
        const auto ls = au192 ? links_of(au192, pin.first) : std::vector<std::pair<double, double>>{};
        double pmax = 0.0, p316 = -1.0;
        for (const auto& l : ls) {
          pmax = std::max(pmax, l.second);
          if (std::fabs(l.first - 316.51) < 0.01) p316 = l.second;
        }
        check(!ls.empty() && ls[0].first > 0.0 && pmax <= 1.0 && near(p316, pin.second, 0.01),
              "Au192 " + std::to_string(pin.first) + " keV: one record, links <= 1, 316.51 keV at "
              + std::to_string(pin.second) + ", got " + std::to_string(p316) + " (max " + std::to_string(pmax) + ")");
      }
    }
    const SandiaDecay::Nuclide* i133m2 = db.nuclide("I133m2");
    check(i133m2 && near(i133m2->halfLife, 1.7E-07, 1e-6), "I133m2 half-life 170 ns (ENSDF 1729 keV level; was 9 s)");
  } catch (const std::exception& e) {
    std::cerr << "exception: " << e.what() << "\n";
    return 1;
  }

  std::cout << (g_failures ? "FAILED: " : "PASSED: ") << g_failures << " failure(s)\n";
  return g_failures ? 1 : 0;
}
