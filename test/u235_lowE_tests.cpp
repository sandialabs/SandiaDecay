// Regression tests for the reviewed low-energy U-235 / U-238 data (2026-10): line energies and intensities checked
// against ENSDF (Singh, Tuli and Browne, NDS 185, 560 (2022)), DDEP and LANL micro-calorimeter and IDB planar HPGe
// spectra of U standards; see the commit message.  Run once per delivered XML variant.
//
// Usage: u235_lowE_tests <sandia.decay[.min|.nocoinc.min].xml>

#include "SandiaDecay.h"

#include <cmath>
#include <iostream>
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

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: " << argv[0] << " <sandia.decay.xml>\n";
    return 2;
  }
  const std::string file = argv[1];
  try {
    const SandiaDecay::SandiaDecayDataBase db(file);
    const SandiaDecay::Transition* u5 = find_transition(db, "U235", "Th231", SandiaDecay::AlphaDecay);
    const SandiaDecay::Transition* u8 = find_transition(db, "U238", "Th234", SandiaDecay::AlphaDecay);
    check(u5 && u8, file + ": U-235 and U-238 alpha transitions present");
    if (!(u5 && u8)) return 1;
    using SandiaDecay::GammaParticle;
    using SandiaDecay::XrayParticle;

    // --- U-235 gamma energies (ENSDF; micro-cal 163.341(11) keV; 109.182 keV from the micro-cal against the Th K-N3 /
    //     K-O2,3 x-rays of the same decays, 2026-10-08) ---
    int n = 0;
    check(sum_in(u5, GammaParticle, 108.94, 109.04, &n) == 0.0 && n == 0, "U235: no gamma at 108.99 keV");
    check(sum_in(u5, GammaParticle, 109.170, 109.179, &n) == 0.0 && n == 0, "U235: no gamma at 109.176 keV");
    check(near(sum_in(u5, GammaParticle, 109.180, 109.185, &n), 0.0154, 1e-6) && n == 1,
          "U235: 109.182 keV gamma, 1.54 per 100");
    // --- U-235 74.67 keV (2026-10-08): micro-cal line at 74.664-74.691 keV, nothing at ENSDF's 74.94(4) keV ---
    check(sum_in(u5, GammaParticle, 74.85, 75.10, &n) == 0.0 && n == 0, "U235: no gamma at 74.94/75.02 keV");
    check(near(sum_in(u5, GammaParticle, 74.66, 74.68, &n), 6.0e-4, 1e-6) && n == 1, "U235: 74.67 keV gamma, 0.060 per 100");
    // --- U-235 72.70 keV removed (2026-10-08): planar HPGe and micro-cal give I(72.70) consistent with zero ---
    check(sum_in(u5, GammaParticle, 72.6, 72.72, &n) == 0.0 && n == 0, "U235: no 72.70 keV gamma");
    check(sum_in(u5, GammaParticle, 163.37, 163.39, &n) == 0.0 && n == 0, "U235: no gamma at 163.38 keV");
    // --- U-235 163.357 keV (2026-12): the evaluated 5.07-5.08 % is the unresolved doublet with Th-231's 163.105 keV
    //     line, which the micro-cal resolves (163.105/163.356 = 2.9-3.0 %; 163.356 reads 0.968-0.982 x 5.08 %) ---
    check(near(sum_in(u5, GammaParticle, 163.352, 163.362, &n), 0.0493, 1e-6) && n == 1,
          "U235: 163.357 keV gamma, 4.93 per 100");
    // --- U-235 gamma intensities (ENSDF) ---
    check(near(sum_in(u5, GammaParticle, 172.95, 173.05), 1.144e-4, 1e-3), "U235: 173.0 keV 0.01144 per 100");
    // --- U-235 182.5 keV doublet (2026-10-05): micro-cal resolves 182.504 + an unplaced 183.02 keV line (Th-231) ---
    check(sum_in(u5, GammaParticle, 182.515, 182.525, &n) == 0.0 && n == 0, "U235: no gamma at 182.52 keV");
    check(near(sum_in(u5, GammaParticle, 182.50, 182.51, &n), 3.54e-3, 1e-6) && n == 1,
          "U235: 182.504 keV gamma, 0.354 per 100");
    {
      const SandiaDecay::Transition* th231 = find_transition(db, "Th231", "Pa231", SandiaDecay::BetaDecay);
      check(th231 != nullptr, "Th231 beta- transition present");
      if (th231) {
        // Th-231's 53.2 keV line (ENSDF TI from intensity balance only) removed 2026-10-08; U-234's 53.20 keV stays
        check(sum_in(th231, GammaParticle, 52.9, 53.5, &n) == 0.0 && n == 0, "Th231: no 53.2 keV gamma");
        // Pa L x-rays (2026-10-08): the 2017Le03 measured group totals quoted in ENSDF NDS 185 (2022) (DDEP 65(3) per 100)
        check(near(sum_in(th231, XrayParticle, 10.0, 21.0), 0.651, 2e-3), "Th231: Pa L x-rays 65.1 per 100");
        check(near(sum_in(th231, XrayParticle, 13.2, 13.4), 0.294, 1e-3), "Th231: Pa L-alpha 29.4 per 100");
        check(near(sum_in(th231, XrayParticle, 19.5, 20.3), 0.0493, 2e-3), "Th231: Pa L-gamma 4.93 per 100");
        check(near(sum_in(th231, GammaParticle, 72.74, 72.76), 0.0026, 1e-6), "Th231: 72.751 keV unchanged, 0.26 per 100");
        check(near(sum_in(th231, GammaParticle, 183.015, 183.025, &n), 6.4e-4, 1e-6) && n == 1,
              "Th231: unplaced 183.02 keV gamma, 0.064 per 100");
        check(near(sum_in(th231, GammaParticle, 183.49, 183.50), 3.4e-4, 1e-6), "Th231: 183.495 keV unchanged");
        check(near(sum_in(th231, GammaParticle, 163.10, 163.11, &n), 1.58e-3, 1e-6) && n == 1,
              "Th231: 163.105 keV gamma, 0.158 per 100");
        check(near(sum_in(u5, GammaParticle, 163.0, 163.5) + sum_in(th231, GammaParticle, 163.0, 163.5), 0.05088, 1e-6),
              "163.357 + 163.105 keV = 5.088 per 100 (evaluated unresolved 5.08(3))");
        check(near(sum_in(u5, GammaParticle, 182.4, 182.6) + sum_in(th231, GammaParticle, 183.0, 183.05), 4.18e-3, 1e-6),
              "182.504 + 183.02 keV = 0.418 per 100 (evaluated unresolved 0.411(15))");
        // the placed 182.504 keV line keeps its cascade data; the unplaced line has none (full/min XML only)
        for (const SandiaDecay::RadParticle& p : u5->products)
          if (p.type == GammaParticle && std::fabs(p.energy - 182.504) < 0.001 && file.find("nocoinc") == std::string::npos) {
            check(!p.coincidences.empty(), "U235: 182.504 keV keeps its coincidences");
            // 182.504 keV feeds the 205.3 keV level, which emits 163.357 keV in 0.0493 of its 0.74488 per decay (TI)
            double p163 = -1.0;
            for (const SandiaDecay::CoincidenceData& c : p.coincidences)
              if (std::fabs(u5->products[c.first].energy - 163.357) < 0.001) p163 = c.second;
            check(near(p163, 0.0661853, 1e-3), "U235: P(163.357 | 182.504 keV) = 0.06619 (was 0.06804 at 5.08 %)");
          }
        for (const SandiaDecay::RadParticle& p : th231->products)
          if (p.type == GammaParticle && std::fabs(p.energy - 183.02) < 0.001)
            check(p.coincidences.empty(), "Th231: 183.02 keV has no coincidences (unplaced)");
      }
    }
    check(near(sum_in(u5, GammaParticle, 198.92, 198.935, &n), 4.233e-4, 1e-3) && n == 1,
          "U235: 198.927 keV 0.04233 per 100");
    // --- U-235 240.88 keV (2026-10-09): ENSDF 0.068(4) %; micro-cal 0.918(16) x the former DDEP-equal 0.075 % ---
    check(near(sum_in(u5, GammaParticle, 240.87, 240.89, &n), 6.8e-4, 1e-6) && n == 1, "U235: 240.88 keV gamma, 0.068 per 100");

    // --- Th K x-rays from U-235 alpha: ENSDF group totals, K'b1 (K-M) and K'b2 (K-N, K-O) ---
    check(near(sum_in(u5, XrayParticle, 93.30, 93.40), 0.04839, 1e-3), "U235: Th Ka1 4.839 per 100");
    check(near(sum_in(u5, XrayParticle, 89.90, 90.00), 0.029914, 1e-3), "U235: Th Ka2 2.991 per 100");
    check(near(sum_in(u5, XrayParticle, 104.5, 106.6), 0.017219, 1e-3), "U235: Th K'b1 (K-M) 1.722 per 100");
    check(near(sum_in(u5, XrayParticle, 108.3, 110.0), 0.0058027, 1e-3), "U235: Th K'b2 (K-N, K-O) 0.580 per 100");

    // --- U-238 49.49 keV (2026-10-08): micro-cal against the adjacent Sn-escape peaks; ENSDF 49.55(6) ---
    check(sum_in(u8, GammaParticle, 49.52, 49.58, &n) == 0.0 && n == 0, "U238: no gamma at 49.55 keV");
    check(near(sum_in(u8, GammaParticle, 49.48, 49.50, &n), 6.4e-4, 1e-6) && n == 1, "U238: 49.49 keV gamma, 0.064 per 100");

    // --- Th K x-rays from U-238 alpha: same split (ENSDF K'b1/Ka1 0.356, K'b2/Ka1 0.120) ---
    check(near(sum_in(u8, XrayParticle, 104.5, 106.6), 3.9806e-6, 1e-3), "U238: Th K'b1 3.98e-6 per decay");
    check(near(sum_in(u8, XrayParticle, 108.3, 110.0), 1.3415e-6, 1e-3), "U238: Th K'b2 1.34e-6 per decay");
  } catch (const std::exception& e) {
    std::cerr << "exception: " << e.what() << "\n";
    return 1;
  }
  std::cout << (g_failures ? "FAILED" : "PASSED") << " (" << g_failures << " failures)\n";
  return g_failures ? 1 : 0;
}
