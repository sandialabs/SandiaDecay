// Regression tests for decay x-ray yields (2026-12).
//
// An x-ray intensity is conditional on its transition, like every other product, so the x-rays a parent emits per
// decay are sum_i(br_i * I_i) over its transitions.  Until 2026-12 NuclideMixture skipped the x-rays of every
// transition after the first into a given daughter element; with I-123 -> Te-123m (br 4.4e-5) listed before
// I-123 -> Te-123 that left I-123 with 4e-5 Te K x-rays per decay instead of 0.87.  The data were then made to give
// the evaluated yields (tools/ensdf_audit/xray_plan.py: IAEA LiveChart / ENSDF, cross-checked with ENDF/B-VIII.0).
//
// Checks, once per delivered XML variant:
//   - for every parent, NuclideMixture's x-ray emission equals sum_i(br_i * I_i) (no transition is skipped);
//   - every transition of a parent into one daughter element that carries x-rays carries the same list;
//   - the K x-rays per decay of I-123, In-111, Se-75, Cs-131, Br-83 and Kr-83m (and a few parents whose x-rays used
//     to repeat their daughter isomer's) against the evaluated values.
//
// Usage: xray_yield_tests <sandia.decay[.min|.nocoinc.min].xml>

#include "SandiaDecay.h"

#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

int g_failures = 0;

void check(bool value, const std::string& message) {
  if (!value) {
    std::cout << "FAIL: " << message << "\n";
    ++g_failures;
  }
}

void check_verbose(bool value, const std::string& message) {
  std::cout << (value ? "ok: " : "FAIL: ") << message << "\n";
  if (!value) ++g_failures;
}

// x-rays per decay of `nuc` that the data give: sum over transitions of br * intensity, in [lo_keV, hi_keV].
double data_yield(const SandiaDecay::Nuclide* nuc, double lo_keV = 0.0, double hi_keV = 1.0e9) {
  double sum = 0.0;
  for (const SandiaDecay::Transition* tr : nuc->decaysToChildren)
    for (const SandiaDecay::RadParticle& p : tr->products)
      if (p.type == SandiaDecay::XrayParticle && p.energy >= lo_keV && p.energy <= hi_keV)
        sum += tr->branchRatio * p.intensity;
  return sum;
}

// x-rays per decay that NuclideMixture emits for 1 Bq of `nuc` at t = 0 (no daughters yet).
double emitted_yield(const SandiaDecay::Nuclide* nuc, double lo_keV = 0.0, double hi_keV = 1.0e9) {
  SandiaDecay::NuclideMixture mix;
  mix.addNuclideByActivity(nuc, 1.0);
  double sum = 0.0;
  for (const SandiaDecay::EnergyRatePair& x : mix.xrays(0.0))
    if (x.energy >= lo_keV && x.energy <= hi_keV)
      sum += x.numPerSecond;
  return sum;
}

std::string fmt(double v) {
  char buf[64];
  snprintf(buf, sizeof(buf), "%.5g", v);
  return buf;
}

// K x-rays per decay of `nuc` from its transitions into element `z`, in [lo_keV, hi_keV].
double element_yield(const SandiaDecay::Nuclide* nuc, int z, double lo_keV, double hi_keV) {
  double sum = 0.0;
  for (const SandiaDecay::Transition* tr : nuc->decaysToChildren)
    if (tr->child && tr->child->atomicNumber == z)
      for (const SandiaDecay::RadParticle& p : tr->products)
        if (p.type == SandiaDecay::XrayParticle && p.energy >= lo_keV && p.energy <= hi_keV)
          sum += tr->branchRatio * p.intensity;
  return sum;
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

    // 1) Emission equals the data for every parent, and 2) one x-ray list per (parent, daughter element).
    int n_parents = 0, n_with_xrays = 0;
    for (const SandiaDecay::Nuclide* nuc : db.nuclides()) {
      if (nuc->decaysToChildren.empty() || !(nuc->halfLife > 0.0) || std::isinf(nuc->halfLife))
        continue;
      ++n_parents;
      const double data = data_yield(nuc);
      if (data <= 0.0)
        continue;
      ++n_with_xrays;
      const double emitted = emitted_yield(nuc);
      check(std::fabs(emitted - data) <= 1.0e-6 * data,
            nuc->symbol + ": NuclideMixture emits " + fmt(emitted) + " x-rays per decay, the data give " + fmt(data));

      std::map<int, std::vector<std::pair<float, float>>> list_by_element;
      for (const SandiaDecay::Transition* tr : nuc->decaysToChildren) {
        std::vector<std::pair<float, float>> xs;
        for (const SandiaDecay::RadParticle& p : tr->products)
          if (p.type == SandiaDecay::XrayParticle)
            xs.push_back(std::make_pair(p.energy, p.intensity));
        if (xs.empty() || !tr->child)
          continue;
        const auto pos = list_by_element.find(tr->child->atomicNumber);
        if (pos == list_by_element.end())
          list_by_element[tr->child->atomicNumber] = xs;
        else
          check(pos->second == xs, nuc->symbol + " -> " + tr->child->symbol
                                       + ": x-rays differ from another transition into the same element");
      }
    }
    check_verbose(n_parents > 3000 && n_with_xrays > 1500,
                  "checked emission == data for the " + std::to_string(n_with_xrays) + " parents with x-rays (of "
                      + std::to_string(n_parents) + " parents)");

    // 3) Evaluated K x-rays per decay (IAEA LiveChart decay_rads, ENSDF; K lines >= 10 keV), 5 % unless noted.
    struct Expect {
      const char* nuclide;
      int z;                   // daughter element
      double lo_keV, hi_keV;   // its K lines
      double expected;
      double rel_tol;
      const char* note;
    };
    const Expect expect[] = {
      // A small branch to a daughter isomer is listed first; the old de-dup kept only its share.
      {"I123", 52, 26.0, 33.0, 0.8646, 0.05, "Te K; was 3.8e-5 (Te-123m branch, br 4.4e-5, listed first)"},
      {"In111", 48, 22.0, 27.0, 0.8250, 0.05, "Cd K; was 4.2e-5 (Cd-111m branch first)"},
      {"Se75", 33, 10.0, 12.0, 0.5624, 0.05, "As K; was 0.036 (As-75m branch first)"},
      // An EC parent that had no x-rays at all.
      {"Cs131", 54, 29.0, 35.0, 0.7405, 0.05, "Xe K; was 0"},
      // Br-83 -> Kr-83m: the isomer's IT carries its own Kr K x-rays; Br-83's beta decay makes few.
      {"Kr83m", 36, 12.0, 15.0, 0.1617, 0.10, "Kr K of the 41.6 keV IT"},
      // The 2019 data repeated a daughter isomer's IT x-rays on the parent's own transition.
      {"Mo99", 43, 17.0, 21.5, 0.0325, 0.15, "Tc K of Mo-99's own decay (Tc-99m's are on Tc-99m)"},
      {"Sn113", 49, 23.0, 28.5, 0.7283, 0.05, "In K of Sn-113's own decay (In-113m's are on In-113m)"},
      {"Ba137m", 56, 31.0, 38.0, 0.0740, 0.05, "Ba K of the 661.7 keV IT"},
      {"Cd109", 47, 21.0, 26.0, 0.6760, 0.05, "Ag K of Cd-109's EC (ENDF 0.680; Ag-109m's are on Ag-109m)"},
      {"Bi207", 82, 72.0, 88.0, 0.6642, 0.05, "Pb K of Bi-207's EC (IAEA and ENDF less Pb-207m's IT x-rays)"},
      {"Ag109m", 47, 21.0, 26.0, 0.3471, 0.05, "Ag K of the 88.0 keV IT"},
      // A minor EC branch: the x-rays had been a per-parent value multiplied by the branch ratio again.
      {"Ir192", 76, 61.0, 75.0, 0.0415, 0.05, "Os K of the 4.87 % EC branch (was 0.002)"},
      {"Np236m", 92, 93.0, 116.0, 0.3777, 0.06, "U K of the 50 % EC branch (IAEA 0.359, ENDF 0.356; was 0.189)"},
      // IAEA and ENDF disagree; the library's own conversion data back IAEA (and DDEP 0.129).
      {"Hg203", 81, 70.0, 86.0, 0.1241, 0.05, "Tl K (IAEA 0.124, ENDF 0.162; was 0.171)"},
    };
    for (const Expect& e : expect) {
      const SandiaDecay::Nuclide* nuc = db.nuclide(e.nuclide);
      check_verbose(nuc != nullptr, std::string(e.nuclide) + " is in " + file);
      if (!nuc)
        continue;
      const double emitted = element_yield(nuc, e.z, e.lo_keV, e.hi_keV);
      check_verbose(std::fabs(emitted - e.expected) <= e.rel_tol * e.expected,
                    std::string(e.nuclide) + " emits " + fmt(emitted) + " K x-rays per decay, evaluated "
                        + fmt(e.expected) + " (" + e.note + ")");
    }

    // Br-83's own decay makes almost no Kr K x-rays (IAEA 0.0021, ENDF 2e-6 per decay); Kr-83m's 0.16 belong to
    //  Kr-83m's IT and must not be repeated on Br-83's branches.
    const SandiaDecay::Nuclide* br83 = db.nuclide("Br83");
    check_verbose(br83 && element_yield(br83, 36, 12.0, 15.0) < 0.005,
                  "Br83's own decay emits < 0.005 Kr K x-rays per decay (Kr-83m's are on Kr-83m)");

    // Cs-137's own decay makes essentially no Ba K x-rays; they all come from Ba-137m's IT.
    const SandiaDecay::Nuclide* cs137 = db.nuclide("Cs137");
    check_verbose(cs137 && emitted_yield(cs137) < 1.0e-3, "Cs137's own decay emits < 1e-3 x-rays per decay");

    // Cs-137 in equilibrium: Ba K x-rays per Cs-137 decay = 0.9439 (Ba-137m branch) * 0.0740.
    if (cs137) {
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideInPromptEquilibrium(cs137, 1.0);
      double ba_k = 0.0;
      for (const SandiaDecay::EnergyRatePair& x : mix.xrays(0.0))
        if (x.energy > 31.0 && x.energy < 38.0)
          ba_k += x.numPerSecond;
      check_verbose(std::fabs(ba_k - 0.0700) <= 0.05 * 0.0700,
                    "Cs137 in equilibrium emits " + fmt(ba_k) + " Ba K x-rays per Cs-137 decay (ENSDF 0.0701)");
    }

    // Bi-207 with Pb-207m (0.8 s) in equilibrium: DDEP 0.746 Pb K x-rays per Bi-207 decay (the 2019 data plus the
    //  first IAEA-based edit gave 0.82, Pb-207m's IT x-rays counted on both).
    const SandiaDecay::Nuclide* bi207 = db.nuclide("Bi207");
    if (bi207) {
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideInPromptEquilibrium(bi207, 1.0);
      double pb_k = 0.0;
      for (const SandiaDecay::EnergyRatePair& x : mix.xrays(0.0))
        if (x.energy > 72.0 && x.energy < 88.0)
          pb_k += x.numPerSecond;
      check_verbose(std::fabs(pb_k - 0.746) <= 0.05 * 0.746,
                    "Bi207 in equilibrium emits " + fmt(pb_k) + " Pb K x-rays per Bi-207 decay (DDEP 0.746)");
    }

    // Cd-109 in equilibrium with Ag-109m: the 2019 data also put Ag-109m's IT x-rays on Cd-109's own EC transition,
    //  giving 1.37 Ag K x-rays per decay; DDEP 1.022, NuDat 1.024, IAEA 1.023.
    const SandiaDecay::Nuclide* cd109 = db.nuclide("Cd109");
    if (cd109) {
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideInPromptEquilibrium(cd109, 1.0);
      double ag_k = 0.0;
      for (const SandiaDecay::EnergyRatePair& x : mix.xrays(0.0))
        if (x.energy > 21.0 && x.energy < 26.0)
          ag_k += x.numPerSecond;
      check_verbose(std::fabs(ag_k - 1.022) <= 0.05 * 1.022,
                    "Cd109 in equilibrium emits " + fmt(ag_k) + " Ag K x-rays per Cd-109 decay (DDEP 1.022)");
    }
  } catch (const std::exception& e) {
    std::cerr << "exception: " << e.what() << "\n";
    return 1;
  }
  std::cout << (g_failures ? "FAILED: " : "PASSED") << (g_failures ? std::to_string(g_failures) : "") << "\n";
  return g_failures ? 1 : 0;
}
