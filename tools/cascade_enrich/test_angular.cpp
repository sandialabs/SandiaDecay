// Tests for the Wigner symbols and gamma-gamma angular-correlation coefficients.
// Returns non-zero on failure.

#include "AngularCorrelation.h"
#include "Wigner.h"

#include <cmath>
#include <iostream>
#include <string>

using namespace cascade_enrich;

namespace {
int g_failures = 0;

void check_close(double got, double want, double tol, const std::string& msg) {
  if (std::fabs(got - want) > tol) {
    std::cerr << "FAIL: " << msg << " (got " << got << ", want " << want
              << " +/- " << tol << ")\n";
    ++g_failures;
  } else {
    std::cout << "ok:   " << msg << " = " << got << "\n";
  }
}
} // namespace

int main() {
  // --- Wigner 3j known values (arguments are 2*j, 2*m) ---
  // (1 1 0 / 0 0 0) = -1/sqrt(3)
  check_close(wigner_3j(2, 2, 0, 0, 0, 0), -1.0 / std::sqrt(3.0), 1e-12,
              "3j(1 1 0;0 0 0)");
  // (1 1 2 / 0 0 0) = sqrt(2/15)
  check_close(wigner_3j(2, 2, 4, 0, 0, 0), std::sqrt(2.0 / 15.0), 1e-12,
              "3j(1 1 2;0 0 0)");
  // (2 2 0 / 0 0 0) = 1/sqrt(5)
  check_close(wigner_3j(4, 4, 0, 0, 0, 0), 1.0 / std::sqrt(5.0), 1e-12,
              "3j(2 2 0;0 0 0)");

  // --- Wigner 6j known values ---
  // {1 1 1 / 1 1 1} = 1/6
  check_close(wigner_6j(2, 2, 2, 2, 2, 2), 1.0 / 6.0, 1e-12, "6j(1 1 1;1 1 1)");
  // {1 1 2 / 1 1 2} = -1/30  (standard table value)
  check_close(wigner_6j(2, 2, 4, 2, 2, 4), 1.0 / 30.0, 1e-12, "6j(1 1 2;1 1 2)");
  // {2 2 2 / 2 2 2} = -3/70
  check_close(wigner_6j(4, 4, 4, 4, 4, 4), -3.0 / 70.0, 1e-12, "6j(2 2 2;2 2 2)");

  // --- Co-60 angular correlation: 4(E2)2(E2)0 cascade ---
  // Literature: a2 = 0.1020, a4 = 0.0091.
  // J0=4 (twoJ=8), intermediate J1=2 (twoJ=4), J2=0; both pure E2 (L=2, d=0).
  {
    AngularCorrCoeffs c = angular_correlation(/*2J0*/ 8,
                                              /*L1*/ 2, /*L1p*/ 2, /*d1*/ 0.0,
                                              /*2J1*/ 4,
                                              /*L2*/ 2, /*L2p*/ 2, /*d2*/ 0.0,
                                              /*2J2*/ 0);
    check_close(c.a2, 0.1020, 0.001, "Co-60 a2 (4(E2)2(E2)0)");
    check_close(c.a4, 0.0091, 0.0005, "Co-60 a4 (4(E2)2(E2)0)");
  }

  // --- A 0(E1)1(E1)0 cascade: classic dipole-dipole, a2 = 0.5, a4 = 0. ---
  // Pure E1 (L=1), J0=0, intermediate J1=1, J2=0.
  {
    AngularCorrCoeffs c = angular_correlation(0, 1, 1, 0.0, 2, 1, 1, 0.0, 0);
    check_close(c.a2, 0.5, 1e-6, "0(E1)1(E1)0 a2 = 1/2");
    check_close(c.a4, 0.0, 1e-9, "0(E1)1(E1)0 a4 = 0");
  }

  // --- Mixed first transition: Krane-Steffen sign (-2*delta1 cross term) ---
  // Literature a2/a4 computed from ENSDF (Krane-Steffen) mixing ratios, as
  // tabulated by J.K. Smith et al., NIM A 922, 47 (2019), Table 2. With the
  // second-transition sign (+2*delta1) Zn-66 2+2+0 would give a2 = -0.31.
  {
    // Zn-66 2751.8 keV, 1+ -(M1+E2, d=-0.12)-> 2+ -(E2)-> 0+: a2=-0.112, a4=-0.0108.
    AngularCorrCoeffs c = angular_correlation(2, 1, 2, -0.12, 4, 2, 2, 0.0, 0);
    check_close(c.a2, -0.112, 0.001, "Zn-66 1+2+0 (d1=-0.12) a2");
    check_close(c.a4, -0.0108, 0.0002, "Zn-66 1+2+0 (d1=-0.12) a4");
    // Zn-66 833.5 keV, 2+ -(M1+E2, d=-1.6)-> 2+ -(E2)-> 0+: a2=+0.34, a4=+0.23.
    c = angular_correlation(4, 1, 2, -1.6, 4, 2, 2, 0.0, 0);
    check_close(c.a2, 0.34, 0.005, "Zn-66 2+2+0 (d1=-1.6) a2");
    check_close(c.a4, 0.23, 0.005, "Zn-66 2+2+0 (d1=-1.6) a4");
    // Gd-152 778.9 keV, 3- -(E1+M2, d=+0.003)-> 2+ -(E2)-> 0+: a2=-0.0691.
    c = angular_correlation(6, 1, 2, 0.003, 4, 2, 2, 0.0, 0);
    check_close(c.a2, -0.0691, 0.0002, "Gd-152 3-2+0 (d1=+0.003) a2");
    // Co-60 with ENSDF's 1173 keV E2(+M3) d=-0.0025: a2=0.1005, a4=0.0094.
    c = angular_correlation(8, 2, 3, -0.0025, 4, 2, 2, 0.0, 0);
    check_close(c.a2, 0.1005, 0.0002, "Co-60 E2(+M3) d1=-0.0025 a2");
    check_close(c.a4, 0.0094, 0.0001, "Co-60 E2(+M3) d1=-0.0025 a4");
  }

  // --- Mixed second transition: Ba-133 356 -> 81 keV, 1/2+ -(E2)-> 5/2+ -(M1+E2)-> 7/2+.
  // With d(81) = -0.151 (gamma-gamma, ENSDF) a2 = +0.036; measured +0.033(2) to
  // +0.042(5). An unsigned d = +0.158 would give a2 = -0.19.
  {
    AngularCorrCoeffs c = angular_correlation(1, 2, 2, 0.0, 5, 1, 2, -0.151, 7);
    check_close(c.a2, 0.036, 0.001, "Ba-133 356-81 (d2=-0.151) a2");
    check_close(c.a4, -0.0016, 0.0002, "Ba-133 356-81 (d2=-0.151) a4");
  }

  // --- GEANT4 multipolarity code + delta -> correlation multipoles ---
  {
    int L, Lp;
    double d = -9.3;  // Eu-152 964 keV, E2+M1 (code 403): delta is E2/M1
    bool ok = correlation_multipoles(403, d, L, Lp);
    if (!ok || L != 1 || Lp != 2 || d != -9.3) {
      std::cerr << "FAIL: 403 with delta -> L=1, Lp=2\n"; ++g_failures;
    }
    d = 0.0;  // no evaluated mixing: dominant first-listed E2, pure
    ok = correlation_multipoles(403, d, L, Lp);
    if (!ok || L != 2 || Lp != 2) {
      std::cerr << "FAIL: 403 without delta -> pure E2\n"; ++g_failures;
    }
    d = 3.5;  // E0+M1+E2 (code 103): delta is E2/M1
    ok = correlation_multipoles(103, d, L, Lp);
    if (!ok || L != 1 || Lp != 2 || d != 3.5) {
      std::cerr << "FAIL: 103 with delta -> L=1, Lp=2\n"; ++g_failures;
    }
    d = 0.0;  // E0+E2 without delta -> pure E2
    ok = correlation_multipoles(104, d, L, Lp);
    if (!ok || L != 2 || Lp != 2) {
      std::cerr << "FAIL: 104 without delta -> pure E2\n"; ++g_failures;
    }
    d = 0.5;  // pure code with a stray delta: delta dropped
    ok = correlation_multipoles(4, d, L, Lp);
    if (!ok || L != 2 || Lp != 2 || d != 0.0) {
      std::cerr << "FAIL: 4 with delta -> pure E2, delta zeroed\n"; ++g_failures;
    }
    d = 0.0;
    if (correlation_multipoles(1, d, L, Lp) || correlation_multipoles(0, d, L, Lp)) {
      std::cerr << "FAIL: E0 / unknown code should be rejected\n"; ++g_failures;
    }
    std::cout << "ok:   correlation_multipoles decodes\n";
  }

  // --- Spin-0 intermediate -> isotropic ---
  {
    AngularCorrCoeffs c = angular_correlation(2, 1, 1, 0.0, 0, 1, 1, 0.0, 2);
    check_close(c.a2, 0.0, 1e-12, "J_inter=0 -> a2=0");
    if (!c.valid) { std::cerr << "FAIL: J_inter=0 should be valid\n"; ++g_failures; }
  }

  if (g_failures == 0) {
    std::cout << "\nALL ANGULAR-CORRELATION TESTS PASSED\n";
    return 0;
  }
  std::cerr << "\n" << g_failures << " test(s) FAILED\n";
  return 1;
}
