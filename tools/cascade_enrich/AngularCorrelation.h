#ifndef CASCADE_ENRICH_ANGULARCORRELATION_H
#define CASCADE_ENRICH_ANGULARCORRELATION_H

// Gamma-gamma directional correlation coefficients a2/a4 for a two-step cascade
//
//     J0  --(gamma1: L1/L1', mixing d1)-->  J1  --(gamma2: L2/L2', d2)-->  J2
//
// through a shared intermediate level J1, computed from the standard
// F-coefficient (Racah) formalism. The correlation function is
//
//     W(theta) = 1 + a2*P2(cos theta) + a4*P4(cos theta),
//
// with a_k = A_k(gamma1) * A_k(gamma2), and per-transition
//
//     A_k(gamma2) = [F_k(L,L) + 2 d F_k(L,L') + d^2 F_k(L',L')] / (1 + d^2),
//     A_k(gamma1) = [F_k(L,L) - 2 d F_k(L,L') + d^2 F_k(L',L')] / (1 + d^2),
//
// where each F_k references the transition's "far" level and the shared
// intermediate level, L' = L + 1, and d = <L'>/<L> is the mixing ratio in the
// Krane-Steffen sign convention (Phys. Rev. C 2, 724 (1970); used by ENSDF and
// so by GEANT4). In that convention d is defined the same way for both
// emissions, so the interference term changes sign for the first transition of
// the cascade. Spins are passed as 2*J (integers).

namespace cascade_enrich {

/// F_k(L, Lp; j_far, j_inter) coefficient. Angular momenta L,Lp,k are integers;
/// the two spins are passed as 2*J. j_inter is the shared intermediate level.
double F_coefficient(int k, int L, int Lp, int two_j_far, int two_j_inter);

/// Orientation coefficient A_k (mixing-weighted) for emission from the oriented
/// level j_inter to j_far: the second-transition form above (+2 d cross term).
double A_coefficient(int k, int L, int Lp, double mixing_delta,
                     int two_j_far, int two_j_inter);

/// Multipoles for the correlation from a GEANT4 PhotonEvaporation multipolarity
/// code and mixing ratio. GEANT4 writes a mixed code in ENSDF's text order
/// (dominant multipole first, e.g. 403 = E2+M1), but ENSDF's delta is always
/// <higher L>/<lower L>; so a nonzero delta gives L = lower, Lp = higher. A zero
/// delta means none was evaluated: the first-listed multipole is used, pure. An
/// E0 component emits no photon; ENSDF's delta for E0+M1+E2 is E2/M1, so a code
/// with E0 and a nonzero delta gives L = 1, Lp = 2. Returns false for an unknown
/// or pure-E0 code. On return, delta is zeroed when the result is pure.
bool correlation_multipoles(int code, double& delta, int& L, int& Lp);

struct AngularCorrCoeffs {
  double a2 = 0.0;
  double a4 = 0.0;
  bool valid = false;  ///< false if any spin is unknown / inputs degenerate
};

/// a2/a4 for the J0->J1->J2 cascade. Pass 2*J for each spin; (L,Lp,delta) per
/// transition, with Krane-Steffen deltas. Returns valid=false when a spin is
/// unknown (negative) or a multipole order is not positive; a spin-0
/// intermediate gives isotropic a2=a4=0, valid=true.
AngularCorrCoeffs angular_correlation(int two_j0,
                                      int L1, int L1p, double delta1,
                                      int two_j1_inter,
                                      int L2, int L2p, double delta2,
                                      int two_j2);

} // namespace cascade_enrich

#endif
