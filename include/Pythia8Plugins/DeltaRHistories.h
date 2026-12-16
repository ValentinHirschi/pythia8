// DeltaRHistories.h: header-only inverse of the SimpleSpaceShower
// initial-initial (II) global-recoil QCD branching, for MC@NLO-Delta_r.
//
// Given an external real state (two massless incoming partons along +z and
// -z, any number of final-state momenta) and the index of an emitted final
// parton, reconstruct each candidate underlying Born state that the Pythia
// SimpleSpaceShower II branching with global ("normal") recoil maps onto that
// real state, together with the shower variables (side, flavours, pT2 = the
// Pythia evolution scale, z, phi, Q2, pT2corr) and the phase-space Jacobian.
//
// Scope (everything else gets an explicit non-Ok status or caveat bit):
//  * QCD splittings only: q -> q g, g -> g g, g -> q qbar, q -> g q,
//    for quark flavours 1..5 and their antiquarks, gluon = 21.
//  * SpaceShower:dipoleRecoil = off (II global recoil, iColPartner == 0),
//    hard system (iSys = 0), normal (massless) recoiler, no rescattering,
//    no photon/lepton beams, no weak or QED branchings.
//  * Colours are not reconstructed.
//
// Frame and ordering convention for all momentum vectors:
//   p[0] = incoming parton moving along +z (Pythia side 1, beam A),
//   p[1] = incoming parton moving along -z (Pythia side 2, beam B),
//   p[2..] = outgoing particles, any masses, any order.
// Momenta may be given in any frame related to the hadronic CM frame by a
// boost along z (the construction is covariant under such boosts and under
// rotations about z). Momentum fractions are only reported when eCM > 0, and
// then assume the hadronic CM frame (x = 2E/eCM).
//
// Measure (declared): with dPhi_n the standard n-body Lorentz-invariant phase
// space including (2 pi)^4 delta^4 and prod d^3p/((2 pi)^3 2E),
//   dxa dxb dPhi_{n+1}(xa PA + xb PB; k, p_1..p_n)
//     = J  dx1 dx2 dPhi_n(x1 PA + x2 PB; p'_1..p'_n)  dpT2 dz dphi,
//   J = 1 / (32 pi^3 z (1 - z)),
// where (xa, xb) are the real fractions, (x1, x2) the Born fractions,
// pT2 the Pythia evolution variable, z = x_daughter / x_mother and phi in
// [0, 2 pi). For the heavy-quark threshold rule (see ScaleRule) the same J
// holds with its own pT2 definition (pT2 is shifted by a z-only term). J
// does not depend on the sister mass. Flux, PDFs and symmetry factors are not
// included.
//
// Inverse construction (proven equivalent to SimpleSpaceShower::branch in the
// notes and checked numerically in examples/mainDeltaRHistories.cc):
//   1. z-boost to the rest frame of the real incoming pair,
//   2. pure boost to the rest frame of Q = pa + pb - k,
//   3. minimal rotation that puts the recoiler on -z (side 1) or +z (side 2),
//   4. z-boost to the frame of the Born pair (z pa + pb or pa + z pb).
// The Born finals are this Lorentz transformation applied to the real
// finals; the Born incoming momenta are z * p_mother and p_recoiler.

#ifndef Pythia8_DeltaRHistories_H
#define Pythia8_DeltaRHistories_H

#include "Pythia8/Basics.h"
#include "Pythia8/ParticleData.h"
#include "Pythia8/Settings.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace Pythia8 {
namespace DeltaRHistories {

//==========================================================================

// Outcome of one candidate history. Only Ok carries a valid Born state.
enum class Status {
  Ok = 0,
  BadInput,          // malformed vectors, non-collinear/massive incoming,
                     // momentum not conserved, index out of range.
  NotQCDParton,      // emitted particle (or radiator) is not q/qbar/g.
  NoQCDSplitting,    // no QCD II splitting with these flavours (e.g. u -> d).
  BornRejected,      // the caller's Born-flavour filter rejected it.
  OutsidePhaseSpace, // z or Q2 or pT2corr out of range: zero Pythia support.
  NoPythiaSupport,   // kinematically valid but unreachable by the Pythia
                     // evolution (heavy-quark threshold gap / Q -> Q g below
                     // the threshold).
  NumericalFailure   // reconstruction did not close within tolerance.
};

inline const char* statusName(Status s) {
  switch (s) {
  case Status::Ok:                return "Ok";
  case Status::BadInput:          return "BadInput";
  case Status::NotQCDParton:      return "NotQCDParton";
  case Status::NoQCDSplitting:    return "NoQCDSplitting";
  case Status::BornRejected:      return "BornRejected";
  case Status::OutsidePhaseSpace: return "OutsidePhaseSpace";
  case Status::NoPythiaSupport:   return "NoPythiaSupport";
  case Status::NumericalFailure:  return "NumericalFailure";
  }
  return "Unknown";
}

// Non-fatal caveats (bit mask) on an Ok history.
enum Caveat : unsigned {
  CaveatNone           = 0u,
  // Emitted-parton mass differs from what Pythia would give the sister
  // (Pythia uses ParticleData m0 for quark sisters, e.g. 0.33 GeV for u/d).
  // Requires Options::particleData. A massless real quark from a fixed-order
  // generator therefore lies outside the image of the Pythia map unless it is
  // reshuffled onto that mass shell first.
  CaveatSisterMass     = 1u,
  // A c or b quark is involved (Pythia applies extra mass-dependent
  // support restrictions, e.g. zMaxMassive and the g->QQbar room check,
  // which are not tested here).
  CaveatHeavyFlavour   = 2u,
  // pT2 is below the SpaceShower:pTmin cutoff given in Options (zero
  // Pythia support unless the cutoff is lowered).
  CaveatBelowPTmin     = 4u,
  // Real mother fraction xa >= 1 (only when eCM given): no PDF support.
  CaveatXAboveOne      = 8u
};

// Which Pythia definition of the evolution variable applies.
enum class ScaleRule {
  Standard,           // pT2 = (1 - z) Q2,         Q2 = 2 pM.k - m_k^2.
  HeavyQuarkThreshold // pT2 = (1 - z) (Q2 + m_Q^2): g -> Q Qbar below
                      // 2 m_Q^2 (SimpleSpaceShower::pT2nearThreshold).
};

// Options for the inverse.
struct Options {
  // Relative tolerance for collinearity, masslessness of incoming partons
  // and momentum conservation (relative to the incoming energy sum, squared
  // for masses). Loosen it for momenta read from low-precision LHE files.
  double tolerance = 1e-7;
  // Hadronic CM energy; > 0 enables momentum fractions in that frame.
  double eCM = 0.;
  // Optional Pythia particle data: enables CaveatSisterMass, and supplies
  // m_c, m_b for the heavy-quark rules (else 1.5 and 4.8 GeV are used).
  const ParticleData* particleData = nullptr;
  // Optional SpaceShower:pTmin (GeV); > 0 enables CaveatBelowPTmin.
  double pTmin = 0.;
  // Tolerance for the sister-mass caveat: flagged if |m^2 - m0^2| exceeds
  // sisterMassTolerance * max(m0^2, 1 GeV^2) + 1e-11 E_k^2 (rounding floor).
  double sisterMassTolerance = 1e-6;
  // Optional Born filter: receives the Born ids in the standard ordering
  // (+z incoming, -z incoming, finals). Return false to reject.
  std::function<bool(const std::vector<int>&)> bornFilter;
};

// One candidate underlying Born state.
struct History {
  Status   status   = Status::BadInput;
  unsigned caveats  = CaveatNone;
  std::string message;           // human-readable reason when not Ok.

  // Labels.
  int side          = 0;   // 1: radiating beam along +z, 2: along -z.
  int iEmitted      = -1;  // index of the emitted parton in the real vectors.
  int idMother      = 0;   // real incoming parton on the radiating side.
  int idDaughter    = 0;   // Born incoming parton on the radiating side.
  int idSister      = 0;   // emitted parton.
  int idRecoiler    = 0;   // incoming parton on the other side.
  std::string splitting;   // "isr:Q2QG", "isr:G2GG", "isr:G2QQ", "isr:Q2GQ".
  ScaleRule scaleRule = ScaleRule::Standard;

  // Born state in the standard ordering, and the real index of each Born
  // final (Born index i >= 2 came from real index realIndex[i]; entries 0,1
  // map to the real incoming partons 0,1).
  std::vector<Vec4> pBorn;
  std::vector<int>  idBorn;
  std::vector<int>  realIndex;

  // Shower variables, exactly as in SimpleSpaceShower.
  double z       = 0.;  // x_daughter / x_mother = m2Born / sHatReal.
  double pT2     = 0.;  // evolution variable (sister scale() = sqrt(pT2)).
  double Q2      = 0.;  // Pythia Q2 = 2 p_mother.k - m_k^2 (spacelike virt.).
  double pT2corr = 0.;  // Pythia pT2corr (kinematic pT2 in old rest frame,
                        // up to the factor (m2II / (z (m2II + Q2)))^2).
  double phi     = 0.;  // Pythia branch azimuth, in [0, 2 pi).
  double m2Sister = 0.; // emitted-parton mass squared (from its momentum).
  double m2Born  = 0.;  // Born partonic invariant mass squared (m2II).
  double sHatReal = 0.; // real partonic invariant mass squared.

  // Momentum fractions (only if Options::eCM > 0; else 0).
  double xMother = 0., xDaughter = 0., xRecoiler = 0.;

  // Jacobian J with respect to the declared measure (see top of file).
  double jacobian = 0.;

  bool ok() const { return status == Status::Ok; }
};

//==========================================================================

namespace detail {

inline bool isQuark(int id) { return id != 0 && std::abs(id) <= 5; }
inline bool isGluon(int id) { return id == 21; }
inline bool isQCD(int id)   { return isQuark(id) || isGluon(id); }

inline double heavyMass(int idAbs, const ParticleData* pd) {
  // SimpleSpaceShower: mc = max(MCMIN = 1.2, m0(4)), mb = max(MBMIN = 4.0,
  // m0(5)).
  if (idAbs == 4) return std::max(1.2, pd ? pd->m0(4) : 1.5);
  if (idAbs == 5) return std::max(4.0, pd ? pd->m0(5) : 4.8);
  return 0.;
}

// Daughter flavour for mother -> daughter + sister (QCD, II). 0 if none.
inline int daughterId(int idMother, int idSister, std::string& name) {
  if (isGluon(idSister)) {
    if (isGluon(idMother)) { name = "isr:G2GG"; return 21; }
    if (isQuark(idMother)) { name = "isr:Q2QG"; return idMother; }
    return 0;
  }
  if (isQuark(idSister)) {
    if (isGluon(idMother)) { name = "isr:G2QQ"; return -idSister; }
    if (idMother == idSister) { name = "isr:Q2GQ"; return 21; }
  }
  return 0;
}

// Old-rest-frame kinematics of SimpleSpaceShower::branch (normal recoil,
// iColPartner == 0) and the phi-independent part of MfromRest.
struct RestFrame {
  Vec4 pMother, pSister, pNewRec;
  double theta = 0.;
  bool ok = false;
};

inline RestFrame restFrame(int side, double m2II, double Q2, double z,
  double m2Sister) {
  RestFrame r;
  double sideSign = (side == 1) ? 1. : -1.;
  double mII      = std::sqrt(m2II);
  double pT2corr  = Q2 - z * (m2II + Q2) * (Q2 + m2Sister) / m2II;
  if (!(pT2corr > 0.)) return r;
  double eNewRec  = 0.5 * (m2II + Q2) / mII;
  double pzNewRec = -sideSign * eNewRec;
  double pTbranch = std::sqrt(pT2corr) * m2II / (z * (m2II + Q2));
  double pzMother = sideSign * 0.5 * mII * ((m2II - Q2) / (z * (m2II + Q2))
                  + (Q2 + m2Sister) / m2II);
  double eMother  = std::sqrt(pTbranch * pTbranch + pzMother * pzMother);
  double pzSister = pzMother + pzNewRec;
  double eSister  = std::sqrt(pTbranch * pTbranch + pzSister * pzSister
                  + m2Sister);
  r.pMother.p(pTbranch, 0., pzMother, eMother);
  r.pSister.p(pTbranch, 0., pzSister, eSister);
  r.pNewRec.p(0., 0., pzNewRec, eNewRec);
  // Theta of the mother after boosting to the new rest frame.
  Vec4 sumNew = r.pMother + r.pNewRec;
  Vec4 pM = r.pMother;
  pM.bst(-sumNew.px() / sumNew.e(), 0., -sumNew.pz() / sumNew.e());
  double theta = pM.theta();
  if (pM.px() < 0.) theta = -theta;
  if (side == 2) theta += M_PI;
  r.theta = theta;
  r.ok = true;
  return r;
}

inline double pT2corrOf(double m2II, double Q2, double z, double m2Sister) {
  return Q2 - z * (m2II + Q2) * (Q2 + m2Sister) / m2II;
}

} // end namespace detail

//==========================================================================

// Jacobian of the declared measure (see top of file).
inline double jacobian(double z) {
  return 1. / (32. * M_PI * M_PI * M_PI * z * (1. - z));
}

// Check that Pythia settings are within the scope of this inverse.
// Returns true if compatible; otherwise fills 'why'.
inline bool compatibleSettings(Settings& s, std::string& why) {
  why.clear();
  if (s.flag("SpaceShower:dipoleRecoil"))
    why += "SpaceShower:dipoleRecoil = on (IF local recoil) unsupported; ";
  if (s.mode("PartonShowers:model") != 1)
    why += "PartonShowers:model != 1 (not the Simple shower); ";
  if (s.flag("SpaceShower:QEDshowerByQ") || s.flag("SpaceShower:QEDshowerByL"))
    why += "QED ISR on: photon emissions are reported NotQCDParton; ";
  if (s.flag("PartonLevel:MPI"))
    why += "MPI on: only system 0 branchings are covered; ";
  return why.empty();
}

//--------------------------------------------------------------------------

// Forward map: replica of SimpleSpaceShower::branch for an II QCD branching
// with global recoil. Input Born state in the standard ordering. 'side' is
// the radiating beam (1: +z, 2: -z). pT2 and z are Pythia's, phi the branch
// azimuth, mSister the sister mass Pythia would use. For
// ScaleRule::HeavyQuarkThreshold Q2 = pT2/(1-z) - mSister^2.
// Output real state: incoming mother / recoiler in slots 0,1, the transformed
// Born finals in their order, then the sister appended last.
inline Status branch(const std::vector<Vec4>& pBorn, int side, double pT2,
  double z, double phi, double mSister, std::vector<Vec4>& pReal,
  ScaleRule rule = ScaleRule::Standard) {
  pReal.clear();
  if (pBorn.size() < 3 || (side != 1 && side != 2) || !(z > 0. && z < 1.)
    || !(pT2 > 0.)) return Status::BadInput;
  double m2Sister = mSister * mSister;
  double Q2 = pT2 / (1. - z);
  if (rule == ScaleRule::HeavyQuarkThreshold) Q2 -= m2Sister;
  const Vec4& pD = (side == 1) ? pBorn[0] : pBorn[1];
  const Vec4& pR = (side == 1) ? pBorn[1] : pBorn[0];
  double m2II = (pD + pR).m2Calc();
  if (!(m2II > 0.) || !(Q2 > 0.)) return Status::OutsidePhaseSpace;
  detail::RestFrame r = detail::restFrame(side, m2II, Q2, z, m2Sister);
  if (!r.ok) return Status::OutsidePhaseSpace;

  // Born pair -> old rest frame (Pythia: z boost by (x2-x1)/(x1+x2)).
  RotBstMatrix Mtot;
  Mtot.bstback(pD + pR);
  Mtot.rot(0., -phi);
  // Old rest frame -> event frame.
  RotBstMatrix MfromRest;
  Vec4 sumNew = r.pMother + r.pNewRec;
  MfromRest.bst(-sumNew.px() / sumNew.e(), 0., -sumNew.pz() / sumNew.e());
  MfromRest.rot(-r.theta, phi);
  // Pythia: z boost by (x1New - x2New)/(x1New + x2New).
  Vec4 pMotherLab = pD / z;
  MfromRest.bst(pMotherLab + pR);
  Mtot.rotbst(MfromRest);

  Vec4 pM = r.pMother, pRec = r.pNewRec, pS = r.pSister;
  pM.rotbst(MfromRest); pRec.rotbst(MfromRest); pS.rotbst(MfromRest);
  pReal.resize(pBorn.size() + 1);
  pReal[side - 1] = pM;
  pReal[2 - side] = pRec;
  for (size_t i = 2; i < pBorn.size(); ++i) {
    Vec4 p = pBorn[i];
    p.rotbst(Mtot);
    pReal[i] = p;
  }
  pReal.back() = pS;
  return Status::Ok;
}

//--------------------------------------------------------------------------

// Inverse for a given emitted final-state index and radiating side.
inline History invert(const std::vector<Vec4>& p, const std::vector<int>& id,
  int iEmitted, int side, const Options& opt = Options()) {
  History h;
  h.side = side;
  h.iEmitted = iEmitted;
  int n = int(p.size());
  if (n < 4 || int(id.size()) != n || iEmitted < 2 || iEmitted >= n
    || (side != 1 && side != 2)) {
    h.message = "need >= 4 momenta, matching ids, iEmitted >= 2, side 1|2";
    return h;
  }

  // Incoming partons: massless, along +z and -z.
  const Vec4& pA = p[0];
  const Vec4& pB = p[1];
  double eIn = pA.e() + pB.e();
  double tol = opt.tolerance;
  if (!(pA.e() > 0. && pB.e() > 0.) || pA.pz() <= 0. || pB.pz() >= 0.
    || pA.pT() > tol * eIn || pB.pT() > tol * eIn
    || std::abs(pA.m2Calc()) > tol * eIn * eIn
    || std::abs(pB.m2Calc()) > tol * eIn * eIn) {
    h.message = "incoming partons must be massless along +z / -z";
    return h;
  }
  Vec4 pSum = pA + pB;
  for (int i = 2; i < n; ++i) {
    if (!(p[i].e() > 0.)) { h.message = "final with E <= 0"; return h; }
    pSum -= p[i];
  }
  if (std::abs(pSum.e()) + std::abs(pSum.px()) + std::abs(pSum.py())
    + std::abs(pSum.pz()) > tol * eIn) {
    h.message = "momentum not conserved";
    return h;
  }

  // Flavours.
  h.idMother   = id[side - 1];
  h.idRecoiler = id[2 - side];
  h.idSister   = id[iEmitted];
  if (!detail::isQCD(h.idSister) || !detail::isQCD(h.idMother)) {
    h.status = Status::NotQCDParton;
    h.message = "emitted parton or radiator is not q/qbar/g";
    return h;
  }
  h.idDaughter = detail::daughterId(h.idMother, h.idSister, h.splitting);
  if (h.idDaughter == 0) {
    h.status = Status::NoQCDSplitting;
    h.message = "no QCD splitting mother -> daughter + sister";
    return h;
  }
  if (std::abs(h.idDaughter) >= 4 && std::abs(h.idDaughter) <= 5)
    h.caveats |= CaveatHeavyFlavour;
  if (std::abs(h.idSister) == 4 || std::abs(h.idSister) == 5
    || std::abs(h.idMother) == 4 || std::abs(h.idMother) == 5)
    h.caveats |= CaveatHeavyFlavour;

  // Born ids and index map.
  h.idBorn.assign(1, 0);
  h.idBorn.push_back(0);
  h.idBorn[side - 1] = h.idDaughter;
  h.idBorn[2 - side] = h.idRecoiler;
  h.realIndex = {0, 1};
  for (int i = 2; i < n; ++i) if (i != iEmitted) {
    h.idBorn.push_back(id[i]);
    h.realIndex.push_back(i);
  }
  if (opt.bornFilter && !opt.bornFilter(h.idBorn)) {
    h.status = Status::BornRejected;
    h.message = "Born flavours rejected by filter";
    return h;
  }

  // Invariants.
  const Vec4& pM = (side == 1) ? pA : pB;
  const Vec4& pR = (side == 1) ? pB : pA;
  const Vec4& k  = p[iEmitted];
  // Numerically stable light-cone forms (no large cancellations for soft
  // or collinear k): k+ = E + pz, k- = E - pz, k+ k- = kT2 + m2.
  h.sHatReal = 4. * pA.e() * pB.e();
  h.m2Sister = std::max(0., k.m2Calc());
  double kT2 = k.pT2();
  double kPlus = k.e() + k.pz(), kMinus = k.e() - k.pz();
  if (k.pz() > 0.) kMinus = (kT2 + h.m2Sister) / kPlus;
  else             kPlus  = (kT2 + h.m2Sister) / kMinus;
  // 2 pA.k = 2 EA k-, 2 pB.k = 2 EB k+.
  double twoPAk = 2. * pA.e() * kMinus, twoPBk = 2. * pB.e() * kPlus;
  double oneMinusZ = (twoPAk + twoPBk - h.m2Sister) / h.sHatReal;
  h.z  = 1. - oneMinusZ;
  h.m2Born = h.z * h.sHatReal;
  Vec4 Q = pA + pB - k;
  h.Q2 = ((side == 1) ? twoPAk : twoPBk) - h.m2Sister;
  if (!(h.m2Born > 0.) || !(h.z > 0. && oneMinusZ > 0.) || !(h.Q2 > 0.)) {
    h.status = Status::OutsidePhaseSpace;
    h.message = "z not in (0,1) or Q2 <= 0";
    return h;
  }
  h.pT2corr = detail::pT2corrOf(h.m2Born, h.Q2, h.z, h.m2Sister);
  if (!(h.pT2corr > 0.)) {
    h.status = Status::OutsidePhaseSpace;
    h.message = "pT2corr <= 0";
    return h;
  }

  // Evolution variable, including the heavy-quark rules of
  // SimpleSpaceShower::pT2nextQCD / pT2nearThreshold.
  h.pT2 = oneMinusZ * h.Q2;
  int idDauAbs = std::abs(h.idDaughter);
  if (idDauAbs == 4 || idDauAbs == 5) {
    double m2Q = std::pow(detail::heavyMass(idDauAbs, opt.particleData), 2);
    double m2Thr = 2. * m2Q; // CTHRESHOLD = BTHRESHOLD = 2.
    if (h.pT2 < m2Thr) {
      double pT2thr = oneMinusZ * (h.Q2 + m2Q);
      if (detail::isGluon(h.idMother) && pT2thr < m2Thr && pT2thr >= m2Q) {
        h.scaleRule = ScaleRule::HeavyQuarkThreshold;
        h.pT2 = pT2thr;
      } else {
        h.status = Status::NoPythiaSupport;
        h.message = "heavy-quark daughter below threshold not reachable";
        return h;
      }
    }
  }
  if (opt.pTmin > 0. && h.pT2 < opt.pTmin * opt.pTmin)
    h.caveats |= CaveatBelowPTmin;
  if (opt.particleData) {
    double m0 = detail::isGluon(h.idSister) ? 0.
      : (std::abs(h.idSister) == 4 || std::abs(h.idSister) == 5)
      ? detail::heavyMass(std::abs(h.idSister), opt.particleData)
      : opt.particleData->m0(h.idSister);
    if (std::abs(h.m2Sister - m0 * m0) > opt.sisterMassTolerance
      * std::max(m0 * m0, 1.) + 1e-11 * k.e() * k.e())
      h.caveats |= CaveatSisterMass;
  }

  // Lorentz transformation real -> Born (steps 1-4 of the header comment).
  RotBstMatrix M;
  M.bstback(pA + pB);
  Vec4 Qn = Q;
  Qn.rotbst(M);
  RotBstMatrix Mb;
  Mb.bstback(Qn);
  M.rotbst(Mb);
  Vec4 rec = pR;
  rec.rotbst(M);
  double thetaRec = rec.theta();
  double phiRec   = rec.phi();
  RotBstMatrix Mr;
  Mr.rot(0., -phiRec);
  Mr.rot((side == 1) ? M_PI - thetaRec : -thetaRec, 0.);
  Mr.rot(0., phiRec);
  M.rotbst(Mr);
  Vec4 pDBorn = h.z * pM;
  M.bst(pDBorn + pR);

  h.pBorn.assign(2, Vec4());
  h.pBorn[side - 1] = pDBorn;
  h.pBorn[2 - side] = pR;
  Vec4 check = pDBorn + pR;
  for (int i = 2; i < n; ++i) if (i != iEmitted) {
    Vec4 q = p[i];
    q.rotbst(M);
    h.pBorn.push_back(q);
    check -= q;
  }
  if (std::abs(check.e()) + std::abs(check.px()) + std::abs(check.py())
    + std::abs(check.pz()) > 1e2 * tol * eIn) {
    h.status = Status::NumericalFailure;
    h.message = "Born momentum conservation failed";
    return h;
  }

  // Pythia azimuth: sister azimuth in the real-pair rest frame, minus the
  // azimuth the sister has there for phi = 0.
  Vec4 kN = k;
  kN.bstback(pA + pB);
  detail::RestFrame r = detail::restFrame(side, h.m2Born, h.Q2, h.z,
    h.m2Sister);
  if (!r.ok) {
    h.status = Status::NumericalFailure;
    h.message = "rest-frame reconstruction failed";
    return h;
  }
  Vec4 s0 = r.pSister;
  Vec4 sumNew = r.pMother + r.pNewRec;
  s0.bst(-sumNew.px() / sumNew.e(), 0., -sumNew.pz() / sumNew.e());
  s0.rot(-r.theta, 0.);
  double phi = kN.phi() - s0.phi();
  while (phi < 0.) phi += 2. * M_PI;
  while (phi >= 2. * M_PI) phi -= 2. * M_PI;
  h.phi = phi;

  // Fractions.
  if (opt.eCM > 0.) {
    h.xMother   = 2. * pM.e() / opt.eCM;
    h.xDaughter = h.z * h.xMother;
    h.xRecoiler = 2. * pR.e() / opt.eCM;
    if (h.xMother >= 1.) h.caveats |= CaveatXAboveOne;
  }

  h.jacobian = jacobian(h.z);
  h.status = Status::Ok;
  return h;
}

//--------------------------------------------------------------------------

// All candidate histories for one emitted parton: side 1 then side 2.
// Every candidate is returned with its status (non-Ok ones explain why).
inline std::vector<History> findHistories(const std::vector<Vec4>& p,
  const std::vector<int>& id, int iEmitted, const Options& opt = Options()) {
  return { invert(p, id, iEmitted, 1, opt), invert(p, id, iEmitted, 2, opt) };
}

// All candidate histories over every final-state QCD parton as the emitted
// one. Non-QCD finals are skipped silently; non-Ok QCD candidates are kept.
inline std::vector<History> findAllHistories(const std::vector<Vec4>& p,
  const std::vector<int>& id, const Options& opt = Options()) {
  std::vector<History> out;
  for (int i = 2; i < int(p.size()) && i < int(id.size()); ++i) {
    if (!detail::isQCD(id[i])) continue;
    for (int side = 1; side <= 2; ++side)
      out.push_back(invert(p, id, i, side, opt));
  }
  return out;
}

//==========================================================================

} // end namespace DeltaRHistories
} // end namespace Pythia8

#endif // Pythia8_DeltaRHistories_H
