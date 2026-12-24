// DeltaRProfile.h is a part of the PYTHIA event generator.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Header-only, read-only summary of the infrared profile of the Simple
// (PartonShowers:model = 1) QCD showers, for external matching codes.
// The header does not touch the shower evolution: nothing is set, hooked or
// vetoed.
//
//   DeltaRProfile deltaRProfile(Pythia& pythia);         // after init()
//
// Take effective cutoffs, heavy thresholds and coupling copies from the
// installed showers. Record the tune inputs separately. The kinematics
// helpers below implement the Simple shower evolution variables.
//
// Closed-form evolution variables from momenta (GeV; any frame, since only
// invariants are used):
//
//   DeltaRProfileEvol deltaRProfileISR(pA, pB, pC, m2Forced = 0.);
//   DeltaRProfileEvol deltaRProfileFSR(pRad, pEmt, pRec, split);
//   DeltaRProfileEvol deltaRProfileFSRInitialRecoiler(pRad, pEmt, pRecIn,
//                                                     split);
//
// ISR (SimpleSpaceShower, SpaceShower:dipoleRecoil = off):
//   z = (pA + pB - pC)^2 / (pA + pB)^2, Q2 = -(pA - pC)^2,
//   pT2 = (1 - z) (Q2 + m2Forced).
//   pA: incoming mother (real-emission incoming leg on the emitting side),
//   pB: the other incoming parton, pC: the emitted final-state parton.
//   m2Forced = 0 for ordinary branchings. For the forced backward
//   g -> Q Qbar branching below forcedCharm/forcedBottom pass isrMc^2 or
//   isrMb^2 (SimpleSpaceShower::pT2nearThreshold: Q2 = pT2/(1-z) - m2Q).
// FSR (SimpleTimeShower; same z as History::pTLund):
//   Q2 = (pRad + pEmt)^2, P = pRad + pEmt + pRec, x1 = 2 P.pRad/P^2,
//   x2 = 2 P.pRec/P^2, z = (x1/(2 - x2) - k3)/(1 - k1 - k3),
//   pT2 = z (1 - z) (Q2 - m2RadBef), m2RadBef = pRad^2 for QtoQG, else 0.
//   Global recoil (the first FSR emission of an S event when
//   TimeShower:globalRecoil = on): pRec = Pin - pRad - pEmt.
//   Local recoil: pRec = colour partner. An incoming partner needs the
//   ...InitialRecoiler variant (History::pTLund rescaling of the recoiler).
//   pTorig is the mass-reduced pT that SimpleTimeShower::branch() compares
//   with pTmin: QtoQG pT (1 - m2Rad/Q2), GtoGG pT, GtoQQ pT sqrt(1-4m2/Q2).
//   Gluon emissions (QtoQG, GtoGG) are vetoed when pTorig < fsrPTmin;
//   see deltaRProfileFSRAccepts().

#ifndef Pythia8_DeltaRProfile_H
#define Pythia8_DeltaRProfile_H

#include "Pythia8/Pythia.h"
#include "Pythia8/SimpleSpaceShower.h"
#include "Pythia8/SimpleTimeShower.h"
#include <memory>
#include <cmath>
#include <cstdio>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace Pythia8 {

//==========================================================================

namespace DeltaRProfileConst {
constexpr int FORMAT = 1;
}

//==========================================================================

// Post-init infrared profile of the Simple QCD showers.

struct DeltaRProfile {

  // Beams at init. ISR pT0 is fixed at init from this eCM.
  int    idA = 0, idB = 0;
  double eA = 0., eB = 0., eCM = 0.;

  // Which QCD showers are active (PartonLevel:ISR/FSR and *:QCDshower).
  bool   isrQCD = false, fsrQCD = false;

  // ISR regularisation: weight alphaS(kR (pT2 + pT0^2)) dpT2/(pT2 + pT0^2).
  int    isrPT0Mode = 0;       // 0: pT0Ref (eCM/ecmRef)^ecmPow, 1: log form
  double isrPT0Ref = 0., isrEcmRef = 0., isrEcmPow = 0.;
  bool   isrSamePTasMPI = false;
  double isrPT0 = 0.;
  double isrPTminInput = 0.;   // pTmin setting that was read
  double isrPTmin = 0.;        // effective cutoff (after the Lambda3 raise)
  bool   isrPTminRaised = false;

  // Forced backward g -> Q Qbar: pT in [isrMc, forcedCharm) for charm and
  // [isrMb, forcedBottom) for bottom (upper end also below the start scale).
  double forcedCharm = 0., forcedBottom = 0.;

  // Flavour-region thresholds of the shower evolution (nf = 3, 4, 5).
  double isrMc = 0., isrMb = 0., fsrMc = 0., fsrMb = 0.;

  // ISR coupling and scale choices.
  double isrAlphaSvalue = 0.;
  int    isrAlphaSorder = 0;
  bool   isrAlphaSuseCMW = false;
  double isrRenormMultFac = 1., isrFactorMultFac = 1.;
  bool   isrUseFixedFacScale = false;
  double isrFixedFacScale = 0.;
  int    isrPdfMode = 0;
  double isrLambda3 = 0., isrLambda4 = 0., isrLambda5 = 0.;

  // FSR cutoff (pTcolCut) and coupling.
  double fsrPTminInput = 0., fsrPTmin = 0.;
  bool   fsrPTminRaised = false;
  double fsrAlphaSvalue = 0.;
  int    fsrAlphaSorder = 0;
  bool   fsrAlphaSuseCMW = false;
  double fsrAlphaSmax = 0., fsrAlphaSrenormShift = 0.;
  double fsrRenormMultFac = 1.;
  double fsrLambda3 = 0., fsrLambda4 = 0., fsrLambda5 = 0.;
  int    alphaSnfmax = 5;

  // Input PDF settings (PDF:pSet, PDF:pSetB), before any LHAPDF remap.
  std::string pdfSetA, pdfSetB;
  int    pdfPreferLHAPDF = 0;

  // Other settings that change the meaning of the evolution variables.
  bool   isrDipoleRecoil = false, fsrGlobalRecoil = false;
  int    fsrWeightGluonToQuark = 0;

  // ISR damping factor pT2/(pT2 + pT0^2) relative to dpT2/pT2.
  double isrDamping(double pT) const {
    double pT2 = pT * pT;
    return isrPT0 == 0. ? 1. : pT2 / (pT2 + isrPT0 * isrPT0);
  }

  // Coupling of the ISR veto algorithm at evolution scale pT: one-loop
  // (order 1) in the shower's own flavour region with Lambda_nf, evaluated
  // at kR (pT2 + pT0^2); times AlphaStrong::alphaS2OrdCorr for order >= 2;
  // alphaSvalue for order 0. Not used for forced g -> Q Qbar branchings.
  double isrAlphaS(double pT) const {
    double pT2 = pT * pT;
    if (isrAlphaSorder == 0) return isrAlphaSvalue;
    double mu2 = isrRenormMultFac * (pT2 + isrPT0 * isrPT0);
    double a = oneLoop(mu2, pT2, isrMc, isrMb,
      isrLambda3, isrLambda4, isrLambda5);
    if (isrAlphaSorder >= 2)
      a *= isrAS.alphaS2OrdCorr(std::max(mu2, isrMinAlphaSScale2));
    return a;
  }

  // Coupling of the FSR veto algorithm at evolution scale pT (kR pT2).
  // TimeShower:weightGluonToQuark > 4 rescales g -> q qbar further.
  double fsrAlphaS(double pT) const {
    double pT2 = pT * pT;
    if (fsrAlphaSorder == 0) return fsrAlphaSvalue;
    double mu2 = fsrRenormMultFac * pT2;
    double a = oneLoop(mu2, pT2, fsrMc, fsrMb,
      fsrLambda3, fsrLambda4, fsrLambda5);
    if (fsrAlphaSorder >= 2) a *= fsrAS.alphaS2OrdCorr(mu2);
    return a;
  }

  // Stable text record: "key = value" lines, %.17g, ending with "end".
  void write(std::ostream& os) const {
    auto d = [&](const char* k, double v) {
      char buf[64]; snprintf(buf, sizeof(buf), "%.17g", v);
      os << k << " = " << buf << "\n"; };
    auto i = [&](const char* k, long v) { os << k << " = " << v << "\n"; };
    auto s = [&](const char* k, const std::string& v) {
      os << k << " = " << v << "\n"; };
    os << "# DeltaRProfile record; units GeV\n";
    i("format", DeltaRProfileConst::FORMAT);
    i("pythia.version", PYTHIA_VERSION_INTEGER);
    i("beams.idA", idA); i("beams.idB", idB);
    d("beams.eA", eA); d("beams.eB", eB); d("beams.eCM", eCM);
    i("isr.qcd", isrQCD); i("fsr.qcd", fsrQCD);
    d("isr.pT0", isrPT0); d("isr.pTmin", isrPTmin);
    d("fsr.pTmin", fsrPTmin);
    d("isr.forcedCharm", forcedCharm); d("isr.forcedBottom", forcedBottom);
    d("isr.mc", isrMc); d("isr.mb", isrMb);
    d("fsr.mc", fsrMc); d("fsr.mb", fsrMb);
    i("isr.pT0Mode", isrPT0Mode); d("isr.pT0Ref", isrPT0Ref);
    d("isr.ecmRef", isrEcmRef); d("isr.ecmPow", isrEcmPow);
    i("isr.samePTasMPI", isrSamePTasMPI);
    d("isr.pTminInput", isrPTminInput); i("isr.pTminRaised", isrPTminRaised);
    d("fsr.pTminInput", fsrPTminInput); i("fsr.pTminRaised", fsrPTminRaised);
    d("isr.alphaSvalue", isrAlphaSvalue); i("isr.alphaSorder", isrAlphaSorder);
    i("isr.alphaSuseCMW", isrAlphaSuseCMW);
    d("isr.renormMultFac", isrRenormMultFac);
    d("isr.factorMultFac", isrFactorMultFac);
    i("isr.useFixedFacScale", isrUseFixedFacScale);
    d("isr.fixedFacScale", isrFixedFacScale);
    i("isr.pdfMode", isrPdfMode);
    d("isr.Lambda3", isrLambda3); d("isr.Lambda4", isrLambda4);
    d("isr.Lambda5", isrLambda5);
    d("fsr.alphaSvalue", fsrAlphaSvalue); i("fsr.alphaSorder", fsrAlphaSorder);
    i("fsr.alphaSuseCMW", fsrAlphaSuseCMW);
    d("fsr.alphaSmax", fsrAlphaSmax);
    d("fsr.alphaSrenormShift", fsrAlphaSrenormShift);
    d("fsr.renormMultFac", fsrRenormMultFac);
    d("fsr.Lambda3", fsrLambda3); d("fsr.Lambda4", fsrLambda4);
    d("fsr.Lambda5", fsrLambda5);
    i("alphaS.nfmax", alphaSnfmax);
    s("pdf.showerA", pdfSetA); s("pdf.showerB", pdfSetB);
    i("pdf.preferLHAPDF", pdfPreferLHAPDF);
    i("isr.dipoleRecoil", isrDipoleRecoil);
    i("fsr.globalRecoil", fsrGlobalRecoil);
    i("fsr.weightGluonToQuark", fsrWeightGluonToQuark);
    os << "end\n";
  }

  // Coupling snapshots for the second-order term.
  double isrMinAlphaSScale2 = 0.;
  mutable AlphaStrong isrAS, fsrAS;

private:

  // One-loop coupling with the shower's own region choice: the region is
  // picked from pT2 against the shower thresholds, Lambda_nf is AlphaStrong's
  // (matched at its own fixed thresholds 1.5, 4.8 GeV).
  static double oneLoop(double mu2, double pT2, double mc, double mb,
    double L3, double L4, double L5) {
    double b0, L;
    if      (pT2 > mb * mb) { b0 = 23. / 6.; L = L5; }
    else if (pT2 > mc * mc) { b0 = 25. / 6.; L = L4; }
    else                    { b0 = 27. / 6.; L = L3; }
    return 2. * M_PI / (b0 * std::log(mu2 / (L * L)));
  }

};

//--------------------------------------------------------------------------

// Build the profile from an initialised Pythia object (Simple shower).

inline DeltaRProfile deltaRProfile(Pythia& pythia) {

  Settings&     set = pythia.settings;
  if (set.mode("PartonShowers:model") != 1)
    throw std::runtime_error("deltaRProfile: PartonShowers:model != 1");
  auto model = pythia.getShowerModelPtr();
  if (!(pythia.info.eCM() > 0.) || !model)
    throw std::runtime_error("deltaRProfile: call after Pythia::init()");
  auto space = std::dynamic_pointer_cast<SimpleSpaceShower>(
    model->getSpaceShower());
  auto time = std::dynamic_pointer_cast<SimpleTimeShower>(
    model->getTimeShower());
  if (!space || !time)
    throw std::runtime_error("deltaRProfile: need both Simple showers");
  const auto isr = space->qcdProfile();
  const auto fsr = time->qcdProfile();

  DeltaRProfile p;
  p.idA = pythia.info.idA();  p.idB = pythia.info.idB();
  p.eA  = pythia.info.eA();   p.eB  = pythia.info.eB();
  p.eCM = pythia.info.eCM();
  p.isrQCD = set.flag("PartonLevel:ISR") && set.flag("SpaceShower:QCDshower");
  p.fsrQCD = set.flag("PartonLevel:FSR") && set.flag("TimeShower:QCDshower");
  p.alphaSnfmax = set.mode("StandardModel:alphaSnfmax");

  p.isrMc = isr.mc;  p.isrMb = isr.mb;
  p.fsrMc = fsr.mc;  p.fsrMb = fsr.mb;
  p.forcedCharm  = SimpleSpaceShower::forcedBranchingPTmax(4, p.isrMc);
  p.forcedBottom = SimpleSpaceShower::forcedBranchingPTmax(5, p.isrMb);

  // ISR coupling.
  p.isrAlphaSvalue   = set.parm("SpaceShower:alphaSvalue");
  p.isrAlphaSorder   = set.mode("SpaceShower:alphaSorder");
  p.isrAlphaSuseCMW  = set.flag("SpaceShower:alphaSuseCMW");
  p.isrRenormMultFac = set.parm("SpaceShower:renormMultFac");
  p.isrFactorMultFac = set.parm("SpaceShower:factorMultFac");
  p.isrUseFixedFacScale = set.flag("SpaceShower:useFixedFacScale");
  p.isrFixedFacScale = set.parm("SpaceShower:fixedFacScale");
  p.isrPdfMode       = set.mode("SpaceShower:pdfMode");
  p.isrAS = isr.coupling;
  p.isrMinAlphaSScale2 = isr.minAlphaSScale2;
  p.isrLambda3 = p.isrAS.Lambda3(); p.isrLambda4 = p.isrAS.Lambda4();
  p.isrLambda5 = p.isrAS.Lambda5();

  // ISR pT0 and pTmin.
  p.isrSamePTasMPI = set.flag("SpaceShower:samePTasMPI");
  std::string pre = "SpaceShower:";
  if (p.isrSamePTasMPI) pre = (p.idA == 22 && p.idB == 22)
    ? "PhotonPhoton:" : "MultipartonInteractions:";
  p.isrPT0Mode = set.mode(pre + "pT0parametrization");
  p.isrPT0Ref  = set.parm(pre + "pT0Ref");
  p.isrEcmRef  = set.parm(pre + "ecmRef");
  p.isrEcmPow  = set.parm(pre + "ecmPow");
  p.isrPTminInput = set.parm(pre + "pTmin");
  p.isrPT0 = isr.pT0;
  p.isrPTmin = isr.pTmin;
  p.isrPTminRaised = p.isrPTmin > p.isrPTminInput;

  // FSR coupling and cutoff.
  p.fsrAlphaSvalue   = set.parm("TimeShower:alphaSvalue");
  p.fsrAlphaSorder   = set.mode("TimeShower:alphaSorder");
  p.fsrAlphaSuseCMW  = set.flag("TimeShower:alphaSuseCMW");
  p.fsrAlphaSmax     = set.parm("TimeShower:alphaSmax");
  p.fsrAlphaSrenormShift = set.parm("TimeShower:alphaSrenormShift");
  p.fsrRenormMultFac = set.parm("TimeShower:renormMultFac");
  p.fsrAS = fsr.coupling;
  p.fsrLambda3 = p.fsrAS.Lambda3(); p.fsrLambda4 = p.fsrAS.Lambda4();
  p.fsrLambda5 = p.fsrAS.Lambda5();
  p.fsrPTminInput = set.parm("TimeShower:pTmin");
  p.fsrPTmin = fsr.pTmin;
  p.fsrPTminRaised = p.fsrPTmin > p.fsrPTminInput;

  // Shower PDFs (sequence 1 of BeamSetup::getPDFPtr, nucleon beams).
  auto pdfWord = [&](bool beamB) {
    std::string w = beamB ? set.word("PDF:pSetB") : set.word("PDF:pSet");
    if (w == "void") w = set.word("PDF:pSet");
    return w;
  };
  p.pdfSetA = pdfWord(false);
  p.pdfSetB = pdfWord(true);
  p.pdfPreferLHAPDF = set.mode("Tune:preferLHAPDF");

  p.isrDipoleRecoil = set.flag("SpaceShower:dipoleRecoil");
  p.fsrGlobalRecoil = set.flag("TimeShower:globalRecoil");
  p.fsrWeightGluonToQuark = set.mode("TimeShower:weightGluonToQuark");
  return p;
}

//==========================================================================

// Closed-form evolution variables of one branching.

struct DeltaRProfileEvol {
  double pT = 0.;      // evolution pT (common ordering variable of ISR/FSR)
  double pT2 = 0.;     // its square; negative means no valid branching
  double z = 0.;       // shower energy-sharing variable
  double Q2 = 0.;      // ISR: -(pA - pC)^2; FSR: (pRad + pEmt)^2
  double pTorig = 0.;  // FSR mass-reduced pT checked against pTmin (ISR: pT)
  bool   valid = false;
};

enum class DeltaRProfileSplit { QtoQG, GtoGG, GtoQQ };

//--------------------------------------------------------------------------

inline DeltaRProfileEvol deltaRProfileISR(const Vec4& pA, const Vec4& pB,
  const Vec4& pC, double m2Forced = 0.) {
  DeltaRProfileEvol r;
  double sR = m2(pA, pB);
  if (!(sR > 0.) || !(m2Forced >= 0.)) return r;
  r.z   = (pA + pB - pC).m2Calc() / sR;
  r.Q2  = -(pA - pC).m2Calc();
  r.pT2 = (1. - r.z) * (r.Q2 + m2Forced);
  r.valid = r.pT2 >= 0. && r.z > 0. && r.z < 1.;
  r.pT = r.pTorig = sqrtpos(r.pT2);
  return r;
}

//--------------------------------------------------------------------------

inline DeltaRProfileEvol deltaRProfileFSR(const Vec4& pRad, const Vec4& pEmt,
  const Vec4& pRec, DeltaRProfileSplit split) {
  DeltaRProfileEvol r;
  double m2Rad = std::max(pRad.m2Calc(), 0.);
  double m2Emt = std::max(pEmt.m2Calc(), 0.);
  double m2RadBef = (split == DeltaRProfileSplit::QtoQG) ? m2Rad : 0.;
  r.Q2 = (pRad + pEmt).m2Calc();
  Vec4 P = pRad + pEmt + pRec;
  double m2Dip = P.m2Calc();
  if (!(r.Q2 > 0.) || !(m2Dip > 0.)) return r;
  double x1 = 2. * (P * pRad) / m2Dip;
  double x2 = 2. * (P * pRec) / m2Dip;
  double lam = sqrtpos(pow2(r.Q2 - m2Rad - m2Emt) - 4. * m2Rad * m2Emt);
  if (!(lam > 0.) || !(x2 < 2.)) return r;
  double k1 = (r.Q2 - lam + (m2Emt - m2Rad)) / (2. * r.Q2);
  double k3 = (r.Q2 - lam - (m2Emt - m2Rad)) / (2. * r.Q2);
  if (!(1. - k1 - k3 > 0.)) return r;
  r.z   = (x1 / (2. - x2) - k3) / (1. - k1 - k3);
  r.pT2 = r.z * (1. - r.z) * (r.Q2 - m2RadBef);
  r.valid = r.pT2 >= 0. && r.z >= 0. && r.z <= 1.;
  r.pT  = sqrtpos(r.pT2);
  if (split == DeltaRProfileSplit::QtoQG) r.pTorig = r.pT * (1. - m2Rad/r.Q2);
  else if (split == DeltaRProfileSplit::GtoQQ)
    r.pTorig = r.pT * sqrtpos(1. - 4. * m2Emt / r.Q2);
  else r.pTorig = r.pT;
  return r;
}

//--------------------------------------------------------------------------

// Colour partner is an incoming parton (local recoil, History::pTLund).

inline DeltaRProfileEvol deltaRProfileFSRInitialRecoiler(const Vec4& pRad,
  const Vec4& pEmt, const Vec4& pRecIn, DeltaRProfileSplit split) {
  double m2RadBef = (split == DeltaRProfileSplit::QtoQG)
    ? std::max(pRad.m2Calc(), 0.) : 0.;
  double Q2   = (pRad + pEmt).m2Calc();
  double mar2 = (pRad + pRecIn + pEmt).m2Calc() - 2. * Q2 + 2. * m2RadBef;
  if (Q2 > mar2 || !(mar2 > m2RadBef)) return DeltaRProfileEvol();
  double rr = (Q2 - m2RadBef) / (mar2 - m2RadBef);
  return deltaRProfileFSR(pRad, pEmt, pRecIn * ((1. - rr) / (1. + rr)),
    split);
}

//--------------------------------------------------------------------------

// Overloads on arrays p[4] = (E, px, py, pz).

inline Vec4 deltaRProfileVec(const double p[4]) {
  return Vec4(p[1], p[2], p[3], p[0]); }

inline DeltaRProfileEvol deltaRProfileISR(const double pA[4],
  const double pB[4], const double pC[4], double m2Forced = 0.) {
  return deltaRProfileISR(deltaRProfileVec(pA), deltaRProfileVec(pB),
    deltaRProfileVec(pC), m2Forced); }

inline DeltaRProfileEvol deltaRProfileFSR(const double pRad[4],
  const double pEmt[4], const double pRec[4], DeltaRProfileSplit split) {
  return deltaRProfileFSR(deltaRProfileVec(pRad), deltaRProfileVec(pEmt),
    deltaRProfileVec(pRec), split); }

//--------------------------------------------------------------------------

// Would SimpleTimeShower::branch() keep this gluon emission? (pTorig veto;
// the evolution itself stops at pT = fsrPTmin.) g -> q qbar is not vetoed.

inline bool deltaRProfileFSRAccepts(const DeltaRProfile& prof,
  const DeltaRProfileEvol& e, DeltaRProfileSplit split) {
  if (!e.valid || e.pT < prof.fsrPTmin) return false;
  return split == DeltaRProfileSplit::GtoQQ || e.pTorig >= prof.fsrPTmin;
}

//==========================================================================

} // end namespace Pythia8

#endif // Pythia8_DeltaRProfile_H
