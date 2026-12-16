// DeltaRShower.h is a part of the PYTHIA event generator.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Header-only helper that returns the FIRST ACCEPTED QCD branching of the
// simple Pythia 8 shower (interleaved ISR + FSR, PartonShowers:model = 1)
// started from a user-supplied Born configuration in the pp lab frame.
//
// Intended use: an auxiliary, normalised "first emission" mark for an
// optional MG5_aMC / MG7 MC@NLO mode. No emission density or Sudakov value
// is computed or claimed: one call = one forward shower trial with a given
// random seed, stopped as soon as the first radiative branching of the hard
// system has been accepted by Pythia (after all internal vetoes).
//
// Interface
// ---------
//   Pythia8::DeltaRLeg   {int id, col, acol; double e, px, py, pz;}
//   Pythia8::DeltaRTrial {double pt; int kind;}
//   Pythia8::DeltaRShower(double beamA, double beamB, int nBornColoured,
//                         const std::vector<std::string>& extra = {});
//   DeltaRTrial DeltaRShower::first(const std::vector<DeltaRLeg>& legs,
//                                   double scalup, int seed);
//   double DeltaRShower::forcedPtMax(int idA, int idB) const;
//
// legs : legs[0] incoming parton along +z (beam A), legs[1] incoming parton
//        along -z (beam B), both massless; legs[2...] the final-state Born
//        particles (no intermediate resonances, no decay products). Momenta
//        in GeV in the pp lab frame, colour tags in Les Houches convention.
// scalup : SCALUP of the S event, the starting scale of ISR and FSR.
// seed : Pythia random seed in [1, 900000000]. The result depends only on
//        (legs, scalup, seed) and the configuration of the object, not on
//        earlier calls: the generator is re-seeded before every trial and all
//        per-event shower state is rebuilt from the Born each time.
// Result : pt = Pythia ordering pT of the first accepted branching (the
//        evolution variable of SimpleSpaceShower / SimpleTimeShower, as used
//        for the interleaved ordering, i.e. Info::pTnow() at acceptance),
//        kind = 1 for ISR, 2 for FSR. If the hard system evolves down to the
//        shower cutoffs without any accepted branching: pt = 0, kind = 0.
// forcedPtMax : upper bound in GeV on a forced QCD branching for these
//        incoming PDG codes. Zero if no such step is possible. A raw first
//        branching below the bound need not carry an explicit alpha_s.
//
// Errors: malformed input, an unsupported configuration, a failing Pythia
// initialisation or an unexpected Pythia failure throw DeltaRShowerError
// (derived from std::runtime_error) with an explanatory message. The object
// stays usable after a per-trial exception. A parton-level retry throws
// DeltaRShowerRetry, so that the caller can keep the unchanged contribution.
//
// Settings (see settingsList() for the exact strings) follow the locked
// settings of MadGraph7 madgraph/various/mcatnlo_shower.py for the simple
// shower (MC@NLO, no FxFx, no QED matching), with the MG7 free defaults for
// couplings, plus everything not needed for the first emission switched off:
//   PartonShowers:model = 1, PartonLevel:ISR = FSR = on, PartonLevel:MPI off,
//   Time/SpaceShower:pTmaxMatch = 1 and pTmaxFudge = 1 (start at SCALUP),
//   TimeShower:globalRecoil on, nMaxGlobalRecoil 1, globalRecoilMode 2,
//   nMaxGlobalBranch 1, nPartonsInBorn = nBornColoured, limitPTmaxGlobal on,
//   dampenBeamRecoil off, weightGluonToQuark 1, recoilDeadCone on,
//   SpaceShower:rapidityOrder off, dipoleRecoil off, MEcorrections off,
//   TimeShower:MEextended off (MEcorrections, MEafterFirst: Pythia/MG7
//   defaults on/off), Beams:setProductionScalesFromLHEF off,
//   JetMatching:doFxFx off, Merging:doMerging-type options untouched (off),
//   all QED showers off, alphaS 0.118 order 1 no CMW, alphaEMorder 0,
//   PDF:pSet = 13 (internal NNPDF2.3 QCD+QED LO),
//   ProcessLevel:resonanceDecays off, HadronLevel:all off,
//   BeamRemnants:primordialKT off, PartonLevel:Remnants off, Check:event off,
//   LesHouches:setQuarkMass = setLeptonMass = 0 (keep the supplied momenta),
//   Check:abortIfVeto on (used for the fast termination).
// Optional extra settings (e.g. "TimeShower:pTmin = 1.0") are applied after
// these and are the caller's responsibility.
//
// Limitations
// -----------
// - pp beams only, incoming partons g, d..b (anti)quarks or photon.
// - Final-state colour must be colourless, triplet, antitriplet or octet.
// - Masses of final-state particles are taken from the supplied momenta.
// - Only system 0 exists (no MPI); emissions in later resonance-decay showers
//   cannot occur because resonance decays are off.
// - Not thread safe; use one object per thread.
// - The trial is the forward shower from the supplied Born only; the result
//   is the first branching of an uninterrupted evolution with the same seed
//   (verified in examples/mainDeltaRShower.cc), nothing more.

#ifndef Pythia8_DeltaRShower_H
#define Pythia8_DeltaRShower_H

#include "Pythia8/Pythia.h"
#include "Pythia8/SimpleSpaceShower.h"
#include <cmath>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <map>
#include <string>
#include <vector>

namespace Pythia8 {

//==========================================================================

// Input leg and trial result.

struct DeltaRLeg { int id, col, acol; double e, px, py, pz; };
struct DeltaRTrial { double pt; int kind; };

// Exception thrown for any failure.

class DeltaRShowerError : public std::runtime_error {
public:
  explicit DeltaRShowerError(const std::string& msg)
    : std::runtime_error("DeltaRShower: " + msg) {}
};

class DeltaRShowerRetry : public DeltaRShowerError {
public:
  DeltaRShowerRetry() : DeltaRShowerError("parton level retried") {}
};

//==========================================================================

// Les Houches interface that hands one stored Born configuration to Pythia.

class DeltaRLHAup : public LHAup {

public:

  DeltaRLHAup(double eAIn, double eBIn) : eA(eAIn), eB(eBIn) {}

  bool setInit() override {
    setBeamA(2212, eA, 0, 0);
    setBeamB(2212, eB, 0, 0);
    setStrategy(3);
    addProcess(9999, 1., 0., 1.);
    return true;
  }

  // Hand over the pending event exactly once; anything else is "end of file".
  bool setEvent(int = 0) override {
    if (!pending) return false;
    pending = false;
    setProcess(9999, 1., scale, 0.0078125, 0.118);
    for (const Row& r : rows)
      addParticle(r.id, r.status, r.mother1, r.mother2, r.col, r.acol,
        r.px, r.py, r.pz, r.e, r.m, 0., 9., scale);
    return true;
  }

  struct Row { int id, status, mother1, mother2, col, acol;
    double px, py, pz, e, m; };

  void load(const std::vector<Row>& rowsIn, double scaleIn) {
    rows = rowsIn; scale = scaleIn; pending = true;
  }
  void clearPending() { pending = false; }

private:
  double eA, eB, scale = 0.;
  bool pending = false;
  std::vector<Row> rows;

};

//==========================================================================

// User hook: record the first accepted ISR/FSR step of the hard system and
// (optionally) abort the evolution right there.

class DeltaRFirstHook : public UserHooks {

public:

  explicit DeltaRFirstHook(bool stopIn = true) : stop(stopIn) {}

  bool canVetoStep() override { return true; }
  int  numberVetoStep() override { return 1; }

  bool doVetoStep(int iPos, int, int, const Event&) override {
    if (nSeen++ > 0) return false;
    pt   = infoPtr->pTnow();
    kind = (iPos == 2) ? 1 : (iPos == 3 || iPos == 4) ? 2 : -iPos;
    return stop;
  }

  void reset() { nSeen = 0; pt = 0.; kind = 0; }

  bool   stop;
  int    nSeen = 0, kind = 0;
  double pt = 0.;

};

//==========================================================================

// The first-emission trial generator.

class DeltaRShower {

public:

  DeltaRShower(double beamA, double beamB, int nBornColoured,
    const std::vector<std::string>& extraSettings = {})
    : DeltaRShower(beamA, beamB, nBornColoured, extraSettings, true) {}

  // Same, but stopIn = false runs the uninterrupted evolution (all ISR/FSR
  // down to the cutoffs) and only records the first step. For validation.
  DeltaRShower(double beamA, double beamB, int nBornColoured,
    const std::vector<std::string>& extraSettings, bool stopIn)
    : eA(beamA), eB(beamB), nBorn(nBornColoured) {
    if (!(std::isfinite(beamA) && std::isfinite(beamB) && beamA > 0.
      && beamB > 0.)) throw DeltaRShowerError("beam energies must be finite"
        " and positive, got " + num(beamA) + ", " + num(beamB));
    if (nBornColoured < -1) throw DeltaRShowerError("nBornColoured must be"
      " >= -1 (-1: not set), got " + std::to_string(nBornColoured));
    pythia = std::make_unique<Pythia>("../share/Pythia8/xmldoc", false);
    lha    = std::make_shared<DeltaRLHAup>(beamA, beamB);
    hook   = std::make_shared<DeltaRFirstHook>(stopIn);
    for (const std::string& s : settingsList(nBornColoured))
      if (!pythia->readString(s, false)) throw DeltaRShowerError(
        "Pythia rejected the setting '" + s + "'");
    for (const std::string& s : extraSettings)
      if (!pythia->readString(s, false)) throw DeltaRShowerError(
        "Pythia rejected the extra setting '" + s + "'");
    pythia->readString(std::string("Check:abortIfVeto = ")
      + (stopIn ? "on" : "off"));
    pythia->setLHAupPtr(lha);
    pythia->setUserHooksPtr(hook);
    if (!pythia->init()) throw DeltaRShowerError("Pythia initialisation"
      " failed (check the PYTHIA8DATA path and the settings)");
  }

  DeltaRShower(const DeltaRShower&) = delete;
  DeltaRShower& operator=(const DeltaRShower&) = delete;

  // The locked settings (extra settings and Check:abortIfVeto come after).
  static std::vector<std::string> settingsList(int nBornColoured) {
    return {
      "Print:quiet = on",
      "Init:showChangedSettings = off",
      "Next:numberCount = 0",
      "Beams:frameType = 5",
      "Beams:setProductionScalesFromLHEF = off",
      "PartonShowers:model = 1",
      "PartonLevel:ISR = on",
      "PartonLevel:FSR = on",
      "PartonLevel:MPI = off",
      "PartonLevel:Remnants = off",
      "Check:event = off",
      "ProcessLevel:resonanceDecays = off",
      "HadronLevel:all = off",
      "BeamRemnants:primordialKT = off",
      "LesHouches:setQuarkMass = 0",
      "LesHouches:setLeptonMass = 0",
      "TimeShower:pTmaxMatch = 1",
      "SpaceShower:pTmaxMatch = 1",
      "TimeShower:pTmaxFudge = 1.0",
      "SpaceShower:pTmaxFudge = 1.0",
      "TimeShower:globalRecoil = on",
      "TimeShower:nMaxGlobalRecoil = 1",
      "TimeShower:globalRecoilMode = 2",
      "TimeShower:nMaxGlobalBranch = 1",
      "TimeShower:nPartonsInBorn = " + std::to_string(nBornColoured),
      "TimeShower:limitPTmaxGlobal = on",
      "TimeShower:dampenBeamRecoil = off",
      "TimeShower:weightGluonToQuark = 1",
      "TimeShower:recoilDeadCone = on",
      "SpaceShower:rapidityOrder = off",
      "SpaceShower:dipoleRecoil = off",
      "SpaceShower:MEcorrections = off",
      "TimeShower:MEextended = off",
      "TimeShower:QEDshowerByQ = off",
      "TimeShower:QEDshowerByL = off",
      "TimeShower:QEDshowerByOther = off",
      "TimeShower:QEDshowerByGamma = off",
      "SpaceShower:QEDshowerByQ = off",
      "SpaceShower:QEDshowerByL = off",
      "JetMatching:doFxFx = off",
      "TimeShower:alphaSvalue = 0.118",
      "SpaceShower:alphaSvalue = 0.118",
      "TimeShower:alphaSorder = 1",
      "SpaceShower:alphaSorder = 1",
      "TimeShower:alphaSuseCMW = off",
      "SpaceShower:alphaSuseCMW = off",
      "TimeShower:alphaEMorder = 0",
      "SpaceShower:alphaEMorder = 0",
      "PDF:pSet = 13",
      "Random:setSeed = on"
    };
  }

  // Keep first() faithful to the shower, including its threshold branch.
  // The bound lets a caller require an ordinary perturbative emission
  // without vetoing a branch or conditioning the trial on a successful retry.
  double forcedPtMax(int idA, int idB) const {
    if (pythia->mode("PartonShowers:model") != 1)
      throw DeltaRShowerError("forcedPtMax requires the Simple shower");
    auto bound = [&](int id) {
      return SimpleSpaceShower::forcedBranchingPTmax(id,
        pythia->particleData.m0(id));
    };
    return std::max(bound(idA), bound(idB));
  }

  // One forward trial.
  DeltaRTrial first(const std::vector<DeltaRLeg>& legs, double scalup,
    int seed) {
    if (!(std::isfinite(scalup) && scalup > 0.)) throw DeltaRShowerError(
      "scalup must be finite and positive, got " + num(scalup));
    if (seed < 1 || seed > 900000000) throw DeltaRShowerError("seed must be"
      " in [1, 900000000], got " + std::to_string(seed));
    lha->load(validate(legs), scalup);
    hook->reset();
    pythia->rndm.init(seed);
    bool ok = pythia->next();
    lha->clearPending();
    // Pythia::next can repeat the parton level. PartonLevel::next also
    // has its own retry loop for the hard system.
    if (pythia->info.getCounter(14) > 1 || pythia->info.getCounter(21) > 1)
      throw DeltaRShowerRetry();
    if (hook->nSeen > 0) {
      if (hook->kind < 1) throw DeltaRShowerError("unexpected first step"
        " type " + std::to_string(-hook->kind));
      if (hook->stop && ok) throw DeltaRShowerError("evolution was not"
        " aborted after the first emission");
      if (!hook->stop && !ok) throw DeltaRShowerError("Pythia::next failed"
        " after the first emission");
      if (!(hook->pt > 0.)) throw DeltaRShowerError("non-positive pT of the"
        " first emission");
      lastEvent = pythia->event;
      return {hook->pt, hook->kind};
    }
    if (!ok) throw DeltaRShowerError("Pythia::next failed before the first"
      " emission (process-level or parton-level error)");
    lastEvent = pythia->event;
    return {0., 0};
  }

  // Event record after the last trial (validation and debugging only).
  const Event& event() const { return lastEvent; }
  Pythia& pythiaObject() { return *pythia; }

private:

  double eA, eB;
  int    nBorn;
  std::unique_ptr<Pythia> pythia;
  std::shared_ptr<DeltaRLHAup> lha;
  std::shared_ptr<DeltaRFirstHook> hook;
  Event  lastEvent;

  static std::string num(double x) {
    std::ostringstream os; os.precision(10); os << x; return os.str();
  }

  // Check the Born and translate it into LHA rows.
  std::vector<DeltaRLHAup::Row> validate(const std::vector<DeltaRLeg>& legs) {
    ParticleData& pd = pythia->particleData;
    if (legs.size() < 3) throw DeltaRShowerError("need two incoming and at"
      " least one final-state leg, got " + std::to_string(legs.size()));
    double eSum = legs[0].e + legs[1].e;
    if (!(std::isfinite(eSum) && eSum > 0.)) throw DeltaRShowerError(
      "incoming energies must be finite and positive");
    double tol = 1e-6 * eSum;
    std::vector<DeltaRLHAup::Row> rows;
    double sum[4] = {0., 0., 0., 0.};
    std::map<int, int> nC, nA;
    int nColFinal = 0;
    for (size_t i = 0; i < legs.size(); ++i) {
      const DeltaRLeg& l = legs[i];
      std::string tag = "leg " + std::to_string(i) + " (id "
        + std::to_string(l.id) + ")";
      if (!(std::isfinite(l.e) && std::isfinite(l.px) && std::isfinite(l.py)
        && std::isfinite(l.pz))) throw DeltaRShowerError(tag
          + ": non-finite momentum");
      if (l.id == 0 || !pd.isParticle(l.id)) throw DeltaRShowerError(tag
        + ": unknown PDG code");
      if (l.col < 0 || l.acol < 0) throw DeltaRShowerError(tag
        + ": negative colour tag");
      int ct = pd.colType(l.id);
      bool cOK = (ct == 0) ? (l.col == 0 && l.acol == 0)
        : (ct == 1) ? (l.col > 0 && l.acol == 0)
        : (ct == -1) ? (l.col == 0 && l.acol > 0)
        : (ct == 2) ? (l.col > 0 && l.acol > 0 && l.col != l.acol) : false;
      if (ct != 0 && ct != 1 && ct != -1 && ct != 2) throw DeltaRShowerError(
        tag + ": unsupported colour representation");
      if (!cOK) throw DeltaRShowerError(tag + ": colour tags (" +
        std::to_string(l.col) + "," + std::to_string(l.acol) +
        ") inconsistent with its colour representation");
      double p2 = l.px * l.px + l.py * l.py + l.pz * l.pz;
      double m  = 0.;
      bool in   = (i < 2);
      if (in) {
        int a = std::abs(l.id);
        if (!(a == 21 || a == 22 || (a >= 1 && a <= 5)))
          throw DeltaRShowerError(tag + ": incoming leg must be a gluon,"
            " photon or d..b (anti)quark");
        double sgn = (i == 0) ? 1. : -1.;
        if (!(l.e > 0.) || std::abs(l.px) > tol || std::abs(l.py) > tol
          || std::abs(sgn * l.pz - l.e) > tol) throw DeltaRShowerError(tag
          + ": incoming leg must be massless and along "
          + (i == 0 ? "+z" : "-z"));
        if (l.e > (i == 0 ? eA : eB) * (1. + 1e-12)) throw DeltaRShowerError(
          tag + ": energy exceeds the beam energy");
        for (int k = 0; k < 4; ++k) sum[k] += (k == 0 ? l.e : k == 1 ? l.px
          : k == 2 ? l.py : l.pz);
        if (l.col) ++nA[l.col];
        if (l.acol) ++nC[l.acol];
      } else {
        double m2 = l.e * l.e - p2;
        if (!(l.e > 0.) || m2 < -std::max(1e-10 * l.e * l.e, tol * tol))
          throw DeltaRShowerError(tag + ": spacelike or negative-energy"
            " momentum");
        m = (m2 > 1e-10 * l.e * l.e) ? std::sqrt(m2) : 0.;
        for (int k = 0; k < 4; ++k) sum[k] -= (k == 0 ? l.e : k == 1 ? l.px
          : k == 2 ? l.py : l.pz);
        if (l.col) ++nC[l.col];
        if (l.acol) ++nA[l.acol];
        if (ct != 0) ++nColFinal;
      }
      rows.push_back({l.id, in ? -1 : 1, in ? 0 : 1, in ? 0 : 2, l.col,
        l.acol, l.px, l.py, l.pz, l.e, m});
    }
    for (int k = 0; k < 4; ++k) if (std::abs(sum[k]) > tol)
      throw DeltaRShowerError("four-momentum not conserved (component "
        + std::to_string(k) + " off by " + num(sum[k]) + " GeV)");
    std::set<int> tags;
    for (auto& t : nC) tags.insert(t.first);
    for (auto& t : nA) tags.insert(t.first);
    for (int t : tags) if (nC[t] != 1 || nA[t] != 1) throw DeltaRShowerError(
      "colour tag " + std::to_string(t) + " is not connected exactly once"
      " (not a valid leading-colour flow)");
    if (nBorn >= 0 && nColFinal != nBorn) throw DeltaRShowerError(
      "the Born has " + std::to_string(nColFinal) + " coloured final-state"
      " particles but nBornColoured = " + std::to_string(nBorn));
    return rows;
  }

};

//==========================================================================

} // end namespace Pythia8

#endif // Pythia8_DeltaRShower_H
