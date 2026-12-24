// mainDeltaRShower.cc is a part of the PYTHIA event generator.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Standalone check of Pythia8Plugins/DeltaRShower.h: the first accepted
// QCD branching returned by DeltaRShower::first is compared, seed by seed,
// with the first branching of an uninterrupted evolution of the same Born
// (same settings, no abort), read both from the user hook and independently
// from the event record. Also checks determinism (seed independence of the
// call history), input validation and timing.
// Usage: ./mainDeltaRShower [nSeeds=2000]
// Exit code 0 if all checks pass.

#include "Pythia8Plugins/DeltaRShower.h"
#include <chrono>
#include <cstdio>
#include <functional>

using namespace Pythia8;

//==========================================================================

// Helpers to build on-shell Born configurations in the pp lab frame.

static int nFail = 0;
static void check(bool ok, const std::string& what) {
  if (!ok) { ++nFail; std::printf("  FAIL: %s\n", what.c_str()); }
}

struct Born {
  std::string name;
  double eA, eB;
  int nBorn;
  std::vector<DeltaRLeg> legs;
  double scalup;
};

// 2 -> 2 with masses m3, m4 at partonic mass sqrt(sHat), rapidity y of the
// partonic system and polar angle theta / azimuth phi in the partonic frame.
static std::vector<DeltaRLeg> born22(int id1, int c1, int a1, int id2, int c2,
  int a2, int id3, int c3, int a3, double m3, int id4, int c4, int a4,
  double m4, double sHat, double y, double theta, double phi) {
  double mHat = std::sqrt(sHat);
  double x1e = 0.5 * mHat * std::exp(y), x2e = 0.5 * mHat * std::exp(-y);
  double e3 = 0.5 * (sHat + m3 * m3 - m4 * m4) / mHat;
  double pAbs = std::sqrt(std::max(0., e3 * e3 - m3 * m3));
  double e4 = mHat - e3;
  Vec4 p3(pAbs * std::sin(theta) * std::cos(phi),
    pAbs * std::sin(theta) * std::sin(phi), pAbs * std::cos(theta), e3);
  Vec4 p4(-p3.px(), -p3.py(), -p3.pz(), e4);
  p3.bst(0., 0., std::tanh(y));
  p4.bst(0., 0., std::tanh(y));
  return { {id1, c1, a1, x1e, 0., 0., x1e}, {id2, c2, a2, x2e, 0., 0., -x2e},
    {id3, c3, a3, p3.e(), p3.px(), p3.py(), p3.pz()},
    {id4, c4, a4, p4.e(), p4.px(), p4.py(), p4.pz()} };
}

// 2 -> 1 at rest in the partonic frame.
static std::vector<DeltaRLeg> born21(int id1, int c1, int a1, int id2, int c2,
  int a2, int id3, double m, double y) {
  double x1e = 0.5 * m * std::exp(y), x2e = 0.5 * m * std::exp(-y);
  return { {id1, c1, a1, x1e, 0., 0., x1e}, {id2, c2, a2, x2e, 0., 0., -x2e},
    {id3, 0, 0, x1e + x2e, 0., 0., x1e - x2e} };
}

// Plain Pythia with the same settings and no user hook at all: the
// uninterrupted reference evolution.
struct PlainPythia {
  Pythia pythia{"../share/Pythia8/xmldoc", false};
  std::shared_ptr<DeltaRLHAup> lha;
  PlainPythia(double eA, double eB, int nBorn)
    : lha(std::make_shared<DeltaRLHAup>(eA, eB)) {
    for (const std::string& s : DeltaRShower::settingsList(nBorn))
      pythia.readString(s);
    pythia.setLHAupPtr(lha);
    if (!pythia.init()) throw std::runtime_error("plain init failed");
  }
  // Rows without validation (inputs are known to be good here).
  bool run(const std::vector<DeltaRLeg>& legs, double scalup, int seed) {
    std::vector<DeltaRLHAup::Row> rows;
    for (size_t i = 0; i < legs.size(); ++i) {
      const DeltaRLeg& l = legs[i];
      // Same arithmetic as DeltaRShower, so the input mass is bit-identical.
      double m2 = l.e * l.e - (l.px * l.px + l.py * l.py + l.pz * l.pz);
      double m = (i > 1 && m2 > 1e-10 * l.e * l.e) ? std::sqrt(m2) : 0.;
      rows.push_back({l.id, i < 2 ? -1 : 1, i < 2 ? 0 : 1, i < 2 ? 0 : 2,
        l.col, l.acol, l.px, l.py, l.pz, l.e, m});
    }
    lha->load(rows, scalup);
    pythia.rndm.init(seed);
    bool ok = pythia.next();
    lha->clearPending();
    return ok;
  }
};

// First branching from the event record of a complete evolution:
// the first entry appended after the copy of the hard process.
static DeltaRTrial fromRecord(const Event& ev, int sizeHard) {
  if (ev.size() <= sizeHard) return {0., 0};
  int st = ev[sizeHard].statusAbs();
  if (st >= 41 && st <= 49) {
    for (int i = sizeHard; i < ev.size(); ++i)
      if (ev[i].statusAbs() == 43) return {ev[i].scale(), 1};
    return {-1., -1};
  }
  if (st >= 51 && st <= 59) return {ev[sizeHard].scale(), 2};
  return {-1., -st};
}

//==========================================================================

int main(int argc, char* argv[]) {

  int nSeeds = (argc > 1) ? std::atoi(argv[1]) : 2000;
  const double E = 6500.;

  std::vector<Born> borns;
  borns.push_back({"u ubar > e- e+ (DY, M=91)", E, E, 0,
    born22(2, 501, 0, -2, 0, 501, 11, 0, 0, 0., -11, 0, 0, 0., 91.19 * 91.19,
      0.4, 1.1, 0.3), 91.19});
  borns.push_back({"g g > h (m=125)", E, E, 0,
    born21(21, 501, 502, 21, 502, 501, 25, 125., -0.7), 125.});
  borns.push_back({"u d~ > W+ g (pT~60)", E, E, 1,
    born22(2, 501, 0, -1, 0, 502, 24, 0, 0, 80.4, 21, 501, 502, 0.,
      220. * 220., 0.2, 0.9, 1.7), 60.});
  borns.push_back({"u g > u g (dijet, pT~150)", E, E, 2,
    born22(2, 501, 0, 21, 502, 501, 2, 503, 0, 0., 21, 502, 503, 0.,
      400. * 400., -0.5, 1.3, 0.2), 150.});
  borns.push_back({"g g > t t~ (m=173)", E, E, 2,
    born22(21, 501, 502, 21, 503, 501, 6, 503, 0, 173., -6, 0, 502, 173.,
      450. * 450., 0.1, 2.0, 2.5), 200.});
  borns.push_back({"g g > b b~ (m=4.75, nBornColoured=-1)", E, E, -1,
    born22(21, 501, 502, 21, 503, 501, 5, 503, 0, 4.75, -5, 0, 502, 4.75,
      80. * 80., -1.2, 0.5, 5.0), 30.});
  borns.push_back({"d d~ > g g, asymmetric beams 4+7 TeV", 4000., 7000., 2,
    born22(1, 501, 0, -1, 0, 502, 21, 501, 503, 0., 21, 503, 502, 0.,
      300. * 300., 0.8, 0.6, 4.0), 120.});

  int nTotal = 0;
  double tFast = 0., tLive = 0.;
  std::printf("\nDeltaRShower check, %d seeds per Born\n", nSeeds);

  for (const Born& b : borns) {
    std::printf("\n%s  [nBornColoured=%d, SCALUP=%g]\n", b.name.c_str(),
      b.nBorn, b.scalup);
    DeltaRShower fast(b.eA, b.eB, b.nBorn);
    DeltaRShower live(b.eA, b.eB, b.nBorn, {}, false);
    PlainPythia plain(b.eA, b.eB, b.nBorn);
    int nKind[3] = {0, 0, 0}, nMis = 0, nRecMis = 0, nPlainMis = 0;
    double sumPt[3] = {0., 0., 0.}, maxDiff = 0.;
    std::vector<DeltaRTrial> res;
    for (int s = 1; s <= nSeeds; ++s) {
      int seed = 1000 + 7919 * s;
      auto t0 = std::chrono::steady_clock::now();
      DeltaRTrial f = fast.first(b.legs, b.scalup, seed);
      auto t1 = std::chrono::steady_clock::now();
      DeltaRTrial l = live.first(b.legs, b.scalup, seed);
      auto t2 = std::chrono::steady_clock::now();
      tFast += std::chrono::duration<double>(t1 - t0).count();
      tLive += std::chrono::duration<double>(t2 - t1).count();
      int sizeHard = live.pythiaObject().process.size();
      DeltaRTrial r = fromRecord(live.event(), sizeHard);
      res.push_back(f);
      ++nKind[f.kind];
      sumPt[f.kind] += f.pt;
      if (f.kind != l.kind || f.pt != l.pt) ++nMis;
      double d = std::abs(f.pt - r.pt) / std::max(1., f.pt);
      maxDiff = std::max(maxDiff, d);
      if (f.kind != r.kind || d > 1e-9) ++nRecMis;
      if (!plain.run(b.legs, b.scalup, seed)) ++nPlainMis;
      else {
        DeltaRTrial q = fromRecord(plain.pythia.event,
          plain.pythia.process.size());
        if (q.kind != f.kind || q.pt != f.pt) ++nPlainMis;
      }
      if (f.pt > b.scalup * (1. + 1e-12)) check(false, "pT above SCALUP");
      ++nTotal;
    }
    std::printf("  empty %5d  ISR %5d (<pT> %7.2f)  FSR %5d (<pT> %7.2f)\n",
      nKind[0], nKind[1], nKind[1] ? sumPt[1] / nKind[1] : 0., nKind[2],
      nKind[2] ? sumPt[2] / nKind[2] : 0.);
    std::printf("  mismatches vs live hook: %d, vs live event record: %d"
      " (max rel. pT diff %.2e), vs hook-free Pythia record: %d\n", nMis,
      nRecMis, maxDiff, nPlainMis);
    check(nPlainMis == 0, b.name + ": fast vs hook-free Pythia");
    check(nMis == 0, b.name + ": fast vs live hook");
    check(nRecMis == 0, b.name + ": fast vs live event record");

    // Determinism: replay a subset in reverse order, interleaved with
    // trials of another Born on the same object.
    int nDet = 0;
    const Born& other = borns[(&b - &borns[0] + 1) % borns.size()];
    for (int s = std::min(nSeeds, 200); s >= 1; --s) {
      if (other.eA == b.eA && other.eB == b.eB && other.nBorn == b.nBorn)
        fast.first(other.legs, other.scalup, 31 * s);
      DeltaRTrial f = fast.first(b.legs, b.scalup, 1000 + 7919 * s);
      if (f.kind != res[s - 1].kind || f.pt != res[s - 1].pt) ++nDet;
    }
    std::printf("  determinism replay mismatches: %d\n", nDet);
    check(nDet == 0, b.name + ": determinism");
    // A fresh object gives the same numbers.
    DeltaRShower fresh(b.eA, b.eB, b.nBorn);
    DeltaRTrial f3 = fresh.first(b.legs, b.scalup, 1000 + 7919 * 3);
    check(nSeeds < 3 || (f3.pt == res[2].pt && f3.kind == res[2].kind),
      b.name + ": fresh object");
  }

  std::printf("\nTiming: %.1f us per fast trial, %.1f us per live evolution"
    " (%d trials)\n", 1e6 * tFast / nTotal, 1e6 * tLive / nTotal, nTotal);

  // Input validation: each must throw DeltaRShowerError.
  std::printf("\nInput validation:\n");
  DeltaRShower dy(E, E, 0);
  const std::vector<DeltaRLeg> good = borns[0].legs;
  check(dy.forcedPtMax(2, -2) == 0. && dy.forcedPtMax(21, 21) == 0.,
    "no forced light-quark or gluon evolution");
  // At very weak fixed coupling a heavy beam still evolves backwards
  // near its PDF threshold. Do not interpret that step as O(alpha_s).
  DeltaRShower weak(E, E, 0, {"SpaceShower:alphaSorder = 0",
    "TimeShower:alphaSorder = 0", "SpaceShower:alphaSvalue force = 0.00001",
    "TimeShower:alphaSvalue force = 0.00001"});
  for (int id : {4, 5}) {
    auto heavy = good;
    heavy[0].id = id;
    heavy[1].id = -id;
    double bound = weak.forcedPtMax(id, -id);
    check(bound > 0. && bound == weak.forcedPtMax(-id, 21)
      && bound == weak.forcedPtMax(21, id), "both incoming sides");
    int raw = 0, above = 0;
    for (int i = 1; i <= 200; ++i) {
      auto mark = weak.first(heavy, 90., 4079 * i);
      raw += (mark.pt > 0.);
      above += (mark.pt > bound);
    }
    std::printf("Heavy beam %d: raw %d/200, above %.6g GeV %d/200\n",
      id, raw, bound, above);
    check(raw > 180 && above < 5, "heavy threshold at weak coupling");
  }
  auto expectThrow = [&](const std::string& what,
    std::function<void()> f) {
    try { f(); check(false, "no exception for " + what); }
    catch (const DeltaRShowerError& e) {
      std::printf("  ok  %-28s -> %s\n", what.c_str(), e.what()); }
    catch (const std::exception& e) {
      check(false, what + ": wrong exception type " + e.what()); }
  };
  auto mod = [&](std::function<void(std::vector<DeltaRLeg>&)> g) {
    std::vector<DeltaRLeg> l = good; g(l); return l; };
  expectThrow("too few legs", [&]{ dy.first({good[0], good[1]}, 91., 1); });
  expectThrow("bad scalup", [&]{ dy.first(good, -1., 1); });
  expectThrow("bad seed", [&]{ dy.first(good, 91., -5); });
  expectThrow("clock seed", [&]{ dy.first(good, 91., 0); });
  expectThrow("momentum not conserved", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[2].px += 1.; l[2].e = std::sqrt(
    l[2].px * l[2].px + l[2].py * l[2].py + l[2].pz * l[2].pz); }), 91., 1);});
  expectThrow("incoming not along z", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ std::swap(l[0], l[1]); }), 91., 1); });
  expectThrow("incoming lepton", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[0].id = 11; l[0].col = 0;
      l[1].acol = 0; }), 91., 1); });
  expectThrow("broken colour flow", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[1].acol = 502; }), 91., 1); });
  expectThrow("colour vs PDG", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[2].col = 7; }), 91., 1); });
  expectThrow("unknown PDG", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[2].id = 9999991; }), 91., 1); });
  expectThrow("spacelike final", [&]{ dy.first(mod(
    [](std::vector<DeltaRLeg>& l){ l[2].e *= 0.5; l[3].e += l[2].e;}), 91.,
    1); });
  expectThrow("x > 1", [&]{ DeltaRShower small(10., 10., 0);
    small.first(good, 91., 1); });
  expectThrow("nBornColoured mismatch", [&]{ DeltaRShower w(E, E, 3);
    w.first(borns[3].legs, 150., 1); });
  expectThrow("bad beam energy", [&]{ DeltaRShower w(-1., E, 0); });
  expectThrow("bad extra setting", [&]{
    DeltaRShower w(E, E, 0, {"NoSuch:thing = 3"}); });
  // Still usable after the exceptions.
  DeltaRTrial again = dy.first(good, 91.19, 1000 + 7919);
  DeltaRShower dy2(E, E, 0);
  DeltaRTrial ref = dy2.first(good, 91.19, 1000 + 7919);
  check(again.pt == ref.pt && again.kind == ref.kind,
    "object usable after exceptions");

  std::printf("\n%s: %d failure(s)\n", nFail ? "FAILED" : "ALL CHECKS PASSED",
    nFail);
  return nFail ? 1 : 0;
}
