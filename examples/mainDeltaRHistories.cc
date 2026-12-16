// mainDeltaRHistories.cc: standalone tests of
// include/Pythia8Plugins/DeltaRHistories.h.
//
//  A. Synthetic round trip: random Born states (massless and massive finals,
//     random longitudinal frame), both sides, all QCD splittings, standard
//     and heavy-quark threshold rules: forward replica -> inverse.
//  B. Finite-difference Jacobian of the forward map against
//     J = 1 / (32 pi^3 z (1 - z)) (massless and massive sister).
//  C. Flavour / status table, Born filter, bad input.
//  D. Live Pythia: every system-0 ISR branching of SimpleSpaceShower is
//     intercepted by a UserHook; the inverse applied to the post-branching
//     record must reproduce the pre-branching record, pT2 = sister scale^2,
//     z = E_daughter / E_mother, and the forward replica with the
//     reconstructed (pT2, z, phi) must reproduce the record after branching.
//
// Build in examples after compiling Pythia:
//   g++ -O2 -std=c++17 -I../include mainDeltaRHistories.cc -o mainDeltaRHistories
//     -L../lib -Wl,-rpath,../lib -lpythia8 -ldl
// Returns 0 if all tests pass.

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/DeltaRHistories.h"
#include <cstdio>
#include <map>

using namespace Pythia8;
namespace DR = Pythia8::DeltaRHistories;

static int nFail = 0;
static void check(bool ok, const char* what) {
  if (!ok) { ++nFail; if (nFail < 30) printf("  FAIL: %s\n", what); }
}

static double maxDev(const vector<Vec4>& a, const vector<Vec4>& b) {
  if (a.size() != b.size()) return 1e99;
  double d = 0.;
  for (size_t i = 0; i < a.size(); ++i) {
    Vec4 x = a[i] - b[i];
    d = max(d, abs(x.e()) + abs(x.px()) + abs(x.py()) + abs(x.pz()));
  }
  return d;
}

static double dphi(double a, double b) {
  double d = fmod(abs(a - b), 2. * M_PI);
  return min(d, 2. * M_PI - d);
}

// Two-body decay of p into masses m1, m2, isotropic in the rest frame.
static void decay2(Rndm& r, const Vec4& p, double m1, double m2,
  Vec4& p1, Vec4& p2) {
  double M = p.mCalc();
  double e1 = 0.5 * (M * M + m1 * m1 - m2 * m2) / M;
  double pa = sqrt(max(0., e1 * e1 - m1 * m1));
  double ct = 2. * r.flat() - 1., st = sqrt(1. - ct * ct);
  double ph = 2. * M_PI * r.flat();
  p1.p(pa * st * cos(ph), pa * st * sin(ph), pa * ct, e1);
  p2.p(-p1.px(), -p1.py(), -p1.pz(), M - e1);
  p1.bst(p); p2.bst(p);
}

// Random Born: incoming along +-z, nFin = 2 or 3 finals.
static vector<Vec4> randomBorn(Rndm& r, double eCM, int nFin,
  const vector<double>& masses, double yBoost) {
  vector<Vec4> b(2);
  double sumM = 0.;
  for (double m : masses) sumM += m;
  double x1, x2;
  do { x1 = pow(10., -3. * r.flat()); x2 = pow(10., -3. * r.flat()); }
  while (x1 * x2 * eCM * eCM < pow2(sumM + 20.));
  b[0].p(0., 0., 0.5 * x1 * eCM, 0.5 * x1 * eCM);
  b[1].p(0., 0., -0.5 * x2 * eCM, 0.5 * x2 * eCM);
  Vec4 P = b[0] + b[1];
  if (nFin == 2) {
    Vec4 p1, p2; decay2(r, P, masses[0], masses[1], p1, p2);
    b.push_back(p1); b.push_back(p2);
  } else {
    double M = P.mCalc();
    double m23 = masses[1] + masses[2]
      + r.flat() * (M - masses[0] - masses[1] - masses[2]);
    Vec4 p1, p23, p2, p3;
    decay2(r, P, masses[0], m23, p1, p23);
    decay2(r, p23, masses[1], masses[2], p2, p3);
    b.push_back(p1); b.push_back(p2); b.push_back(p3);
  }
  // Longitudinal frame change (any z-boosted frame is allowed).
  double beta = tanh(yBoost);
  for (Vec4& v : b) v.bst(0., 0., beta);
  return b;
}

//==========================================================================

static void testRoundTrip(Rndm& r) {
  printf("A. synthetic round trip\n");
  const double eCM = 13000.;
  struct Spl { int idMo, idSis; };
  vector<Spl> spl = { {2, 21}, {-1, 21}, {21, 21}, {21, -3}, {21, 2},
    {3, 3}, {-2, -2}, {21, -5}, {5, 21} };
  int nOk = 0, nTry = 0;
  double worstP = 0., worstVar = 0.;
  for (int it = 0; it < 20000; ++it) {
    int nFin = (it % 2) ? 2 : 3;
    vector<double> masses = (it % 3 == 0) ? vector<double>{0., 0., 0.}
      : vector<double>{173., 91.2, 0.};
    if (nFin == 2 && it % 3 != 0) masses = {173., 173.};
    double yB = (it % 5 == 0) ? 0. : 2. * (r.flat() - 0.5);
    vector<Vec4> born = randomBorn(r, eCM, nFin, masses, yB);
    int side = 1 + (it % 2 == 0 ? 0 : 1);
    if (it % 7 == 0) side = 3 - side;
    Spl s = spl[it % spl.size()];
    double mSis = (s.idSis == 21) ? 0. : (abs(s.idSis) == 5 ? 4.8
      : (it % 4 == 0 ? 0. : 0.33));
    string name;
    int idDau = DR::detail::daughterId(s.idMo, s.idSis, name);
    DR::ScaleRule rule = DR::ScaleRule::Standard;
    double m2II = (born[0] + born[1]).m2Calc();
    double pT2, z;
    if (abs(idDau) == 5 && s.idMo == 21 && it % 2 == 0) {
      rule = DR::ScaleRule::HeavyQuarkThreshold;
      pT2 = 23.04 * (1. + 0.999 * r.flat());   // [m2b, 2 m2b)
    } else {
      pT2 = pow(10., -1. + 4. * r.flat());
      if (abs(idDau) == 5) pT2 = 2. * 23.04 * (1. + 100. * r.flat());
    }
    z = 0.02 + 0.97 * r.flat();
    double phi = 2. * M_PI * r.flat();
    ++nTry;
    vector<Vec4> real;
    if (DR::branch(born, side, pT2, z, phi, mSis, real, rule)
      != DR::Status::Ok) continue;
    // Pythia-like vetoes are not needed: the map just has to invert.
    vector<int> idReal(real.size(), 23);
    idReal[side - 1] = s.idMo;
    idReal[2 - side] = 21;
    idReal.back() = s.idSis;
    DR::Options opt;
    DR::History h = DR::invert(real, idReal, int(real.size()) - 1, side, opt);
    if (!h.ok()) {
      printf("  inverse status %s (%s) z=%g pT2=%g m2II=%g\n",
        DR::statusName(h.status), h.message.c_str(), z, pT2, m2II);
      ++nFail; continue;
    }
    ++nOk;
    double scale = born[0].e() + born[1].e();
    double dP = maxDev(h.pBorn, born) / scale;
    // Rounding floor: a double-precision momentum of energy E fixes its
    // light-cone component only to ~eps E, i.e. pT2 only to ~eps E^2
    // (times boost factors). Accept |dpT2| < 1e-7 pT2 + 1e-13 E^2.
    double ek = real[0].e() + real[1].e();
    double dV = max({abs(h.pT2 - pT2) / (1e-7 * pT2 + 1e-13 * ek * ek)
      * 1e-7, abs(h.z / z - 1.), dphi(h.phi, phi)});
    worstP = max(worstP, dP);
    worstVar = max(worstVar, dV);
    check(dP < 1e-8, "Born momenta");
    if (dV > 1e-7 && nFail < 12) printf("  dV %.2e: %d->%d+%d pT2 %.6g/%.6g "
      "z %.6g/%.6g phi %.4f/%.4f\n", dV, s.idMo, idDau, s.idSis, h.pT2, pT2,
      h.z, z, h.phi, phi);
    check(dV < 1e-7, "pT2/z/phi");
    check(h.idDaughter == idDau && h.idBorn[side - 1] == idDau, "flavour");
    check(h.scaleRule == rule, "scale rule");
    // Forward with reconstructed variables reproduces the real state.
    vector<Vec4> real2;
    DR::branch(h.pBorn, side, h.pT2, h.z, h.phi, sqrt(h.m2Sister), real2,
      h.scaleRule);
    check(maxDev(real2, real) / scale < 1e-8, "forward(inverse(real))");
  }
  printf("  %d/%d forward branches inverted; worst Born dev %.2e, "
    "worst var dev %.2e\n", nOk, nTry, worstP, worstVar);
}

//==========================================================================

// Map (x1, pT2, z, phi) -> (xa, k) at fixed x2 via the forward replica.
static bool fwdMap(const double v[4], double x2, int side, double mSis,
  double eCM, double out[4], double& eK) {
  vector<Vec4> born(2);
  double xr = (side == 1) ? v[0] : x2, xl = (side == 1) ? x2 : v[0];
  born[0].p(0., 0., 0.5 * xr * eCM, 0.5 * xr * eCM);
  born[1].p(0., 0., -0.5 * xl * eCM, 0.5 * xl * eCM);
  born.push_back(born[0] + born[1]);    // a single massive "final".
  vector<Vec4> real;
  if (DR::branch(born, side, v[1], v[2], v[3], mSis, real)
    != DR::Status::Ok) return false;
  out[0] = 2. * real[side - 1].e() / eCM;
  out[1] = real.back().px(); out[2] = real.back().py();
  out[3] = real.back().pz(); eK = real.back().e();
  return true;
}

static double det4(double a[4][4]) {
  double m[4][4]; for (int i=0;i<4;++i) for (int j=0;j<4;++j) m[i][j]=a[i][j];
  double d = 1.;
  for (int c = 0; c < 4; ++c) {
    int p = c; for (int i = c+1; i < 4; ++i) if (abs(m[i][c]) > abs(m[p][c])) p = i;
    if (p != c) { for (int j = 0; j < 4; ++j) swap(m[p][j], m[c][j]); d = -d; }
    d *= m[c][c];
    for (int i = c+1; i < 4; ++i) { double f = m[i][c] / m[c][c];
      for (int j = c; j < 4; ++j) m[i][j] -= f * m[c][j]; }
  }
  return d;
}

static void testJacobian(Rndm& r) {
  printf("B. finite-difference Jacobian\n");
  const double eCM = 13000.;
  double worst = 0.;
  int n = 0;
  for (int it = 0; it < 400; ++it) {
    int side = 1 + it % 2;
    double mSis = (it % 4 < 2) ? 0. : 1.5;
    double v[4] = { 0.01 + 0.2 * r.flat(), pow(10., 4. * r.flat()),
      0.05 + 0.9 * r.flat(), 2. * M_PI * r.flat() };
    double x2 = 0.01 + 0.2 * r.flat();
    double f0[4], eK;
    if (!fwdMap(v, x2, side, mSis, eCM, f0, eK)) continue;
    double J[4][4]; bool ok = true;
    for (int j = 0; j < 4; ++j) {
      double h = 1e-5 * (j == 3 ? 1. : v[j]);
      double vp[4], vm[4], fp[4], fm[4], e;
      for (int k = 0; k < 4; ++k) { vp[k] = v[k]; vm[k] = v[k]; }
      vp[j] += h; vm[j] -= h;
      ok = ok && fwdMap(vp, x2, side, mSis, eCM, fp, e)
              && fwdMap(vm, x2, side, mSis, eCM, fm, e);
      for (int i = 0; i < 4; ++i) J[i][j] = (fp[i] - fm[i]) / (2. * h);
    }
    if (!ok) continue;
    // d^3k/((2 pi)^3 2E) dxa = Jdr dx1 dpT2 dz dphi.
    double num = abs(det4(J)) / (2. * eK) / pow(2. * M_PI, 3);
    double ref = DR::jacobian(v[2]);
    worst = max(worst, abs(num / ref - 1.));
    ++n;
  }
  printf("  %d points, worst relative deviation %.2e\n", n, worst);
  check(n > 300 && worst < 1e-5, "Jacobian");
}

//==========================================================================

static void testFlavours() {
  printf("C. flavour / status table\n");
  // A simple real configuration: u(+z) g(-z) -> Z(91.2) + emitted.
  Vec4 pa(0., 0., 300., 300.), pb(0., 0., -200., 200.);
  Vec4 k(30., 10., 50., sqrt(30.*30. + 10.*10. + 50.*50.));
  Vec4 Z = pa + pb - k;
  vector<Vec4> p = {pa, pb, Z, k};
  struct Case { int ida, idb, idk, side; DR::Status st; int idDau;
    const char* name; };
  vector<Case> cases = {
    { 2, 21, 21, 1, DR::Status::Ok, 2,  "isr:Q2QG"},
    { 2, 21, 21, 2, DR::Status::Ok, 21, "isr:G2GG"},
    {21, 21, -1, 1, DR::Status::Ok, 1,  "isr:G2QQ"},
    { 2, 21,  2, 1, DR::Status::Ok, 21, "isr:Q2GQ"},
    { 2, 21,  1, 1, DR::Status::NoQCDSplitting, 0, ""},
    { 2, 21,  2, 2, DR::Status::Ok, -2, "isr:G2QQ"},
    { 2, 21, 22, 1, DR::Status::NotQCDParton, 0, ""},
    {11, 21, 21, 1, DR::Status::NotQCDParton, 0, ""},
  };
  for (const Case& c : cases) {
    vector<int> id = {c.ida, c.idb, 23, c.idk};
    DR::History h = DR::invert(p, id, 3, c.side);
    bool ok = h.status == c.st && (c.st != DR::Status::Ok
      || (h.idDaughter == c.idDau && h.splitting == c.name));
    printf("  %3d %3d -> emit %3d side %d : %-15s %s %d\n", c.ida, c.idb,
      c.idk, c.side, DR::statusName(h.status), h.splitting.c_str(),
      h.idDaughter);
    check(ok, "flavour case");
  }
  // findAllHistories on u g -> Z g: 2 candidates.
  vector<int> id = {2, 21, 23, 21};
  auto all = DR::findAllHistories(p, id);
  check(all.size() == 2 && all[0].ok() && all[1].ok(), "findAllHistories");
  // Born filter: allow only q qbar -> Z (rejects u g and g g Borns).
  DR::Options opt;
  opt.bornFilter = [](const vector<int>& b) { return b[0] == -b[1]; };
  auto filt = DR::findHistories(p, id, 3, opt);
  check(filt[0].status == DR::Status::BornRejected
     && filt[1].status == DR::Status::BornRejected, "Born filter");
  // Bad inputs.
  vector<Vec4> bad = p; bad[0].px(1.);
  check(DR::invert(bad, id, 3, 1).status == DR::Status::BadInput,
    "non-collinear beam");
  bad = p; bad[2].e(bad[2].e() + 1.);
  check(DR::invert(bad, id, 3, 1).status == DR::Status::BadInput,
    "momentum conservation");
  check(DR::invert(p, id, 1, 1).status == DR::Status::BadInput, "index");
  // Soft/collinear limit outside: emitted parton with z >= 1 impossible;
  // an emitted parton collinear to the *other* beam has Q2 -> large, fine.
  // Heavy-quark gap: b daughter, gluon mother, pT2 in the dead zone.
  {
    // Construct via the forward map with the standard rule just below 2 m2b.
    vector<Vec4> born = {Vec4(0,0,100,100), Vec4(0,0,-100,100),
      Vec4(0,0,0,200)};
    double z = 0.5, m2b = 23.04;
    // Standard pT2 slightly below 2 m2b while (1-z)(Q2+m2b) >= 2 m2b.
    double pT2 = 2. * m2b - 0.1;
    vector<Vec4> real;
    DR::branch(born, 1, pT2, z, 1.0, 4.8, real);
    vector<int> idr = {21, 21, 25, -5};
    DR::History h = DR::invert(real, idr, 3, 1);
    printf("  b-gap case: %s\n", DR::statusName(h.status));
    check(h.status == DR::Status::NoPythiaSupport, "heavy-quark gap");
  }
}

//==========================================================================

// Live Pythia comparison.
class ISRProbe : public UserHooks {
public:
  ISRProbe(double eCMIn, const ParticleData* pdIn) : eCM(eCMIn), pd(pdIn) {}
  bool canVetoISREmission() override { return true; }
  bool doVetoISREmission(int sizeOld, const Event& ev, int iSys) override {
    if (iSys != 0) return false;
    ++nSeen;
    // Born (before branching) from the unchanged parton system.
    vector<Vec4> pBorn; vector<int> idBorn;
    int inA = partonSystemsPtr->getInA(0), inB = partonSystemsPtr->getInB(0);
    pBorn.push_back(ev[inA].p()); idBorn.push_back(ev[inA].id());
    pBorn.push_back(ev[inB].p()); idBorn.push_back(ev[inB].id());
    for (int i = 0; i < partonSystemsPtr->sizeOut(0); ++i) {
      int j = partonSystemsPtr->getOut(0, i);
      pBorn.push_back(ev[j].p()); idBorn.push_back(ev[j].id());
    }
    // Real: new copies (inA, inB, outs) then sister (last).
    int side = (ev[sizeOld].status() == -41) ? 1 : 2;
    vector<Vec4> pReal; vector<int> idReal;
    for (int i = sizeOld; i < ev.size(); ++i) {
      pReal.push_back(ev[i].p()); idReal.push_back(ev[i].id());
    }
    int iSis = int(pReal.size()) - 1;
    int idSis = idReal[iSis];
    if (!DR::detail::isQCD(idSis)) { ++nNonQCD; return false; }
    DR::Options opt;
    opt.eCM = eCM; opt.particleData = pd;
    auto hs = DR::findHistories(pReal, idReal, iSis, opt);
    const DR::History& h = hs[side - 1];
    const DR::History& o = hs[2 - side];
    stat[string(DR::statusName(h.status)) + " (Pythia side)"]++;
    stat[string(DR::statusName(o.status)) + " (other side)"]++;
    if (!h.ok()) {
      if (nFailLive++ < 10)
        printf("  live: status %s (%s) id %d->%d+%d pT=%g\n",
          DR::statusName(h.status), h.message.c_str(), idReal[side-1],
          idBorn[side-1], idSis, ev.back().scale());
      return false;
    }
    ++nOkLive;
    if (side == 1) ++nSide1; else ++nSide2;
    if (h.scaleRule == DR::ScaleRule::HeavyQuarkThreshold) ++nThr;
    if (h.caveats & DR::CaveatSisterMass) ++nMassCav;
    double scale = pBorn[0].e() + pBorn[1].e();
    double dP = maxDev(h.pBorn, pBorn) / scale;
    double pT2rec = pow2(ev.back().scale());
    double zRec = pBorn[side - 1].e() / pReal[side - 1].e();
    double ek = pReal[0].e() + pReal[1].e();
    double dV = max(abs(h.pT2 - pT2rec) / (1e-7 * pT2rec + 1e-13 * ek * ek)
      * 1e-7, abs(h.z / zRec - 1.));
    bool idOk = (h.idBorn == idBorn);
    worstP = max(worstP, dP); worstV = max(worstV, dV);
    if (dP > 1e-8 || dV > 1e-7 || !idOk) {
      if (nBad++ < 10) printf("  live mismatch: dP %.2e dV %.2e ids %d "
        "(%s, side %d, pT2 %g vs %g)\n", dP, dV, int(idOk),
        h.splitting.c_str(), side, h.pT2, pT2rec);
    }
    // Forward replica with reconstructed variables == Pythia record.
    vector<Vec4> real2;
    DR::branch(h.pBorn, side, h.pT2, h.z, h.phi, sqrt(h.m2Sister), real2,
      h.scaleRule);
    double dF = maxDev(real2, pReal) / scale;
    worstF = max(worstF, dF);
    if (dF > 1e-8 && nBad++ < 10) printf("  live forward mismatch %.2e\n", dF);
    // Fractions vs Pythia's beam-record convention.
    double dx = abs(h.xDaughter - 2. * pBorn[side - 1].e() / eCM);
    if (dx > 1e-10 && nBad++ < 10) printf("  live x mismatch %.2e\n", dx);
    return false;
  }
  double eCM; const ParticleData* pd;
  int nSeen = 0, nNonQCD = 0, nOkLive = 0, nFailLive = 0, nBad = 0;
  int nSide1 = 0, nSide2 = 0, nThr = 0, nMassCav = 0;
  double worstP = 0., worstV = 0., worstF = 0.;
  std::map<string, int> stat;
};

static void testLive(const vector<string>& procs, bool fsr, int nEv) {
  Pythia pythia("../share/Pythia8/xmldoc", false);
  pythia.readString("Beams:eCM = 13000.");
  for (const string& s : procs) pythia.readString(s);
  pythia.readString("PartonLevel:MPI = off");
  pythia.readString("PartonLevel:FSR = " + string(fsr ? "on" : "off"));
  pythia.readString("HadronLevel:all = off");
  pythia.readString("SpaceShower:QEDshowerByQ = off");
  pythia.readString("SpaceShower:QEDshowerByL = off");
  pythia.readString("TimeShower:QEDshowerByQ = off");
  pythia.readString("TimeShower:QEDshowerByL = off");
  pythia.readString("BeamRemnants:primordialKT = off");
  pythia.readString("Next:numberCount = 0");
  pythia.readString("Print:quiet = on");
  auto probe = make_shared<ISRProbe>(13000., &pythia.particleData);
  pythia.setUserHooksPtr(probe);
  string why;
  bool compat = DR::compatibleSettings(pythia.settings, why);
  if (!pythia.init()) { printf("  init failed\n"); ++nFail; return; }
  for (int i = 0; i < nEv; ++i) pythia.next();
  printf("  [%s%s] ISR branchings %d (non-QCD %d), inverted %d "
    "(side1 %d side2 %d, b/c threshold %d, sister-mass caveat %d)\n",
    procs[0].c_str(), fsr ? ", FSR on" : "", probe->nSeen, probe->nNonQCD,
    probe->nOkLive, probe->nSide1, probe->nSide2, probe->nThr,
    probe->nMassCav);
  printf("    worst Born dev %.2e, worst pT2/z dev %.2e, worst forward dev "
    "%.2e; settings compatible: %s %s\n", probe->worstP, probe->worstV,
    probe->worstF, compat ? "yes" : "no", why.c_str());
  for (auto& s : probe->stat) printf("    %-32s %d\n", s.first.c_str(),
    s.second);
  check(probe->nOkLive > 0 && probe->nFailLive == 0 && probe->nBad == 0,
    "live Pythia");
  check(probe->nSide1 > 0 && probe->nSide2 > 0, "both beams exercised");
  check(probe->nMassCav == 0, "sister mass equals Pythia m0");
}

//==========================================================================

int main(int argc, char* argv[]) {
  int nEv = (argc > 1) ? atoi(argv[1]) : 2000;
  Rndm r(4711);
  testRoundTrip(r);
  testJacobian(r);
  testFlavours();
  {
    Pythia p("../share/Pythia8/xmldoc", false);
    string why;
    check(DR::compatibleSettings(p.settings, why) == false, "MPI default");
    p.readString("PartonLevel:MPI = off");
    p.readString("SpaceShower:QEDshowerByQ = off");
    p.readString("SpaceShower:QEDshowerByL = off");
    check(DR::compatibleSettings(p.settings, why), "compatible settings");
    p.readString("SpaceShower:dipoleRecoil = on");
    check(!DR::compatibleSettings(p.settings, why), "dipoleRecoil flagged");
    printf("  settings check with dipoleRecoil on: %s\n", why.c_str());
  }
  printf("D. live Pythia SimpleSpaceShower\n");
  testLive({"WeakSingleBoson:ffbar2gmZ = on", "23:onMode = off",
    "23:onIfAny = 11", "PhaseSpace:mHatMin = 60."}, false, nEv);
  testLive({"HiggsSM:gg2H = on", "25:mayDecay = off"}, false, nEv);
  testLive({"Top:gg2ttbar = on", "Top:qqbar2ttbar = on",
    "6:mayDecay = off"}, true, nEv);
  testLive({"HardQCD:all = on", "PhaseSpace:pTHatMin = 50."}, true, nEv);
  printf("%s: %d failures\n", nFail ? "FAILED" : "PASSED", nFail);
  return nFail ? 1 : 0;
}
