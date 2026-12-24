// mainDeltaRProfile.cc is a part of the PYTHIA event generator.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Write the post-init infrared profile of the Simple QCD showers as a
// stable "key = value" text record (see Pythia8Plugins/DeltaRProfile.h).
//
// usage: mainDeltaRProfile eBeamA eBeamB ["Key = value" ...] [-o file]
//
// The beams default to p p (Beams:frameType = 2). A cheap hard process
// (WeakSingleBoson:ffbar2gmZ) is switched on only so that init() succeeds;
// it does not enter the shower initialisation. Print:quiet keeps stdout
// clean for the record. Extra settings are applied
// after these defaults, in the order given, so they can override them.
// Exit status 0 on success, 1 on bad usage, 2 on a failed init or a
// rejected setting.

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/DeltaRProfile.h"
#include <fstream>
#include <iostream>

using namespace Pythia8;

int main(int argc, char* argv[]) {

  std::vector<std::string> extra;
  std::string outFile;
  std::vector<std::string> pos;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "-o") {
      if (++i >= argc || !outFile.empty()) { pos.clear(); break; }
      outFile = argv[i];
    }
    else if (a == "-h" || a == "--help") { pos.clear(); break; }
    else if (pos.size() < 2) pos.push_back(a);
    else extra.push_back(a);
  }
  if (pos.size() != 2) {
    std::cerr << "usage: mainDeltaRProfile eBeamA eBeamB"
                 " [\"Key = value\" ...] [-o file]\n";
    return 1;
  }

  Pythia pythia("", false);
  std::vector<std::string> s = {
    "Beams:frameType = 2", "Beams:idA = 2212", "Beams:idB = 2212",
    "Beams:eA = " + pos[0], "Beams:eB = " + pos[1],
    "WeakSingleBoson:ffbar2gmZ = on",
    "Print:quiet = on",
    "Init:showProcesses = off", "Init:showMultipartonInteractions = off",
    "Init:showChangedSettings = off", "Init:showChangedParticleData = off",
    "Next:numberCount = 0"};
  for (auto& x : extra) s.push_back(x);
  for (auto& x : s)
    if (!pythia.readString(x, false)) {
      std::cerr << "mainDeltaRProfile: rejected setting \"" << x << "\"\n";
      return 2;
    }
  if (pythia.settings.mode("PartonShowers:model") != 1) {
    std::cerr << "mainDeltaRProfile: needs PartonShowers:model = 1\n";
    return 2;
  }
  if (!pythia.init()) {
    std::cerr << "mainDeltaRProfile: Pythia::init() failed\n";
    return 2;
  }

  DeltaRProfile prof;
  try { prof = deltaRProfile(pythia); }
  catch (const std::exception& e) {
    std::cerr << "mainDeltaRProfile: " << e.what() << "\n";
    return 2;
  }

  std::ofstream fout;
  if (!outFile.empty()) {
    fout.open(outFile);
    if (!fout) { std::cerr << "cannot write " << outFile << "\n"; return 1; }
  }
  std::ostream& os = outFile.empty() ? std::cout : fout;
  os << "# command:";
  for (int i = 1; i < argc; ++i) os << " '" << argv[i] << "'";
  os << "\n";
  prof.write(os);
  if (!os.flush()) {
    std::cerr << "mainDeltaRProfile: could not write profile\n";
    return 1;
  }
  return 0;
}
