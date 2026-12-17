// DeltaREvolution.h is a part of the PYTHIA event generator.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Inputs for an external calculation of the first perturbative QCD
// emission. Use after init(), before the first event. The query uses the
// installed proton PDFs, including an injected setPDFPtr(), and never
// samples a branching. See README-DeltaRProfile.md for scope and units.

#ifndef Pythia8_DeltaREvolution_H
#define Pythia8_DeltaREvolution_H

#include "Pythia8Plugins/DeltaRProfile.h"
#include <cmath>
#include <stdexcept>

namespace Pythia8 {

class DeltaREvolution {

public:

  // BeamParticle copies share the PDF handles and their caches. A fresh
  // getPDFPtr(id) could instead open a different, settings-selected set.
  explicit DeltaREvolution(Pythia& pythia)
    : profile(deltaRProfile(pythia)),
      beams{pythia.beamA, pythia.beamB} {
    if (profile.idA != 2212 || profile.idB != 2212 ||
        !profile.isrQCD || !profile.fsrQCD)
      throw std::invalid_argument("DeltaREvolution requires pp QCD showers");
  }

  const DeltaRProfile profile;

  // xf(x,mu^2) of the unconditioned incoming beam, for one hard system.
  // The beam index is 1 (A) or 2 (B). Use signed PDG flavour numbers and
  // a scale in GeV. This function never samples a valence/sea assignment.
  double xf(int beam, int id, double x, double mu) {
    if ((beam != 1 && beam != 2) ||
        !(id == 21 || (id != 0 && id >= -5 && id <= 5)) ||
        !(x > 0. && x <= 1. && mu > 0. && std::isfinite(mu * mu)))
      throw std::invalid_argument("DeltaREvolution: invalid ISR query");
    double f = beams[beam - 1].xf(id, x, mu * mu);
    if (!std::isfinite(f))
      throw std::runtime_error("DeltaREvolution: nonfinite beam density");
    return f;
  }

private:
  BeamParticle beams[2];

};

} // namespace Pythia8

#endif // Pythia8_DeltaREvolution_H
