# Hooks for MC@NLO-ρ in the Simple shower

[MadGraph7](https://github.com/MadGraphTeam/MadGraph7) uses these header-only
interfaces to generate the first emission of an event together with the hard
process, with the coupling, the thresholds and the parton densities of the
shower. Ordinary evolution is unchanged. Build with `./configure && make`
and use the matching headers and library.

* `Pythia8Plugins/DeltaREvolution.h` supplies these inputs of an initialized
  shower. See [README-DeltaRProfile.md](README-DeltaRProfile.md).
* `Pythia8Plugins/DeltaRShower.h` runs a trial shower and returns the scale
  of its first emission. Construct one `DeltaRShower(EA, EB, nBornColoured)`
  per thread and configuration. Call `first(legs, scalup, seed)` with on-shell
  lab momenta in GeV, Les Houches colours, the two massless incoming
  partons in +z, −z order, then the Born finals. Each `DeltaRLeg`
  is `{id, col, acol, e, px, py, pz}`. Seeds range from 1 to 900000000.
  The result is `{pt, kind}` for the first accepted QCD branching
  (1 ISR, 2 FSR) or `{0, 0}` for no branching. A parton-level retry
  raises `DeltaRShowerRetry`. The caller can then leave the event unchanged.
  Other errors raise `DeltaRShowerError`. The trial supplies neither a
  differential density nor a reusable shower history. The full
  configuration is in `settingsList`.
* `forcedPtMax(idA, idB)` returns a conservative upper bound in GeV
  on the ordering scale of forced QCD evolution for two incoming PDG
  codes. Zero means that neither leg needs a forced step. Near the
  heavy PDF threshold the Simple shower can generate a backward
  splitting even for arbitrarily small fixed coupling. With the default
  masses the bounds are 2.12 GeV for charm and 6.79 GeV for bottom.
  The query assumes the specified Simple QCD configuration with QED, weak
  radiation and MPI off. It does not certify other settings or a change of
  PDF scheme.
* `SpaceShower:lightPDFScaleMin`, `SpaceShower:QCDtrialFactor` and
  `SpaceShower:thresholdTrialFactor` serve beam PDFs that start above
  the shower cutoff. The defaults leave the evolution unchanged. See
  the Spacelike Showers page of the manual.

From the root of the built tree, run the check with a C++17 compiler. It
compares the trials with complete showers at identical seeds and checks
forced heavy evolution at weak coupling.

```sh
export PYTHIA8DATA="$PWD/share/Pythia8/xmldoc"
c++ -O2 -std=c++17 -Iinclude examples/mainDeltaRShower.cc -o mainDeltaRShower \
    -Llib -Wl,-rpath,"$PWD/lib" -lpythia8 -ldl
./mainDeltaRShower 5000
```
