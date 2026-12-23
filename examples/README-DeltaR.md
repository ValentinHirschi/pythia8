# MC@NLO-Δr hooks for Pythia 8.318

This branch starts at the official `pythia8318` release. It adds two
header-only interfaces for the Simple shower and a read-only threshold
query in `SimpleSpaceShower.h`. Ordinary evolution is unchanged. Build
with `./configure && make` and use the matching headers and library.

* `Pythia8Plugins/DeltaRShower.h` supplies the auxiliary trial used by
  [MadGraph7](https://github.com/madGraphTeam/MadGraph7/tree/mcatnlo_deltar).
  Construct one `DeltaRShower(EA, EB, nBornColoured)` per thread and
  configuration. Call `first(legs, scalup, seed)` with on-shell lab
  momenta in GeV, Les Houches colours, the two massless incoming
  partons in +z, −z order, then the Born finals. Each `DeltaRLeg`
  is `{id, col, acol, e, px, py, pz}`. Seeds range from 1 to 900000000.
  The result is `{pt, kind}` for the first accepted QCD branching
  (1 ISR, 2 FSR) or `{0, 0}` for no branching. A parton-level retry
  raises `DeltaRShowerRetry`. The caller can leave the entire row unchanged.
  Other errors raise `DeltaRShowerError`. This trial samples one auxiliary
  scale. It supplies neither a differential density nor a reusable shower
  history. The full configuration is in `settingsList`.
* `forcedPtMax(idA, idB)` returns a conservative upper bound in GeV
  on the ordering scale of forced QCD evolution for two incoming PDG
  codes. Zero means that neither leg needs a forced step. Near the
  heavy PDF threshold the Simple shower can generate a backward
  splitting even for arbitrarily small fixed coupling. With the default
  masses the bounds are 2.12 GeV for charm and 6.79 GeV for bottom.
  The auxiliary test in MG7 therefore requires `pt > max(q, bound)`.
  This can reject ordinary emissions in that interval too. The caller
  keeps the full trial count and the original shower start for any
  incoming state with a positive bound. The query assumes the specified
  Simple QCD configuration with QED, weak radiation and MPI off.
  It does not certify other settings or a change of PDF scheme.
* `Pythia8Plugins/DeltaRHistories.h` is a separate kinematic check.
  It inverts global-recoil initial–initial QCD branchings and exposes
  the phase-space Jacobian. Read the status and caveat flags, especially
  the emitted mass. No colour, PDF, acceptance or Sudakov factor is included.
  The MG7 forward-trial calculation does not depend on this check.
* `SpaceShower:lightPDFScaleMin`, `SpaceShower:QCDtrialFactor` and
  `SpaceShower:thresholdTrialFactor` serve beam PDFs that start above
  the shower cutoff. The defaults leave the evolution unchanged. See
  the Spacelike Showers page of the manual.

From the root of the built tree, run the checks with a C++17 compiler.

```sh
export PYTHIA8DATA="$PWD/share/Pythia8/xmldoc"
for name in mainDeltaRShower mainDeltaRHistories; do
    c++ -O2 -std=c++17 -Iinclude "examples/$name.cc" -o "$name" \
        -Llib -Wl,-rpath,"$PWD/lib" -lpythia8 -ldl
    "./$name" 5000 || exit 1
done
```

The first check compares fast termination against uninterrupted showers
at identical seeds and checks forced heavy evolution at weak coupling.
The second checks the inverse, its Jacobian and live
branchings on both beams.
