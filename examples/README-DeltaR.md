# MC@NLO-Δr hooks for Pythia 8.318

This branch starts at the official `pythia8318` release. It adds two
header-only interfaces for the Simple shower and leaves the ordinary
shower unchanged. Use the source tree after `./configure && make` or
install the headers alongside the same Pythia release.

* `Pythia8Plugins/DeltaRShower.h` supplies the auxiliary trial used by
  [MadGraph7](https://github.com/madGraphTeam/MadGraph7/tree/mcatnlo_deltar).
  Construct one `DeltaRShower(EA, EB, nBornColoured)` per thread and
  configuration. Call `first(legs, scalup, seed)` with on-shell lab
  momenta in GeV, Les Houches colours, the two massless incoming
  partons in +z, −z order, then the Born finals. Each `DeltaRLeg`
  is `{id, col, acol, E, px, py, pz}`. Seeds range from 1 to 900000000.
  The result is `{pt, kind}` for the first accepted QCD branching
  (1 ISR, 2 FSR) or `{0, 0}` for no branching. A parton-level retry
  raises `DeltaRShowerRetry`. The caller can leave the entire row unchanged.
  Other errors raise `DeltaRShowerError`. This trial samples one auxiliary
  scale. It supplies neither a differential density nor a reusable shower
  history. The full configuration is in `settingsList`.
* `Pythia8Plugins/DeltaRHistories.h` is a separate kinematic check.
  It inverts global-recoil initial–initial QCD branchings and exposes
  the phase-space Jacobian. Read the status and caveat flags, especially
  the emitted mass. No colour, PDF, acceptance or Sudakov factor is included.
  The MG7 forward-trial calculation does not depend on this check.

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
at identical seeds. The second checks the inverse, its Jacobian and live
branchings on both beams.
