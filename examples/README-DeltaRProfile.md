# QCD shower scales for external matching

Use [DeltaRProfile.h](../include/Pythia8Plugins/DeltaRProfile.h) to query the
two Simple showers immediately after a successful `Pythia::init()`, before
the first event. A profile contains the effective scales at initialization.
Request a new one after changing the settings and reinitializing the run.

```cpp
#include "Pythia8Plugins/DeltaRProfile.h"

auto prof = Pythia8::deltaRProfile(pythia);
prof.write(std::cout);
double rho = prof.isrDamping(q);
double alpha = prof.isrAlphaS(q);
```

The call takes cutoffs, heavy thresholds and a copy of each coupling from
the live showers through `qcdProfile()`. The ISR accessor also returns its
screening scale and the minimum scale squared for its two-loop correction.
A query can only update the copy's coupling cache. The adapter records the
input settings and beam energies separately. It consumes no random numbers
or events. A missing or unsupported shower raises `std::runtime_error`.

## Export a run profile

Build [mainDeltaRProfile.cc](mainDeltaRProfile.cc) like the other examples,
or use a compiled Pythia installation with this branch's headers.

```sh
c++ -std=c++17 -I"$PYTHIA8/include" mainDeltaRProfile.cc \
    -L"$PYTHIA8/lib" -Wl,-rpath,"$PYTHIA8/lib" -lpythia8 -ldl -o mainDeltaRProfile
./mainDeltaRProfile 6500 6500 "4:m0=1.5" "5:m0=4.8" \
    "SpaceShower:alphaSvalue=0.118" "TimeShower:alphaSvalue=0.118" \
    "SpaceShower:dipoleRecoil=off" -o example.profile
```

The two energies are in GeV. The example selects proton beams and a
single-boson process for initialization. Subsequent arguments override
settings in order. Include the same tune, masses, coupling, PDFs and
shower settings as in the physics run. Omit `-o` to use standard output.
The example returns 1 for usage or file errors and 2 for settings or
initialization errors.

The record starts with comments prefixed by `#`. Read each `key = value`
at the first equals sign and require a final `end`. Format 1 uses GeV,
17 significant digits for reals and 0 or 1 for flags. The complete list of
fields is in `DeltaRProfile::write()`. Typical 13 TeV values are

```text
isr.pT0 = 2
isr.pTmin = 0.20000000000000001
fsr.pTmin = 0.5
isr.forcedCharm = 2.1213203435596428
isr.forcedBottom = 6.7882250993908562
```

The effective cutoffs include any raise needed to keep the coupling
finite. The flags `*.pTminRaised` track the difference from the settings.
`isrPT0` includes the energy dependence and the choice of a common MPI
scale. `isrDamping(q)` is q²/(q² + pT0²). The trial coupling uses q² +
pT0² for ISR and q² for FSR, with the corresponding scale multiplier.
At order zero it returns the fixed coupling. Query it within shower
support. The forced heavy-branch coupling, special gluon conversion
rescalings and uncertainty variations need separate treatment. The PDF
fields record input setting words and the LHAPDF preference flag. They
cannot identify an arbitrary PDF object supplied by the caller.

## Reconstruct a specified history

The momentum arguments accept `Vec4` or `double[4]` in (E, px, py, pz)
order. The result `DeltaRProfileEvol` contains `valid`, `pT`, `pT2`,
`Q2`, `z` and `pTorig`. Check `valid` before using the result.

* `deltaRProfileISR(pA, pB, pC, m2Forced)` takes the incoming mother,
  the other incoming leg and the emitted parton. Use the non-dipole recoil
  convention. The squared evolution scale is (1−z)(Q² + m2Forced), where
  z = (pA+pB−pC)²/(pA+pB)² and Q² = −(pA−pC)². The default mass term is
  zero. For a forced backward heavy conversion, supply `isrMc²` or
  `isrMb²`. The upper end is the smaller of the leg's start and the
  corresponding `forcedCharm` or `forcedBottom`.
* `deltaRProfileFSR(pRad, pEmt, pRec, split)` uses the daughters and the
  recoiler. For global recoil use the incoming sum minus both daughters.
  For local recoil use the colour partner. For an initial-state partner
  call `deltaRProfileFSRInitialRecoiler` with its incoming momentum.
  The squared evolution scale is z(1−z)(Q² − m²_parent).
* Pass `DeltaRProfileSplit::QtoQG`, `GtoGG` or `GtoQQ`.
  `deltaRProfileFSRAccepts(prof, evol, split)` checks the gluon
  resolution condition. For Q → Qg this is
  q(1 − m²/Q²) ≥ `fsrPTmin`. For g → gg it is q ≥ `fsrPTmin`.
  The gluon resolution condition does not apply to g → qq̄.

The caller chooses the history and recoil system. The scale calculation
alone cannot decide full kinematic support, shower dead zones, rapidity
ordering, or which emission uses global recoil. It supplies neither the
branching probability nor a Sudakov factor.

## Fetch the PDF from the initialized shower

`Pythia8Plugins/DeltaREvolution.h` provides two inputs to a calculation
of the first perturbative emission. It does not generate an event.

```cpp
Pythia8::DeltaREvolution evolution(pythia);  // after init(), before next()
double coupling = evolution.profile.isrAlphaS(t);
double xf = evolution.xf(1, 21, x, t);       // gluon, beam A, scale in GeV
```

The profile is a snapshot. The two copies of `BeamParticle` share the
installed PDF handles. This honours an application that supplied its own
PDFs with `setPDFPtr`, even when the settings report a different set.
Use one instance per initialized pp shower. Keep the shower alive and
avoid concurrent access to its PDF caches. Rebuild the instance after
a new initialization.

`xf` accepts beam 1 or 2, a signed five-flavour quark PDG code or 21,
the momentum fraction and a positive scale in GeV. It returns x times
the ordinary beam density at that scale. It does not include multiple
interaction rescaling, remnant depletion, forced heavy-flavour branchings,
or an initial-state splitting function. The caller chooses the two scales
for an evolution ratio and handles zero support. The method uses neither
shower trials nor random numbers.
