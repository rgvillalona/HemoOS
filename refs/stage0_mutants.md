# Stage 0: the planted errors

Twelve small changes of the kind a restructure makes by accident, planted one at a time in a scratch
copy of the repository. For each, two layers are run against what was saved before the change:
`test/runtests.jl` (the unit tests and the checks that run in seconds) and
`test/regress.jl run quick` (the fast alarm, which re-runs ten outputs and compares them line for line).
A change nothing notices is a hole in the net, and is listed as one.

The control, C0, is the same copy with no change at all: both layers must pass it.

| | what is changed | where |
| --- | --- | --- |
| C0 | control: no change at all | -- |
| M01 | the one fitted parameter of the clotting switch, 0.2% higher | `src/surface.jl` |
| M02 | network flow: conductance with diameter to the power 3.98 instead of 4 | `src/vesselnet.jl` |
| M03 | clot cascade: first round uses thresholds 1% lower | `src/vesselnet.jl` |
| M04 | blood oxygen: half-saturation pressure 27.0 instead of 26.8 mmHg | `src/o2transport.jl` |
| M05 | tissue oxygen: largest consumption rate 0.7% higher | `src/oxygen.jl` |
| M06 | large-network flow solver: default tolerance 1e-9 instead of 1e-12 | `src/bignet.jl` |
| M07 | clotting chemistry: one rate constant (k16) 1.3% higher | `src/hockin_mann.jl` |
| M08 | cells: mean time to death in anoxia 47 h instead of 48 h | `src/cells.jl` |
| M09 | a study script (not the model): spread of vessel widths 0.31 instead of 0.3 | `scripts/aps_cascade.jl` |
| M10 | statistics: default seed of the bootstrap 2 instead of 1 | `src/stats.jl` |
| M11 | oxygen-to-tissue-factor loop: gain applied 1% weaker | `src/loop.jl` |
| M12 | fibrin: gel point at 21% of fibrinogen converted instead of 20% | `src/fibrin.jl` |

## What each layer noticed

(The run is still going; the table goes here when it finishes.)

