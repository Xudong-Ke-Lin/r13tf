# r13tf

r13tf solves the two-fluid moment models of

> X. Ke Lin, S. T. Millmore and N. Nikiforakis, *Regularised Grad closure for the two-fluid 13-moment plasma model*, Journal of Plasma Physics (under revision).

It is a C++17 finite-volume code on one uniform Cartesian grid in one or two dimensions, with optional OpenMP threading. It reads input decks in the AMReX ParmParse format and writes AMReX plotfiles. No external libraries are needed. The decks in `inputs/` and the command lines in `scripts/paper_runs.sh` give the calculations reported in the paper.

## Models

The model is chosen by `mat.sharpProblem` (or `mat.diffuseProblem` when `mat.numberOfSharpMaterials = 0`) and the closure by `swi.closure`.

| Problem class | Model | Closures and options | Dimensions |
|---|---|---|---|
| `TwoFluid13MPlasma` | Two-fluid 13-moment: ρ, ρu, ℰ_ij and ℋ_i per species, with B and E | `Grad`, `GradReg` (R13), `GradRegLinear`, `Pearson`. Optional pressure and heat-flux diffusion (`swi.useHeatFlux = 1`, `sim.solveResistiveTerms = 1`) | 1D, 2D |
| `TwoFluid10MPlasma` | Two-fluid 10-moment: ρ, ρu and ℰ_ij per species | Zero heat flux, or the trace-free Landau-fluid closure of Allmann-Rahn et al. with k₀ = 1/d_s (`swi.useHeatFlux = 1`, `sim.solveResistiveTerms = 1`) | 1D, 2D |
| `TwoFluidPlasma` | Two-fluid 5-moment, ideal gas | none | 1D, 2D |
| `Electron13MePoisson` | Electron 13-moment with fixed ions, E from Gauss's law | `None` (Grad), `GradReg`, `GradRegFull`, `Pearson`. `sim.neutralGas`, `sim.collisions` (BGK), `sim.collisionLaw` | 1D |
| `Electron10MePoisson` | Electron 10-moment with fixed ions | `None`, `GaussianReg`, `LandauReg`. Landau-fluid term with `swi.useHeatFlux = 1` and `sim.solveResistiveTerms = 1`, `swi.landauVariant = trace_free` or `energy_cons`, k₀ = `sim.kappa` | 1D |

The regularisation rate of the R13 closure is ν = max(a ν̂, ν_min) with a = `sim.regNuFactor` (default 1) and ν_min = `sim.regNuFloor` (default 1/`sim.Kn`, which is 10 with the default `sim.Kn = 0.1`). The electron classes use ν = max(a Pr ν̂, `sim.regNuFloor`) with Pr = `sim.regPrandtl`.

## Building

```
cmake -S . -B build
cmake --build build -j
```

This builds `build/r13tf1d` and `build/r13tf2d`. A C++17 compiler and CMake 3.13 or later are needed, nothing else. OpenMP is used if CMake finds it (`-DR13TF_OPENMP=OFF` to switch it off). Running `ctest` in `build` checks the linear solvers.

Without CMake, each executable can be built with one compiler call:

```
mkdir -p build
for d in 1 2; do g++ -O3 -std=c++17 -fopenmp -DSPACEDIM=$d -o build/r13tf${d}d $(find src -name '*.cpp'); done
```

## Running

```
build/r13tf1d inputs/LandauDampingk3 amr.plot_file=out/plt
build/r13tf2d inputs/HarrisReconnection adv.stop_time=25 amr.plot_file=gem/plt
```

The first argument is a deck in the AMReX ParmParse format. Any `key=value` after it overrides the deck, and the last definition of a key wins. Keys for features that are not included, such as checkpointing and mesh refinement, are ignored. Settings that would change the calculation but are not implemented stop the run with a message. The material file named in the deck (`adiabaticIndex`) is looked for relative to the working directory, then the deck's directory, then `inputs/MaterialData`.

A run can continue from a plotfile written by r13tf, with `amr.restart_from_plotfile=<plotfile directory>`. The conservative variables, the time and the step number are read from the plotfile, and the deck must describe the same grid. The plotfiles hold the state in double precision and no other quantity carries over from one step to the next, so the continued run is identical to an uninterrupted one.

If a step leaves a non-finite value in any cell, the run stops with a message that gives the step, the time, the cell and the variable, and exits with status 1. No plotfile is written for that step.

Output follows `amr.plot_file`, `amr.plot_int` and `amr.plot_per`, with a plotfile at the start and at the end. Each plotfile holds the conservative variables of the model followed by derived quantities such as velocities, pressures and heat fluxes. The plotfiles can be read with yt, VisIt, ParaView or the AMReX tools, and with `scripts/amrex_plotfile.py`, which needs only NumPy:

```python
from amrex_plotfile import read_plotfile
pf = read_plotfile("out/plt05242")
pf.time, pf.x, pf["E_x"]
```

## Input decks and the runs in the paper

`inputs/` holds the decks of the paper: `LandauDampingk3` (§4.1), `ShockTubeM140`, `ShockTubeM207` and `ShockTubeM338` (§4.2), `BrioWuAbgrall` and `BrioWuAbgrallM100` (§4.3), `HarrisReconnection` (GEM, §4.4) and `LHDIes` (§4.5). The other cases are these decks with a few overrides. `scripts/paper_runs.sh list` prints every case with its full command, and `scripts/paper_runs.sh run 'landau_r13_*'` runs a group of them. Some common overrides:

| Case | Overrides |
|---|---|
| Landau, other wavenumbers | `sim.k=0.4 geometry.prob_hi="15.707963267948966 1.0 1.0"` |
| R13 with ν scaled by a | `sim.regNuFactor=a` |
| R13 with floor ν_min = f | `sim.regNuFloor=f` |
| Brio–Wu with δ_i = 0.1 | `sim.chargeToMassRatio=10` |
| 10-moment with the Landau-fluid closure (GEM) | `mat.sharpProblem=TwoFluid10MPlasma swi.useHeatFlux=1 sim.solveResistiveTerms=1` |
| 10-moment Landau damping, k₀ | `mat.diffuseProblem=Electron10MePoisson swi.closure=None swi.useHeatFlux=1 sim.solveResistiveTerms=1 sim.kappa=k0` |
| 5-moment | `mat.sharpProblem=TwoFluidPlasma` |
| GEM R13 with the first-order fallback | `sim.moodFallback=1 sim.moodLambdaMin=0.3` |

Six cases continue from a plotfile of another case, as the calculations in the paper did. The GEM base run continues with the fallback from t = 20, and each of the four regularisation-rate variants continues with the fallback from its own output at t = 15. The 1024 × 512 run continues with the fallback from t = 17.5. For these GEM curves, use the parent output up to the restart and the continuation thereafter. The GEM run with the sub-cycled electromagnetic source runs from t = 0 with the fallback switched on throughout. In this run, as in the base run, the fallback first acts after t = 20.

Pass case names to `run` in execution order, with each parent before its continuation. For example, `scripts/paper_runs.sh run gem_r13 gem_r13_mood` runs the GEM base calculation and its continuation with the fallback. A quoted shell pattern runs its matching cases in catalogue order.

Calculations that break down, as reported in the paper, stop with a message and are listed as failed, and the script then exits with status 1.

Rough run times on two cores: Landau 4 to 15 s, a shock tube about 20 min, GEM 512 × 256 to t = 10 about 5 h. On eight threads of a shared node, GEM 512 × 256 to t = 10 took 1.9 h and LHDI 256 × 512 to t = 7.75 took 15 h. The two-fluid 13-moment Brio–Wu runs take about two days, because Δt is set by c and the electron regularisation is sub-cycled several thousand times per step.

## Numerical method

The scheme is the one described in §3 of the paper.

* Finite volumes with the FORCE-α flux (α = `mat.forceAlpha`, default 5) on the fluid variables, and third-order WENO (`RiccardoWENO`) or slope-limited piecewise-linear (MUSCL) reconstruction (`PiecewiseLinear`) on the conservative variables. The piecewise-linear slope equals minmod when both one-sided differences have magnitude at least 10⁻¹⁰. To form their ratio r, the solver replaces smaller magnitudes by 10⁻¹⁰, preserving the sign and treating zero as positive. It multiplies the original centred difference by min(2r/(1 + r), 2/(1 + r)) for r > 0 and uses a zero slope otherwise.
* SSP Runge–Kutta of order `swi.RK` (1 to 3) for the fluxes.
* With an IMEX flux method (`WENOHLLCIMEX`, `HLLCUnsplitIMEX`), one Crank–Nicolson step of Maxwell's equations per time step. Otherwise the explicit Rankine–Hugoniot Maxwell flux (`HLLCUnsplit`).
* A locally implicit midpoint update of the electromagnetic sources, applied for Δt/2 before and after the fluxes.
* The regularisation and diffusion terms in explicit sub-steps within each half step, with the number of sub-steps set by their stability limit.
* A projection of E onto Gauss's law (`projectionNotGOL` in 2D, `projectionPoisson` for the 1D electron models).
* Optionally, an a posteriori first-order fallback of MOOD type on cells whose pressure tensor leaves the admissible set (`sim.moodFallback`).

The time step is C min(Δx_d/s) over cells and directions, where s is the model's largest wave-speed estimate. With the explicit Maxwell flux s = c. With the implicit Maxwell step s is replaced by c when it exceeds c, except with the 1D Poisson projection.

The elliptic problems of the Maxwell step and of the projection are solved directly. In 2D the operator is diagonalised along one direction with discrete Fourier, sine or cosine bases chosen by the boundary conditions, which leaves tridiagonal systems along the other direction.

## Details that affect results

These are easy to miss in the decks.

* The deck CFL number is multiplied by 0.6 in 1D and by 0.399 in 2D when the problem name contains `TwoFluid` and `mat.numericalFlux = "FORCEalpha"` (by 0.5 in 2D for other fluxes). The electron classes are not scaled.
* `sim.FIXEDTIMESTEP` is an upper bound on Δt, not a fixed step.
* At reflective walls the normal momentum and the tangential E change sign in every model, and the normal B in the two-fluid models. The two-fluid 13-moment class also reverses the normal heat flux, and the shear stresses with `sim.reflectShearAtWall = 1` (default 0). The 10-moment class reverses no stress component, and the 1D electron 13-moment class does not reverse the heat flux.
* In the 2D projection, a wall is a Neumann boundary for φ if all three components of E are even there, otherwise φ = 0. Ghost values of φ copy the interior value at walls unless `sim.projWallConsistent = 1`.
* The 10-moment electron wave-speed estimate uses the ion density and the summed normal pressures. The 5-moment electron sound speed uses p_i + p_e.
* `GradRegFull` in the electron 13-moment class regularises without a sub-step limit.
* `TwoFluidPlasma` ignores `state.eta` when it sets the electron density.
* The LHDI perturbation draws from a Mersenne Twister seeded at each quadrature point with 12345 + X + 1000 Y + 100000 Z in 32-bit arithmetic, where X, Y and Z are the point's coordinates times 10⁶, rounded. In 2D, Z is computed from prob_hi_x + 1/(2Δx) at every point. The values are mapped to (−1.5, 1.5).
* A non-finite wave speed stops the run.

## Limitations

The grid is one level on one box, with no mesh refinement and no MPI. Only the options listed above are implemented. Among those that stop the run with a message are the HLLC and MUSTA fluxes, other reconstructions, hyperbolic divergence cleaning, RK-IMEX time stepping, reconstruction of primitive variables and the 13-moment closures that the paper does not use.

## Source layout

```
src/core        basic types
src/io          deck reader, plotfile writer
src/mesh        grid, fields, boundary conditions
src/numerics    small dense solvers, direct elliptic solver
src/models      model classes, electromagnetic source, factory
src/closures    Pearson closure
src/problems    initial conditions
src/solver      time integration, implicit Maxwell step, projection, fallback
scripts         plotfile reader, command lines of the paper runs
tests           linear-solver test
```

## Citation

If you use r13tf, please cite the paper above.
