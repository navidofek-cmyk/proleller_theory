# propvlm — propeller vortex-lattice solver + genetic optimizer (C++20)

A dependency-free (STL + OpenMP only) vortex-lattice method for propeller
aerodynamics, plus a real-coded genetic algorithm that optimizes the blade
twist and chord distributions.

## Build & run

```bash
make              # builds ./propvlm  (g++ -std=c++20 -O2 -fopenmp)
make run          # baseline analysis
make optimize     # genetic optimization (parallel, ~1 s on 12 cores)

# or with CMake:
cmake -B build && cmake --build build
```

Requires g++ 13+ (or any C++20 compiler). OpenMP is optional — without it the
GA runs serially.

## What it does

**Analyze** — builds the lattice, solves for the bound circulation Γ, integrates
thrust/torque, and reports the performance coefficients:

```
CT ≈ 0.037   CP ≈ 0.027   η ≈ 0.82   tip Mach 0.47 (subsonic, no shocks)
```

**Optimize** — holds the baseline thrust (CT target) and evolves the blade to
maximize efficiency, respecting a tip-Mach limit (stay shock-free). Typical
result: **same thrust, ~0.9 points higher η, lower shaft power** — the GA
offloads the tip (Betz-like optimal loading) and trims the chord to cut profile
drag.

Outputs (in `out/`): `gamma_baseline.csv`, `gamma_optimized.csv`,
`convergence.csv`.

## Method (see `include/prop/`)

| file | contents |
|------|----------|
| `vec3.hpp`     | 3D vector algebra |
| `geometry.hpp` | blade parametrization, panel + horseshoe construction, prescribed **helical wake** |
| `vlm.hpp`      | Biot–Savart, influence-matrix assembly, dense linear solve, Kutta–Joukowski forces + viscous strip drag, coefficients |
| `ga.hpp`       | general real-coded GA: tournament selection, BLX-α crossover, Gaussian mutation, elitism, OpenMP-parallel fitness |

### Physics
- **Frame:** `z` = shaft axis (thrust +z); blades rotate about +z; wake trails to −z.
- **Lattice:** each panel carries a horseshoe vortex — bound segment at ¼ chord,
  control point at ¾ chord, trailing legs following a prescribed helix of pitch
  `Va/Ω`.
- **Solve:** enforce no-through-flow `(U∞ + Ω×r + Σ Γⱼ u_ij)·nᵢ = 0` → `A·Γ = b`.
- **Forces:** Kutta–Joukowski `dF = ρ Γ (W × dl)` per bound segment, plus a
  section profile-drag correction `cd = cd0 + k·cl²`. Integrate to `T`, `Q`,
  `P`, then `CT`, `CP`, `J`, `η = J·CT/CP`.
- **Compressibility:** the tip Mach is reported and constrained below `M_crit`
  so the flow stays subsonic — **no shocks**, keeping the linear model valid.

### Genetic algorithm
Genome = 5 twist knots [deg] + 5 chord knots [c/R], linearly interpolated along
the span. Fitness = η, penalized for missing the thrust target or exceeding the
tip-Mach limit. Deterministic (seeded) and reproducible.

## Extending — scenarios

The `Case` struct in `src/main.cpp` isolates the operating point (Va, Ω), fluid,
thrust target and Mach limit. New scenarios (climb, cruise, static, multi-point)
plug in by varying `Case` and, if needed, the objective lambda.
