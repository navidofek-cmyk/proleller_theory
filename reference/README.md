# Reference propeller-design tools (cross-check)

Two independent propeller-design implementations used to validate the C++
vortex-lattice / BEMT solver in [`../solver`](../solver). Both come from the
classical vortex theory of the airscrew (bound circulation + Kutta–Žukovskij
force); they differ only in how the optimum circulation is found.

| file | method | theory |
|------|--------|--------|
| `adkins_larrabee_design.py` | Adkins & Liebeck 1994 / Larrabee optimum | momentum interference factors `a, a'`, Prandtl tip loss (eq. 16–20) |
| `zhukovsky_variational.py`  | Žukovskij variational optimum | optimum circulation `Cb(r)` via calculus of variations, Lagrange multiplier `K` for the power constraint (Betz/Goldstein loading) |

Both are self-contained (`numpy` + `scipy`). Run:

```bash
python3 reference/adkins_larrabee_design.py
python3 reference/zhukovsky_variational.py
```

## Cross-check vs the C++ solver

Feeding each designed geometry back into the solver's BEMT analysis
(`solver/propvlm xcheck`, `xcheck2`) reproduces the design-point thrust:

| design tool | thrust vs C++ BEMT | efficiency |
|-------------|--------------------|------------|
| Adkins/Larrabee | **+1.1 %** | +0.1 % |
| Žukovskij variational | **−0.5 %** | −3.8 % |

The remaining η gap on the Žukovskij case is the drag model only
(`cd = 0.023·cl` linear vs a constant approximation in the check).

The prescribed-wake VLM path is *not* reliable for these heavily loaded
design points (it drives the effective angle of attack strongly negative);
that is tracked as future work in [`../solver/NOTES.md`](../solver/NOTES.md).
