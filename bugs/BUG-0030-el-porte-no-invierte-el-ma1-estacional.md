---
id: BUG-0030
title: The port does not take the invertible form of a seasonal MA(1) with |Θ| > 1, which fue.c does; with the C engine it reports the non-invertible root, and the pure-Python estimator refuses the point
status: fixed
severity: medium
component: cast
found_in: 0.1.22
fixed_in: unreleased (after 0.1.22)
reported: 2026-11-28
reporter: David / Claude — reviewing fue's MA flip before the suite's release
tags: [cast, invertibility, seasonal-ma, homologation]
references:
  - atsw-gui engines/fue/src/fue.c unscramble, steps [6] (regular MA(1)) and [8] (seasonal MA(1))
  - csrc/fue_api.c, the same steps
  - src/fue/cast_us.py cast_us_py [2], normalize_ma_invertibility
  - docs/CAST.md [2]
  - bugs/BUG-0030-repro/repro.py
  - drvarma-python BUG-0030 (cast_us_py(flip=False))
---

## Summary

fue.c's cast replaces a one-coefficient MA factor with |θ₁| > 1 by 1/θ₁, the
regular one (step [6]) **and the seasonal one** (step [8]); the compiled
engine's cast (`csrc/fue_api.c`) is the same. The port did it only for the
regular one: `cast_us_py` and `normalize_ma_invertibility` skipped the
seasonal MA. On a seasonal MA(1) seeded or wandering outside the unit circle:

* with the compiled engine the fit is fue C's, but `Model.fit` reports (and
  `write_pre` writes) the optimiser's raw Θ, the non-invertible root, where the
  fue C binary writes its reciprocal;
* the pure-Python estimator builds the non-invertible polynomial and refuses
  the point (`ifault = 4`), where fue C estimates.

## Impact

Any seasonal MA(1) above 1 in absolute value at the seed or along the search:
a .pre with Θ > 1 (an observationally equivalent but non-canonical model, which
art and the ladder then read as such), or a refused estimate on the port. The
likelihood with the compiled engine was right.

## Reproduction

`SMA.inp`: 240 monthly observations of (1 − 0.6 B¹²) aₜ, and the model
(1 − Θ B¹²) seeded at Θ = 1.25. fue C (atsw-gui engines/fue, FUE 1.14):
Θ = 0.590911 (0.184560), logelf = −328.0385979. Before the fix:

    backend: c       Model.fit: Theta = 1.692301, logL = -328.0385979
    backend: python  Model.fit: refused, ifault = 4

`PYTHONPATH=src python3 bugs/BUG-0030-repro/repro.py` exits 1 while open.

## Root cause

`cast_us_py` [2] transcribed step [6] of fue.c's unscramble and not step [8];
`normalize_ma_invertibility`, which writes the reported estimates in the
invertible representation, followed the cast.

## Fix

`cast_us_py` flips a first-order seasonal MA factor too (under `flip`, so
`flip=False` keeps it as it is, as drvarma's ladder needs), and
`normalize_ma_invertibility` normalises it. The C is not touched.

## Validation

The repro exits 0. With the compiled engine `Model.fit` gives fue C's
Θ = 0.590911 and logelf −328.0385979; the pure-Python estimator takes the seed
1.25 and reaches the same likelihood as from its reciprocal 0.8 (its own
optimum on this series, ~1e-3 above fue C's from either seed: not this bug).
`tests/test_bug_0030_ma_estacional.py`, `tests/test_cast_us.py`.
