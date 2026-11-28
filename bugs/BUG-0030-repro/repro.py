"""BUG-0030: fue.c takes the invertible form of a seasonal (annual) MA(1)
with |Theta| > 1, step [8] of its cast; the port's pure-Python cast and the
normalisation of the reported estimates did not.

SMA.inp: 240 monthly observations of (1 - 0.6 B^12) a_t (seed 7) and the model
(1 - Theta B^12) with the seed Theta = 1.25, outside the unit circle. fue C
(atsw-gui engines/fue, FUE 1.14) estimates it to

    Theta = 0.590911 (0.184560), logelf = -328.0385979

Before the fix the port reported Theta = 1.6923 (= 1/0.5909, the
non-invertible root, written to the .pre as such) with the compiled engine,
and the pure-Python estimator refused the seed (ifault 4: MA non-invertible).

    PYTHONPATH=src python3 bugs/BUG-0030-repro/repro.py   # exits 1 while open
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))

import fue                                        # noqa: E402
from fue import cast_us                           # noqa: E402

THETA_C, LOGL_C = 0.590911, -328.0385979
bad = []

ts, m = fue.load(os.path.join(HERE, "SMA.inp"))
print("backend:", fue.engine_backend() if hasattr(fue, "engine_backend") else "?")
try:
    m.fit()
    theta = m.params[-1]
    print(f"Model.fit      : Theta = {theta:.6f}, logL = {m.loglik:.7f}")
    if abs(theta - THETA_C) > 1e-3 or abs(m.loglik - LOGL_C) > 2e-3:
        bad.append("Model.fit does not report fue C's estimate")
except RuntimeError as e:
    print("Model.fit      : refused:", e)
    bad.append("Model.fit refused the model fue C estimates")

# The pure-Python estimator, from the seed outside and from its reciprocal
# inside: the same likelihood (its own optimum, ~1e-3 above fue C's on this
# series from either seed: not this bug).
ts, m = fue.load(os.path.join(HERE, "SMA.inp"))
r = cast_us.estimate_py(m)
m.ma_s = [[1 / 1.25]]
r0 = cast_us.estimate_py(m)
print(f"estimate_py    : seed 1.25: ifault = {r['ifault']}, logL = {r['loglik']:.7f}; "
      f"seed 0.8: ifault = {r0['ifault']}, logL = {r0['loglik']:.7f}")
if r["ifault"] != 0 or abs(r["loglik"] - r0["loglik"]) > 1e-6:
    bad.append("the pure-Python estimator refuses or misses the seed fue C takes")

for b in bad:
    print("OPEN:", b)
sys.exit(1 if bad else 0)
