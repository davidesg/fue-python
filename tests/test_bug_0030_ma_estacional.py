"""BUG-0030: a seasonal MA(1) seeded outside the unit circle is estimated and
reported in its invertible form, as fue C does (bugs/BUG-0030-repro)."""
import os

import pytest

import fue
from fue import cast_us

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "bugs", "BUG-0030-repro", "SMA.inp")
THETA_C, LOGL_C = 0.590911, -328.0385979        # fue C (FUE 1.14) on SMA.inp


def test_the_fit_reports_the_invertible_seasonal_ma():
    _ts, m = fue.load(INP)
    m.fit()
    assert m.params[-1] == pytest.approx(THETA_C, abs=1e-4)
    assert m.ma_s == [[pytest.approx(THETA_C, abs=1e-4)]]
    if fue.engine_backend() == "c":
        assert m.loglik == pytest.approx(LOGL_C, abs=1e-6)


def test_the_port_takes_the_seed_outside_as_its_reciprocal():
    _ts, m = fue.load(INP)
    r = cast_us.estimate_py(m)
    m.ma_s = [[1 / 1.25]]
    r0 = cast_us.estimate_py(m)
    assert r["ifault"] == 0
    assert r["loglik"] == pytest.approx(r0["loglik"], abs=1e-6)
