"""BUG-0032: the pure-Python path evaluated the approximate likelihood.

fue.c signs the tolerance of the quick recursions, `xitol = (met == 1) ?
-1.0e-3 : 1.0e-3`: negative under eml, which is the exact likelihood (the
TOLER contract of AS 197). The pure-Python path passed +1e-3 always, so with
a moving average it truncated the Xi sequence in elf and switched to the quick
recursions in flikam.

What is left between the port and fuf C is pi: fue.c and fuf.c build the
harmonics with 3.141592654 and the port with math.pi, which moves a residual
by 1e-7 of the largest at most. The tolerance below is that, and it is fifty
times under what the truncation moved.

The residuals fuf C lists: tests/data/residuos_de_fuf/README.md.
"""
import pathlib
import re
import warnings

import numpy as np
import pytest

import fue
from fue import cast_us
from fue.cast_us import (build_est_spec, cast_us_py, estimate_py,
                         eval_at_params, _xitol)
from fue.elfvarma import elf_scalar, flikam_scalar

DATOS = pathlib.Path(__file__).parent / "data"
CASOS = sorted(p.stem for p in (DATOS / "residuos_de_fuf").glob("*.residuos"))
#: what the ten-figure pi of fue.c may move a residual, over the largest one
PI_DE_FUE = 2e-7
_FILA = re.compile(r"\s*\d+\s+\d+(?:/\d{4})?.*?(-?\d+\.\d{10})\s*$")


def test_the_sign_of_xitol_is_fue_c():
    assert _xitol(True) == -1e-3
    assert _xitol(False) == 1e-3


def test_there_are_the_fourteen_cases():
    assert len(CASOS) == 14


@pytest.mark.parametrize("caso", CASOS)
def test_the_out_lists_the_residuals_of_fuf(caso, tmp_path):
    warnings.simplefilter("ignore")
    suyos = (DATOS / "residuos_de_fuf" / (caso + ".residuos")).read_text().split()
    ts, m = fue.load_fuf(str(DATOS / "tablas_de_fuf" / (caso + ".inp")))
    fr = m.forecast_fuf()
    out = tmp_path / "x.out"
    m.write_fuf_out(fr, path=str(out), inp_name="x.inp", out_name="x.out")
    mios = [g.group(1) for l in out.read_text(errors="replace").splitlines()
            for g in [_FILA.match(l)] if g]
    a, b = np.array(suyos, float), np.array(mios, float)
    assert a.shape == b.shape
    assert np.max(np.abs(a - b)) <= PI_DE_FUE * np.max(np.abs(a))


def _ima11():
    rng = np.random.default_rng(32)
    a = rng.standard_normal(121)
    y = np.cumsum(a[1:] - 0.6 * a[:-1]) + 50.0
    return fue.Model(fue.TimeSeries(y, freq=1, start=(1900, 1)),
                     ma=[[0.3]], d=1)


def test_eml_evaluates_the_exact_likelihood():
    """At eml the sum of squares is the one elf gives with nothing truncated."""
    m = _ima11()
    spec = build_est_spec(m)
    p, q, phi, theta, mu, w, _ = cast_us_py(cast_us._build_initial_x(m), spec)
    n = len(w)
    exacta = elf_scalar(n, p, q, phi, theta, w, sigma2=1.0, mu=mu,
                        xitol=-1e-3, do_chkma=False)[1]
    truncada = elf_scalar(n, p, q, phi, theta, w, sigma2=1.0, mu=mu,
                          xitol=1e-3, do_chkma=False)[1]
    assert abs(exacta - truncada) > 1e-9 * exacta      # the two are not one
    assert eval_at_params(m)["sigma2"] == pytest.approx(exacta / n, rel=1e-14)


def test_the_objective_of_eml_does_not_switch_to_quick_recursions():
    """estimate_py at eml ends where the exact objective is flat."""
    m = _ima11()
    r = estimate_py(m)
    spec = build_est_spec(m)

    def f(x, tol):
        p, q, phi, theta, mu, w, _ = cast_us_py(np.array([x]), spec)
        s, fact, *_ = flikam_scalar(len(w), p, q, phi, theta, mu, w,
                                    xitol=tol, do_chkma=False)
        return s * fact

    x, h = float(r["params"][0]), 1e-4
    pend = lambda tol: (f(x + h, tol) - f(x - h, tol)) / (2 * h) / f(x, tol)
    assert abs(pend(-1e-3)) < 1e-6


def test_pure_python_and_the_c_engine_estimate_the_same():
    from fue._engine import engine_backend, estimate
    if engine_backend() != "c":
        pytest.skip("the C engine is not built")
    c = estimate(_ima11())
    py = estimate_py(_ima11())
    assert py["params"][0] == pytest.approx(c["params"][0], abs=1e-6)
    assert py["loglik"] == pytest.approx(c["loglik"], abs=1e-6)
    assert np.max(np.abs(np.asarray(py["residuals"])
                         - np.asarray(c["residuals"]))) < 1e-6
