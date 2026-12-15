"""fue.equation: the equation of fue C and its LaTeX file, byte for byte."""

import json
import os
import pathlib
import re
import warnings

import pytest

import fue
from fue import equation as eqn

DATA = pathlib.Path(__file__).parent / "data" / "equation"
ESTIMATES = json.loads((DATA / "estimates.json").read_text())


def _load(inp):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return fue.load(str(inp))[1]


def _equation(name):
    e = ESTIMATES[name]
    return eqn.build(_load(DATA / f"{name}.inp"), params=e["params"],
                     std_errors=e["std_errors"], sigma2=e["sigma2"],
                     residuals=e["residuals"])


@pytest.mark.parametrize("name", sorted(ESTIMATES))
def test_the_latex_file_is_that_of_fue_c(name):
    golden = (DATA / f"{name}.tex").read_bytes().decode("latin1")
    assert eqn.write_latex(_equation(name), name) == golden


def test_a_delta_has_its_own_standard_error():
    """fue C's BUG-0004: the parameter vector has every omega before every
    delta, and the equation is written variable by variable."""
    e = ESTIMATES["DELTA_dos"]
    coefs = [it for it in _equation("DELTA_dos").item[eqn.EQ_DETER]
             if it.kind == eqn.EI_COEF]
    omega1, delta1, omega2 = coefs
    assert (omega1.style, delta1.style, omega2.style) == (
        eqn.CS_OMEGA, eqn.CS_DELTA, eqn.CS_OMEGA)
    assert omega1.se == pytest.approx(e["std_errors"][0])
    assert omega2.se == pytest.approx(e["std_errors"][1])
    assert delta1.se == pytest.approx(e["std_errors"][2])
    assert delta1.value == pytest.approx(e["params"][2])


def test_the_values_are_in_the_units_of_the_page():
    """An omega and the mean are divided by the scaling factor; sigma of a
    series in logarithms is in per cent."""
    name = "RIPC.3.1"
    model, e = _load(DATA / f"{name}.inp"), ESTIMATES[name]
    eq = _equation(name)
    assert model.refactor == 100.0 and eq.is_log and eq.sigma_pct
    mu = eq.item[eqn.EQ_MU][0]
    assert mu.value == pytest.approx(abs(e["params"][-1]) / 100.0)
    assert eq.sigma == pytest.approx(100.0 * e["sigma2"] ** 0.5 / 100.0)


def test_as_dict_gives_the_coefficients_of_the_sheet():
    d = eqn.as_dict(_equation("DELTA_dos"))
    assert d["residuals"] == "ADELTA_dos" and d["log"] and d["sigma_percent"]
    assert set(d["parts"]) == {"deter", "arr", "nrdiff", "ifadf"}
    coefs = [r for r in d["parts"]["deter"] if r["kind"] == "coef"]
    assert [r["style"] for r in coefs] == ["omega", "delta", "omega"]
    assert all(r["estimated"] and r["se"] > 0 for r in coefs)
    assert [r["decimals"] for r in coefs] == [3, 2, 3]
    dummies = [r for r in d["parts"]["deter"] if r["kind"] == "dummy"]
    assert [(r["text"], r["a"], r["b"]) for r in dummies] == [
        ("I", 1, 2010), ("I", 1, 2015)]
    json.dumps(d)


def test_a_model_that_is_not_fitted_needs_its_estimates():
    with pytest.raises(ValueError, match="not fitted"):
        eqn.build(_load(DATA / "DELTA_dos.inp"))


def test_the_equation_of_a_fit():
    """With no more arguments the equation is that of the fit."""
    model = _load(DATA / "DELTA_dos.inp")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.fit()
    eq = eqn.build(model)
    assert eq.residuals == "ADELTA_dos"
    coefs = [it for it in eq.item[eqn.EQ_DETER] if it.kind == eqn.EI_COEF]
    assert coefs[1].value == pytest.approx(0.7074, abs=5e-3)
    assert coefs[1].se == pytest.approx(0.117, abs=5e-3)
    assert coefs[2].se == pytest.approx(0.0048, abs=5e-4)


# ── Every run of the battery of fue C, when a checkout is at hand ─────────

C_TESTS = os.environ.get("FUE_C_TESTS", "")

# The `.out` prints six decimals in the units of the engine; an omega of a
# series scaled by 100 that the equation writes with six decimals needs
# eight. These two runs have one that rounds the other way from the `.out`.
# Estimated by the port they give the file of fue C.
NEEDS_MORE_DIGITS = {"DE.1", "IPC_ES_m01_ar1"}


def _runs():
    if not C_TESTS:
        return []
    rows = []
    for line in (pathlib.Path(C_TESTS) / "runs.tsv").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rid, inp, args, fmt, status = line.split("\t")
        if fmt == "fue" and status == "0":
            rows.append((rid, inp, args))
    return rows


@pytest.mark.skipif(not C_TESTS, reason="FUE_C_TESTS is not set")
@pytest.mark.parametrize("rid,inp,args", _runs())
def test_every_run_of_the_battery_of_fue_c(rid, inp, args):
    tests = pathlib.Path(C_TESTS)
    golden = (tests / "golden" / rid / f"{inp}.tex").read_bytes().decode("latin1")
    out = (tests / "golden" / rid / f"{inp}.out").read_text(errors="replace")
    model = _load(tests / "corpus" / f"{inp}.inp")
    header = (tests / "corpus" / f"{inp}.inp").read_text(errors="replace").splitlines()
    k = next(i for i, l in enumerate(header) if "Number of observations" in l)
    toks = header[k + 1].split()
    residuals = toks[4] if len(toks) > 4 else "A" + inp
    if rid in NEEDS_MORE_DIGITS:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            model.fit()
        if fue.engine_backend() != "c":
            pytest.skip("needs the estimates of the C engine")
        eq = eqn.build(model, residuals=residuals)
    else:
        est = re.findall(r"^\s*(-?\d+\.\d+)\s+\((\d+\.\d+)\)\s+\[\s*\d+\]", out, re.M)
        eq = eqn.build(model, params=[float(v) for v, _ in est],
                       std_errors=[float(s) for _, s in est],
                       sigma2=float(re.search(r"^sigma2:\s+(\S+)", out, re.M).group(1)),
                       residuals=residuals, geom="geom" in args.split())
    assert eqn.write_latex(eq, inp) == golden


def test_a_fixed_regular_ar_factor_is_written():
    """fue C's BUG-0005: with the first phi of the first factor fixed the
    equation had no regular AR part, and the mean had the standard error of
    another parameter."""
    e = ESTIMATES["RIPC.3.1"]
    eq = _equation("RIPC.3.1")
    coefs = [it for it in eq.item[eqn.EQ_ARR] if it.kind == eqn.EI_COEF]
    assert eq.used[eqn.EQ_ARR] and [c.has_se for c in coefs] == [False, True, True]
    assert coefs[0].value == pytest.approx(0.944444)
    assert eq.item[eqn.EQ_MU][0].se == pytest.approx(e["std_errors"][-1] / 100.0)


def test_a_factor_fixed_at_zero_is_the_number_one():
    """The .inp writes a model with no AR part as an AR(1) fixed at 0."""
    eq = _equation("syn_AR0FIX")
    assert not eq.used[eqn.EQ_ARR] and eq.item[eqn.EQ_ARR] == []
