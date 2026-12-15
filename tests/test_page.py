"""fue.page: the page of a model, drawn by pyfug as fue C draws it."""

import json
import pathlib
import warnings

import pytest

import fue
from fue import page

pytest.importorskip("pyfug.graphics.eqpage")

DATA = pathlib.Path(__file__).parent / "data" / "equation"


@pytest.fixture(scope="module")
def model():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = fue.load(str(DATA / "DELTA_dos.inp"))[1]
        m.fit()
    return m


def test_the_page_has_the_graph_and_the_equation(model):
    fig, eq = page.model_page(model)
    assert len(fig.axes) == 3                       # series, acf, pacf
    assert eq.residuals == "ADELTA_dos"
    w, h = fig.get_size_inches()
    assert (round(w * 72, 1), round(h * 72, 1)) == (841.9, 595.3)   # A4 landscape
    assert len(fig.artists) > 50                    # the equation and the table


def test_the_residuals_are_in_the_units_of_the_equation(model):
    """Divided by the scaling factor: their deviation is sigma (here in %)."""
    fig, eq = page.model_page(model)
    y = max((l.get_ydata() for l in fig.axes[0].lines), key=len)
    assert len(y) == len(model._result.residuals)
    assert abs(float(y.std()) - 1.0) < 1e-6         # the graph is standardised
    assert eq.sigma == pytest.approx(
        100 * model._result.sigma2 ** 0.5 / model.refactor)


def test_write_page_writes_the_page_and_its_coefficients(model, tmp_path):
    paths = page.write_page(model, str(tmp_path / "S1"))
    assert set(paths) == {"pdf", "png", "json"}
    for p in paths.values():
        assert pathlib.Path(p).stat().st_size > 500
    d = json.loads(pathlib.Path(paths["json"]).read_text())
    coefs = [r for r in d["parts"]["deter"] if r["kind"] == "coef"]
    assert [r["style"] for r in coefs] == ["omega", "delta", "omega"]


def test_a_model_that_is_not_fitted_has_no_page():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = fue.load(str(DATA / "DELTA_dos.inp"))[1]
    with pytest.raises(Exception):
        page.model_page(m)


def test_the_command_line_writes_the_whole_report(tmp_path, capsys):
    """`fue-py NAME` estimates NAME.inp and writes what fue C writes: the
    record, the optimum, the equation in LaTeX (byte for byte) and the page."""
    import shutil
    from fue import cli
    shutil.copy(DATA / "DELTA_dos.inp", tmp_path / "DELTA_dos.inp")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cli.main([str(tmp_path / "DELTA_dos")])
    out = capsys.readouterr().out
    for ext in ("out", "pre", "tex", "pdf", "png", "json"):
        assert (tmp_path / f"DELTA_dos.{ext}").stat().st_size > 300, ext
        assert f"DELTA_dos.{ext}" in out
    assert (tmp_path / "DELTA_dos.tex").read_bytes() == (DATA / "DELTA_dos.tex").read_bytes()
