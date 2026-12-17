"""BUG-0031: the page of the report has the rows and the heads of fuf C.

The cases: tests/data/pagina_de_fuf/README.md.
"""
import pathlib
import warnings

import pytest

import fue
from fue.report_forecast import _table_data, write_forecast_report

from tests._plataforma import EXACT

AQUI = pathlib.Path(__file__).parent / "data"
CASOS = sorted(p.stem for p in (AQUI / "pagina_de_fuf").glob("*.pagina"))
CAMPOS = ("level", "level_std", "diff1", "diff1_std", "annual", "annual_std", "err")


def _pagina(caso, full=False):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ts, m = fue.load_fuf(str(AQUI / "tablas_de_fuf" / (caso + ".inp")))
        fr = m.forecast_fuf()
    hist, main, end, meta = _table_data(m, fr, full)
    filas = [[r["date"]] + [r.get(c, "—").replace("—", "-") for c in CAMPOS]
             for r in hist + main + end]
    return filas, (hist, main, end, meta), (m, fr)


@pytest.mark.parametrize("caso", CASOS)
def test_the_rows_are_fufs(caso):
    suyas = [l.split("\t") for l in
             (AQUI / "pagina_de_fuf" / (caso + ".pagina")).read_text().splitlines()]
    filas, _, _ = _pagina(caso)
    assert [f[0] for f in filas] == [s[0] for s in suyas]
    for f, s in zip(filas, suyas):
        for a, b in zip(f[1:], s[1:]):
            assert (a == "-") == (b == "-"), (f[0], a, b)
            if a == "-":
                continue
            if EXACT:
                assert a.replace("-0.00", "0.00") == b.replace("-0.00", "0.00"), f[0]
            else:                       # another libm: the last digit may part
                assert float(a) == pytest.approx(float(b), abs=0.011, rel=1e-4), f[0]


def test_a_year_of_horizon_gives_half_a_year_each_side():
    """forecast_RIPC.2: L = 12 from 6/2008."""
    _, (hist, main, end, _), _ = _pagina("forecast_RIPC.2")
    assert [r["date"] for r in hist] == ["12/2007"] + [f"{k}/2008" for k in range(1, 7)]
    assert [r["date"] for r in main] == [f"{k}/2008" for k in range(7, 13)]
    assert end == []


def test_after_the_first_half_only_the_ends_of_year():
    """S.3: 24 periods from 3/2025; the December left is 2026's."""
    _, (hist, main, end, _), _ = _pagina("S.3")
    assert len(hist) == 13 and len(main) == 12
    assert [(r["date"], r["gap"]) for r in end] == [("12/2026", True)]


def test_full_lists_every_forecast():
    _, (hist, main, end, _), _ = _pagina("S.3", full=True)
    assert len(main) == 24 and end == [] and not any(r["gap"] for r in main)


def test_the_heads_are_fufs(tmp_path):
    pytest.importorskip("jinja2")          # the page is fue[report]
    _, (_, _, _, meta), (m, fr) = _pagina("FR_CPI.fuf")
    assert meta["group_label"] == "LOG RATE OF CHANGE" and meta["diff1_label"] == "MONT"
    html = pathlib.Path(write_forecast_report(
        m, fr, str(tmp_path / "p.html"), source="INSEE")).read_text()
    for texto in ("Series brief description", "Base/Unit:", "Data Source:",
                  "<strong>INSEE</strong>", "Forecast Origin:", "<strong>12/2019</strong>",
                  ">LEVEL<", "LOG RATE OF CHANGE", ">VALUE<", "MONT", "ANNUAL", "ERR"):
        assert texto in html, texto
    assert "Monthly" not in html and "Horizon" not in html


def test_a_level_too_long_for_its_column_is_in_thousands():
    import numpy as np
    rng = np.random.default_rng(3)
    y = 250000.0 * np.exp(np.cumsum(rng.normal(0.002, 0.01, 120)))
    ts = fue.TimeSeries(list(map(float, y)), freq=12, start=(2010, 1), name="BIG")
    m = fue.Model(ts, d=1, D=0, boxlam=0.0, ar=[[0.1]], ar_free=[[True]], refactor=100.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.fit()
        fr = m.forecast(24)
    hist, _, _, meta = _table_data(m, fr)
    assert meta["scale_word"] == "thousands"
    assert float(hist[-1]["level"]) == pytest.approx(y[-1] / 1000.0, abs=0.006)
    assert float(hist[-1]["diff1"]) == pytest.approx(100 * np.log(y[-1] / y[-2]), abs=0.006)
