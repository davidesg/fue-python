"""The page of an estimated model: the graph of its residuals, its equation
and the table of its outliers, as fue C draws it.

The equation is `fue.equation`'s and the page is drawn by pyfug
(`pyfug.graphics.eqpage`, the port of fue C's page): this module only gives
pyfug what fue C gives its own page: the residuals in the units of the
equation, where they begin and how many ARMA parameters were estimated.
"""

from __future__ import annotations

import json
import os

from . import equation as _equation
from .diagnostics import default_lags, free_arma_count


def model_page(model, geom=False):
    """The page of a fitted model, as a matplotlib Figure (A4 landscape).

    Needs pyfug 2.2 or later. Returns (figure, equation): the equation is
    the one drawn, and `fue.equation.as_dict` gives its coefficients.
    """
    try:
        from pyfug import Tseries
        from pyfug.graphics.eqpage import plot_model_page
    except ImportError as e:
        raise ImportError("the page of a model is drawn by pyfug 2.2 or "
                          "later (pyfug.graphics.eqpage)") from e
    import numpy as np

    model._require_fit()
    ts = model.series
    eq = _equation.build(model, geom=geom)
    res = np.asarray(model._result.residuals, dtype=float) / model.refactor
    lost = len(ts.data) - len(res)
    freq = int(ts.freq)
    series = Tseries(name=eq.residuals, nobs=len(res), freq=freq,
                     begyear=int(ts.start[0]), begtime=int(ts.start[1]), data=res)
    if freq == 1:        # the offset of the time axis of an annual series
        series.outyear = int(getattr(ts, "annual_field", 0) or 0)
    fig = plot_model_page(eq, series, lost=lost, npar=free_arma_count(model),
                          nlags=default_lags(len(ts.data), freq),
                          cbands=float(getattr(model, "cbands", 0.0) or 0.0))
    return fig, eq


def write_page(model, stem, formats=("pdf", "png"), dpi=170, geom=False):
    """Write the page of a fitted model: `stem`.pdf, `stem`.png (and .svg if
    asked), and `stem`.json with the equation as plain data
    (`fue.equation.as_dict`). Returns {extension: path}."""
    fig, eq = model_page(model, geom=geom)
    paths = {}
    for ext in formats:
        paths[ext] = f"{stem}.{ext}"
        fig.savefig(paths[ext], **({"dpi": dpi} if ext == "png" else {}))
    paths["json"] = stem + ".json"
    with open(paths["json"], "w", encoding="utf-8") as fh:
        json.dump(_equation.as_dict(eq), fh, indent=1)
        fh.write("\n")
    return paths
