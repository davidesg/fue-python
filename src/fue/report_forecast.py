"""
HTML forecast report generator — SPS (Sistema de Previsión y Seguimiento).

Layout
------
LEFT column  : table (hist + first-year forecast + H=L row)  + model details
RIGHT column : single SVG with two panels (mirrors C gnuplot multiplot)
                  top    — annual rate of change (history + full horizon)
                  bottom — ERR (x-axis truncated at forecast origin,
                               aligned with historical half of top panel)

Both panels share the same figure → same column widths → perfect x-alignment.
ERR spine ends at the forecast origin; impulses stop there naturally.

Public API
----------
write_forecast_report(model, fr, path,
                      title=None, source=None, sps_name=None,
                      narrative=None, pdf=False)
"""

import io
import math
from datetime import date as _date

import numpy as np


# ── HTML/CSS template (Jinja2) ────────────────────────────────────────────────

_HTML = """\
<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>{{ page_title }}</title>
  <style>
    :root {
      --font: system-ui, -apple-system, "Segoe UI", Helvetica, sans-serif;
      --mono: ui-monospace, "Cascadia Code", "Fira Code", monospace;
      --fg:    #111827;
      --muted: #6b7280;
      --border:#e5e7eb;
      --fore-bg:#eff6ff;
      --accent: #1d4ed8;
      --max-w:  1200px;
    }
    *  { box-sizing: border-box; margin: 0; padding: 0 }
    body {
      font-family: var(--font);
      font-size: 14px;
      color: var(--fg);
      background: #fff;
      padding: 2rem 1.5rem;
    }
    .container { max-width: var(--max-w); margin: 0 auto }

    /* ── Header ── */
    header {
      border-bottom: 2.5px solid var(--fg);
      padding-bottom: .9rem;
      margin-bottom: 1.8rem;
    }
    .sps-label {
      font-size: .72rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: .1em;
      color: var(--accent);
      margin-bottom: .3rem;
    }
    header h1 { font-size: 1.55rem; font-weight: 700; line-height: 1.2 }
    .desc { font-weight: 600; margin: 2px 0 4px }
    .meta {
      display: flex;
      flex-wrap: wrap;
      gap: .25rem 1.6rem;
      margin-top: .55rem;
      font-size: .81rem;
      color: var(--muted);
    }
    .meta strong { color: var(--fg) }

    /* ── Two-column body ─────────────────────────────────────────────────
       LEFT:  table + model details
       RIGHT: forecast chart (top) + ERR chart (bottom) — single SVG
    ─────────────────────────────────────────────────────────────────── */
    .report-body {
      display: grid;
      grid-template-columns: minmax(0, 1fr) minmax(0, 1.2fr);
      gap: 2rem 2.5rem;
      align-items: start;
    }
    .col-left  {}
    .col-right {}
    .col-right figure { margin: 0 }
    .col-right figure svg { width: 100%; height: auto; display: block }
    .col-right figcaption {
      font-size: .73rem;
      color: var(--muted);
      margin-top: .3rem;
      text-align: center;
      font-style: italic;
    }

    /* ── Data table ── */
    .table-wrap { overflow-x: auto }
    .data-table {
      width: 100%;
      border-collapse: collapse;
      font-size: .77rem;
    }
    .data-table caption {
      font-size: .72rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: .07em;
      color: var(--muted);
      text-align: left;
      padding-bottom: .5rem;
    }
    .data-table thead tr:first-child th {
      padding: .3rem .45rem;
      border-bottom: 1px solid var(--border);
      font-size: .65rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: .06em;
      color: var(--muted);
      text-align: center;
    }
    .data-table thead tr:first-child th:first-child { text-align: left }
    .data-table thead tr:last-child th {
      padding: .28rem .45rem;
      border-bottom: 2px solid var(--fg);
      font-size: .68rem;
      font-weight: 600;
      text-align: right;
      white-space: nowrap;
    }
    .data-table thead tr:last-child th:first-child { text-align: left }
    .data-table td {
      padding: .22rem .45rem;
      border-bottom: 1px solid var(--border);
      text-align: right;
      font-family: var(--mono);
      font-size: .74rem;
      font-variant-numeric: tabular-nums;
      white-space: nowrap;
    }
    .data-table td:first-child { text-align: left; font-family: var(--font) }
    .data-table tr.fore td     { background: var(--fore-bg) }
    .data-table tr.sep  td     { border-top: 2px solid var(--fg) }
    .data-table tr.blank td    {
      padding-top: .04rem; padding-bottom: .04rem;
      border-bottom: none;
      background: #fff;
      height: 6px;
    }
    .data-table .na            { color: var(--muted) }

    /* ── Model details ── */
    .model-details { margin-top: 1.2rem }
    details > summary {
      cursor: pointer;
      font-size: .72rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: .08em;
      color: var(--muted);
      padding: .4rem 0;
      border-top: 1px solid var(--border);
      list-style: none;
      user-select: none;
    }
    details > summary::after       { content: " ▸"; font-size: .7rem }
    details[open] > summary::after { content: " ▾" }
    .model-grid {
      display: flex; flex-wrap: wrap;
      gap: .3rem 2rem; padding: .7rem 0; font-size: .79rem;
    }
    .model-grid span   { color: var(--muted) }
    .model-grid strong { font-family: var(--mono) }

    /* ── Narrative ── */
    .narrative {
      margin-top: 2rem; border-top: 1px solid var(--border);
      padding-top: 1.2rem; line-height: 1.7;
    }
    .narrative h2 {
      font-size: .72rem; font-weight: 600; text-transform: uppercase;
      letter-spacing: .08em; color: var(--muted); margin-bottom: .8rem;
    }
    .narrative p { margin-bottom: .7rem }

    /* ── Footer ── */
    footer {
      margin-top: 2.5rem; padding-top: .7rem;
      border-top: 1px solid var(--border);
      font-size: .71rem; color: var(--muted);
    }

    @media print {
      body { padding: 0; font-size: 10pt }
      .report-body { grid-template-columns: 1fr 1.2fr }
      .data-table  { font-size: 7.5pt }
      details > summary { display: none }
      details { display: none }
    }
    @media (max-width: 860px) {
      .report-body { grid-template-columns: 1fr }
    }
  </style>
</head>
<body>
<div class="container">

<header>
  {% if sps_name %}<div class="sps-label">SPS: {{ sps_name }}</div>{% endif %}
  <h1>{{ series_name }}</h1>
  <div class="desc">{{ description }}</div>
  <div class="meta">
    <span>Base/Unit:&#160;<strong>{{ scale_word }}</strong></span>
    <span>Data Source:&#160;<strong>{{ source }}</strong></span>
    <span>Forecast Origin:&#160;<strong>{{ origin }}</strong></span>
  </div>
</header>

<div class="report-body">

  <!-- LEFT: table + model details -->
  <div class="col-left">
    <div class="table-wrap">
    <table class="data-table">
      <caption>Forecast</caption>
      <thead>
        <tr>
          <th rowspan="2">DATE</th>
          <th colspan="2">LEVEL</th>
          <th colspan="4">{{ group_label }}</th>
          <th rowspan="2">ERR{{ unit_br }}</th>
        </tr>
        <tr>
          <th>VALUE</th><th>Std{{ unit_br }}</th>
          <th>{{ diff1_label }}{{ unit_br }}</th><th>Std{{ unit_br }}</th>
          <th>ANNUAL{{ unit_br }}</th><th>Std{{ unit_br }}</th>
        </tr>
      </thead>
      <tbody>
        {% for row in hist_rows %}
        <tr>
          <td>{{ row.date }}</td>
          <td>{{ row.level }}</td>
          <td class="na">—</td>
          <td>{{ row.diff1 }}</td>
          <td class="na">—</td>
          <td>{{ row.annual }}</td>
          <td class="na">—</td>
          <td>{{ row.err }}</td>
        </tr>
        {% endfor %}
        {% for row in fore_rows_main %}
        <tr class="fore{% if loop.first %} sep{% endif %}">
          <td>{{ row.date }}</td>
          <td>{{ row.level }}</td>
          <td>{{ row.level_std }}</td>
          <td>{{ row.diff1 }}</td>
          <td>{{ row.diff1_std }}</td>
          <td>{{ row.annual }}</td>
          <td>{{ row.annual_std }}</td>
          <td class="na">—</td>
        </tr>
        {% endfor %}
        {% for row in fore_rows_end %}
        {% if row.gap %}<tr class="fore blank"><td colspan="8"></td></tr>{% endif %}
        <tr class="fore">
          <td>{{ row.date }}</td>
          <td>{{ row.level }}</td>
          <td>{{ row.level_std }}</td>
          <td>{{ row.diff1 }}</td>
          <td>{{ row.diff1_std }}</td>
          <td>{{ row.annual }}</td>
          <td>{{ row.annual_std }}</td>
          <td class="na">—</td>
        </tr>
        {% endfor %}
      </tbody>
    </table>
    </div>

    <div class="model-details">
      <details>
        <summary>Model details</summary>
        <div class="model-grid">
          <div><span>Model&#160;</span><strong>{{ stem }}</strong></div>
          <div><span>npar&#160;</span><strong>{{ npar }}</strong></div>
          <div><span>σ²&#160;</span><strong>{{ sigma2 }}</strong></div>
          <div><span>AIC&#160;</span><strong>{{ aic }}</strong></div>
          <div><span>BIC&#160;</span><strong>{{ bic }}</strong></div>
          <div><span>N&#160;</span><strong>{{ nobs }}</strong></div>
          <div><span>Sample&#160;</span><strong>{{ sample }}</strong></div>
        </div>
      </details>
    </div>
  </div><!-- .col-left -->

  <!-- RIGHT: forecast + ERR charts (single SVG, panels share x-axis) -->
  <div class="col-right">
    <figure>
      {{ charts_svg | safe }}
      <figcaption>Forecast bands ±1σ &nbsp;·&nbsp; ERR bands ±2σ</figcaption>
    </figure>
  </div>

</div><!-- .report-body -->

{% if narrative %}
<div class="narrative">
  <h2>Analysis</h2>
  {{ narrative | safe }}
</div>
{% endif %}

<footer>
  FUE Python {{ version }} · {{ generated }}
</footer>

</div>
</body>
</html>
"""


# ── Public API ────────────────────────────────────────────────────────────────

def write_forecast_report(model, fr, path,
                          title=None, source=None, sps_name=None,
                          narrative=None, pdf=False, full=False):
    """Write a self-contained HTML forecast report: the page of fuf's report
    (table and graph). `full` lists every forecast, as `fuf -full` does."""
    try:
        from jinja2 import Environment
    except ImportError:
        raise ImportError("write_forecast_report requires jinja2 — pip install jinja2")

    if model._result is None:
        raise RuntimeError(
            "model._result not set — call forecast_fuf() first"
        )

    hist_rows, fore_rows_main, fore_rows_end, meta = _table_data(model, fr, full)
    charts_svg = _make_charts_svg(model, fr)

    stem       = meta["stem"]

    r   = model._result
    ts  = model.series
    env = Environment(autoescape=False)
    html = env.from_string(_HTML).render(
        page_title     = title or ts.name or stem,
        series_name    = ts.name or stem,
        description    = title or "Series brief description",
        sps_name       = sps_name or "",
        stem           = stem,
        source         = source or "",
        scale_word     = meta["scale_word"],
        origin         = meta["origin"],
        diff1_label    = meta["diff1_label"],
        group_label    = meta["group_label"],
        unit_br        = "<br>(%)" if meta["percent"] else "",
        sigma2         = f"{fr.sigma2:.6f}",
        aic            = f"{r.aic:.2f}"  if hasattr(r, "aic")  else "—",
        bic            = f"{r.bic:.2f}"  if hasattr(r, "bic")  else "—",
        npar           = r.npar          if hasattr(r, "npar")  else "—",
        nobs           = ts.nobs,
        sample         = meta["sample"],
        hist_rows      = hist_rows,
        fore_rows_main = fore_rows_main,
        fore_rows_end  = fore_rows_end,
        charts_svg     = charts_svg,
        narrative      = narrative,
        version        = "1.13 (Python port)",
        generated      = _date.today().isoformat(),
    )

    path = str(path)
    if not path.endswith(".html"):
        path += ".html"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(html)

    if pdf:
        _write_pdf(html, path.replace(".html", ".pdf"))

    return path


# ── Chart — combined multiplot ────────────────────────────────────────────────

def _make_charts_svg(model, fr) -> str:
    """fuf's forecast graph as SVG: pyfug's `plot_forecast` with the data of
    `forecast_graph_data`. Without pyfug, the old drawing below."""
    try:
        from pyfug.graphics import plot_forecast as _pyfug_forecast
    except ImportError:
        return _make_charts_svg_legacy(model, fr)
    import matplotlib.pyplot as plt
    from .forecast import forecast_graph_data
    fig = _pyfug_forecast(**forecast_graph_data(model, fr))
    svg = _fig_to_svg(fig)
    plt.close(fig)
    return svg


def _make_charts_svg_legacy(model, fr) -> str:
    """Two-panel figure (mirrors C gnuplot multiplot).

    Top    : annual rate of change — history (dots+line) + forecast (line)
             + dashed ±1σ bands + vertical separator at forecast origin.
    Bottom : ERR residuals as impulses + ±2σ dashed bands.
             x-axis ends at the forecast origin (spine truncated); the
             impulse data naturally stops there.

    Both panels share the same figure and same x-range so their x-axes
    are pixel-perfectly aligned.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mticker
    from matplotlib.gridspec import GridSpec
    from .forecast import _boxcox
    from .plots    import _tj_spines

    ts       = model.series
    nobs     = ts.nobs
    freq     = ts.freq if ts.freq > 0 else 1
    L        = fr.horizon
    refactor = model.refactor
    boxlam   = model.boxlam
    raw      = ts.data

    # ── Shared x-setup ────────────────────────────────────────────────────────
    xtick_pos, xtick_lbl = _year_ticks(ts, nobs, L, freq)
    xlim = (-0.5, 2 * L - 0.5)

    # ── Figure with two panels ────────────────────────────────────────────────
    fig = plt.figure(figsize=(7, 7.5))
    gs  = GridSpec(2, 1, figure=fig,
                   height_ratios=[2.2, 1],
                   hspace=0.18,
                   left=0.10, right=0.97, top=0.96, bottom=0.07)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1])

    # ── Top panel: annual rate of change ─────────────────────────────────────
    # BUG-0028: a percentage with logs, the change itself otherwise (the
    # .out's rule, BUG-0027). ForecastResult's variations are 100*delta/refactor
    # whatever lambda is, so they are taken back with q.
    pct = 100.0 if abs(boxlam) < 1e-8 else 1.0
    q   = pct / 100.0
    hist_annual = np.array([
        pct * (_boxcox(raw[nobs - L + i],         boxlam, refactor)
                 - _boxcox(raw[nobs - L + i - freq], boxlam, refactor)) / refactor
        for i in range(L)
    ])
    f3, s3 = q * np.asarray(fr.seasonal_diff), q * np.asarray(fr.seasonal_diff_std)
    y_all  = np.concatenate([hist_annual, f3])
    x_all  = np.arange(2 * L)
    x_hist = np.arange(L)
    x_fore = np.arange(L, 2 * L)

    _tj_spines(ax_top, ('left', 'bottom'))
    # col1: linespoints for all 2L — dashed line + circles (gnuplot ls 6 lt 5, linespoints)
    ax_top.plot(x_all, y_all, color='k', ls='--', marker='o', lw=1.2, ms=4.0, zorder=3)
    # col4: larger circles for historical only (gnuplot: with points ls 1)
    ax_top.plot(x_hist, hist_annual, 'ko', ms=6.0, zorder=4)
    # bands (matches gnuplot ls 3: dashed, lw 1.5)
    ax_top.plot(x_fore, f3 + s3, 'k--', lw=1.5, zorder=2)
    ax_top.plot(x_fore, f3 - s3, 'k--', lw=1.5, zorder=2)
    ax_top.axvline(L - 0.5, color='0.55', lw=0.9, zorder=1)
    ax_top.axhline(0,        color='k',    lw=0.7, zorder=1)
    ax_top.set_xlim(*xlim)
    ax_top.set_xticks(xtick_pos)
    ax_top.set_xticklabels(xtick_lbl, fontsize=9)
    ax_top.tick_params(direction='out', labelsize=9)
    # grid at xtic positions (matches gnuplot: set grid xtics lt 1)
    ax_top.set_axisbelow(True)
    ax_top.grid(axis='x', color='0.75', lw=0.5, ls='-', zorder=0)
    ax_top.set_title('Annual rate of change (%)' if pct == 100.0 else 'Annual change',
                     loc='left', fontsize=9, pad=4)

    # ── Bottom panel: ERR ─────────────────────────────────────────────────────
    residuals  = np.asarray(model._result.residuals)
    err_L      = min(L, len(residuals))
    err_vals   = pct * residuals[-err_L:] / refactor
    x_err      = np.arange(err_L)
    sigma_plot = math.sqrt(fr.sigma2) * pct / refactor
    prevcmax   = _prevcmax(err_vals, sigma_plot)

    # x-ticks: only historical years (< err_L)
    hist_tick_pos = [p for p in xtick_pos if p < err_L]
    hist_tick_lbl = xtick_lbl[:len(hist_tick_pos)]

    x_end = err_L - 0.5   # data x-coordinate of the forecast origin

    _tj_spines(ax_bot, ('left', 'bottom'))
    ax_bot.vlines(x_err, 0, err_vals, colors='k', lw=1.6, zorder=3)
    # bands and zero-line end at the forecast origin, not at the plot edge
    ax_bot.hlines( 2 * sigma_plot, -0.5, x_end, colors='k', lw=1.0, ls='--', zorder=2)
    ax_bot.hlines(-2 * sigma_plot, -0.5, x_end, colors='k', lw=1.0, ls='--', zorder=2)
    ax_bot.hlines(0,               -0.5, x_end, colors='k', lw=1.2,          zorder=2)
    margin = 0.1 * sigma_plot
    ax_bot.set_ylim(-(prevcmax + margin), prevcmax + margin)
    yt = np.arange(0, prevcmax + 0.05 * sigma_plot, 2 * sigma_plot)
    ax_bot.set_yticks(np.concatenate([-yt[1:][::-1], yt]))
    ax_bot.yaxis.set_major_formatter(mticker.FormatStrFormatter('%.1f'))

    # same x-range as top panel → pixel-perfect alignment
    ax_bot.set_xlim(*xlim)
    ax_bot.set_xticks(hist_tick_pos)
    ax_bot.set_xticklabels(hist_tick_lbl, fontsize=9)
    ax_bot.tick_params(direction='out', labelsize=9)
    # grid at historical xtic positions only (matches gnuplot: set grid xtics lt 1)
    ax_bot.set_axisbelow(True)
    ax_bot.grid(axis='x', color='0.75', lw=0.5, ls='-', zorder=0)

    # truncate the bottom spine at the last ERR point (forecast origin)
    ax_bot.spines['bottom'].set_bounds(-0.5, err_L - 0.5)

    ax_bot.set_title('ERR', loc='left', fontsize=9, pad=4)

    return _fig_to_svg(fig)


# ── Table data ────────────────────────────────────────────────────────────────

_BIG = 100000.0     # more digits than a column can hold (fuf, report.c)


def _table_data(model, fr, full=False):
    """Return (hist_rows, fore_rows_main, fore_rows_end, meta_dict).

    The rows are those of fuf's report (engines/fuf/src/report.c), which is
    the page of the SPS as it was designed:

    hist_rows      : the last L/2 + 1 observations, ending at the origin
    fore_rows_main : the first L/2 forecasts, one by one
    fore_rows_end  : of the rest, only the ends of year (every row when the
                     data are annual), the first one after a gap. With
                     `full` every forecast is listed and there is no gap.
    """
    from .forecast import _boxcox
    from .report   import _fuf_obs_to_date_str

    ts       = model.series
    nobs     = ts.nobs
    freq     = ts.freq if ts.freq > 0 else 1
    L        = fr.horizon
    refactor = model.refactor
    boxlam   = model.boxlam
    raw      = ts.data
    begyear, begtime = ts.start

    residuals = np.asarray(model._result.residuals)
    ornsop    = nobs - len(residuals)
    half      = L // 2

    # BUG-0028: a percentage with logs, the change itself otherwise -- the
    # rule of the .out's table (BUG-0027) and of fuf. ForecastResult's
    # variations are 100*delta/refactor whatever lambda is: q takes them back.
    percent = abs(boxlam) < 1e-8
    pct = 100.0 if percent else 1.0
    q   = pct / 100.0

    # Every cell as a number first: what is in the units of the series (the
    # level always, and the changes without logs) is divided by a thousand or
    # a million when it does not fit, and that needs the largest of them.
    COLS = ("level", "level_std", "diff1", "diff1_std", "annual", "annual_std", "err")

    def z(k):                       # the transformed datum of observation k
        return _boxcox(raw[k - 1], boxlam, refactor)

    # ── Historical rows ───────────────────────────────────────────────────────
    hist = []
    for k in range(max(1, nobs - half), nobs + 1):
        res_idx = k - ornsop - 1
        hist.append({
            "date":   _fuf_obs_to_date_str(k, begyear, begtime, freq),
            # fuf takes the level back from the transformed datum
            "level":  float(np.exp(z(k) / refactor)) if percent else float(raw[k - 1]),
            "diff1":  pct * (z(k) - z(k - 1)) / refactor if k > 1 else None,
            "annual": pct * (z(k) - z(k - freq)) / refactor if k > freq else None,
            "err":    (pct * residuals[res_idx] / refactor
                       if 0 <= res_idx < len(residuals) else None),
        })

    # ── Forecast rows ─────────────────────────────────────────────────────────
    fore_main, fore_end = [], []
    last_year = True
    for h in range(1, L + 1):
        k = nobs + h
        gap = False
        if not full and h > half:
            season = (begtime - 1 + k - 1) % freq + 1
            if freq > 1 and season != freq:
                continue
            gap = (h == half + 1) or last_year
            last_year = False
        row = {
            "date":       _fuf_obs_to_date_str(k, begyear, begtime, freq),
            "level":      float(fr.level[h - 1]),
            "level_std":  float(fr.level_std[h - 1]) * pct,   # relative with logs
            "diff1":      q * float(fr.diff1[h - 1]),
            "diff1_std":  q * float(fr.diff1_std[h - 1]),
            "annual":     q * float(fr.seasonal_diff[h - 1]),
            "annual_std": q * float(fr.seasonal_diff_std[h - 1]),
            "gap":        gap,
        }
        (fore_main if (full or h <= half) else fore_end).append(row)

    # ── The units ─────────────────────────────────────────────────────────────
    in_units = ("level",) if percent else COLS
    big = max((abs(r[c]) for r in hist + fore_main + fore_end
               for c in in_units if r.get(c) is not None), default=0.0)
    div = 1.0
    while big / div >= _BIG and div < 1e12:
        div *= 1000.0
    scale_word = ("billions" if div >= 1e12 else "thousand millions" if div >= 1e9
                  else "millions" if div >= 1e6 else "thousands" if div >= 1e3 else "")
    for r in hist + fore_main + fore_end:
        for c in COLS:
            if c in r:
                v = r[c]
                r[c] = "—" if v is None else _f2(v / div if c in in_units else v)

    # ── Meta ──────────────────────────────────────────────────────────────────
    sample = (f"{_fuf_obs_to_date_str(1,    begyear, begtime, freq)} – "
              f"{_fuf_obs_to_date_str(nobs, begyear, begtime, freq)}")
    stem   = model._inp_stem or ts.name
    origin = _fuf_obs_to_date_str(nobs, begyear, begtime, freq)

    return hist, fore_main, fore_end, {
        "stem":        stem,
        "origin":      origin,
        "diff1_label": "QUART" if freq == 4 else "MONT",
        "group_label": "LOG RATE OF CHANGE" if percent else "CHANGE",
        "percent":     percent,
        "sample":      sample,
        "scale_word":  scale_word,
    }


# ── Helpers ───────────────────────────────────────────────────────────────────

def _f2(v) -> str:
    return f"{v:.2f}"


def _fig_to_svg(fig) -> str:
    import matplotlib.pyplot as plt
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches=None)
    plt.close(fig)
    buf.seek(0)
    svg = buf.read()
    idx = svg.find("<svg")
    return svg[idx:] if idx >= 0 else svg


def _year_ticks(ts, nobs, L, freq):
    begyear, begtime = ts.start

    def obs_yr_per(obs1):
        total = begyear * freq + (begtime - 1) + (obs1 - 1)
        return int(total // freq), int(total % freq + 1)

    prevby = previndex = None
    for i in range(freq):
        yr, per = obs_yr_per(nobs - L + 1 + i)
        if per == 1:
            prevby, previndex = yr, i
            break
    if prevby is None:
        prevby, _ = obs_yr_per(nobs - L + 1)
        previndex = 0

    yr_step = 1 if freq == 12 else (2 if freq == 4 else 10)
    x_step  = freq * yr_step if freq > 1 else 10

    pos, lbl = [], []
    cur_yr, cur_x = prevby, previndex
    while cur_x < 2 * L:
        pos.append(cur_x)
        lbl.append(str(cur_yr))
        cur_yr += yr_step
        cur_x  += x_step
    return pos, lbl


def _prevcmax(err_vals, sigma_plot):
    prevcmax = 4.0 * sigma_plot
    for v in np.abs(err_vals):
        if v >= prevcmax:
            prevcmax = float(v)
    if   4.0 * sigma_plot < prevcmax <= 6.0 * sigma_plot:  prevcmax = 6.0 * sigma_plot
    elif 6.0 * sigma_plot < prevcmax <= 7.0 * sigma_plot:  prevcmax = 7.0 * sigma_plot
    elif prevcmax > 7.0 * sigma_plot:                       prevcmax = 10.0 * sigma_plot
    return prevcmax


def _write_pdf(html: str, path: str):
    try:
        from weasyprint import HTML as _W
    except ImportError:
        raise ImportError("PDF output requires weasyprint — pip install weasyprint")
    _W(string=html).write_pdf(path)
