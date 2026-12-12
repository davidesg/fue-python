"""
Generate .out-style estimation reports matching fue's ASCII output format.

Known differences from fue.c .out output (by design, not bugs):

1. Header block (file names, estimation method, observations, convergence info):
   fue.c writes this at the top of .out before the parameter table.
   In the Python port the CLI (cli.py) prints it to stdout; write_out() omits
   it so the returned string is self-contained and reusable without a CLI context.

2. Last-digit rounding in residual plot values:
   Minor accumulation from different floating-point print paths (~1 ULP).
   Irrelevant for interpretation.

4. Label padding in residual statistics:
   "Mean:" / "Minimum:" etc. have slightly different left-padding.
   Cosmetic only.
"""

import math
import numpy as np

from .scale import format_refactor


# ── Public API ─────────────────────────────────────────────────────────────────

def write_fuf_out(model, fr, path=None, inp_name="", out_name=""):
    """
    Generate a forecast report in fuf .out format.

    The output mirrors fuf-1.08.1's output: a forecast table (observed history
    + future forecasts) followed by residual diagnostics, ACF, PACF, and the
    calibration of distortions table.

    Parameters
    ----------
    model : Model  (fitted or unfitted; parameters read from initial values)
    fr : ForecastResult  (from model.forecast_fuf())
    path : str or None
        Write to file; return as string if None.
    inp_name : str
        Name shown in the "Input file" header line.
    out_name : str
        Name shown in the "Output file" header line.

    Returns
    -------
    str
    """
    from .cast_us import eval_at_params
    raw = eval_at_params(model)
    residuals = np.asarray(raw['residuals'])

    ts    = model.series
    freq  = ts.freq if ts.freq > 0 else 1
    n_eff = len(residuals)
    ornsop = ts.nobs - n_eff

    lines = []
    _fuf_section_header(lines, model, fr, inp_name, out_name)
    _fuf_section_forecast_table(lines, model, fr, residuals, ornsop)
    _section_residual_stats(lines, ts, residuals, freq, ornsop)
    _section_plot(lines, ts, residuals, freq, ornsop)
    _section_histogram(lines, residuals)
    _section_corr(lines, model, residuals, n_eff, freq)

    text = "\n".join(lines)
    if path is not None:
        with open(path, "w") as fh:
            fh.write(text + "\n")
    return text


def write_out(model, path=None, inp_name="", out_name=""):
    """
    Generate an estimation report in fue .out format.

    Parameters
    ----------
    model : Model  (must be fitted)
    path : str or None
        If given, write to this file path.  If None, return the text.
    inp_name : str
        Label shown in "Input file" header line.
    out_name : str
        Label shown in "Output file" header line.  If empty and *path* is
        given, the basename of *path* is used.

    Returns
    -------
    str
    """
    if model._result is None:
        raise RuntimeError("Model has not been fitted. Call .fit() first.")
    if not out_name and path:
        import os
        out_name = os.path.basename(path)
    text = "\n".join(_build_report(model, inp_name=inp_name, out_name=out_name))
    if path is not None:
        with open(path, "w") as fh:
            fh.write(text + "\n")
    return text


# ── Top-level report builder ───────────────────────────────────────────────────

_TERMCODE_MSG = {
    1: "GRADIENT STOPPING CRITERIUM SATISFIED TO WITHIN TOLERANCE LIMITS",
    2: "STEP STOPPING CRITERIUM SATISFIED TO WITHIN TOLERANCE LIMITS",
    3: "RELATIVE GRADIENT SMALL, CURRENT ITERATE MAY BE A LOCAL MINIMIZER",
    4: "INITIAL GRADIENT SMALL, INITIAL ITERATE MAY BE A LOCAL MINIMIZER",
    5: "MAXIMUM CONSECUTIVE STEP LIMIT EXCEEDED",
}


def _section_header(lines, model, inp_name, out_name):
    r  = model._result
    ts = model.series

    lines.append("")   # reference .out starts with a blank line
    if inp_name:
        lines.append(f"Input file             : {inp_name}")
    if out_name:
        lines.append(f"Output file            : {out_name}")
    method = "exact maximum likelihood" if model.eml else "approximate maximum likelihood"
    lines.append(f"Estimation method      : {method}")
    chk = "constrained search" if model.chkma else "unconstrained search"
    lines.append(f"Check for invertibility: {chk}")
    lines.append("")
    lines.append(f"Observations: {ts.nobs}.")
    lines.append(f"Parameters  : {r.npar}.")
    lines.append("")

    if r.termcode is not None:
        msg = _TERMCODE_MSG.get(r.termcode, f"TERMINATION CODE {r.termcode}")
        lines.append(f"**** {msg}")
        gnorm_str = f"{r.gnorm:.4f}" if r.gnorm is not None else "N/A"
        niter_str = str(r.niter) if r.niter is not None else "N/A"
        lines.append(
            f"**** CONVERGENCE OBTAINED AFTER {niter_str} ITERATIONS"
            f" [GRADIENT NORM = {gnorm_str}]"
        )
        if getattr(r, "restarts", 0):
            lines.append(f"**** OPTIMIZER RESTARTED {r.restarts} TIME(S) FROM "
                         "WHERE IT STOPPED (fue BUG-0005)")
    elif not r.converged:
        lines.append("**** CONVERGENCE NOT ACHIEVED")
    lines.append("")


def _build_report(model, inp_name="", out_name=""):
    r      = model._result
    ts     = model.series
    freq   = ts.freq if ts.freq > 0 else 1
    n_eff  = len(r.residuals)
    ornsop = ts.nobs - n_eff
    sigma2 = r.sigma2
    sigma  = math.sqrt(sigma2)
    res    = r.residuals          # length n_eff

    fitted = _extract_fitted(model, r)

    lines = []
    _section_header(lines, model, inp_name, out_name)
    _section_params(lines, model, r, fitted)
    _section_boxcox(lines, model, freq)
    _section_arma_ops(lines, model, fitted, freq, ornsop)
    _section_sigma(lines, r, sigma, sigma2, n_eff)
    _section_hq(lines, model, sigma2, n_eff)
    _section_matrices(lines, r)
    _section_residual_stats(lines, ts, res, freq, ornsop)
    _section_plot(lines, ts, res, freq, ornsop)
    _section_histogram(lines, res)
    _section_corr(lines, model, res, n_eff, freq)
    _section_acf_calibration(lines, model, res, n_eff, freq, ornsop)
    return lines


# ── Parameter extraction ───────────────────────────────────────────────────────

def _extract_fitted(model, r):
    """
    Walk the free-parameter list in the same order as count_npar_build_par
    and return a dict with fitted arrays for AR/MA/omega/delta/etc.
    """
    idx = [0]   # mutable so inner function can advance it

    def _next():
        v = r.params[idx[0]]
        idx[0] += 1
        return v

    def _next_se():
        return r.std_errors[idx[0] - 1]

    # omegas and deltas: collect (value, se) pairs
    omega_vals = []   # list of lists
    omega_se   = []
    delta_vals = []
    delta_se   = []

    for itv in model.interventions:
        ov, os_ = [], []
        for w, wf in zip(itv.omega, itv.omega_free):
            if wf:
                idx[0] += 1   # advance
                ov.append(r.params[idx[0] - 1])
                os_.append(r.std_errors[idx[0] - 1])
            else:
                ov.append(w)
                os_.append(None)
        omega_vals.append(ov)
        omega_se.append(os_)

    for itv in model.interventions:
        dv, ds = [], []
        for d, df in zip(itv.delta, itv.delta_free):
            if df:
                idx[0] += 1
                dv.append(r.params[idx[0] - 1])
                ds.append(r.std_errors[idx[0] - 1])
            else:
                dv.append(d)
                ds.append(None)
        delta_vals.append(dv)
        delta_se.append(ds)

    def _fit_factor_list(factors, free_lists):
        result, result_se = [], []
        for i, factor in enumerate(factors):
            fl = (free_lists[i]
                  if free_lists is not None else [True] * len(factor))
            fv, fs = [], []
            for phi, pf in zip(factor, fl):
                if pf:
                    idx[0] += 1
                    fv.append(r.params[idx[0] - 1])
                    fs.append(r.std_errors[idx[0] - 1])
                else:
                    fv.append(phi)
                    fs.append(None)
            result.append(fv)
            result_se.append(fs)
        return result, result_se

    ar,    ar_se    = _fit_factor_list(model.ar,   model.ar_free)
    ar_s,  ar_s_se  = _fit_factor_list(model.ar_s, model.ar_s_free)
    ma,    ma_se    = _fit_factor_list(model.ma,   model.ma_free)
    ma_s,  ma_s_se  = _fit_factor_list(model.ma_s, model.ma_s_free)

    # f-fixed AR/MA (only phi2/theta2 is free; phi1 is derived)
    ar_f_phi2, ar_f_se = [], []
    for ff in model.ar_f:
        if ff.free:
            idx[0] += 1
            ar_f_phi2.append(r.params[idx[0] - 1])
            ar_f_se.append(r.std_errors[idx[0] - 1])
        else:
            ar_f_phi2.append(ff.coef)
            ar_f_se.append(None)

    ma_f_th2, ma_f_se = [], []
    for ff in model.ma_f:
        if ff.free:
            idx[0] += 1
            ma_f_th2.append(r.params[idx[0] - 1])
            ma_f_se.append(r.std_errors[idx[0] - 1])
        else:
            ma_f_th2.append(ff.coef)
            ma_f_se.append(None)

    # mu
    if model.estimate_mu:
        idx[0] += 1
        mu_val = r.params[idx[0] - 1]
        mu_se  = r.std_errors[idx[0] - 1]
    else:
        mu_val = model.mu0
        mu_se  = None

    return {
        'omega_vals': omega_vals, 'omega_se': omega_se,
        'delta_vals': delta_vals, 'delta_se': delta_se,
        'ar': ar,   'ar_se': ar_se,
        'ar_s': ar_s, 'ar_s_se': ar_s_se,
        'ma': ma,   'ma_se': ma_se,
        'ma_s': ma_s, 'ma_s_se': ma_s_se,
        'ar_f_phi2': ar_f_phi2, 'ar_f_se': ar_f_se,
        'ma_f_th2':  ma_f_th2,  'ma_f_se': ma_f_se,
        'mu_val': mu_val, 'mu_se': mu_se,
    }


# ── Section helpers ────────────────────────────────────────────────────────────

def _emit(lines, val, se, par_num):
    if se is not None:
        lines.append(f"{val:14.6f}  ({se:8.6f}) [{par_num:2d}]")
    else:
        lines.append(f"{val:14.6f}")


def _section_params(lines, model, r, fitted):
    par_num = 0

    def _emit_par(val, se):
        nonlocal par_num
        if se is not None:
            par_num += 1
            lines.append(f"{val:14.6f}  ({se:8.6f}) [{par_num:2d}]")
        else:
            lines.append(f"{val:14.6f}")

    # Omegas
    for i, itv in enumerate(model.interventions):
        lines.append(f"Omegas for deterministic variable {i + 1}:")
        for val, se in zip(fitted['omega_vals'][i], fitted['omega_se'][i]):
            _emit_par(val, se)

    # Deltas (only for interventions that have them)
    for i, itv in enumerate(model.interventions):
        if not itv.delta:
            continue
        lines.append(f"Deltas for deterministic variable {i + 1}:")
        for val, se in zip(fitted['delta_vals'][i], fitted['delta_se'][i]):
            _emit_par(val, se)

    # Regular AR
    for i, factor in enumerate(model.ar):
        lines.append(f"Coefficients for regular AR factor {i + 1}:")
        for val, se in zip(fitted['ar'][i], fitted['ar_se'][i]):
            _emit_par(val, se)

    # Annual/seasonal AR
    for i, factor in enumerate(model.ar_s):
        lines.append(f"Coefficients for annual AR factor {i + 1}:")
        for val, se in zip(fitted['ar_s'][i], fitted['ar_s_se'][i]):
            _emit_par(val, se)

    # Regular MA
    for i, factor in enumerate(model.ma):
        lines.append(f"Coefficients for regular MA factor {i + 1}:")
        for val, se in zip(fitted['ma'][i], fitted['ma_se'][i]):
            _emit_par(val, se)

    # Annual/seasonal MA
    for i, factor in enumerate(model.ma_s):
        lines.append(f"Coefficients for annual MA factor {i + 1}:")
        for val, se in zip(fitted['ma_s'][i], fitted['ma_s_se'][i]):
            _emit_par(val, se)

    # f-fixed AR: phi1 (derived, no SE), phi2 (free or fixed)
    sper = model.series.freq if model.series.freq > 0 else 1
    for i, ff in enumerate(model.ar_f):
        lines.append(
            f"Coefficients for regular f-fixed AR factor {i + 1}"
            f" [f = {ff.freq:.1f}]:"
        )
        phi2 = fitted['ar_f_phi2'][i]
        phi1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-phi2)
        lines.append(f"{phi1:14.6f}")
        _emit_par(phi2, fitted['ar_f_se'][i])

    # f-fixed MA
    for i, ff in enumerate(model.ma_f):
        lines.append(
            f"Coefficients for regular f-fixed MA factor {i + 1}"
            f" [f = {ff.freq:.1f}]:"
        )
        th2 = fitted['ma_f_th2'][i]
        th1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-th2)
        lines.append(f"{th1:14.6f}")
        _emit_par(th2, fitted['ma_f_se'][i])

    # Mean parameter (always printed)
    lines.append("Mean parameter (mu):")
    _emit_par(fitted['mu_val'], fitted['mu_se'])
    lines.append("")


def _section_boxcox(lines, model, freq):
    lines.append(f"Box-Cox lambda     : {model.boxlam:4.1f}")
    lines.append(f"Seasonal period    : {freq:2d}")
    lines.append(f"Regular differences: {model.d:2d}")
    lines.append(f"Annual differences : {model.D:2d}")
    if freq > 1:
        ifadf = getattr(model, 'ifadf', [])
        n_ifadf = freq // 2 + 1
        flags = ifadf[:n_ifadf] + [0] * max(0, n_ifadf - len(ifadf))
        lines.append("Irreducible factors: " + "".join(f"{v:2d}" for v in flags))
    lines.append("")


def _section_arma_ops(lines, model, fitted, freq, ornsop):
    sper = freq

    # Non-stationary operator
    if ornsop >= 1:
        from .forecast import _nonsop_coefs
        ifadf = getattr(model, 'ifadf', None)
        rnsop = _nonsop_coefs(model.d, model.D, freq, ifadf=ifadf)
        lines.append("Coefficients of the non-stationary operator: ")
        for i, c in enumerate(rnsop, 1):
            lines.append(f"  u[{i:2d}]     = {c:15.10f}")

    # Combined AR polynomial
    ar_poly = [1.0]
    for factor in fitted['ar']:
        ar_poly = _poly_mul(ar_poly, [1.0] + [-c for c in factor])
    for factor in fitted['ar_s']:
        ar_poly = _poly_mul(ar_poly, _seasonal_poly(factor, sper))
    for i, ff in enumerate(model.ar_f):
        phi2 = fitted['ar_f_phi2'][i]
        phi1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-phi2)
        ar_poly = _poly_mul(ar_poly, [1.0, -phi1, -phi2])

    lines.append("Coefficients of the Autoregressive operator: ")
    for k in range(1, len(ar_poly)):
        lines.append(f"  phi[{k:2d}]   = {-ar_poly[k]:15.10f}")

    # Combined MA polynomial
    ma_poly = [1.0]
    for factor in fitted['ma']:
        ma_poly = _poly_mul(ma_poly, [1.0] + [-c for c in factor])
    for factor in fitted['ma_s']:
        ma_poly = _poly_mul(ma_poly, _seasonal_poly(factor, sper))
    for i, ff in enumerate(model.ma_f):
        th2 = fitted['ma_f_th2'][i]
        th1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-th2)
        ma_poly = _poly_mul(ma_poly, [1.0, -th1, -th2])

    lines.append("Coefficients of the Moving-Average operator: ")
    for k in range(1, len(ma_poly)):
        lines.append(f"  theta[{k:2d}] = {-ma_poly[k]:15.10f}")
    lines.append("")



def _section_sigma(lines, r, sigma, sigma2, n_eff):
    se_sigma2 = sigma2 * math.sqrt(2.0 / n_eff)
    lines.append(f"sigma2: {sigma2:14.10f} ({se_sigma2:15.10f})")
    lines.append(f"sigma : {sigma:14.10f}")
    lines.append(f"logelf: {r.loglik:14.10f}")
    lines.append("")


def _section_hq(lines, model, sigma2, n_eff):
    nparma = _count_nparma(model)
    ln_s2  = math.log(sigma2)
    factor = 2.0 * (1 + nparma) / n_eff
    hq     = ln_s2 + factor * math.log(math.log(n_eff))
    schwarz = ln_s2 + factor * math.log(n_eff)
    lines.append("Selection Model Criterium:")
    lines.append(f"Hannan-Quinn = {hq:6.2f}")
    lines.append(f"Schwarz   = {schwarz:6.2f}")
    lines.append("")


def _section_matrices(lines, r):
    npar = r.npar
    cov  = r.cov_matrix   # (npar, npar)
    se   = r.std_errors

    # Which Hessian gave these numbers, as the C's .out says it (BUG-0015).
    how = getattr(r, "se_method", None)
    if how:
        lines.append(f"Standard errors: {how}")
        lines.append("")
    lines.append("Estimated covariance matrix:")
    lines.append("")
    for i in range(npar):
        row = f"x[{i + 1:2d}] ->"
        for j in range(i + 1):
            row += f"{cov[i, j]:13.9f}"
        lines.append(row)
    lines.append("")

    lines.append("")
    lines.append("Estimated correlation matrix:")
    lines.append("")
    for i in range(npar):
        row = f"x[{i + 1:2d}] ->"
        for j in range(i + 1):
            corr_ij = cov[i, j] / (se[i] * se[j])
            row += f"{corr_ij:6.2f}"
        lines.append(row)
    lines.append("")

    lines.append("Correlations greater than or equal to 0.7 in absolute value:")
    lines.append("")
    for i in range(npar):
        for j in range(i):
            c = cov[i, j] / (se[i] * se[j])
            if abs(c) >= 0.7:
                lines.append(f"corr[{i + 1:2d}][{j + 1:2d}] ={c:6.2f}")
    lines.append("")


def _section_residual_stats(lines, ts, res, freq, ornsop):
    """Residual statistics block (mirrors TimeSeries.describe())."""
    n   = len(res)
    mu  = float(res.mean())
    std = float(res.std(ddof=0))
    se  = std / math.sqrt(n)
    skew = float((((res - mu) / std) ** 3).mean()) if std > 1e-20 else 0.0
    kurt = float((((res - mu) / std) ** 4).mean() - 3.0) if std > 1e-20 else 0.0
    jb   = n / 6.0 * (skew ** 2 + kurt ** 2 / 4.0)    # n/6 exacto (BUG-0026)

    imin = int(res.argmin())
    imax = int(res.argmax())

    # Residuals start at observation ornsop+1 of the original series
    res_begyear, res_begtime = ts._obs_to_date(ornsop + 1)
    res_endyear, res_endtime = ts._obs_to_date(ornsop + n)

    def _obs_to_date_res(k_1based):
        """1-based index within residuals → (year, period)."""
        total = res_begyear * freq + (res_begtime - 1) + (k_1based - 1)
        return total // freq, total % freq + 1

    ey, ep = _obs_to_date_res(imin + 1)
    ay, ap = _obs_to_date_res(imax + 1)

    if freq > 1:
        span   = f"from {res_begtime}/{res_begyear} to {res_endtime}/{res_endyear}"
        min_at = f"at {ep:2d}/{ey} (observation {imin + 1:3d})"
        max_at = f"at {ap:2d}/{ay} (observation {imax + 1:3d})"
    else:
        span   = f"from {res_begyear} to {res_endyear}"
        min_at = f"at {ey} (observation {imin + 1:3d})"
        max_at = f"at {ay} (observation {imax + 1:3d})"

    lines.append(f"Unconditional residuals (seasonal period: {freq})")
    lines.append(f"{n} observations: {span}")
    lines.append("")
    lines.append(f"{'Mean':>22s}: {mu:18.6f}")
    lines.append(f"{'Standard error of mean':>22s}: {se:18.6f}")
    lines.append(f"{'Variance':>22s}: {std**2:18.6f}")
    lines.append(f"{'Standard deviation':>22s}: {std:18.6f}")
    lines.append(f"{'Skewness':>22s}: {skew:18.6f}")
    lines.append(f"{'Kurtosis':>22s}: {kurt:18.6f}")
    lines.append(f"{'Jarque-Bera':>22s}: {jb:18.6f}")
    lines.append(f"{'Minimum':>22s}: {res[imin]:18.6f} {min_at}")
    lines.append(f"{'Maximum':>22s}: {res[imax]:18.6f} {max_at}")
    lines.append("")


def _section_plot(lines, ts, res, freq, ornsop):
    """Standardized time series plot (File_PlotSer port)."""
    n   = len(res)
    mu  = float(res.mean())
    std = float(res.std(ddof=0))

    if std < 1e-20:
        return

    # AbsMax: largest |z| among all residuals (forced >= 3.0)
    z_all  = (res - mu) / std
    absmax = float(np.abs(z_all).max())
    if absmax <= 2.0:
        absmax = 3.0
    if absmax > 8.0:
        lines.append("Warning: at least one observation above 8 sigmas")
        return

    horinc   = 25.0 / absmax
    bandpos1 = horinc
    bandpos2 = 2.0 * horinc

    # Build Guions and Marcas strings (length 77)
    guions = list("-------------+-------------------------+-------------------------+--------------")
    marcas = list("                                       0                          ")

    for sigma_i in range(1, 9):
        if absmax >= sigma_i:
            pos = _iround(sigma_i * horinc)
            guions[39 - pos] = '+'
            guions[39 + pos] = '+'
            digit = str(sigma_i)
            marcas[39 - pos]     = digit
            marcas[39 - pos - 1] = '-'
            marcas[39 + pos]     = digit
            marcas[39 + pos - 1] = '+'

    guions_s = "".join(guions)
    marcas_s = "".join(marcas)

    lines.append("Standardized time series plot "
                 "(original values on right-side column):")
    lines.append("")
    lines.append(marcas_s)
    lines.append(guions_s)

    res_begyear, res_begtime = ts._obs_to_date(ornsop + 1)

    for i in range(1, n + 1):
        val = res[i - 1]
        z   = (val - mu) / std

        # Date of this residual observation
        total = res_begyear * freq + (res_begtime - 1) + (i - 1)
        aper  = total // freq
        asub  = total % freq + 1

        if freq == 1:
            prefix = f"{i:4d}{aper:7d} "
        else:
            prefix = f"{i:4d}{asub:3d}/{aper:4d}"

        # Build 55-char Tmpstr (indices 0-54)
        bar = [' '] * 55
        is_outlier = abs(z) >= 2.0

        # Period boundary marker
        if freq != 1 and asub == freq:
            bar[1]  = '+'
            bar[53] = '+'
        else:
            bar[1]  = '|'
            bar[53] = '|'

        if is_outlier:
            bar[0]  = '@'
            bar[54] = '@'

        # Star position
        idx = 27 + _iround(z * horinc)
        if 0 <= idx <= 54:
            bar[idx] = '*'

        # Center marker (only if position 27 is still space)
        if bar[27] == ' ':
            bar[27] = '|'

        # Band markers
        for bp in (bandpos1, bandpos2):
            p_plus  = 27 + _iround(bp)
            p_minus = 27 - _iround(bp)
            if 0 <= p_plus  <= 54 and bar[p_plus]  == ' ':
                bar[p_plus]  = ':'
            if 0 <= p_minus <= 54 and bar[p_minus] == ' ':
                bar[p_minus] = ':'

        bar_s = "".join(bar)
        lines.append(f"{prefix}{bar_s}{val:13.10f}")

    lines.append(guions_s)
    lines.append(marcas_s)
    lines.append("")

    # Outlier table
    lines.append("                 +------------------------------------------+")
    lines.append("                 |       Table of standardized values       |")
    lines.append("                 |       greater than or equal to 2.0       |")
    lines.append("                 +------------------------------------------+")
    lines.append("                 |                                          |")
    lines.append("                 | Observation    Date   Standardized value |")
    lines.append("                 |                                          |")

    for i in range(1, n + 1):
        val = res[i - 1]
        z   = (val - mu) / std
        if abs(z) >= 2.0:
            total = res_begyear * freq + (res_begtime - 1) + (i - 1)
            aper  = total // freq
            asub  = total % freq + 1
            if freq == 1:
                lines.append(
                    f"                 |{i:7d}{aper:13d} {z:13.2f}        |"
                )
            else:
                lines.append(
                    f"                 |{i:7d}{asub:9d}/{aper:4d}{z:13.2f}        |"
                )

    lines.append("                 +------------------------------------------+")
    lines.append("")


def _section_histogram(lines, res):
    """Standardized histogram (File_HistSer port)."""
    n   = len(res)
    mu  = float(res.mean())
    std = float(res.std(ddof=0))

    if std < 1e-20:
        return

    z_all  = (res - mu) / std
    xmax_raw = float(np.abs(z_all).max())

    if xmax_raw > 8.0:
        lines.append("Warning: at least one observation above 8 sigmas")
        return
    xmax = 4.0 if xmax_raw <= 4.0 else 8.0

    if xmax == 4.0:
        nphor = 4
        no_s  = "    "
        yes_s = "...."
        base1 = "        +---+---+---+---+---+---+---+---+---+---+---+---+---+---+---+---+"
        base2 = "       -4      -3      -2      -1       0      +1      +2      +3      +4"
    else:
        nphor = 2
        no_s  = "  "
        yes_s = ".."
        base1 = "        +-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+"
        base2 = "       -8  -7  -6  -5  -4  -3  -2  -1   0  +1  +2  +3  +4  +5  +6  +7  +8"

    # Breakpoints: from -xmax+0.5 to xmax in steps of 0.5
    bk = []
    b  = -xmax + 0.5
    while b <= xmax + 1e-10:
        bk.append(b)
        b += 0.5
    num_cat = len(bk)

    # Frequencies
    freqs = [0] * (num_cat + 1)
    atip1 = 0
    atip2 = 0
    for zi in z_all:
        if zi <= bk[0]:
            freqs[0] += 1
        else:
            for j in range(1, num_cat):
                if bk[j - 1] < zi <= bk[j]:
                    freqs[j] += 1
                    break
        if abs(zi) >= 1.0:
            atip1 += 1
        if abs(zi) >= 2.0:
            atip2 += 1

    # Trim to num_cat entries
    freqs = freqs[:num_cat]
    fmax  = max(freqs) if freqs else 1
    obs_per_fil = fmax / 16.0

    NUM_FIL = 17
    NUM_COL = 64

    # Build shist rows (index 0 = top/numbers, 1..16 = dot rows)
    shist = [None] * NUM_FIL

    # Rows 2..17 (j in 2..17) → shist[j-1] (indices 1..16)
    for j in range(2, NUM_FIL + 1):
        row = []
        for i in range(num_cat):
            if freqs[i] > obs_per_fil * (NUM_FIL - j):
                row.append(yes_s)
            else:
                row.append(no_s)
        s = "".join(row)
        shist[j - 1] = s[: NUM_COL - 1] + "|"

    # Build aux[0..15]: frequency label strings, one slot per j (j=2..17 → aux[0..15]).
    # Label for category i goes into aux[j_first-2] where j_first is the first j
    # (lowest threshold) where freqs[i] > ObsPerFil*(NumFil-j_first).
    # aux[0] → shist[0] (numbers row, above the tallest bars)
    # aux[k] → merged into shist[k] for k=1..15

    def _freq_label(f):
        s = str(f)
        if nphor == 4:
            if len(s) == 1:
                return "  " + s + " "
            elif len(s) == 2:
                return " " + s + " "
            elif len(s) == 3:
                return s + " "
            else:
                return s[:4]
        else:
            return (s + " ")[:2]

    aux  = [list(no_s * num_cat) for _ in range(NUM_FIL - 1)]   # 16 rows of blanks
    chk  = [False] * num_cat
    for j in range(2, NUM_FIL + 1):
        aux_row = aux[j - 2]  # 0-indexed
        col_pos = 0
        for i in range(num_cat):
            if freqs[i] > obs_per_fil * (NUM_FIL - j) and not chk[i]:
                chk[i] = True
                label = _freq_label(freqs[i])
                # Write label into aux row at col_pos
                for ci, ch in enumerate(label):
                    if col_pos + ci < len(aux_row):
                        aux_row[col_pos + ci] = ch
            col_pos += nphor

    # Collapse aux rows to strings
    aux_strs = ["".join(row) for row in aux]

    # shist[0] = aux[0] with '|' at end (the numbers row above tallest bar)
    shist[0] = (aux_strs[0][: NUM_COL - 1] + "|")

    # Merge aux[k] into shist[k] for k=1..15 (only non-space chars replace spaces)
    for k in range(1, NUM_FIL - 1):
        row_list = list(shist[k])
        for ci, ch in enumerate(aux_strs[k]):
            if ch != ' ' and ci < len(row_list) and row_list[ci] == ' ':
                row_list[ci] = ch
        shist[k] = "".join(row_list)

    lines.append("Standardized time series histogram:")
    lines.append("")
    lines.append(base2)
    lines.append(base1)
    for row in shist:
        lines.append("        |" + row)
    lines.append(base1)
    lines.append(base2)
    lines.append("")

    lines.append(
        f"{atip1:16d} values outside (-1,+1):"
        f" {atip1 * 100.0 / n:5.2f} % (31.74 % expected)"
    )
    lines.append(
        f"{atip2:16d} values outside (-2,+2):"
        f" {atip2 * 100.0 / n:5.2f} % ( 4.56 % expected)"
    )
    lines.append("")


def _section_corr(lines, model, res, n_eff, freq):
    """ACF and PACF bar plots with Ljung-Box Q (PlotCor port)."""
    from .diagnostics import acf as _acf, pacf as _pacf, default_lags

    std = float(np.std(res))
    if std < 1e-20:
        return

    n = n_eff

    lags = default_lags(n, freq)          # fug C rule, one place (BUG-0023)
    nparma = _count_nparma(model)

    acf_vals  = _acf(res, lags=lags)
    pacf_vals = _pacf(res, lags=lags)

    _plot_corr(lines, acf_vals, lags, n, freq, nparma, is_acf=True)
    _plot_corr(lines, pacf_vals, lags, n, freq, nparma, is_acf=False)


def _plot_corr(lines, corr, lags, nobs, freq, nparma, is_acf):
    """ASCII ACF/PACF bar plot (PlotCor port)."""
    HORINC = 25.0
    band   = 2.0 / math.sqrt(nobs)

    GUIONS = "-------------+-------------------------+-------------------------+--------------"
    if is_acf:
        MARCAS = "            -1                         0                         1  L-B Q  DF"
        lines.append(f"Autocorrelation function (acf bands = +- {band:5.3f}):")
    else:
        MARCAS = "            -1                         0                         1"
        lines.append(f"Partial autocorrelation function (pacf bands = +- {band:5.3f}):")
    lines.append("")
    lines.append(MARCAS)
    lines.append(GUIONS)

    band_pos = _iround(band * HORINC)

    for i in range(1, lags + 1):
        r_i = corr[i - 1]

        # Period boundary marker
        if freq != 1 and i % freq == 0:
            prefix = f"{i:4d} {r_i:7.3f} +"
            end_sym = '+'
        else:
            prefix = f"{i:4d} {r_i:7.3f} |"
            end_sym = '*'

        # Build 53-char TmpStr (indices 0-52)
        bar = [' '] * 53
        bar[51] = end_sym if (freq != 1 and i % freq == 0) else '|'

        pos  = r_i * HORINC
        posi = abs(_iround(pos))
        sym  = '+' if (freq != 1 and i % freq == 0) else '*'
        if pos <= 0.0:
            for j in range(25 - posi, 26):
                bar[j] = sym
        else:
            for j in range(25, 26 + posi):
                bar[j] = sym
        bar[25] = '|'

        if bar[25 + band_pos] == ' ':
            bar[25 + band_pos] = ':'
        if bar[25 - band_pos] == ' ':
            bar[25 - band_pos] = ':'

        bar_s = "".join(bar)

        # Ljung-Box Q
        lb_str = ""
        if is_acf and (i - nparma) >= 1:
            show_lb = (
                (freq != 1 and i % freq == 0) or
                (freq != 1 and i == lags and i % freq != 0) or
                (freq == 1 and i == lags)
            )
            if show_lb:
                q_stat = _chi_test(corr, i, nobs)
                df     = i - nparma
                lb_str = f"{q_stat:6.2f} {df:3d}"

        lines.append(f"{prefix}{bar_s}{lb_str}")

    lines.append(GUIONS)
    lines.append(MARCAS)
    lines.append("")


def _section_acf_calibration(lines, model, res, n_eff, freq, ornsop):
    """Calibration of distortions of the ACF (port of PlotCalibACF in diagnose.c)."""
    from .diagnostics import acf as _acf

    n = n_eff
    if n < 3 * (freq + 1):
        lags = n - freq // 2
    elif freq == 1 and n > 200:
        lags = 45
    elif freq == 1:
        lags = 9
    else:
        lags = 3 * (freq + 1)
    lags = max(1, lags)

    mu  = float(res.mean())
    var = float(res.var())   # ddof=0, same as C ser->var
    if var < 1e-20:
        return

    acf_vals = _acf(res, lags=lags)

    ts = model.series
    use_dates = not ts.numbering
    res_begyear, res_begtime = ts._obs_to_date(ornsop + 1)

    def _obs_to_date_res(k_1based):
        total = res_begyear * freq + (res_begtime - 1) + (k_1based - 1)
        return total // freq, total % freq + 1

    def _date_line(k_pos, i1, i2, c, is_first, r_j):
        """Build one calibration line matching C format exactly."""
        if use_dates:
            if freq == 1:
                y1, _ = _obs_to_date_res(i1)
                y2, _ = _obs_to_date_res(i2)
                if r_j > 0:
                    date_str = f"{y1:12d} - {y2:4d}   " if is_first else f"{y1:13d} - {y2:4d}   "
                else:
                    date_str = f"{y1:12d} - {y2:4d}  " if is_first else f"{y1:13d} - {y2:4d}  "
            else:
                p1, y1 = _obs_to_date_res(i1)[1], _obs_to_date_res(i1)[0]
                p2, y2 = _obs_to_date_res(i2)[1], _obs_to_date_res(i2)[0]
                if r_j > 0:
                    date_str = f"{p1:9d}/{y1:4d} - {p2:2d}/{y2:4d}"  # 24 chars
                    indent   = "             " if not is_first else None  # 13 spaces
                else:
                    date_str = f"{p1:8d}/{y1:4d} - {p2:2d}/{y2:4d}"  # 23 chars
                    indent   = "              " if not is_first else None  # 14 spaces
        else:
            if r_j > 0:
                date_str = f"{i1:9d} - {i2:9d}"
                indent   = "             " if not is_first else None
            else:
                date_str = f"{i1:9d} - {i2:9d}"
                indent   = "              " if not is_first else None

        if is_first:
            prefix = f"  r({k_pos}) = {r_j:.3f}"
        else:
            if r_j > 0:
                prefix = "             "   # 13 spaces
            else:
                prefix = "              "  # 14 spaces

        return f"      |{prefix}{date_str}{c:13.3f}    |"

    lines.append("      +------------------------------------------------------+")
    lines.append("      |         Calibration of distortions of the ACF        |")
    lines.append("      |                                                      |")
    lines.append("      +------------------------------------------------------+")
    lines.append("      |                                                      |")
    if use_dates:
        lines.append("      |     Lag                 Dates          Contribution  |")
    else:
        lines.append("      |     Lag             Observations       Contribution  |")
    lines.append("      |                                                      |")

    THRESH = 0.9999

    for j in range(1, lags + 1):
        r_j = acf_vals[j - 1]

        contribs = []
        for i in range(1, n - j + 1):
            c = (res[i - 1] - mu) * (res[i + j - 1] - mu) / (n * var)
            contribs.append((c, i, i + j))

        if r_j > 0:
            top = []
            prev = None
            for c, i1, i2 in sorted(contribs, key=lambda x: -x[0]):
                if prev is None or c < prev * THRESH:
                    top.append((c, i1, i2))
                    prev = c
                    if len(top) == 4:
                        break
        elif r_j < 0:
            top = []
            prev = None
            for c, i1, i2 in sorted(contribs, key=lambda x: x[0]):
                if prev is None or c > prev * THRESH:
                    top.append((c, i1, i2))
                    prev = c
                    if len(top) == 4:
                        break
        else:
            continue

        for k, (c, i1, i2) in enumerate(top):
            lines.append(_date_line(j, i1, i2, c, k == 0, r_j))
        lines.append("      |                                                      |")

    lines.append("      +------------------------------------------------------+")


# ── Utility functions ──────────────────────────────────────────────────────────

def _iround(x):
    """C-style round-half-away-from-zero."""
    return int(x + 0.5) if x >= 0.0 else -int(-x + 0.5)


def _poly_mul(p, q):
    """Multiply two polynomials [1, c1, c2, ...]."""
    result = [0.0] * (len(p) + len(q) - 1)
    for i, pi in enumerate(p):
        for j, qj in enumerate(q):
            result[i + j] += pi * qj
    return result


def _seasonal_poly(coefs, sper):
    """
    Convert seasonal factor [Phi1, Phi2, ...] → polynomial array.
    Represents 1 - Phi1*B^s - Phi2*B^(2s) - ...
    """
    poly = [0.0] * (len(coefs) * sper + 1)
    poly[0] = 1.0
    for k, c in enumerate(coefs, 1):
        poly[k * sper] = -c
    return poly


def _exacto(v, decimales):
    """`v` con `decimales` decimales si así relee idéntico; si no, con los
    mínimos que lo consigan (BUG-0021).

    Para lo que es ESPECIFICACIÓN y no semilla —un parámetro FIJO, λ, el
    armónico de un cos/sin, la frecuencia de un operador de frecuencia fija—:
    redondearlo no re-siembra nada, cambia el modelo. Cuando el formato de
    siempre ya es exacto, sale el mismo byte que antes.
    """
    v = float(v)
    for d in range(decimales, 18):
        t = f"{v:.{d}f}"
        if float(t) == v:
            return t
    return repr(v)


def _coef(v, free, decimales):
    """Un coeficiente del .pre: la semilla libre con su formato de siempre, el
    valor FIJO con el que relee idéntico (BUG-0021)."""
    return f"{float(v):.{decimales}f}" if free else _exacto(v, decimales)


def _arma_body(factors, free_lists, fitted_factors):
    """Return the body string for one ARMA section, ending with '**' (no newline).

    Pattern matches fue's fprintf output where the closing '**' is shared
    with the next section's opening '**'.
    """
    n = len(factors)
    if n == 0:
        return "0\n**"
    orders = [len(fac) for fac in factors]
    body = str(n) + " " + " ".join(str(o) for o in orders) + "\n**"
    for i, factor in enumerate(factors):
        fl = free_lists[i] if free_lists is not None else [True] * len(factor)
        for val, free in zip(fitted_factors[i], fl):
            flag = "1" if free else "0"
            body += f"\n{_coef(val, free, 4)} {flag}"
        body += "\n**"
    return body


def _ffixed_body(ff_list, fitted_phi2):
    """Return body string for a fixed-frequency AR/MA section, ending with '**'."""
    n = len(ff_list)
    if n == 0:
        return "0\n**"
    # C reader (fue/fuf [3.3.9-14]): fscanf(count) then fscanf every freq BEFORE
    # the '**' separator, then one "coef free" line per factor. So count and all
    # freqs share the first line; the freq must NOT be repeated on the coef line
    # (doing so makes the C read the '**' as a float -> garbage/crash). Coef at
    # .6f to preserve the estimated witness precision in forecasts.
    body = f"{n} " + " ".join(_exacto(ff.freq, 6) for ff in ff_list) + "\n**"
    for _ff, phi2 in zip(ff_list, fitted_phi2):
        flag = "1" if _ff.free else "0"
        body += f"\n{_coef(phi2, _ff.free, 6)} {flag}"
        body += "\n**"
    return body


def write_pre(model, path):
    """
    Write a .pre file from a fitted model — estimated parameters become the
    new initial values, preserving free/fixed flags and original data.

    The .pre file has the same format as .inp and can be fed back to fue (C
    or Python) as starting point for a modified model.

    Parameters
    ----------
    model : Model  (must be fitted)
    path : str
        Output path (e.g. "RIPC.1.pre").
    """
    model._require_fit()
    r  = model._result
    ts = model.series
    f  = _extract_fitted(model, r)

    # Build as raw string so ARMA sections can share ** separators with the
    # next section header (exactly matching fue's fprintf output).
    out = ""

    # ── Header ────────────────────────────────────────────────────────────────
    out += ("************************************************\n"
            "*        Input file for program DRVUS          *\n"
            "* Copyright (C) 1996 Jos? Alberto Mauricio     *\n"
            "************************************************\n\n")

    # ── Frequency ─────────────────────────────────────────────────────────────
    out += "** Frequency of time series: either 1(A), 4(Q) or 12(M):\n"
    # Una serie sin fechar vuelve como `number`, no como anual (BUG-0018).
    out += " number\n" if ts.numbering else f" {ts.freq}\n"

    # ── Observations + start + name ───────────────────────────────────────────
    out += "** Number of observations and starting date of time series:\n"
    begyear, begtime = ts.start
    if ts.freq > 1:
        out += f" {ts.nobs} {begtime:2d} {begyear} {ts.name}\n"
    else:
        # The second field is NOT a date: fue (C) reads it as the offset of
        # the time axis of its graphs and writes it back as read (BUG-0034).
        outyear = int(getattr(ts, "annual_field", 1))
        out += f" {ts.nobs} {outyear:2d} {begyear} {ts.name}\n"

    # ── Deterministic variables ───────────────────────────────────────────────
    out += "** Number of deterministic variables (including seasonal components):\n"
    ndet = len(model.interventions)
    if ndet > 0:
        out += f"{ndet}\n**\n"
        for itv in model.interventions:
            out += _itv_name_line(itv, begyear, begtime, ts.freq) + "\n"
        # omega orders
        omega_orders = [len(itv.omega) - 1 for itv in model.interventions]
        out += "**\n"
        out += " ".join(str(s) for s in omega_orders) + " \n"
        out += "**\n"
        # omega values: one block per detvar, each block ends with **\n
        for i, itv in enumerate(model.interventions):
            for val, free in zip(f['omega_vals'][i], itv.omega_free):
                flag = "1" if free else "0"
                out += f"{_coef(val, free, 6)}  {flag}\n"
            out += "**\n"
        # delta orders
        delta_orders = [len(itv.delta) for itv in model.interventions]
        out += " ".join(str(s) for s in delta_orders) + " \n"
        # delta values (only for detvars with ndelta > 0)
        for i, itv in enumerate(model.interventions):
            if len(itv.delta) > 0:
                out += "**\n"
                # Un par por línea, como en ω y como el motor desde 0d09abb:
                # con el salto fuera del bucle, dos δ salían pegados
                # («1.8400  1-0.8631  1») y el .pre no lo releía nadie
                # (BUG-0020).
                for val, free in zip(f['delta_vals'][i], itv.delta_free):
                    flag = "1" if free else "0"
                    out += f"{_coef(val, free, 4)}  {flag}\n"
    else:
        out += " 0\n"

    # ── ARMA sections — share ** separators with next section header ──────────
    # Pattern: each body ends with "**" (no newline); next label begins with
    # " Label:\n" so they combine to "** Label:\n".
    out += "**Number and orders of regular AR operators:\n"
    out += _arma_body(model.ar, model.ar_free, f['ar'])
    out += " Number and orders of annual AR operators:\n"
    out += _arma_body(model.ar_s, model.ar_s_free, f['ar_s'])
    out += " Number and orders of regular MA operators:\n"
    out += _arma_body(model.ma, model.ma_free, f['ma'])
    out += " Number and orders of anual MA operators:\n"
    out += _arma_body(model.ma_s, model.ma_s_free, f['ma_s'])
    out += " Number and frequencies of regular AR(2) operators with fixed frequency:\n"
    out += _ffixed_body(model.ar_f, f['ar_f_phi2'])
    out += " Number and frequencies of regular MA(2) operators with fixed frequency:\n"
    out += _ffixed_body(model.ma_f, f['ma_f_th2'])

    # ── Mu ───────────────────────────────────────────────────────────────────
    # The trailing "**" from _ffixed_body shares with " Mean parameter" label.
    out += " Mean parameter (mu):\n"
    if model.estimate_mu:
        out += f"{f['mu_val']:.6f} 1\n"
    elif model.mu0:
        # Una μ FIJA no nula es especificación: se escribe con su bandera 0 y
        # exacta. Antes se emitía «0» y la media desaparecía (BUG-0021).
        out += f"{_exacto(model.mu0, 6)} 0\n"
    else:
        out += "0\n"

    # ── Box-Cox + differences ─────────────────────────────────────────────────
    out += "** Box-Cox lambda, regular differences and complete annual differences:\n"
    out += f"{_exacto(model.boxlam, 2)} {model.d} {model.D}\n"

    # ── ifadf ────────────────────────────────────────────────────────────────
    out += "** Individual factors of the annual difference (from freq 0.0): \n"
    if ts.freq > 1:
        n_ifadf = ts.freq // 2 + 1
        ifadf = list(model.ifadf) + [0] * (n_ifadf - len(model.ifadf))
        out += " " + " ".join(str(v) for v in ifadf[:n_ifadf]) + "\n"
    else:
        out += " 0\n"

    # ── cbands + refactor ────────────────────────────────────────────────────
    out += "** ACF/PACF bands (0 Automatic) and reescaling factor: \n"
    out += f" {float(getattr(model, 'cbands', 0.0) or 0.0):.2f} {format_refactor(model.refactor)}\n"

    # ── Data ─────────────────────────────────────────────────────────────────
    out += "** Time series (stochastic and non-standard deterministic variables): \n"
    custom_itvs = [(i, itv) for i, itv in enumerate(model.interventions)
                   if itv.type == "custom"]
    # Declarar el determinista no estándar y omitir su columna es escribir un
    # fichero que miente: se relee como otro modelo (art/bugs/BUG-0187).
    for i, itv in custom_itvs:
        if itv.data is None or len(itv.data) < ts.nobs:
            raise ValueError(
                f"el determinista no estándar #{i + 1} no trae datos para las "
                f"{ts.nobs} observaciones: sin su columna el fichero no "
                f"representa el modelo")
    for k in range(ts.nobs):
        # Los DATOS no son semillas: la observación relee idéntica. Con
        # `.10f` fijo, un .inp exacto y su .pre estimaban sobre datos
        # distintos (art/bugs/BUG-0188). Mismo byte cuando `.10f` ya basta.
        row = f"{_exacto(ts.data[k], 10)} "
        for _, itv in custom_itvs:
            row += f"   {itv.data[k]}"
        out += row + "\n"

    with open(path, "w") as fh:
        fh.write(out)


def _extract_initial(model):
    """Return the same dict shape as _extract_fitted but using initial parameter values."""
    omega_vals = [[w for w in itv.omega] for itv in model.interventions]
    delta_vals = [[d for d in itv.delta] for itv in model.interventions]
    ar   = [list(f) for f in model.ar]
    ar_s = [list(f) for f in model.ar_s]
    ma   = [list(f) for f in model.ma]
    ma_s = [list(f) for f in model.ma_s]
    ar_f_phi2 = [ff.coef for ff in model.ar_f]
    ma_f_th2  = [ff.coef for ff in model.ma_f]
    mu_val = model.mu0
    nones = lambda vals: [[None] * len(v) for v in vals]
    return {
        'omega_vals': omega_vals, 'omega_se': nones(omega_vals),
        'delta_vals': delta_vals, 'delta_se': nones(delta_vals),
        'ar': ar,    'ar_se':   [[None] * len(f) for f in ar],
        'ar_s': ar_s, 'ar_s_se': [[None] * len(f) for f in ar_s],
        'ma': ma,    'ma_se':   [[None] * len(f) for f in ma],
        'ma_s': ma_s, 'ma_s_se': [[None] * len(f) for f in ma_s],
        'ar_f_phi2': ar_f_phi2, 'ar_f_se': [None] * len(ar_f_phi2),
        'ma_f_th2':  ma_f_th2,  'ma_f_se': [None] * len(ma_f_th2),
        'mu_val': mu_val, 'mu_se': None,
    }


def write_fuf(model, horizon, sigma2, path=None):
    """
    Write a fuf forecast input file.

    Same format as the .pre file but with the FUF header and an extra
    "Forecast horizon / sigma2" section after the observations line.

    Works with both fitted and unfitted models: fitted params are written
    for a fitted model; initial param values for an unfitted one.

    Parameters
    ----------
    model : Model
    horizon : int
        Steps ahead to forecast.
    sigma2 : float
        Estimated innovation variance.
    path : str or None
        Write to file; return as string if None.
    """
    f  = _extract_fitted(model, model._result) if model._result is not None \
         else _extract_initial(model)
    ts = model.series

    out = ""

    # ── Header ───────────────────────────────────────────────────────────────
    out += ("************************************************\n"
            "*        Input file for program FUF            *\n"
            "* Copyright (C) 2009 David E. Guerrero         *\n"
            "************************************************\n\n")

    # ── Frequency ────────────────────────────────────────────────────────────
    out += "** Frequency of time series: either 1(A), 4(Q) or 12(M):\n"
    # Una serie sin fechar vuelve como `number`, no como anual (BUG-0018).
    out += " number\n" if ts.numbering else f" {ts.freq}\n"

    # ── Observations + start + name ──────────────────────────────────────────
    out += "** Number of observations and starting date of time series:\n"
    begyear, begtime = ts.start
    if ts.freq > 1:
        out += f" {ts.nobs} {begtime:2d} {begyear} {ts.name}\n"
    else:
        # The second field is NOT a date: fue (C) reads it as the offset of
        # the time axis of its graphs and writes it back as read (BUG-0034).
        outyear = int(getattr(ts, "annual_field", 1))
        out += f" {ts.nobs} {outyear:2d} {begyear} {ts.name}\n"

    # ── Forecast horizon (fuf-only) ──────────────────────────────────────────
    out += "** Forecast horizon and estimated innovation variance:\n"
    out += f"{int(horizon)}  {sigma2:.10g}\n"

    # ── Deterministic variables ───────────────────────────────────────────────
    out += "** Number of deterministic variables (including seasonal components):\n"
    ndet = len(model.interventions)
    if ndet > 0:
        out += f"{ndet}\n**\n"
        for itv in model.interventions:
            out += _itv_name_line(itv, begyear, begtime, ts.freq) + "\n"
        omega_orders = [len(itv.omega) - 1 for itv in model.interventions]
        out += "**\n"
        out += " ".join(str(s) for s in omega_orders) + " \n"
        out += "**\n"
        for i, itv in enumerate(model.interventions):
            for val, free in zip(f['omega_vals'][i], itv.omega_free):
                flag = "1" if free else "0"
                out += f"{_coef(val, free, 6)}  {flag}\n"
            out += "**\n"
        delta_orders = [len(itv.delta) for itv in model.interventions]
        out += " ".join(str(s) for s in delta_orders) + " \n"
        for i, itv in enumerate(model.interventions):
            if len(itv.delta) > 0:
                out += "**\n"
                # Un par por línea, como en ω y como el motor desde 0d09abb:
                # con el salto fuera del bucle, dos δ salían pegados
                # («1.8400  1-0.8631  1») y el .pre no lo releía nadie
                # (BUG-0020).
                for val, free in zip(f['delta_vals'][i], itv.delta_free):
                    flag = "1" if free else "0"
                    out += f"{_coef(val, free, 4)}  {flag}\n"
    else:
        out += " 0\n"

    # ── ARMA ─────────────────────────────────────────────────────────────────
    out += "**Number and orders of regular AR operators:\n"
    out += _arma_body(model.ar, model.ar_free, f['ar'])
    out += " Number and orders of annual AR operators:\n"
    out += _arma_body(model.ar_s, model.ar_s_free, f['ar_s'])
    out += " Number and orders of regular MA operators:\n"
    out += _arma_body(model.ma, model.ma_free, f['ma'])
    out += " Number and orders of anual MA operators:\n"
    out += _arma_body(model.ma_s, model.ma_s_free, f['ma_s'])
    out += " Number and frequencies of regular AR(2) operators with fixed frequency:\n"
    out += _ffixed_body(model.ar_f, f['ar_f_phi2'])
    out += " Number and frequencies of regular MA(2) operators with fixed frequency:\n"
    out += _ffixed_body(model.ma_f, f['ma_f_th2'])

    # ── Mu ───────────────────────────────────────────────────────────────────
    out += " Mean parameter (mu):\n"
    if model.estimate_mu:
        out += f"{f['mu_val']:.6f} 1\n"
    elif model.mu0:
        # Una μ FIJA no nula es especificación: se escribe con su bandera 0 y
        # exacta. Antes se emitía «0» y la media desaparecía (BUG-0021).
        out += f"{_exacto(model.mu0, 6)} 0\n"
    else:
        out += "0\n"

    # ── Box-Cox + differences ─────────────────────────────────────────────────
    out += "** Box-Cox lambda, regular differences and complete annual differences:\n"
    out += f"{_exacto(model.boxlam, 2)} {model.d} {model.D}\n"

    # ── ifadf ────────────────────────────────────────────────────────────────
    out += "** Individual factors of the annual difference (from freq 0.0): \n"
    if ts.freq > 1:
        n_ifadf = ts.freq // 2 + 1
        ifadf = list(model.ifadf) + [0] * (n_ifadf - len(model.ifadf))
        out += " " + " ".join(str(v) for v in ifadf[:n_ifadf]) + "\n"
    else:
        out += " 0\n"

    # ── cbands + refactor ────────────────────────────────────────────────────
    out += "** ACF/PACF bands (0 Automatic) and reescaling factor: \n"
    out += f" {float(getattr(model, 'cbands', 0.0) or 0.0):.2f} {format_refactor(model.refactor)}\n"

    # ── Data ─────────────────────────────────────────────────────────────────
    out += "** Time series (stochastic and non-standard deterministic variables): \n"
    custom_itvs = [(i, itv) for i, itv in enumerate(model.interventions)
                   if itv.type == "custom"]
    # Declarar el determinista no estándar y omitir su columna es escribir un
    # fichero que miente: se relee como otro modelo (art/bugs/BUG-0187).
    for i, itv in custom_itvs:
        if itv.data is None or len(itv.data) < ts.nobs:
            raise ValueError(
                f"el determinista no estándar #{i + 1} no trae datos para las "
                f"{ts.nobs} observaciones: sin su columna el fichero no "
                f"representa el modelo")
    for k in range(ts.nobs):
        # Los DATOS no son semillas: la observación relee idéntica. Con
        # `.10f` fijo, un .inp exacto y su .pre estimaban sobre datos
        # distintos (art/bugs/BUG-0188). Mismo byte cuando `.10f` ya basta.
        row = f"{_exacto(ts.data[k], 10)} "
        for _, itv in custom_itvs:
            row += f"   {itv.data[k]}"
        out += row + "\n"

    if path is None:
        return out
    with open(path, "w") as fh:
        fh.write(out)


def _fuf_count_npar(model):
    """Count total free parameters for a fuf model (fitted or unfitted)."""
    n = 0
    for itv in model.interventions:
        n += sum(1 for f in itv.omega_free if f)
        n += sum(1 for f in itv.delta_free if f)
    n += _count_nparma(model)
    if model.estimate_mu:
        n += 1
    return n


def _fuf_obs_to_date_str(k1, begyear, begtime, freq):
    """Return date string (e.g. '3/2024' or '2024') for 1-based obs index k1."""
    total = begtime - 1 + k1 - 1   # 0-based offset from start
    if freq > 1:
        period = total % freq + 1
        year   = begyear + total // freq
        return f"{period}/{year}"
    else:
        year = begyear + total
        return str(year)


def _fuf_section_header(lines, model, fr, inp_name, out_name):
    ts   = model.series
    npar = _fuf_count_npar(model)
    lines.append("")
    if inp_name:
        lines.append(f"Input file             : {inp_name}")
    if out_name:
        lines.append(f"Output file            : {out_name}")
    lines.append("Estimation method      : exact maximum likelihood")
    lines.append("Check for invertibility: constrained search")
    lines.append("")
    lines.append(f"Observations: {ts.nobs}.")
    lines.append(f"Parameters  : {npar}.")
    lines.append("")


def _fuf_section_forecast_table(lines, model, fr, residuals, ornsop):
    """The forecast table of fuf's .out, as atsw-gui engines/fuf/src/usfo.c
    (`forecast_table_acii`) writes it since fuf BUG-0001/0002/0003 (BUG-0027).

    - The scale: vs = 100/refactor in logarithms (lambda = 0), 1/refactor
      otherwise, on the variations, their std, the level's std and ERR. In
      logarithms the variations are rates in per cent; in levels, changes in
      the units of the series. The level is never scaled.
    - The layout: drtran's, drvarma's and drvec's, with a space between every
      field, so the table can be split on blanks.
    - A series with one period per year has a table too, its date is the
      year and its annual columns are "-" (they would repeat the period's).
      An observed row's annual change is "-" when there is no observation a
      year before, and its period change on the first observation.

    `data[i]` below is the C's: the transformed series times refactor. With a
    negative Box-Cox the C writes, besides, a table of its own, in the level
    with two-std bands; it is not ported (fue never had it either).
    """
    from .forecast import _boxcox   # fue C's Box-Cox (lambda = 1: refactor*y)
    ts       = model.series
    freq     = ts.freq if ts.freq > 0 else 1
    L        = fr.horizon
    nobs     = ts.nobs
    boxlam   = model.boxlam
    refactor = model.refactor
    begyear, begtime = ts.start
    if not (freq > 1 or boxlam >= 0.0):
        return
    logs = abs(boxlam) < 1.0e-8
    vs = (100.0 if logs else 1.0) / refactor

    def fecha(k):
        total = begtime - 1 + k - 1
        if freq > 1:
            return f"  {total % freq + 1:2d}/{begyear + total // freq:4d}"
        return f"     {begyear + total:4d}"

    def nivel(x):                      # x on the C's scale (times refactor)
        return math.exp(x / refactor) if boxlam == 0 else x / refactor

    data = [None] + [_boxcox(v, boxlam, refactor) for v in ts.data]
    origen = fecha(nobs).strip()
    lines.append("FORECAST REPORT: ")
    lines.append(f"VARIABLE NAME: {ts.name}")
    lines.append(f"FORECAST ORIGIN : {fecha(nobs)[2:] if freq > 1 else origen}")
    lines.append(f"LEAD TIME FOR FORECASTING: {L}")
    lines.append("")
    borde = " +" + "-" * 76 + "+"
    lines.append(borde)
    lines.append(" |       |       LEVEL        |              VARIATION              |         |")
    lines.append(" | DATE  +--------------------+-------------------------------------+   ERR   |")
    lines.append(" |       |   VALUE   |  STD   | QUARTER |  STD   | ANNUAL  |  STD   |         |")
    lines.append(" |       |           |        | /MONTH  |        |         |        |         |")
    lines.append(borde)

    # The last L+1 observations, with their residual
    for i in range(nobs - L, nobs + 1):
        if i < 1:
            continue
        row = fecha(i) + f" {nivel(data[i]):11.4f} {'-':>8s}"
        if i > 1:
            row += f" {vs * (data[i] - data[i-1]):9.4f} {'-':>8s}"
        else:
            row += f" {'-':>9s} {'-':>8s}"
        if freq > 1 and i > freq:
            row += f" {vs * (data[i] - data[i-freq]):9.4f} {'-':>8s}"
        else:
            row += f" {'-':>9s} {'-':>8s}"
        if 1 <= i - ornsop <= len(residuals):
            row += f" {vs * residuals[i - ornsop - 1]:9.4f}"
        else:
            row += f" {'-':>9s}"
        lines.append(row)

    # The L forecasts and their std, from the forecast's own arrays (the C's
    # f1, f2, f3 and v1, v2, v3). A ForecastResult built by hand has none:
    # then they are rebuilt from its fields (per cent of the transformed
    # series, and the level's std as sqrt(v1)/refactor).
    c = getattr(fr, "_fuf_c", None)
    if c is None:
        back = refactor / 100.0
        c = dict(f1=[_boxcox(v, boxlam, refactor) for v in fr.level],
                 f2=back * np.asarray(fr.diff1), f3=back * np.asarray(fr.seasonal_diff),
                 v1=(np.asarray(fr.level_std) * refactor) ** 2,
                 v2=(back * np.asarray(fr.diff1_std)) ** 2,
                 v3=(back * np.asarray(fr.seasonal_diff_std)) ** 2)
    for h in range(L):
        row = fecha(nobs + h + 1)
        row += f" {nivel(c['f1'][h]):11.4f} {vs * math.sqrt(c['v1'][h]):8.4f}"
        row += f" {vs * c['f2'][h]:9.4f} {vs * math.sqrt(c['v2'][h]):8.4f}"
        if freq > 1:
            row += f" {vs * c['f3'][h]:9.4f} {vs * math.sqrt(c['v3'][h]):8.4f}"
        else:
            row += f" {'-':>9s} {'-':>8s}"
        row += f" {'-':>9s}"
        lines.append(row)
    lines.append(borde)
    lines.append("")


#: Deterministic types that fue C's own generator understands (fue.c:295-435).
#: An unknown keyword is NOT an error there: it is taken for a non-standard
#: variable whose data comes as extra columns of the series block. So writing a
#: word fue C does not know does not fail — it silently estimates another model.
_PRE_KEYWORDS = {"impulse", "compimp", "step", "ramp",
                 "easter", "trend", "cos", "sin", "alter"}


def _itv_name_line(itv, begyear, begtime, freq):
    """Return the detvar name line as written in fue .pre files."""
    t = itv.type
    if t in ("impulse", "compimp"):
        sub, year = _obs1_to_date(itv.at + 1, begyear, begtime, freq)
        if freq > 1:
            return f"{t} {sub} {year}"
        return f"{t} {year}"
    elif t == "step":
        sub, year = _obs1_to_date(itv.at + 1, begyear, begtime, freq)
        if freq > 1:
            return f"step {sub} {year}"
        return f"step {year}"
    elif t == "ramp":
        sub, year = _obs1_to_date(itv.at + 1, begyear, begtime, freq)
        if freq > 1:
            return f"ramp {sub} {year}"
        return f"ramp {year}"
    elif t == "cos":
        return f"cos {_exacto(itv.harmonic, 0)}"
    elif t == "sin":
        return f"sin {_exacto(itv.harmonic, 0)}"
    elif t in ("alter", "easter", "trend"):
        return t
    elif t == "custom":
        return "non-standard"
    elif t in _PRE_KEYWORDS:
        return t
    else:
        # `seasonal` lands here: a dummy per period is not how this school
        # writes deterministic seasonality — it uses harmonics (cos/sin plus the
        # Nyquist `alter`) — so fue C has no such regressor and the format has no
        # word for it. Emitting the internal name would produce a file fue C
        # reads as a non-standard variable, quietly, and estimates something
        # else. Better to refuse than to write a file that lies.
        raise ValueError(
            f"intervention type {t!r} has no .pre/.inp representation: fue C "
            f"only knows {sorted(_PRE_KEYWORDS)}. Deterministic seasonality is "
            f"written with harmonics (cos/sin/alter), not with dummies.")


def _obs1_to_date(at_1, begyear, begtime, freq):
    """Convert 1-based obs index → (subperiod, year)."""
    srest = freq - begtime + 1
    if at_1 <= srest:
        return begtime + at_1 - 1, begyear
    remaining = at_1 - srest - 1
    full_years = remaining // freq
    period_in_year = remaining % freq
    return period_in_year + 1, begyear + 1 + full_years


def _write_arma_section(lines, factors, free_lists, fitted_factors, fmt):
    """Write count + orders + coefficient blocks for one AR or MA section."""
    n = len(factors)
    if n == 0:
        lines.append("0")
        lines.append("**")
        return
    orders = [len(f) for f in factors]
    lines.append(str(n) + " " + " ".join(str(o) for o in orders))
    lines.append("**")
    for i, factor in enumerate(factors):
        fl = (free_lists[i] if free_lists is not None else [True] * len(factor))
        for val, free in zip(fitted_factors[i], fl):
            flag = "1" if free else "0"
            lines.append(f"\n{val:{fmt[1:]}} {flag}")
        lines.append("**")


def _write_ffixed_section(lines, ff_list, fitted_phi2):
    """Write a f-fixed AR(2) or MA(2) section."""
    n = len(ff_list)
    if n == 0:
        lines.append("0")
        return
    freqs = " ".join(f"{ff.freq:.0f}" for ff in ff_list)
    lines.append(f"{n} {freqs}")
    for ff, phi2 in zip(ff_list, fitted_phi2):
        lines.append("**")
        flag = "1" if ff.free else "0"
        lines.append(f"\n{phi2:.4f} {flag}")
        lines.append("**")


def _count_nparma(model):
    """Count free ARMA parameters, excluding omega/delta/mu (see
    diagnostics.free_arma_count — the one place that counts them, BUG-0023)."""
    from .diagnostics import free_arma_count
    return free_arma_count(model)


def _chi_test(corr, lags, nobs):
    """Ljung-Box Q statistic (ChiTest port)."""
    q = 0.0
    for i in range(1, lags + 1):
        q += corr[i - 1] ** 2 / (nobs - i)
    return q * nobs * (nobs + 2)
