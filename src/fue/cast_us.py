"""
cast_us_py — pure-Python exact ML estimator for scalar ARMAX models.

Mirrors the C chain:  populate_globals → cast_us → est(cast_us, …) → elf.

Implements the exact ML estimation procedure described in:

    Mauricio (1995) "Exact Maximum Likelihood Estimation of Stationary Vector
    ARMA Models", J. Am. Statist. Ass. 90, 282-291.  [JASA95]
    Working-paper version: Documento de Trabajo 9316, Universidad Complutense.

The inner loop uses flikam_scalar (Mélard 1984 AS 197) to evaluate the
approximate likelihood quickly at each BFGS step.  After convergence,
elf_scalar (Mauricio 1997 AS 311) computes the exact likelihood and residuals.

The BFGS optimizer is raxopt (Dennis & Schnabel 1983, Algorithm A9.4.1).
The objective function is scaled so F(x₀) = 1 — Mauricio (1995) Section 3,
eq. (3.5) — which keeps the objective in (0,1) and improves conditioning.

Public entry points
-------------------
build_est_spec(model)        Pre-compute fixed data (DataMat, rnsop, …).
cast_us_py(x, est_spec)      Map parameter vector x → (p, q, phi, theta, mu, w, ifault).
estimate_py(model)           Full pure-Python ML estimator; returns the same dict
                             as _engine.estimate().
eval_at_params(model)        Evaluate at model's current parameters (no optimisation).

References
----------
Kohn & Ansley (1982) J. Statist. Comput. Simul. 15, 273-283.
Mélard (1984) Applied Statistics 33, 104-114.          [AS197]
Dennis & Schnabel (1983) Prentice-Hall, ch. 9.         [D&S83]
Mauricio (1995) J. Am. Statist. Ass. 90, 282-291.      [JASA95]
Mauricio (1997) Applied Statistics 46, 157-171.        [AS311]

Copyright (C) 1995-2009 José Alberto Mauricio (original C estimation engine)
Copyright (C) 2009-2026 A.B. Treadway, D.E. Guerrero (fue integration)
License: GPL-2.0-or-later
"""

import math
import numpy as np
from scipy.optimize import minimize

from .elfvarma  import flikam_scalar, elf_scalar

from .forecast  import (
    _reconstruct_params, _unscramble, _nonsop_coefs,
    _ifadf_ornsop, _boxcox,
)
from .qnewtopt  import raxopt, _cholsol
from .fuedet    import det_noise, nu_weights

#: The tolerance of the quick recursions, and its sign: AS 197 documents TOLER
#: as "negative if the exact likelihood is desired", and fue.c sets
#: `xitol = (met == 1) ? -1.0e-3 : 1.0e-3` for flikam and for elf alike
#: (BUG-0032).
XITOL = 1e-3


def _xitol(eml):
    """fue.c's xitol: negative (exact) under eml, positive under aml."""
    return -XITOL if eml else XITOL

_LOG2PI   = 1.837877066
_SQRT_EPS = math.sqrt(2.2e-16)   # sqrt(machine epsilon)


# ── calcnu_py ─────────────────────────────────────────────────────────────────

def calcnu_py(omega, delta, lags):
    """Impulse response of ω(B)/δ(B) up to lag *lags*.

    calcnu() of fue.c, now ``fuedet.nu_weights``: one Python calcnu for the
    package (cast_us and forecast used to carry one each).

    Parameters
    ----------
    omega : sequence  [ω₀, ω₁, …, ωₛ]  (length Nomega+1)
    delta : sequence  [δ₁, δ₂, …, δᵣ]  (length Ndelta, 0-indexed)
    lags  : int

    Returns
    -------
    nu : ndarray (lags+1,)
    """
    return nu_weights(omega, delta, lags)


# ── indicator series (DataMat[i]) ─────────────────────────────────────────────

def easter_date(year):
    """(day, month) of Easter Sunday. Port of ``Easter`` (nlatools.c:693).

    Ported verbatim instead of taken from a calendar library on purpose: the
    indicator has to be the one fue C builds, and a different-but-more-correct
    rule would silently change every estimate that uses it.
    """
    a = year % 19
    b = year % 4
    c = year % 7
    d = (19 * a + 24) % 30
    e = (2 * b + 4 * c + 6 * d + 5) % 7
    day = 22 + d + e
    return (day, 3) if day <= 31 else (day - 31, 4)


def obs_to_date(begyear, begtime, obs, freq):
    """(year, period) of observation *obs* (1-based). Port of ``ObsToDate``."""
    if obs + begtime - 1 <= freq:
        return begyear, begtime + obs - 1
    q, r = divmod(obs - (freq - begtime + 1), freq)
    return (begyear + q + 1, r) if r > 0 else (begyear + q, freq)


def _build_indicator(itv, nobs, freq, begtime, begyear=None):
    """Return 1-indexed indicator array (shape nobs+1; index 0 unused).

    Mirrors the DataMat[i] construction in populate_globals() / fue_api.c, which
    in turn mirrors fue.c:295-435.  A divergence here is a *silent*
    misspecification: the model estimates cleanly, just not the model asked for.

    begtime = ts.start[1] (the period within the year of observation 1);
    begyear = ts.start[0], needed only by ``easter``.
    """
    ind = np.zeros(nobs + 1)
    obs = itv.at + 1          # 0-based → 1-based
    t   = itv.type

    if t == "impulse":
        if 1 <= obs <= nobs:
            ind[obs] = 1.0
    elif t == "compimp":
        # Compensated impulse: +1, and −1 the NEXT period (fue.c:317).  A pulse
        # that is undone: on a differenced series a plain pulse shifts the level
        # and this one does not.  Reading it as `pulse` estimates a different
        # model without saying so (BUG-0006).
        if 1 <= obs <= nobs:
            ind[obs] = 1.0
        if obs >= 0 and obs + 1 <= nobs:
            ind[obs + 1] = -1.0
    elif t == "easter":
        # Easter-holiday variable, MONTHLY only (fue.c:374).  The weight goes to
        # the month Easter Sunday falls in; if it falls in the first three days
        # of April it is split half and half with March, because the week that
        # moves activity fell in March.
        if freq == 12 and begyear is not None:
            for j in range(1, nobs + 1):
                year, month = obs_to_date(begyear, begtime, j, freq)
                day, e_month = easter_date(year)
                if e_month == 4 and month == 4 and day >= 4:
                    ind[j] = 1.0
                elif e_month == 4 and month == 4 and day < 4:
                    ind[j] = 0.5
                    if j > 1:
                        ind[j - 1] = 0.5
                elif e_month == 3 and month == 3:
                    ind[j] = 1.0
    elif t == "trend":
        for j in range(1, nobs + 1):
            ind[j] = float(j)
    elif t == "step":
        if 1 <= obs <= nobs:
            ind[obs:nobs + 1] = 1.0
    elif t == "ramp":
        if 1 <= obs <= nobs:
            for j in range(obs, nobs + 1):
                ind[j] = float(j - obs + 1)
    elif t == "seasonal":
        for j in range(1, nobs + 1):
            if ((j - begtime) % freq) + 1 == obs:
                ind[j] = 1.0
    elif t == "cos":
        k = itv.harmonic
        for j in range(1, nobs + 1):
            ind[j] = math.cos(2.0 * math.pi * k / freq * j)
    elif t == "sin":
        k = itv.harmonic
        for j in range(1, nobs + 1):
            ind[j] = math.sin(2.0 * math.pi * k / freq * j)
    elif t == "alter":
        for j in range(1, nobs + 1):
            ind[j] = 1.0 if j % 2 == 0 else -1.0
    elif t == "custom":
        # Se rellena lo que HAY y el resto queda a cero. Antes se asignaba
        # `itv.data[:nobs]` a `ind[1:nobs+1]`, que revienta en cuanto se pide
        # una ventana más larga que los datos — y eso es exactamente lo que hace
        # la previsión, que necesita el indicador hasta `nobs+horizonte`.
        if itv.data is not None:
            k = min(len(itv.data), nobs)
            ind[1:k + 1] = itv.data[:k]
    else:
        # NINGÚN TIPO PUEDE CAER AQUÍ EN SILENCIO. Devolver ceros para un tipo
        # que no se conoce es estimar —o prever— un modelo distinto del pedido
        # sin decirlo: el regresor existe en el `.inp`, su ω se estima, y su
        # efecto vale cero. Es el fallo que tuvo la previsión con `compimp`,
        # `easter` y `trend` (BUG-0014).
        raise ValueError(
            f"fue: tipo determinista desconocido {t!r}. Un tipo sin generador "
            f"produciría un regresor idénticamente nulo, que es un modelo "
            f"distinto del pedido."
        )
    return ind


# ── EstSpec ───────────────────────────────────────────────────────────────────

class EstSpec:
    """Pre-computed estimation state (equiv. to C globals Tm + Ts + DataMat).

    Fields
    ------
    model     : Model
    nobs      : int
    sper      : int   seasonal period (≥1)
    eml       : bool  exact ML flag
    chkma     : bool  check MA invertibility
    data0     : ndarray (nobs+1,)  BoxCox-transformed series, 1-indexed
    ind_data  : list[ndarray]  indicator series per intervention, 1-indexed
    rnsop     : ndarray  positive non-stat operator coefs [r1, r2, …]
    ornsop    : int  len(rnsop)
    """
    __slots__ = ("model", "nobs", "sper", "eml", "chkma",
                 "data0", "ind_data", "rnsop", "ornsop")


def build_est_spec(model):
    """Build EstSpec from a Model — called once before optimization."""
    ts      = model.series
    nobs    = ts.nobs
    freq    = ts.freq if ts.freq > 0 else 1
    begtime = ts.start[1] if ts.start else 1
    begyear = ts.start[0] if ts.start else None

    spec         = EstSpec()
    spec.model   = model
    spec.nobs    = nobs
    spec.sper    = freq
    spec.eml     = model.eml
    spec.chkma   = model.chkma

    # DataMat[0]: BoxCox-transformed series (1-indexed)
    raw   = ts.data
    data0 = np.empty(nobs + 1)
    for i in range(1, nobs + 1):
        data0[i] = _boxcox(raw[i - 1], model.boxlam, model.refactor)
    spec.data0 = data0

    # DataMat[1..k]: intervention indicator series
    spec.ind_data = [
        _build_indicator(itv, nobs, freq, begtime, begyear)
        for itv in model.interventions
    ]

    # Non-stationary operator
    ifadf       = model.ifadf or []
    rnsop       = _nonsop_coefs(model.d, model.D, freq, ifadf=ifadf)
    spec.rnsop  = rnsop
    spec.ornsop = len(rnsop)

    return spec


# ── cast_us_py ────────────────────────────────────────────────────────────────

def cast_us_py(x, est_spec, flip=True):
    """Translate parameter vector x → (p, q, phi, theta, mu, w, ifault).

    Mirrors cast_us() in fue_api.c.  x contains only the *free* parameters
    in the same order as count_npar_build_par():
      1. omega free  per intervention
      2. delta free  per intervention
      3. AR regular  free coefs (factor by factor)
      4. AR seasonal free coefs
      5. MA regular  free coefs  (MA(1) |θ|>1 flip applied)
      6. MA seasonal free coefs  (MA(1) |Θ|>1 flip applied)
      7. AR fixed-freq free coef2 per factor
      8. MA fixed-freq free coef2 (|θ₂|>1 flip applied)
      9. mu  if estimate_mu

    Returns
    -------
    p, q      : int  AR and MA orders of the expanded polynomial
    phi       : ndarray (p,)
    theta     : ndarray (q,)
    mu        : float
    w         : ndarray (n_eff,)  differenced noise series (0-indexed)
    ifault    : 0 OK, 1 bad fixed-freq coef (coef2 ≥ 0)

    flip : fue's rule (the default, as fue.c): a regular or seasonal MA(1)
        with |θ| > 1, and a fixed-frequency MA with θ₂ < −1, are replaced by their
        reciprocals before the polynomial is built, so the likelihood is the
        same on both sides. ``flip=False`` builds the polynomial from x as it
        is. It is for callers whose C engine does not take the invertible
        form in its cast and refuses the point instead (drvarma's ladder,
        escalera.c): there, flipping would evaluate a model the C rejects.
    """
    model = est_spec.model
    sper  = est_spec.sper

    # [1] Unpack x → current parameter values (mirrors cast_us step [1])
    itv_omega, itv_delta, ar_est, ar_s_est, ma_est, ma_s_est, \
        ar_f_coefs, ma_f_coefs, mu = _reconstruct_params(model, x)

    # [2] MA(1) invertibility flip: |θ₁| > 1 → invert, regular (mirrors
    #     unscramble [6]) and seasonal (mirrors unscramble [8]; BUG-0030)
    for k, factor in enumerate(ma_est):
        if flip and len(factor) == 1 and abs(factor[0]) > 1.0:
            ma_est[k] = [1.0 / factor[0]]
    for k, factor in enumerate(ma_s_est):
        if flip and len(factor) == 1 and abs(factor[0]) > 1.0:
            ma_s_est[k] = [1.0 / factor[0]]

    # [3] Fixed-freq AR → equivalent 2-lag regular factor [c1, c2]
    #     c1 = 2·cos(2π·freq/sper)·√(−c2),  c2 must be < 0
    ff_ar = []
    for i, ff in enumerate(model.ar_f):
        c2 = ar_f_coefs[i]
        if c2 >= 0.0:
            return 0, 0, np.array([]), np.array([]), 0.0, np.array([]), 1
        c1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-c2)
        ff_ar.append([c1, c2])

    # [4] Fixed-freq MA → [c1, c2] with |θ₂| > 1 flip (mirrors unscramble [7])
    ff_ma = []
    for i, ff in enumerate(model.ma_f):
        c2 = ma_f_coefs[i]
        if flip and c2 < -1.0:
            c2 = 1.0 / c2
        if c2 >= 0.0:
            return 0, 0, np.array([]), np.array([]), 0.0, np.array([]), 1
        c1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(-c2)
        ff_ma.append([c1, c2])

    # [5] Expand combined AR/MA polynomials (regular + fixed-freq as extra factors)
    phi   = np.array(_unscramble(list(ar_est) + ff_ar, ar_s_est, sper))
    theta = np.array(_unscramble(list(ma_est) + ff_ma, ma_s_est, sper))
    p, q  = len(phi), len(theta)

    # [6] Build intervention-filtered series z[1..nobs] (1-indexed).
    #     fue.c's step [5], through fuedet (the compiled routine when the
    #     extension carries it, the same operations in Python otherwise):
    #     nu(B) truncated at Nomega lags, or 40 with a delta, the variables
    #     SUMMED and the sum subtracted ONCE. Until 0.1.18 this subtracted
    #     variable by variable, which moved the last bit against the C.
    nobs = est_spec.nobs
    z    = det_noise(itv_omega, itv_delta, est_spec.ind_data,
                     est_spec.data0, nobs)
    z[0] = est_spec.data0[0]

    # [7] Apply non-stationary operator → w[0..n_eff-1]  (0-indexed output)
    #     w[t] = z[ornsop+1+t] − Σ_{i=0}^{ornsop-1} rnsop[i]·z[ornsop+t-i]
    ornsop = est_spec.ornsop
    rnsop  = est_spec.rnsop
    n_eff  = nobs - ornsop
    if n_eff <= 0:
        return p, q, phi, theta, mu, np.array([]), 0

    w = np.empty(n_eff)
    for idx in range(n_eff):
        j   = ornsop + 1 + idx    # 1-indexed position in z
        val = z[j]
        for i in range(ornsop):
            val -= rnsop[i] * z[j - 1 - i]
        w[idx] = val

    return p, q, phi, theta, mu, w, 0


# ── Initial parameter vector ──────────────────────────────────────────────────

def _build_initial_x(model):
    """Build x0 from model initial values — mirrors count_npar_build_par."""
    x = []

    for itv in model.interventions:
        for j, v in enumerate(itv.omega):
            if itv.omega_free[j]:
                x.append(float(v))

    for itv in model.interventions:
        for j, v in enumerate(itv.delta):
            if itv.delta_free[j]:
                x.append(float(v))

    def _add_factors(factors, free_lists):
        for i, factor in enumerate(factors):
            free = free_lists[i] if free_lists is not None else None
            for j, v in enumerate(factor):
                if free is None or free[j]:
                    x.append(float(v))

    _add_factors(model.ar,   model.ar_free)
    _add_factors(model.ar_s, model.ar_s_free)
    _add_factors(model.ma,   model.ma_free)
    _add_factors(model.ma_s, model.ma_s_free)

    for ff in model.ar_f:
        if ff.free:
            x.append(float(ff.coef))
    for ff in model.ma_f:
        if ff.free:
            x.append(float(ff.coef))

    if model.estimate_mu:
        x.append(float(model.mu0))

    return np.array(x, dtype=float)


# ── Finite-difference Hessian: fdhess of qnewtopt.c (BUG-0015) ────────────

_MACHEPS = float(np.finfo(float).eps)


def _fdhess(f, x, f0, eta=_MACHEPS):
    """Mauricio's `fdhess` (qnewtopt.c; Dennis & Schnabel A5.6.2), line by line.

    Forward differences with step eta^(1/3)·max(|x_i|, 1), signed like x_i.
    The port it replaces used central differences with step sqrt(eps), the step
    of a FIRST derivative: rounding error was amplified by ~1/eps and 2 of 13
    diagonal entries came out negative at the optimum of ES_CPI_m10 (BUG-0015,
    addendum). The C's step is eps^(1/3), and so is this one.
    """
    x = np.array(x, dtype=float)
    n = len(x)
    H = np.zeros((n, n))
    cub = eta ** (1.0 / 3.0)
    step = np.empty(n)
    fneigh = np.empty(n)
    for i in range(n):
        step[i] = cub * (max(x[i], 1.0) if x[i] >= 0.0 else min(x[i], -1.0))
        tempi = x[i]
        x[i] = tempi + step[i]
        step[i] = x[i] - tempi
        fneigh[i] = f(x)
        x[i] = tempi
    for i in range(n):
        tempi = x[i]
        x[i] = tempi + 2.0 * step[i]
        fii = f(x)
        H[i, i] = (f0 + fii - 2.0 * fneigh[i]) / (step[i] * step[i])
        x[i] = tempi + step[i]
        for j in range(i + 1, n):
            tempj = x[j]
            x[j] = tempj + step[j]
            fij = f(x)
            H[i, j] = H[j, i] = (f0 - fneigh[i] + fij - fneigh[j]) / (step[i] * step[j])
            x[j] = tempj
        x[i] = tempi
    return H


# ── logelf matching the C drvmlest.c formula ─────────────────────────────────

def _logelf_c(n, f1, f2):
    """Concentrated exact log-likelihood matching drvmlest.c:

        logelf = −½n·(LOG2π − log n + 1) − ½n·(log f1 + log f2)

    f1 = sumsq from elf_scalar (sigma²=1), f2 = det_factor = exp(log|det|/n).
    """
    if f1 <= 0.0 or f2 <= 0.0:
        return -1e30
    return (-0.5 * n * (_LOG2PI - math.log(n) + 1.0)
            - 0.5 * n * (math.log(f1) + math.log(f2)))


# ── Shared estimation core ────────────────────────────────────────────────────

def _estimate_core(model, optimizer="raxopt"):
    """Shared estimation core (Mauricio 1995 Section 3 procedure).

    1. Build initial parameter vector x₀ from model specification.
    2. Evaluate flikam_scalar at x₀ to get Π₁₀ and Π₂₀ [JASA95 eq.3.2-3.3].
    3. Minimise the scaled objective F(x) = Π(x)/Π₀ ∈ (0,1) [JASA95 eq.3.5]
       using raxopt (Dennis-Schnabel BFGS) or scipy L-BFGS-B.
    4. Final evaluation with elf_scalar (exact, with residuals).
    5. Standard errors from the BFGS Cholesky factor B:
         cov[:,i] = 2·F_opt·cholsol(B, e_i) / n   [JASA95 Section 3]

    optimizer: "raxopt"  Dennis-Schnabel BFGS [D&S83 A9.4.1] — matches C exactly
               "lbfgsb"  scipy L-BFGS-B — may escape poor local optima
    """
    ts    = model.series

    spec    = build_est_spec(model)
    x0      = _build_initial_x(model)
    npar    = len(x0)
    ornsop  = spec.ornsop
    n_eff   = ts.nobs - ornsop

    _empty = {
        "ifault": -1, "npar": npar, "nresiduals": n_eff,
        "sigma2": 0.0, "loglik": 0.0, "aic": 0.0, "bic": 0.0,
        "params": x0.copy(), "std_errors": np.zeros(npar),
        "cov_matrix": np.zeros((npar, npar)),
        "residuals": np.zeros(n_eff),
    }

    xitol    = _xitol(spec.eml)
    do_chkma = model.chkma

    # [1] Evaluate at initial parameters (normalises objective to 1.0 at x0)
    p0, q0, phi0, theta0, mu0, w0, fault0 = cast_us_py(x0, spec)
    if fault0 or len(w0) == 0:
        return {**_empty, "ifault": 6}

    sumsq0, fact0, _, _, iflt0 = flikam_scalar(
        n_eff, p0, q0, phi0, theta0, mu0, w0,
        xitol=xitol, do_chkma=do_chkma,
    )
    if iflt0:
        return {**_empty, "ifault": iflt0}
    if sumsq0 <= 0.0 or fact0 <= 0.0:
        return {**_empty, "ifault": 3}

    # [2] Objective function: normalised to 1.0 at x0 (matches C's objcfunc).
    #     The points it refuses are counted: that is how fdhess sees a boundary.
    rejected = [0]

    def objective(x):
        p, q, phi, theta, mu, w, fault = cast_us_py(x, spec)
        if fault or len(w) == 0:
            rejected[0] += 1
            return 1.0
        sumsq, fact, _, _, iflt = flikam_scalar(
            n_eff, p, q, phi, theta, mu, w,
            xitol=xitol, do_chkma=do_chkma,
        )
        if iflt or sumsq <= 0.0 or fact <= 0.0:
            rejected[0] += 1
            return 1.0
        f = (sumsq / sumsq0) * (fact / fact0)
        if not math.isfinite(f):
            rejected[0] += 1
            return 1.0
        return f

    # [3] Optimize
    B_hess   = None    # Cholesky factor (raxopt only)
    niter    = 0
    gnorm    = 0.0
    sgrad    = 0.0
    termcode = 1
    if npar == 0:
        x_opt     = x0.copy()
        obj_opt   = 1.0
        converged = True
    elif optimizer == "raxopt":
        x_opt, obj_opt, B_hess, termcode, niter, gnorm = raxopt(objective, x0)
        from . import qnewtopt as _qn
        sgrad = _qn.LAST_SGRAD
        converged = termcode in (1, 2)
    else:
        opt = minimize(
            objective, x0,
            method="L-BFGS-B",
            options={"maxiter": 500, "ftol": 1e-14, "gtol": 1e-7},
        )
        x_opt     = opt.x
        obj_opt   = opt.fun
        converged = opt.success
        niter     = opt.nit

    # [4] Final evaluation with elf_scalar (exact ML, compute residuals)
    p, q, phi, theta, mu, w, fault = cast_us_py(x_opt, spec)
    if fault or len(w) == 0:
        return {**_empty, "ifault": 6}

    _, f1, f2, a_res, ifault_e = elf_scalar(
        n_eff, p, q, phi, theta, w,
        sigma2=1.0, mu=mu, xitol=xitol, do_chkma=do_chkma, compute_residuals=True,
    )
    if ifault_e:
        return {**_empty, "ifault": ifault_e}

    sigma2_hat = f1 / n_eff if n_eff > 0 else 1.0
    logelf_c   = _logelf_c(n_eff, f1, f2)
    aic        = -2.0 * logelf_c + 2.0 * npar
    bic        = -2.0 * logelf_c + npar * math.log(n_eff) if n_eff > 0 else 0.0

    # [5] Standard errors (BUG-0015), as drvmlest.c:est does it:
    #     fdhess AT the optimum by default. If a neighbour is refused (the
    #     optimum is on the boundary) or the Hessian is not positive definite
    #     by a plain Cholesky, the BFGS factor of the search is used and
    #     se_method says why -- if the search built one (raxopt starts at the
    #     identity: no iteration, no BFGS Hessian, and then no SE at all).
    cov        = np.zeros((npar, npar))
    std_errors = np.zeros(npar)
    se_code    = 0

    def _from_bfgs():
        c = np.zeros((npar, npar))
        for i in range(npar):
            e    = np.zeros(npar)
            e[i] = 1.0
            c[:, i] = 2.0 * obj_opt * _cholsol(B_hess, e) / n_eff
        return c

    if npar > 0:
        want_fd = getattr(model, "hessian", "fd") != "bfgs" or B_hess is None
        if want_fd:
            rejected[0] = 0
            with np.errstate(over="ignore", invalid="ignore"):
                H = _fdhess(objective, x_opt.copy(), obj_opt)
            Hs = 0.5 * (H + H.T)
            if rejected[0] or not np.all(np.isfinite(Hs)):
                se_code = 2
            else:
                try:
                    L = np.linalg.cholesky(Hs)
                    Linv = np.linalg.inv(L)
                    cov = 2.0 * obj_opt * (Linv.T @ Linv) / n_eff
                    se_code = 1
                except np.linalg.LinAlgError:
                    se_code = 3
            if se_code in (2, 3):
                if B_hess is not None and niter > 0:
                    cov = _from_bfgs()
                else:
                    se_code += 2
                    cov = np.full((npar, npar), np.nan)
        else:
            cov = _from_bfgs()
        diag       = np.diag(cov)
        std_errors = np.sqrt(np.where(diag >= 0.0, diag, np.nan))

    from ._engine import se_method_label        # the C's labels, one source
    se_method = se_method_label(se_code, npar)

    return {
        "ifault":     0 if converged else 6,
        "npar":       npar,
        "nresiduals": n_eff,
        "sigma2":     sigma2_hat,
        "loglik":     logelf_c,
        "aic":        aic,
        "bic":        bic,
        "params":     x_opt,
        "std_errors": std_errors,
        "cov_matrix": cov,
        "residuals":  a_res,
        "w":          w,
        "niter":      niter,
        "gnorm":      gnorm,
        "sgrad":      sgrad,
        "termcode":   termcode,
        "se_method":  se_method,
    }


# ── estimate_py ───────────────────────────────────────────────────────────────

def estimate_py(model):
    """Exact ML estimation using the Mauricio (1995) BFGS procedure.

    Implements the full estimation chain of Mauricio (1995) [JASA95 Section 3]:
    - Objective: Mélard (1984) fast likelihood in the BFGS inner loop
    - Optimizer: Dennis & Schnabel (1983) factorised BFGS [D&S83 A9.4.1]
    - Final eval: Mauricio (1997) exact likelihood + residuals [AS311]
    - Covariance: from BFGS Cholesky factor at convergence

    Returns the same dict as _engine.estimate().
    """
    return _estimate_core(model, optimizer="raxopt")


def estimate_lbfgsb_py(model):
    """Exact ML estimation using scipy L-BFGS-B.

    Alternative to estimate_py: may find better optima on ill-conditioned
    problems (near unit roots, flat likelihood surfaces).  Standard errors
    computed via finite-difference Hessian rather than the BFGS factor.
    Returns the same dict as _engine.estimate().
    """
    return _estimate_core(model, optimizer="lbfgsb")


# ── eval_at_params ────────────────────────────────────────────────────────────

def eval_at_params(model):
    """Evaluate the model at its initial parameter values (no optimisation).

    Used by the fuf forecast workflow: the file already contains the fitted
    parameters as initial values, so we just need one forward pass to get
    the residuals and log-likelihood for forecasting.

    Returns the same dict shape as _engine.estimate(), but with:
    - ifault = 0 (always, since we're not running the optimizer)
    - std_errors / cov_matrix = zeros (not estimated)
    - sigma2 = point estimate from elf_scalar at the provided params
    """
    ts     = model.series
    spec   = build_est_spec(model)
    # BUG-0004: prefer the FITTED parameter vector when a fit is present. Model.fit()
    # does NOT sync the estimate back into the attributes (ar/ar_s/ma/ma_s/mu0), which
    # keep their pre-fit SEED values, so building x0 from the attributes forecasts from
    # the SEEDS, not the fit. That is catastrophic when a seed is far from the fit —
    # e.g. ART's ×100-rescaled mu0 seed makes the level forecast run away. `_result.params`
    # is the same flat free-parameter vector `_build_initial_x` produces (same canonical
    # order), already normalised to the invertible MA root, so it is a drop-in. Fall back
    # to the attributes when there is no fit (a model just loaded from a .pre, whose
    # attributes ARE the fitted values) or if the length does not match the structure.
    x0     = _build_initial_x(model)
    _res   = getattr(model, "_result", None)
    _rp    = getattr(_res, "params", None) if _res is not None else None
    if _rp is not None and len(_rp) == len(x0):
        x0 = np.asarray(_rp, dtype=float)
    npar   = len(x0)
    ornsop = spec.ornsop
    n_eff  = ts.nobs - ornsop

    _empty = {
        "ifault": 6, "npar": npar, "nresiduals": n_eff,
        "sigma2": 0.0, "loglik": 0.0, "aic": 0.0, "bic": 0.0,
        "params": x0.copy(), "std_errors": np.zeros(npar),
        "cov_matrix": np.zeros((npar, npar)),
        "residuals": np.zeros(n_eff),
    }

    do_chkma = model.chkma
    p, q, phi, theta, mu, w, fault = cast_us_py(x0, spec)
    if fault or len(w) == 0:
        return _empty

    _, f1, f2, a_res, ifault_e = elf_scalar(
        n_eff, p, q, phi, theta, w,
        sigma2=1.0, mu=mu, xitol=_xitol(spec.eml), do_chkma=do_chkma,
        compute_residuals=True,
    )
    if ifault_e:
        return _empty

    sigma2_hat = f1 / n_eff if n_eff > 0 else 1.0
    logelf_c   = _logelf_c(n_eff, f1, f2)
    aic        = -2.0 * logelf_c + 2.0 * npar
    bic        = -2.0 * logelf_c + npar * math.log(n_eff) if n_eff > 0 else 0.0

    return {
        "ifault":     0,
        "npar":       npar,
        "nresiduals": n_eff,
        "sigma2":     sigma2_hat,
        "loglik":     logelf_c,
        "aic":        aic,
        "bic":        bic,
        "params":     x0,
        "std_errors": np.zeros(npar),
        "cov_matrix": np.zeros((npar, npar)),
        "residuals":  a_res,
    }


def normalize_ma_invertibility(model):
    """Rewrite a fitted model's stored params/SE/cov into the INVERTIBLE MA
    representation, in place.

    The likelihood reflects a non-invertible MA to its invertible reciprocal
    internally ([2] regular and seasonal MA(1): |θ|>1 → 1/θ; [4] fixed-freq
    MA_f: coef<−1 → 1/coef), so the optimiser's raw x can sit on the non-invertible root while the
    fit is identical. This normalises the *reported* point estimate to the invertible
    root — matching the C engine's constrained-invertibility output — so params and
    everything written to .pre/.out are consistent. Likelihood-invariant.

    SE / cov are left as the unconstrained estimate: a reflection only fires near the
    invertibility boundary (coef just past ±1), where SE is ≈invariant to the flip
    (Jacobian 1/θ² ≈ 1) and the C engine's constrained SE matches the unconstrained
    one to ~1%. (A delta transform 1/θ² would over-correct and disagree with fue-C.)

    Walks the flat parameter vector in the canonical order (count_npar_build_par):
    omega, delta, AR, AR_s, MA, MA_s, AR_f, MA_f, mu.
    """
    res = getattr(model, "_result", None)
    if res is None or res.params is None:
        return
    p = np.array(res.params, dtype=float)
    n = p.size
    if n == 0:
        return

    k = 0
    for itv in model.interventions:
        k += sum(1 for f in itv.omega_free if f)
    for itv in model.interventions:
        k += sum(1 for f in itv.delta_free if f)

    def _skip(factors, free_lists):
        nonlocal k
        for i, fac in enumerate(factors or []):
            fl = free_lists[i] if free_lists and i < len(free_lists) else None
            k += sum(1 for j in range(len(fac)) if fl is None or fl[j])

    _skip(model.ar,   model.ar_free)
    _skip(model.ar_s, model.ar_s_free)

    flipped = []
    # Regular MA — reflect first-order factors with |θ| > 1 (mirrors step [2]).
    for i, fac in enumerate(model.ma or []):
        fl = model.ma_free[i] if model.ma_free and i < len(model.ma_free) else None
        npos = sum(1 for j in range(len(fac)) if fl is None or fl[j])
        if len(fac) == 1 and npos == 1 and abs(p[k]) > 1.0:
            flipped.append(k)
        k += npos

    # Seasonal MA — the same for first-order factors (mirrors step [8]; BUG-0030).
    for i, fac in enumerate(model.ma_s or []):
        fl = model.ma_s_free[i] if model.ma_s_free and i < len(model.ma_s_free) else None
        npos = sum(1 for j in range(len(fac)) if fl is None or fl[j])
        if len(fac) == 1 and npos == 1 and abs(p[k]) > 1.0:
            flipped.append(k)
        k += npos

    k += sum(1 for ff in (model.ar_f or []) if ff.free)

    # Fixed-frequency MA_f — reflect coef < −1 (mirrors step [4]).
    for ff in (model.ma_f or []):
        if ff.free:
            if p[k] < -1.0:
                flipped.append(k)
            k += 1

    if not flipped:
        return

    for idx in flipped:
        p[idx] = 1.0 / p[idx]
    res.params = p.tolist() if isinstance(res.params, list) else p


def sync_params_to_attrs(model):
    """Write the fitted ``_result.params`` back into the model's parameter ATTRIBUTES
    (the inverse of ``_build_initial_x``): interventions' omega/delta, then AR, AR_s,
    MA, MA_s, AR_f, MA_f and mu — walked in the same canonical free-parameter order.

    Rationale (BUG-0004): ``Model.fit()`` otherwise leaves the attributes at their
    pre-fit SEED values, so any attribute consumer (``forecast_fuf``/``eval_at_params``,
    ``_write_inp``, reports) forecasts/writes the seed, not the fit. After this sync a
    fitted model IS the fitted model. Only FREE positions are overwritten (fixed ones
    keep their values); mu and the params share the optimiser's x-space with the
    attributes, so it is a plain copy — no rescaling here (the single ``refactor`` scale
    is applied once in the transform and undone once in the level recovery). Guarded: if
    the fitted vector's length does not match the model structure, nothing is written.
    """
    res = getattr(model, "_result", None)
    if res is None or getattr(res, "params", None) is None:
        return
    p = list(res.params)
    if len(p) != len(_build_initial_x(model)):
        return
    k = 0
    for itv in model.interventions:
        for j, f in enumerate(itv.omega_free):
            if f:
                itv.omega[j] = float(p[k]); k += 1
    for itv in model.interventions:
        for j, f in enumerate(itv.delta_free):
            if f:
                itv.delta[j] = float(p[k]); k += 1

    def _set_factors(factors, free_lists):
        nonlocal k
        for i, fac in enumerate(factors or []):
            fl = free_lists[i] if free_lists and i < len(free_lists) else None
            for j in range(len(fac)):
                if fl is None or fl[j]:
                    fac[j] = float(p[k]); k += 1

    _set_factors(model.ar,   model.ar_free)
    _set_factors(model.ar_s, model.ar_s_free)
    _set_factors(model.ma,   model.ma_free)
    _set_factors(model.ma_s, model.ma_s_free)
    for ff in (model.ar_f or []):
        if ff.free:
            ff.coef = float(p[k]); k += 1
    for ff in (model.ma_f or []):
        if ff.free:
            ff.coef = float(p[k]); k += 1
    if model.estimate_mu:
        model.mu0 = float(p[k]); k += 1
