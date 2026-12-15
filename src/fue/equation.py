"""The estimated model as an equation, and its LaTeX file.

Port of fue C: `engines/fue/src/equation.c` (the builder) and
`lib/equation/eqlatex.c` (the writer of the `.tex`), with the vocabulary of
`lib/equation/equation.h`. The builder walks the model once and records what
the equation says, as lists of items; a writer turns the items into a file.
`write_latex` gives, byte for byte, the `.tex` that fue C writes for the same
model, quirks included: each quirk is noted where it is.

The values of an `Equation` are ALREADY IN THE UNITS OF THE PAGE: an omega
and the mean are divided by the scaling factor of the series, and sigma is
in per cent when the series is in logarithms. `as_dict` gives the same
equation as plain data, for whoever has to read the coefficients of a sheet
without parsing a drawing.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field

from .cast_us import obs_to_date

# How a coefficient is written (CoefStyle)
CS_OMEGA, CS_DELTA, CS_PHI, CS_PHIF, CS_MU = range(5)

# The kinds of item (EqItemKind)
(EI_TEXT, EI_COEF, EI_B, EI_NABLA, EI_HARMONIC, EI_DUMMY, EI_ALTER,
 EI_OPEN, EI_CLOSE, EI_OP, EI_INPUT) = range(11)

# The parts of the equation (EqPart)
(EQ_DETER, EQ_ARR, EQ_ARA, EQ_ARF, EQ_MAR, EQ_MAA, EQ_MAF,
 EQ_MU, EQ_NRDIFF, EQ_NADIFF, EQ_IFADF, EQ_TRANS) = range(12)
EQ_NPARTS = 12

PART_NAMES = ("deter", "arr", "ara", "arf", "mar", "maa", "maf",
              "mu", "nrdiff", "nadiff", "ifadf", "trans")
KIND_NAMES = ("text", "coef", "B", "nabla", "harmonic", "dummy", "alter",
              "open", "close", "op", "input")
STYLE_NAMES = ("omega", "delta", "phi", "phif", "mu")


@dataclass
class Item:
    """One item of the equation (EqItem)."""
    kind: int
    text: str = ""
    sign: str = " "
    value: float = 0.0
    se: float = 0.0
    has_se: bool = False
    style: int = 0
    a: int = 0
    b: int = 0
    bracket: str = ""


@dataclass
class Equation:
    """The equation of an estimated model (Equation)."""
    item: list = field(default_factory=lambda: [[] for _ in range(EQ_NPARTS)])
    used: list = field(default_factory=lambda: [False] * EQ_NPARTS)
    name: str = ""
    residuals: str = ""
    is_log: bool = False
    freq: int = 1
    nobs: int = 0
    sigma: float = 0.0
    sigma_pct: bool = False

    def _add(self, part, kind, **kw):
        it = Item(kind, **kw)
        self.item[part].append(it)
        return it


def decimals(it):
    """The decimals a coefficient is written with (eq_decimals)."""
    v = it.value
    if it.style in (CS_PHI, CS_PHIF):
        return 2
    if it.style == CS_DELTA:
        return 2 if v >= .10 else 3 if v >= .01 else 4
    if v >= .10:
        return 2
    if v >= .01:
        return 3
    if v >= .001:
        return 4
    if v >= .0001:
        return 5
    return 6


# ── Building ──────────────────────────────────────────────────────────────

def _free(free_lists, i, j):
    return True if free_lists is None else bool(free_lists[i][j])


def _harmonic_angle(h, freq):
    """(a, b) of the angle a*pi/b, as the table of equation.c has it."""
    if h == 1:
        return 1, (2 if freq == 4 else 6)
    return {2: (1, 3), 3: (1, 2), 4: (2, 3), 5: (5, 6)}.get(h, (1, 0))


def _deterministic_variable(eq, itv, ts):
    t = itv.type
    if t in ("impulse", "compimp", "step", "ramp"):
        year, season = obs_to_date(ts.start[0], ts.start[1], itv.at + 1, ts.freq)
        eq._add(EQ_DETER, EI_DUMMY,
                text={"impulse": "I", "compimp": "CI", "step": "S", "ramp": "R"}[t],
                a=0 if ts.freq == 1 else season, b=year)
    elif t == "custom":
        # fue C writes xi_t for the keyword "non-standard" and nothing for
        # any other word; the port keeps no keyword, so it is the first.
        eq._add(EQ_DETER, EI_DUMMY, text=getattr(itv, "keyword", "") or "")
    elif t in ("cos", "sin"):
        a, b = _harmonic_angle(itv.harmonic, ts.freq)
        eq._add(EQ_DETER, EI_HARMONIC, text=t, value=itv.harmonic, a=a, b=b)
    elif t == "alter":
        eq._add(EQ_DETER, EI_ALTER)
    else:                                   # easter, trend, or unknown
        eq._add(EQ_DETER, EI_DUMMY, text=t)


def _build_deterministic(eq, model, x, dev, npar):
    ts, rf = model.series, model.refactor
    itvs = model.interventions
    # THE ORDER OF dev IS THAT OF THE PARAMETER VECTOR: the omegas of every
    # variable first and the deltas of every variable after them. The
    # equation is written variable by variable, so they are counted apart
    # (fue C, BUG-0004).
    nomega = sum(1 for itv in itvs for f in itv.omega_free if f)
    iomega = idelta = 0

    eq._add(EQ_DETER, EI_TEXT, text=eq.name)
    eq._add(EQ_DETER, EI_OP, sign="=")

    for itv in itvs:
        omega = []
        for j, v in enumerate(itv.omega):
            if itv.omega_free[j]:
                omega.append((x[npar + iomega], dev[npar + iomega], True))
                iomega += 1
            else:
                omega.append((float(v), 0.0, False))
        delta = []
        for j, v in enumerate(itv.delta):
            if itv.delta_free[j]:
                k = npar + nomega + idelta
                delta.append((x[k], dev[k], True))
                idelta += 1
            else:
                delta.append((float(v), 0.0, False))

        omega0 = omega[0][0]
        # The sign of the term is that of its first omega. fue 1.13.1 wrote
        # nothing (not even the parenthesis) when that omega was exactly
        # zero: marked in `a`, so that the LaTeX file does not change.
        eq._add(EQ_DETER, EI_OP, sign="-" if omega0 < 0 else "+",
                a=int(omega0 == 0))
        if len(omega) > 1:
            eq._add(EQ_DETER, EI_OPEN, bracket="(")
        for j, (v, se, est) in enumerate(omega):
            sign = " "
            if j > 0:                  # relative to the sign of the term
                sign = "-" if (omega0 > 0) == (v > 0) else "+"
            eq._add(EQ_DETER, EI_COEF, style=CS_OMEGA, sign=sign,
                    value=abs(v / rf), has_se=est, se=se / rf if est else 0.0)
            if j > 0:
                eq._add(EQ_DETER, EI_B, a=j, b=0)
        if len(omega) > 1:
            eq._add(EQ_DETER, EI_CLOSE, bracket=")")

        if delta:                      # / ( 1 - delta B ... )
            eq._add(EQ_DETER, EI_OP, sign="/")
            eq._add(EQ_DETER, EI_OPEN, bracket="(")
            eq._add(EQ_DETER, EI_TEXT, text="1")
            for j, (v, se, est) in enumerate(delta, start=1):
                eq._add(EQ_DETER, EI_COEF, style=CS_DELTA,
                        sign="-" if v > 0 else "+", value=abs(v),
                        has_se=est, se=se if est else 0.0)
                eq._add(EQ_DETER, EI_B, a=j, b=0)
            eq._add(EQ_DETER, EI_CLOSE, bracket=")")

        _deterministic_variable(eq, itv, ts)

    eq._add(EQ_DETER, EI_OP, sign="+")
    eq._add(EQ_DETER, EI_TEXT, text="N")
    eq.used[EQ_DETER] = True
    return npar + nomega + idelta


class _Cursor:
    """Where the next free parameter is, in the vector of estimates and in
    that of their standard errors."""
    def __init__(self):
        self.t = self.c = 0


def _build_factors(eq, part, x, dev, cur, factors, free_lists, lag,
                   skip_null=False):
    """(1 - phi B - phi B^2 ...) for each factor; lag is 1 for the regular
    factors and the frequency of the series for the annual ones. skip_null:
    a factor whose coefficients are all fixed at zero is the number 1 (it is
    how a model with no AR part is written in the .inp) and is not written."""
    written = False
    for i, factor in enumerate(factors):
        if skip_null and all(not _free(free_lists, i, j) and float(v) == 0.0
                             for j, v in enumerate(factor)):
            continue
        written = True
        eq._add(part, EI_OPEN, bracket="(")
        eq._add(part, EI_TEXT, text="1")
        for j, v0 in enumerate(factor):
            est = _free(free_lists, i, j)
            v, se = (x[cur.t], dev[cur.c]) if est else (float(v0), 0.0)
            if est:
                cur.t += 1
                cur.c += 1
            eq._add(part, EI_COEF, style=CS_PHI, sign="-" if v > 0 else "+",
                    value=abs(v), has_se=est, se=se)
            eq._add(part, EI_B, a=(j + 1) * lag, b=int(lag > 1))
        eq._add(part, EI_CLOSE, bracket=")")
    if written:
        eq.used[part] = True


def _build_fixed_factors(eq, part, x, dev, cur, factors, sper):
    """underset{f = k}{(1 - phi1 B - phi2 B^2)}: the factors whose frequency
    is fixed. phi1 follows from phi2 and never has its own standard error;
    with f = 3 the term in B is not written."""
    for ff in factors:
        est = bool(ff.free)
        phi2, se = (x[cur.t], dev[cur.c]) if est else (float(ff.coef), 0.0)
        if est:
            cur.t += 1
            cur.c += 1
        # fue.c: Ar1f[k][1] = 2 cos(2 pi f / s) sqrt(-phi2)
        phi1 = 2.0 * math.cos(2.0 * math.pi * ff.freq / sper) * math.sqrt(max(-phi2, 0.0))
        eq._add(part, EI_OPEN, bracket="f", a=int(ff.freq))
        eq._add(part, EI_TEXT, text="1")
        if ff.freq != 3:
            eq._add(part, EI_COEF, style=CS_PHIF, sign="-" if phi1 > 0 else "+",
                    value=abs(phi1))
            eq._add(part, EI_B, a=1, b=0)
        eq._add(part, EI_COEF, style=CS_PHIF, sign="-" if phi2 > 0 else "+",
                value=abs(phi2), has_se=est, se=se)
        eq._add(part, EI_B, a=2, b=0)
        eq._add(part, EI_CLOSE, bracket=")")
    eq.used[part] = True


def build(model, params=None, std_errors=None, sigma2=None, residuals=None,
          geom=False):
    """The equation of an estimated model (eq_build).

    model: a `fue.Model`. With no more arguments it must be fitted, and the
    equation is that of its estimates. params, std_errors and sigma2 replace
    those of the fit: the vector of the free parameters in the order of the
    engine, their standard errors and the innovation variance (for a model
    whose estimates come from a file). residuals: the name of the residual
    series; by default "A" and the name of the file the model was read from,
    as fue C names it. geom: the series was scaled by its geometric mean
    (`fue NAME geom`), and then sigma is not read in per cent.
    """
    res = model._result
    if params is None or std_errors is None or sigma2 is None:
        if res is None:
            raise ValueError("the model is not fitted: fit() it, or give "
                             "params, std_errors and sigma2")
    x = [float(v) for v in (res.params if params is None else params)]
    dev = [float(v) for v in (res.std_errors if std_errors is None else std_errors)]
    s2 = float(res.sigma2 if sigma2 is None else sigma2)
    if len(x) != len(dev):
        raise ValueError("params and std_errors differ in length")

    ts = model.series
    eq = Equation(name=ts.name, freq=int(ts.freq), nobs=len(ts.data),
                  is_log=(model.boxlam == 0))
    stem = os.path.basename(model._inp_stem) if model._inp_stem else ts.name
    eq.residuals = residuals if residuals else "A" + stem

    cur = _Cursor()
    if model.interventions:
        cur.t = cur.c = _build_deterministic(eq, model, x, dev, 0)

    # Every regular AR factor is written, fixed or estimated, save the one
    # that is the number 1. fue 1.13.1 wrote them only when the first phi of
    # the first factor was estimated, and then read the standard errors that
    # follow from the wrong place (fue C, BUG-0005).
    if model.ar:
        _build_factors(eq, EQ_ARR, x, dev, cur, model.ar, model.ar_free, 1,
                       skip_null=True)
    if model.ar_s:
        _build_factors(eq, EQ_ARA, x, dev, cur, model.ar_s, model.ar_s_free, eq.freq)
    if model.ma:
        _build_factors(eq, EQ_MAR, x, dev, cur, model.ma, model.ma_free, 1)
    if model.ma_s:
        _build_factors(eq, EQ_MAA, x, dev, cur, model.ma_s, model.ma_s_free, eq.freq)
    if model.ar_f:
        _build_fixed_factors(eq, EQ_ARF, x, dev, cur, model.ar_f, eq.freq)
    if model.ma_f:
        _build_fixed_factors(eq, EQ_MAF, x, dev, cur, model.ma_f, eq.freq)

    if model.estimate_mu:              # the mean, inside the bracket: [ ... - mu ]
        mu = x[cur.t]
        eq._add(EQ_MU, EI_COEF, style=CS_MU, sign="-" if mu > 0 else "+",
                value=abs(mu / model.refactor), has_se=True,
                se=dev[cur.c] / model.refactor)
        eq.used[EQ_MU] = True

    # the non-stationary factors: nabla^d, nabla_s^D and the individual
    # factors of the annual difference
    if model.d > 0:
        eq._add(EQ_NRDIFF, EI_NABLA, a=model.d)
        eq.used[EQ_NRDIFF] = True
    if model.D > 0:
        eq._add(EQ_NADIFF, EI_NABLA, b=model.D * eq.freq)
        eq.used[EQ_NADIFF] = True
    if eq.freq in (4, 12):
        for i, flag in enumerate(list(model.ifadf)[:eq.freq // 2 + 1]):
            if flag > 0:
                if i == 0:             # nabla = (1 - B)
                    eq._add(EQ_IFADF, EI_NABLA, a=1)
                else:                  # (1 +- c B + B^2)
                    eq._add(EQ_IFADF, EI_OPEN, bracket="i", a=i, b=eq.freq)
        eq.used[EQ_IFADF] = True       # always written

    # sigma in the units of the equation: the engine's are refactor times
    # them, and only a log (without the geometric mean) reads in %.
    eq.sigma_pct = bool(model.boxlam == 0 and not geom)
    eq.sigma = (100 if eq.sigma_pct else 1) * math.sqrt(s2) / model.refactor
    return eq


# ── As plain data ─────────────────────────────────────────────────────────

def as_dict(eq):
    """The equation as plain data: its parts, each a list of items, with the
    coefficients in the units of the page and the decimals they are written
    with."""
    parts = {}
    for p in range(EQ_NPARTS):
        if not eq.used[p]:
            continue
        rows = []
        for it in eq.item[p]:
            d = {"kind": KIND_NAMES[it.kind]}
            if it.kind == EI_COEF:
                d.update(style=STYLE_NAMES[it.style], sign=it.sign.strip(),
                         value=it.value, estimated=it.has_se,
                         decimals=decimals(it))
                if it.has_se:
                    d["se"] = it.se
            else:
                if it.text:
                    d["text"] = it.text
                if it.sign.strip():
                    d["sign"] = it.sign
                if it.bracket:
                    d["bracket"] = it.bracket
                if it.kind == EI_HARMONIC:
                    d["harmonic"] = it.value
                if it.a or it.b:
                    d["a"], d["b"] = it.a, it.b
            rows.append(d)
        parts[PART_NAMES[p]] = rows
    return {"name": eq.name, "residuals": eq.residuals, "log": eq.is_log,
            "freq": eq.freq, "nobs": eq.nobs, "sigma": eq.sigma,
            "sigma_percent": eq.sigma_pct, "parts": parts}


# ── The LaTeX file (eqlatex.c) ────────────────────────────────────────────

# first, minus, plus, width of the value, tail, a fixed one also uses \est
# One row per number of decimals (2 to 6); None: the level does not exist.
_COEF_LATEX = {
    CS_OMEGA: [("    ", "  - ", "  + ", 2, " ", False),
               ("    ", "  - ", "  + ", 2, "", False),
               ("    ", "  - ", "  + ", 2, "", False),
               ("    ", "  - ", "  + ", 6, "", False),
               ("    ", "  - ", "  + ", 6, "", False)],
    CS_DELTA: [("  - ", "  - ", "  + ", 2, " ", True)] * 3 + [None, None],
    CS_PHI:   [(" - ", " - ", " + ", 6, "", False)] + [None] * 4,
    CS_PHIF:  [("- ", "- ", "+ ", 6, "", False)] + [None] * 4,
    CS_MU:    [("- ", "- ", "+ ", 4, "", False)] * 5,
}


def _write_se(out, it, dec):
    """The standard error under the value. With 4 decimals the omegas put the
    parentheses inside \\mathsf and the others outside: it was so in 1.13.1."""
    if it.style == CS_OMEGA and dec == 4:
        out.append("{\\mathsf{(%6.*f)}}" % (dec, it.se))
    elif it.style in (CS_OMEGA, CS_DELTA):
        out.append("{(\\mathsf{%2.*f})}" % (dec, it.se)
                   + (" " if dec == 2 or it.style == CS_DELTA else ""))
    elif it.style == CS_MU:
        out.append("  {(\\mathsf{%4.*f})}} \n " % (dec, it.se))
    else:
        out.append("{(\\mathsf{%6.*f})}" % (dec, it.se))


def _write_coef(out, it):
    """fue 1.13.1 chose the sign by comparing the coefficient with zero, so a
    coefficient that is exactly zero was written with neither sign nor value
    (its standard error was written all the same). Only the first omega of a
    term, which carries no sign, was written when it was zero."""
    dec = decimals(it)
    first, minus, plus, width, tail, est_if_fixed = _COEF_LATEX[it.style][dec - 2]
    if it.value != 0.0 or it.sign == " ":
        out.append(first if it.sign == " " else minus if it.sign == "-" else plus)
        num = "\\mathsf{%*.*f}" % (width, dec, it.value)
        out.append(("\\est{" + num + "}" if it.has_se or est_if_fixed else num) + tail)
    if it.has_se:
        _write_se(out, it, dec)


def _write_dummy(out, it):
    """xi_t of an intervention, with its kind and its date. The impulses were
    written without the three spaces of the steps and the ramps, and easter
    and trend were not written at all: fue 1.13.1 had no branch for them."""
    space = "   "
    if it.text == "season":
        out.append("%s\\xi_t^{%d}" % (space, it.a))
        return
    if it.text == "":                                   # non-standard
        out.append("%s\\xi_t" % space)
        return
    if it.text not in ("I", "CI", "S", "R"):            # easter, trend
        return
    if it.text[0] in "IC":
        space = ""
    if it.a == 0:                                       # annual: the year
        out.append("%s\\xi_{t}^{%s,\\mathsf{%d}}" % (space, it.text, it.b))
    else:
        out.append("%s\\xi_{t}^{%s,\\mathsf{%d/%d}}" % (space, it.text, it.a, it.b))


def _write_harmonic(out, it):
    fn = "\\cos" if it.text[0] == "c" else "\\sin"
    if it.text[0] == "s" and it.value == 3:   # carried a space in 1.13.1
        out.append("%s\\frac{\\pi}{\\mathsf{2} }t" % fn)
    elif it.a == 1:
        out.append("%s\\frac{\\pi}{\\mathsf{%d}}t" % (fn, it.b))
    else:
        out.append("%s\\frac{\\mathsf{%d}\\pi}{\\mathsf{%d}}t" % (fn, it.a, it.b))


def _write_deter(out, eq):
    item = eq.item[EQ_DETER]
    n = len(item)
    out.append("\\newcommand{\\deter}{")
    if eq.is_log:
        out.append("\\ln ")
    out.append("\\mathsf{%s_{t}} =\n" % eq.name)
    i = 2                                   # [0] and [1]: the name and the =
    while i < n:
        it = item[i]
        if it.kind == EI_OP:
            if it.sign == "/":
                out.append(" \\,  / ( 1 ")
                i += 2                      # ( and "1"
            elif (it.sign == "+" and i + 1 < n and item[i + 1].kind == EI_TEXT
                  and item[i + 1].text == "N"):
                out.append("+ \\mathsf{N_t}}")
                i += 1
            else:                           # the sign of a term, and its (
                nomega = i + 1 < n and item[i + 1].kind == EI_OPEN
                if not it.a:                # a: the omega was zero
                    out.append("%s %s" % (it.sign, "(" if nomega else ""))
                if nomega:
                    i += 1
        elif it.kind == EI_COEF:
            _write_coef(out, it)
        elif it.kind == EI_B:
            out.append(" B" if it.a == 1 else " B^{\\mathsf{%d}}" % it.a)
        elif it.kind == EI_CLOSE:
            out.append(")")
        elif it.kind == EI_DUMMY:
            _write_dummy(out, it)
        elif it.kind == EI_HARMONIC:
            _write_harmonic(out, it)
        elif it.kind == EI_ALTER:
            out.append("(\\mathsf{-1})^{t}")
        elif it.kind == EI_TEXT and it.text == "t":
            out.append(" t")
        # every deterministic variable ends its line. `it` is the item the
        # switch was entered with, as in C, also when the index has moved.
        if it.kind in (EI_DUMMY, EI_HARMONIC, EI_ALTER) or (
                it.kind == EI_TEXT and it.text == "t"):
            out.append("\n")
        i += 1
    out.append("\n")


def _write_factors(out, eq, part, macro, open_):
    """Each part opened its parenthesis with its own spacing in fue 1.13.1,
    and the annual AR factors wrote the 1 without \\mathsf."""
    item = eq.item[part]
    out.append("\\newcommand{\\%s}{ " % macro)
    i = 0
    while i < len(item):
        it = item[i]
        if it.kind == EI_OPEN:
            out.append(open_)
            i += 1                          # and the 1
        elif it.kind == EI_COEF:
            _write_coef(out, it)
        elif it.kind == EI_B:
            out.append(" B" if it.a == 1 and not it.b else " B^{\\mathsf{%d}}" % it.a)
        elif it.kind == EI_CLOSE:
            out.append(" ) ")
        i += 1
    out.append("}\n")


def _write_fixed_factors(out, eq, part, macro, one):
    """underset{f = k}{(1 - phi B - phi B^2)}: the B^2 term, its standard
    error and the closing brace were written together in 1.13.1."""
    item = eq.item[part]
    n = len(item)
    out.append("\\newcommand{\\%s}{ " % macro)
    i = 0
    while i < n:
        it = item[i]
        if it.kind == EI_OPEN:
            out.append("\\underset{f = \\mathsf{%2d}}{(%s" % (it.a, one))
            i += 1                          # the "1"
        elif (it.kind == EI_COEF and not it.has_se and i + 1 < n
              and item[i + 1].kind == EI_B and item[i + 1].a == 1):
            if it.value != 0.0:
                out.append("%s\\mathsf{%6.2f} B"
                           % (" - " if it.sign == "-" else " + ", it.value))
            i += 1                          # its B
        elif it.kind == EI_COEF:
            if it.value != 0.0:
                out.append("%s%s\\mathsf{%6.2f}%s"
                           % ("- " if it.sign == "-" else "+ ",
                              "\\est{" if it.has_se else "", it.value,
                              "}" if it.has_se else ""))
            if it.has_se:
                out.append("{(\\mathsf{%6.2f})}" % it.se)
            out.append("B^\\mathsf{2})}")
            i += 2                          # its B^2 and )
        i += 1
    out.append("}\n")


_IFADF_12 = ("", "- \\mathsf{\\sqrt{3}}B + B^\\mathsf{2}", "- B + B^\\mathsf{2}",
             "+ B^\\mathsf{2}", "+ B + B^\\mathsf{2}",
             "+ \\mathsf{\\sqrt{3}}B + B^\\mathsf{2}")


def _write_ifadf_factor(out, i, freq):
    if i == 0:
        out.append("\\nabla ")
    elif freq == 4:
        out.append("\\underset{f=\\mathsf{%d}}{(\\mathsf{1} %s)}\n"
                   % (i, "+ B^\\mathsf{2}" if i == 1 else "+ B"))
    elif i == 6:
        out.append("\\underset{f=\\mathsf{6}}{(\\mathsf{1} + B)}\n")
    else:
        out.append("\\underset{f=\\mathsf{%d}}{(\\mathsf{1} %s)}\n" % (i, _IFADF_12[i]))


_PREAMBLE = (
    "\\documentclass[12pt,a4paper,landscape]{article}\n"
    "\\usepackage[latin1]{inputenc}\n"
    "\\usepackage{amsmath}\n"
    "\\usepackage{amsfonts}\n"
    "\\usepackage{amssymb}\n"
    "\\usepackage{graphicx}\n"
    "\\usepackage{lscape}\n"
    "\\usepackage{multicol}\n"
    "\\usepackage{setspace}\n"
    "\\usepackage[margin=2.5cm]{geometry}\n"
    "\\newcommand{\\est}[2]{\\begin{array}[t]{c}\n"
    "\\hspace{-.125in}#1\\hspace{-.125in}\\vspace{-.13in}\\\\ \n"
    "\\hspace{-.125in}#2\\hspace{-.125in}\n"
    "\\end{array}}\n"
    "\\linespread{1.6}\n")


def write_latex(eq, stem):
    """The LaTeX file of fue for this equation (eq_write_latex), as a string.

    stem: the name of the files of the run, without extension: the graph is
    `A<stem>.eps` and the table of residuals `<stem>_res.tex`.
    """
    # the empty first line is fue.c's: it writes it when it opens the file
    out = ["\n", _PREAMBLE]
    if eq.used[EQ_DETER]:
        _write_deter(out, eq)
    if eq.used[EQ_ARR]:
        _write_factors(out, eq, EQ_ARR, "arr", " (\\mathsf{1}  ")
    if eq.used[EQ_ARA]:
        _write_factors(out, eq, EQ_ARA, "ara", "(1  ")
    if eq.used[EQ_MAR]:
        _write_factors(out, eq, EQ_MAR, "mar", "(\\mathsf{1}  ")
    if eq.used[EQ_MAA]:
        _write_factors(out, eq, EQ_MAA, "maa", "(\\mathsf{1}  ")
    if eq.used[EQ_ARF]:
        _write_fixed_factors(out, eq, EQ_ARF, "arf", "1")
    if eq.used[EQ_MAF]:
        _write_fixed_factors(out, eq, EQ_MAF, "maf", "\\mathsf{1}")
    if eq.used[EQ_MU]:
        out.append("\\newcommand{\\ifmu}{")
        _write_coef(out, eq.item[EQ_MU][0])  # its \n is in the s.e.

    if eq.used[EQ_NRDIFF]:
        d = eq.item[EQ_NRDIFF][0].a
        out.append("\\newcommand{\\nrdiff}{\\nabla} \n" if d == 1
                   else "\\newcommand{\\nrdiff}{\\nabla^{\\mathsf{%2d}}}\n" % d)
    if eq.used[EQ_NADIFF]:
        out.append("\\newcommand{\\nadiff}{\\nabla_{\\mathsf{%2d}}}\n"
                   % eq.item[EQ_NADIFF][0].b)
    if eq.used[EQ_IFADF]:
        out.append("\\newcommand{\\ifadf}{ ")
        for it in eq.item[EQ_IFADF]:
            _write_ifadf_factor(out, 0 if it.kind == EI_NABLA else it.a, eq.freq)
        out.append("}\n")

    out.append("\\begin{document}\n\\begin{flushleft}\n\\thispagestyle{empty}\n")
    out.append("\\includegraphics[scale=%s]{A%s.eps}\n"
               % (".90" if eq.freq == 1 and eq.nobs > 200 else "1", stem))
    out.append("\\begin{footnotesize}\n")
    if eq.used[EQ_DETER]:
        out.append("$\\deter$ \\\\ \n")
    out.append(" $ ")
    if eq.used[EQ_ARR]:
        out.append("\\arr \n")
    if eq.used[EQ_ARA]:
        out.append("\\ara \n")
    if eq.used[EQ_ARF]:
        out.append("\\arf \n")
    if eq.used[EQ_MU]:
        out.append("\\left[ \n")
    if eq.used[EQ_NRDIFF]:
        out.append("\\nrdiff \n")
    if eq.used[EQ_NADIFF]:
        out.append("\\nadiff \n")
    if eq.used[EQ_IFADF]:
        out.append("\\ifadf ")
    if eq.used[EQ_DETER]:
        out.append("\\mathsf{N_t} \n")
    elif eq.is_log:
        out.append("\\ln \\mathsf{%s}_{t}" % eq.name)
    else:
        out.append("\\mathsf{%s}_{t}" % eq.name)
    if eq.used[EQ_MU]:
        out.append("\\ifmu \\right] \n")
    out.append(" = ")
    if eq.used[EQ_MAR]:
        out.append("\\mar \n")
    if eq.used[EQ_MAA]:
        out.append("\\maa \n")
    if eq.used[EQ_MAF]:
        out.append("\\maf \n")
    out.append("\\mathsf{%s_{t}} ; \\quad \n" % eq.residuals)
    if eq.sigma_pct:
        out.append("\\hat{\\sigma}_{\\mathsf{%s}}=  \\mathsf{ %2.2f } \\%%  $ \n"
                   % (eq.residuals, eq.sigma))
    else:
        out.append("\\hat{\\sigma}_{\\mathsf{%s}}=  \\mathsf{ %.4g }  $ \n"
                   % (eq.residuals, eq.sigma))
    out.append("\\input {%s_res}\n" % stem)
    out.append("\\end{footnotesize}\n\\end{flushleft}\n\\end{document}\n")
    return "".join(out)
