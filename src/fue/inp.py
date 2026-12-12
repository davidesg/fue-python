"""
Parser for fue .inp model-data files.

Reproduces the reading order of fue-1.13.1/src/fue.c [sections 3.0–3.7].
Sections that are commented-out in fue.c (seasonal AR/MA, annual f-fixed)
are silently consumed and discarded so that both old and new .inp files work.
"""

import warnings

import numpy as np
from .series import TimeSeries
from .model import Model, FixedFreqFactor
from .intervention import Intervention


# ── Public API ────────────────────────────────────────────────────────────────

def load(path):
    """
    Parse a fue .inp file and return (TimeSeries, Model).

    The returned Model is unfitted; call .fit() to estimate parameters.
    If the file is in fuf format (contains the forecast horizon/sigma2 section),
    the extra fields are stored in model._fuf_horizon and model._fuf_sigma2.

    Parameters
    ----------
    path : str or path-like
        Path to the .inp file (with or without the .inp extension).

    Returns
    -------
    ts : TimeSeries
    model : Model  (unfitted)
    """
    path = str(path)
    if not path.endswith(".inp") and not path.endswith(".pre"):
        path += ".inp"
    ts, model = _InpParser(path).parse()
    from pathlib import Path as _Path
    model._inp_stem = _Path(path).stem
    return ts, model


def load_fuf(path):
    """
    Parse a fuf forecast specification file and return (TimeSeries, Model).

    fuf files are like fue .inp files but contain an extra section after the
    observations line: "** Forecast horizon and estimated innovation variance"
    with two values: L (forecast horizon) and sigma2 (estimated variance).
    All parameter values in the file are treated as pre-estimated (fixed).

    Parameters
    ----------
    path : str or path-like
        Path to the fuf .inp file.

    Returns
    -------
    ts : TimeSeries
    model : Model  (unfitted; call model.forecast_fuf() to get forecasts)
    """
    path = str(path)
    if not path.endswith(".inp") and not path.endswith(".pre"):
        path += ".inp"
    ts, model = _InpParser(path).parse()
    if not hasattr(model, "_fuf_horizon"):
        raise ValueError(
            f"{path}: not a fuf file — missing 'Forecast horizon' section. "
            "Use fue.load() for regular fue .inp files."
        )
    from pathlib import Path as _Path
    stem = _Path(path).stem
    if stem.startswith("forecast_"):
        stem = stem[len("forecast_"):]
    model._inp_stem = stem
    return ts, model


# ── Internal parser ───────────────────────────────────────────────────────────

class _InpParser:
    """
    Sequential parser that mirrors fue.c's fscanf / fgets reading order.

    Internally, lines are classified as:
    - 'sep'  : lines starting with '**' (section headers / unnamed separators)
    - 'data' : all other non-blank, non-pure-comment lines
    Lines starting with a single '*' (not '**') are treated as pure header
    comments and completely skipped.
    """

    def __init__(self, path):
        self._path = path
        blocks = []
        # BUG-0010: los `.inp` escritos por el C original en sistemas Latin-1
        # reventaban con UnicodeDecodeError. Lo que importa del formato es ASCII
        # —números y palabras clave—; los bytes altos están en nombres y
        # comentarios, así que una lectura tolerante no arriesga nada numérico.
        try:
            with open(path, encoding="utf-8") as f:
                _raw = f.readlines()
        except UnicodeDecodeError:
            with open(path, encoding="latin-1") as f:
                _raw = f.readlines()
        if True:
            f = _raw
            for line in f:
                s = line.strip()
                if not s:
                    continue
                if s.startswith("**"):
                    key = s.lstrip("*").strip().lower()
                    blocks.append(("sep", key))
                elif s.startswith("*"):
                    pass  # pure header comment
                else:
                    blocks.append(("data", s.split()))
        self._b = blocks
        self._p = 0

    # ── Low-level helpers ─────────────────────────────────────────────────────

    def _next_data(self):
        """Return tokens of the next data line, skipping all separators."""
        while self._p < len(self._b):
            kind, val = self._b[self._p]
            self._p += 1
            if kind == "data":
                return val
        raise ValueError("Unexpected end of .inp file")

    def _skip_sep(self):
        """Consume (and return the key of) the next separator line."""
        while self._p < len(self._b):
            kind, val = self._b[self._p]
            self._p += 1
            if kind == "sep":
                return val
        return None

    def _peek_sep(self):
        """Return True if the next item is a separator."""
        return self._p < len(self._b) and self._b[self._p][0] == "sep"

    def _peek_key(self):
        """Return the key of the next separator without consuming it, or ''."""
        for k in range(self._p, len(self._b)):
            if self._b[k][0] == "sep":
                return self._b[k][1]
        return ""

    # ── Section readers ───────────────────────────────────────────────────────

    def _read_factor_block(self, nfactors, orders):
        """
        Read nfactors AR or MA factor blocks.  Each block has:
          **            (separator consumed by caller already for the first block)
          coef1 free1
          coef2 free2   (one pair per coefficient)

        Returns (factors, free_lists) where each element is a list of floats/bools.
        """
        factors = []
        free_lists = []
        for i in range(nfactors):
            self._skip_sep()
            order = orders[i]
            coefs, frees = [], []
            # read 'order' coef/free pairs on potentially multiple lines
            remaining = order
            while remaining > 0:
                toks = self._next_data()
                for j in range(0, len(toks), 2):
                    if remaining <= 0:
                        break
                    coefs.append(float(toks[j]))
                    frees.append(bool(int(toks[j + 1])) if j + 1 < len(toks) else False)
                    remaining -= 1
            factors.append(coefs)
            free_lists.append(frees)
        return factors, free_lists

    def _read_arma_section(self):
        """
        Read the next AR or MA section (count + orders + coefficient blocks).
        Returns (factors, free_lists, orders) or ([], [], []) if count is 0.
        """
        toks = self._next_data()
        count = int(toks[0])
        if count == 0:
            return [], [], []
        orders = [int(toks[i + 1]) for i in range(count)]
        factors, free_lists = self._read_factor_block(count, orders)
        return factors, free_lists, orders

    def _read_ffixed_section(self):
        """
        Read a fixed-frequency AR(2) or MA(2) section.
        Format (active in fue-1.13.1):
          count freq1 freq2 ...
          ** coef1 free1
          ** coef2 free2
          ...
        Returns list of FixedFreqFactor.
        """
        toks = self._next_data()
        count = int(toks[0])
        if count == 0:
            return []
        freqs = [float(toks[i + 1]) for i in range(count)]
        result = []
        for i in range(count):
            self._skip_sep()
            coef_toks = self._next_data()
            coef = float(coef_toks[0])
            free = bool(int(coef_toks[1]))
            result.append(FixedFreqFactor(freq=freqs[i], coef=coef, free=free))
        return result

    def _skip_ffixed_section(self):
        """Skip a f-fixed section (commented-out in fue-1.13.1)."""
        toks = self._next_data()
        count = int(toks[0])
        for _ in range(count):
            self._skip_sep()
            self._next_data()

    # ── Main parser ───────────────────────────────────────────────────────────

    def parse(self):
        # [3.0] Skip first 5 lines → in our representation that's at most
        # 5 separator/data blocks before the Frequency section.
        # We find the frequency section by key.
        while self._p < len(self._b):
            kind, val = self._b[self._p]
            if kind == "sep" and "frequency" in val:
                self._p += 1   # consume the separator
                break
            self._p += 1

        # [3.1] Frequency
        freq_toks = self._next_data()
        freq_str = freq_toks[0].lower()
        if freq_str == "number":
            freq, numbering = 1, True
        else:
            freq, numbering = int(freq_str), False

        # [3.1] Observations + start date + name
        self._skip_sep()
        obs_toks = self._next_data()
        nobs = int(obs_toks[0])
        annual_field = 1
        if freq > 1:
            begtime = int(obs_toks[1])
            begyear = int(obs_toks[2])
            name    = obs_toks[3] if len(obs_toks) > 3 else "series"
        else:
            # Anual. La cabecera tiene TRES formas a lo largo de la historia del
            # formato, y el parser sólo conocía dos:
            #
            #   100 1770              DRVUS (1996): nobs, año.  Dos campos.
            #   248 1768 1768 GE      la forma con el año repetido en el campo
            #                         del periodo (BUG-0018)
            #   248 1 1768 GE         la actual: periodo=1, año
            #
            # Con CUATRO tokens no hay ambigüedad de cuenta: son nobs, el
            # segundo campo, el año y el nombre, igual que en el caso estacional
            # y que en el lector del motor. Leerlos por posición es lo que evita
            # que un nombre NUMÉRICO («2020») se tome por el año: la serie se
            # leía 254 años más tarde y sin nombre (BUG-0022).
            #
            # Para las formas cortas, la regla: el año es el último token
            # NUMÉRICO antes del nombre.
            nums = []
            for t in obs_toks[1:]:
                try:
                    nums.append(int(t))
                except ValueError:
                    break
            if not nums:
                raise ValueError(
                    f"cabecera anual sin año: {' '.join(obs_toks)!r}")
            if len(obs_toks) >= 4 and len(nums) >= 2:
                begyear = nums[1]
                annual_field = nums[0]
                name    = obs_toks[3]
            else:
                begyear = nums[-1]
                if len(obs_toks) > 1 + len(nums):
                    name = obs_toks[1 + len(nums)]
                else:
                    name = "series"
                    warnings.warn(
                        f"{self._path}: la cabecera anual "
                        f"{' '.join(obs_toks)!r} no trae nombre de serie; se "
                        f"lee como 'series' (fue/bugs/BUG-0022).",
                        RuntimeWarning, stacklevel=3)
            begtime = 1

        # [fuf only] Optional: "Forecast horizon and estimated innovation variance"
        # fuf files insert this section between observations and det-vars.
        fuf_horizon = None
        fuf_sigma2  = None
        if "forecast" in self._peek_key():
            self._skip_sep()
            fuf_toks   = self._next_data()
            fuf_horizon = int(fuf_toks[0])
            fuf_sigma2  = float(fuf_toks[1])

        # [3.2] Number of deterministic variables
        self._skip_sep()
        ndet = int(self._next_data()[0])

        interventions = []
        custom_col_order = []

        if ndet > 0:
            # [3.2.0] Read intervention type + date for each detvar
            self._skip_sep()
            raw_types = []        # (type_str, at_1based, harmonic, is_custom)
            for _ in range(ndet):
                toks = self._next_data()
                t = toks[0].lower()
                # `impulse` and `compimp` are DIFFERENT regressors: the second is
                # the COMPENSATED impulse (+1, then −1). Folding it into the
                # first — as this reader used to — estimates another model in
                # silence (BUG-0006). `pulse` is accepted because this package
                # spelled it that way; it is not a keyword fue C knows.
                if t in ("impulse", "pulse"):
                    at_1 = _date_to_obs(begyear, begtime, freq, toks[1:])
                    raw_types.append(("impulse", at_1, None, False))
                elif t == "compimp":
                    at_1 = _date_to_obs(begyear, begtime, freq, toks[1:])
                    raw_types.append(("compimp", at_1, None, False))
                elif t == "step":
                    at_1 = _date_to_obs(begyear, begtime, freq, toks[1:])
                    raw_types.append(("step", at_1, None, False))
                elif t == "ramp":
                    at_1 = _date_to_obs(begyear, begtime, freq, toks[1:])
                    raw_types.append(("ramp", at_1, None, False))
                elif t == "cos":
                    raw_types.append(("cos", None, float(toks[1]), False))
                elif t == "sin":
                    raw_types.append(("sin", None, float(toks[1]), False))
                elif t in ("alter", "easter", "trend"):
                    raw_types.append((t, None, None, False))
                else:
                    # Non-standard (external) deterministic variable — data
                    # comes as extra columns in the time series block.
                    custom_col_order.append(len(raw_types))
                    raw_types.append(("custom", None, None, True))

            # [3.2.2] Omega orders for all detvars (one line)
            self._skip_sep()
            omega_orders = [int(x) for x in self._next_data()[:ndet]]

            # [3.2.2] Omega coefficients (one ** block per detvar)
            all_omega = []
            all_omega_free = []
            for s in omega_orders:
                self._skip_sep()
                coefs, frees = [], []
                remaining = s + 1   # s+1 pairs: omega[0..s]
                while remaining > 0:
                    toks = self._next_data()
                    for j in range(0, len(toks), 2):
                        if remaining <= 0:
                            break
                        coefs.append(float(toks[j]))
                        frees.append(bool(int(toks[j + 1])) if j + 1 < len(toks) else False)
                        remaining -= 1
                all_omega.append(coefs)
                all_omega_free.append(frees)

            # [3.2.3] Delta orders for all detvars
            self._skip_sep()
            delta_orders = [int(x) for x in self._next_data()[:ndet]]

            # [3.2.3] Delta coefficients (only for detvars with Ndelta > 0)
            all_delta = [[] for _ in range(ndet)]
            all_delta_free = [[] for _ in range(ndet)]
            for i, r in enumerate(delta_orders):
                if r > 0:
                    self._skip_sep()
                    coefs, frees = [], []
                    remaining = r
                    while remaining > 0:
                        toks = self._next_data()
                        for j in range(0, len(toks), 2):
                            if remaining <= 0:
                                break
                            coefs.append(float(toks[j]))
                            frees.append(bool(int(toks[j + 1])) if j + 1 < len(toks) else False)
                            remaining -= 1
                    all_delta[i] = coefs
                    all_delta_free[i] = frees

            # Build Intervention objects (data for custom filled in after reading)
            for i, (py_type, at_1, harm, is_custom) in enumerate(raw_types):
                if is_custom:
                    # Placeholder — data array assigned after reading the data block
                    interventions.append(Intervention(
                        "custom", at=0, data=np.zeros(nobs),
                        omega=all_omega[i], omega_free=all_omega_free[i],
                        delta=all_delta[i], delta_free=all_delta_free[i],
                    ))
                elif at_1 is not None:
                    at_0 = at_1 - 1
                    interventions.append(Intervention(
                        py_type, at=at_0,
                        omega=all_omega[i], omega_free=all_omega_free[i],
                        delta=all_delta[i], delta_free=all_delta_free[i],
                    ))
                else:
                    # cos / sin / alter / trend / easter
                    interventions.append(Intervention(
                        py_type, at=0,
                        omega=all_omega[i], omega_free=all_omega_free[i],
                        delta=all_delta[i], delta_free=all_delta_free[i],
                        harmonic=harm if harm is not None else 0.0,
                    ))

        # [3.3.1-3.3.2] Regular AR
        self._skip_sep()
        ar, ar_free, _ = self._read_arma_section()

        # Skip optional seasonal AR section (commented-out in fue-1.13.1)
        if "seasonal ar" in self._peek_key() or "frequencies of seasonal ar" in self._peek_key():
            self._skip_sep()
            self._skip_ffixed_section()

        # [3.3.3-3.3.4] Annual / seasonal AR
        self._skip_sep()
        ar_s, ar_s_free, _ = self._read_arma_section()

        # [3.3.5-3.3.6] Regular MA
        self._skip_sep()
        ma, ma_free, _ = self._read_arma_section()

        # Skip optional seasonal MA section
        if "seasonal ma" in self._peek_key() or "frequencies of seasonal ma" in self._peek_key():
            self._skip_sep()
            self._skip_ffixed_section()

        # [3.3.7-3.3.8] Annual / seasonal MA
        self._skip_sep()
        ma_s, ma_s_free, _ = self._read_arma_section()

        # [3.3.9-3.3.10] f-fixed regular AR
        self._skip_sep()
        ar_f = self._read_ffixed_section()

        # Skip optional f-fixed annual AR (commented-out in fue-1.13.1)
        if "anual ar" in self._peek_key() or "annual ar" in self._peek_key():
            self._skip_sep()
            self._skip_ffixed_section()

        # [3.3.13-3.3.14] f-fixed regular MA
        self._skip_sep()
        ma_f = self._read_ffixed_section()

        # Skip optional f-fixed annual MA
        if "anual ma" in self._peek_key() or "annual ma" in self._peek_key():
            self._skip_sep()
            self._skip_ffixed_section()

        # [3.4] Mean parameter
        self._skip_sep()
        mu_toks = self._next_data()
        mu = float(mu_toks[0])
        estimate_mu = bool(int(mu_toks[1])) if len(mu_toks) > 1 else False

        # [3.5] Box-Cox lambda + differences
        self._skip_sep()
        bc_toks = self._next_data()
        boxlam = float(bc_toks[0])
        d      = int(bc_toks[1])
        D      = int(bc_toks[2])

        # [3.6] Individual annual-difference factors
        self._skip_sep()
        toks = self._next_data()
        if freq > 1:
            n_ifadf = freq // 2 + 1
            ifadf = [int(toks[k]) for k in range(min(n_ifadf, len(toks)))]
            ifadf += [0] * (n_ifadf - len(ifadf))
        else:
            ifadf = []

        # [3.7] cbands + refactor
        #
        # BUG-0011: esta sección NO existía en DRVUS, cuyos ficheros van de los
        # factores individuales directamente a la serie. Leerla sin comprobar
        # consumía la primera observación en su lugar y el fichero moría con
        # "Unexpected end of .inp file".
        #
        # La detección es POSITIVA sobre la sección SIGUIENTE, no negativa sobre
        # la ausente: sólo si lo que viene es la serie se da por ausente. Así
        # cualquier redacción de la línea de bandas sigue funcionando, y un
        # fichero moderno —donde lo siguiente es la línea de bandas y no la
        # serie— no cambia de comportamiento.
        #
        # `cbands` (el primer token) se conserva para que los escritores lo
        # devuelvan: antes ni se leía y todo escritor de Python emitía un 0 fijo
        # en su lugar (BUG-0018). El motor lo reescribe tal cual.
        cbands = 0.0
        if "time series" in self._peek_key():
            refactor = 1.0                      # el valor que el propio parser
                                                # ya usaba para un campo a cero
        else:
            self._skip_sep()
            rf_toks = self._next_data()
            cbands = float(rf_toks[0]) if rf_toks else 0.0
            refactor = float(rf_toks[1]) if len(rf_toks) > 1 else 1.0
            if refactor == 0.0:
                refactor = 1.0

        # [3.7] Time series data (col 0 = stochastic; extra cols = custom detvars)
        self._skip_sep()
        #
        # BUG-0017. Si el fichero DECLARA deterministas no estándar, cada
        # observación trae exactamente sus columnas, como exige el motor
        # («observation NN of MM expected»). Antes una columna ausente se leía
        # como 0.0: un fichero mutilado se convertía en un modelo con un
        # regresor idénticamente nulo, con su ω estimable, sin un aviso. La
        # tolerancia a ficheros sin columnas sigue intacta cuando no se declara
        # ninguna, que es el único caso legítimo.
        n_custom = len(custom_col_order)
        custom_data = [[] for _ in range(n_custom)]
        data = []
        while len(data) < nobs:
            toks = self._next_data()
            if len(toks) < 1 + n_custom:
                raise ValueError(
                    f"{self._path}: observación {len(data) + 1} de {nobs}: se "
                    f"esperaban {1 + n_custom} columnas (la serie y {n_custom} "
                    f"determinista(s) no estándar) y hay {len(toks)} "
                    f"(fue/bugs/BUG-0017)")
            data.append(float(toks[0]))
            for k in range(n_custom):
                custom_data[k].append(float(toks[k + 1]))

        # Fill in the custom intervention data arrays
        for k, itv_idx in enumerate(custom_col_order):
            interventions[itv_idx].data = np.array(custom_data[k], dtype=float)

        ts = TimeSeries(
            np.array(data),
            freq=freq,
            start=(begyear, begtime),
            name=name,
        )
        # BUG-0018. Una serie SIN FECHAR (frecuencia `number`) se lee como
        # freq=1 —así la trata el motor al estimar—, pero la marca se guarda
        # para que los escritores devuelvan `number` y no un año inventado.
        ts.numbering = numbering
        # BUG-0034. The annual field is echoed by the writers, as fue (C)
        # does. One value is not: the LAST year of the sample, which the
        # writers of 0.1.22 and earlier put there and which makes the graphs
        # of fue (C) start at year 0. It is read as 1, so that rewriting such
        # a file repairs it.
        if freq == 1 and not numbering:
            if nobs > 1 and annual_field == begyear + nobs - 1:
                annual_field = 1
            ts.annual_field = annual_field
        model = Model(
            ts,
            ar=ar,           ar_free=ar_free if ar else None,
            ma=ma,           ma_free=ma_free if ma else None,
            ar_s=ar_s,       ar_s_free=ar_s_free if ar_s else None,
            ma_s=ma_s,       ma_s_free=ma_s_free if ma_s else None,
            ar_f=ar_f,
            ma_f=ma_f,
            d=d, D=D, ifadf=ifadf,
            interventions=interventions,
            mu=mu, estimate_mu=estimate_mu,
            boxlam=boxlam, refactor=refactor,
        )
        model.cbands = cbands
        if fuf_horizon is not None:
            model._fuf_horizon = fuf_horizon
            model._fuf_sigma2  = fuf_sigma2
        return ts, model


# ── Date helpers ──────────────────────────────────────────────────────────────

def _date_to_obs(begyear, begtime, freq, arg_tokens):
    """
    Reproduce fue.c's DateToObs: convert (year [, subperiod]) from the .inp
    token list to a 1-based observation index.

    For annual data (freq==1): arg_tokens = [year]
    For sub-annual data:       arg_tokens = [subperiod, year]
    """
    if freq == 1:
        year = int(arg_tokens[0])
        sub  = 1
    else:
        sub  = int(arg_tokens[0])
        year = int(arg_tokens[1])

    # Exact port of diagnose.c DateToObs:
    srest = freq - begtime + 1
    if sub == freq:
        pcad   = year - begyear
        obs_no = srest + freq * pcad
    else:
        pcad   = year - begyear - 1
        obs_no = srest + freq * pcad + sub
    return obs_no
