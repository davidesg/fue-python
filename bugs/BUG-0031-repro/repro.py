#!/usr/bin/env python3
"""BUG-0031: the page of the forecast report does not have fuf's rows.

fuf's report (atsw-gui, engines/fuf/src/report.c) lists the last L/2 + 1
observations, the first L/2 forecasts one by one and, of the rest, only the
ends of year. The port listed freq + 1 observations, freq forecasts and the
LAST forecast, which is the same page only with two years of horizon from a
December.

Three inputs of fuf's corpus, with the rows fuf draws for them
(tests/data/pagina_de_fuf): a year of horizon from June (forecast_RIPC.2),
two years from November (IPC_ES_m02) and from March (S.3). Exits 1 while the
dates of any of them are not fuf's; 0 when the three are.
"""
import pathlib
import sys
import warnings

import fue
from fue.report_forecast import _table_data

warnings.filterwarnings("ignore")
DATOS = pathlib.Path(__file__).resolve().parents[2] / "tests" / "data"


def main():
    abierto = False
    for caso in ("forecast_RIPC.2", "IPC_ES_m02", "S.3"):
        suyas = [l.split("\t")[0] for l in
                 (DATOS / "pagina_de_fuf" / (caso + ".pagina")).read_text().splitlines()]
        ts, m = fue.load_fuf(str(DATOS / "tablas_de_fuf" / (caso + ".inp")))
        fr = m.forecast_fuf()
        hist, main_, end, _ = _table_data(m, fr)
        end = end if isinstance(end, list) else ([end] if end else [])
        mias = [r["date"] for r in hist + main_ + end]
        igual = mias == suyas
        abierto |= not igual
        print(f"{caso}: fuf {len(suyas)} rows, last {suyas[-1]}; "
              f"the port {len(mias)} rows, last {mias[-1]}"
              f"{'' if igual else '   <-- not the same page'}")
    return 1 if abierto else 0


if __name__ == "__main__":
    sys.exit(main())
