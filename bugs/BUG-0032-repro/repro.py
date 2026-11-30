#!/usr/bin/env python3
"""BUG-0032: the pure-Python path evaluates the approximate likelihood.

fue.c and fuf.c evaluate the exact likelihood under eml: they pass a NEGATIVE
tolerance (`xitol = (met == 1) ? -1.0e-3 : 1.0e-3`), which never truncates the
Xi sequence of elf nor switches flikam to the quick recursions. The port
passed +1e-3.

Two inputs of fuf's corpus with a moving average, and the residuals fuf C
lists for them (tests/data/residuos_de_fuf). Exits 1 while the port's are
further than 2e-7 of the largest residual (what the ten-figure pi of fue.c
accounts for, which is another matter); 0 when they are within.
"""
import pathlib
import re
import sys
import tempfile
import warnings

import fue

warnings.filterwarnings("ignore")
DATOS = pathlib.Path(__file__).resolve().parents[2] / "tests" / "data"
FILA = re.compile(r"\s*\d+\s+\d+(?:/\d{4})?.*?(-?\d+\.\d{10})\s*$")


def main():
    abierto = False
    for caso in ("CPI_USA_model.fuf", "IPC_DE_model.fuf"):
        suyos = (DATOS / "residuos_de_fuf" / (caso + ".residuos")).read_text().split()
        ts, m = fue.load_fuf(str(DATOS / "tablas_de_fuf" / (caso + ".inp")))
        fr = m.forecast_fuf()
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "x.out"
            m.write_fuf_out(fr, path=str(out), inp_name="x.inp", out_name="x.out")
            mios = [g.group(1) for l in out.read_text(errors="replace").splitlines()
                    for g in [FILA.match(l)] if g]
        mayor = max(abs(float(a) - float(b)) for a, b in zip(suyos, mios))
        tope = 2e-7 * max(abs(float(a)) for a in suyos)
        mal = len(suyos) != len(mios) or mayor > tope
        abierto |= mal
        print(f"{caso}: {len(suyos)} residuals, largest difference with fuf C "
              f"{mayor:.1e} (allowed {tope:.1e})"
              f"{'   <-- not the exact likelihood' if mal else ''}")
    print("BUG-0032 is OPEN" if abierto else "BUG-0032 is fixed")
    return 1 if abierto else 0


if __name__ == "__main__":
    sys.exit(main())
