#!/usr/bin/env python3
"""BUG-0033: elf_scalar and flikam_scalar disagree on a seasonal MA near 1.

Both evaluate the EXACT likelihood under a negative tolerance, so at the same
point they must give the same number. On the airline model of ES_CPI
(theta = -0.4212, Theta = 0.8147, 203 stationary observations) the pure-Python
path searches with flikam_scalar and reports with elf_scalar, and the two are
5.7e-4 apart. flikam's value is the one fue C reports (-26.234052029).

Exits 1 while they are further than 1e-8 apart; 0 when they agree.
"""
import pathlib
import sys
import warnings

import numpy as np

import fue
from fue.cast_us import _logelf_c, build_est_spec, cast_us_py
from fue.elfvarma import elf_scalar, flikam_scalar

warnings.filterwarnings("ignore")
AQUI = pathlib.Path(__file__).resolve().parent
OPTIMO = np.array([-0.42115594, 0.81470646])      # where fue C stops
LOGL_C = -26.234052029                            # what fue C reports there


def main():
    m = [x for x in fue.load(str(AQUI / "ES_CPI_airline.pre")) if hasattr(x, "fit")][0]
    p, q, phi, theta, mu, w, fault = cast_us_py(OPTIMO, build_est_spec(m))
    n = len(w)
    _, f1, f2, _, _ = elf_scalar(n, p, q, phi, theta, w, sigma2=1.0, mu=mu, xitol=-1e-3)
    s, fact, *_ = flikam_scalar(n, p, q, phi, theta, mu, w, xitol=-1e-3)
    de_elf, de_flikam = _logelf_c(n, f1, f2), _logelf_c(n, s, fact)
    print(f"n = {n}, q = {q}")
    print(f"  elf_scalar     log L = {de_elf:.9f}")
    print(f"  flikam_scalar  log L = {de_flikam:.9f}")
    print(f"  fue C          log L = {LOGL_C:.9f}")
    print(f"  elf - flikam = {de_elf - de_flikam:+.2e}")
    if abs(de_elf - de_flikam) > 1e-8:
        print("OPEN: the two exact evaluators disagree")
        return 1
    print("CLOSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
