#!/usr/bin/env python3
"""BUG-0035: from the same .inp, fue (Python) and fue C reach the same optimum
and report different standard errors.

SYN_meg_steps.inp is synthetic: a monthly series in logs with a seasonal
pattern at the first two harmonics and four steps a few months apart (one of
them with four omegas). The model differences those two harmonics (ifadf) and
has an MA(2) factor of fixed frequency at each, an AR(2), an annual AR(1), the
mean and the steps: 13 parameters, all starting at zero.
SYN_meg_steps.fue-c.out is the record of fue C (atsw-gui, fue 1.14) for it.

Both programs stop at the same point (estimates within 1e-4, the same
likelihood) after about 150 iterations, not the same number. The standard
errors of the omegas of the steps differ by up to a third.

Exits 1 while a standard error is more than 5 % from fue C's; 0 when they
agree; 2 if the port does not reach the optimum of the record.
"""
import pathlib
import re
import sys
import warnings

import fue

warnings.filterwarnings("ignore")
HERE = pathlib.Path(__file__).resolve().parent


def main():
    rec = (HERE / "SYN_meg_steps.fue-c.out").read_text(errors="replace")
    c = [(float(a), float(b)) for a, b in re.findall(
        r"^\s+(-?\d+\.\d+)\s+\(\s*(\d+\.\d+)\)\s+\[\s*\d+\]", rec, re.M)]
    logl_c = float(re.findall(r"^logelf:\s*(\S+)", rec, re.M)[-1])
    its_c = int(re.search(r"AFTER (\d+) ITER", rec).group(1))

    model = fue.load(str(HERE / "SYN_meg_steps.inp"))[1]
    model.fit()
    r = model._result
    dx = max(abs(v - float(p)) for (v, _), p in zip(c, r.params))
    print(f"engine: {fue.engine_backend()}")
    print(f"iterations: fue C {its_c}, port {r.niter}")
    print(f"same optimum: estimates within {dx:.1e}, "
          f"likelihood {r.loglik:.8f} (fue C {logl_c:.8f})")
    if len(c) != len(r.params) or dx > 1e-3 or abs(r.loglik - logl_c) > 1e-5:
        print("not the optimum of the record: the case does not apply")
        return 2
    worst = 0.0
    for i, ((v, se), ps) in enumerate(zip(c, r.std_errors), 1):
        gap = abs(float(ps) - se) / se
        worst = max(worst, gap)
        if gap > 0.05:
            print(f"  [{i:2d}] {v:10.6f}   s.e. fue C {se:.6f}   port {float(ps):.6f}"
                  f"   {100 * gap:.0f} %")
    print(f"largest difference of a standard error: {100 * worst:.0f} %")
    return 1 if worst > 0.05 else 0


if __name__ == "__main__":
    sys.exit(main())
