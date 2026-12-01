"""BUG-0033: elf_scalar gives the exact likelihood when the MA has not died
out within the sample. The port dropped Xi_{n-i} instead of Xi_{n-i+1} in the
recursion of H'H (elfvarma.c, step [7]), which only shows with a seasonal MA
near 1 or a short sample."""
import os
import subprocess
import sys

import numpy as np
import pytest

from fue.cast_us import _logelf_c
from fue.elfvarma import elf_scalar, flikam_scalar

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_the_repro_is_closed():
    r = subprocess.run([sys.executable,
                        os.path.join(ROOT, "bugs", "BUG-0033-repro", "repro.py")],
                       capture_output=True, text=True, timeout=300,
                       env={**os.environ, "PYTHONPATH": os.path.join(ROOT, "src")})
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "CLOSED" in r.stdout


def _airline(theta, Theta):
    th = np.zeros(13)
    th[0], th[11], th[12] = theta, Theta, -theta * Theta
    return th


@pytest.mark.parametrize("n", [40, 60, 120, 203])
@pytest.mark.parametrize("Theta", [0.5, 0.8147, 0.95])
def test_elf_and_flikam_agree_under_the_exact_tolerance(n, Theta):
    w = np.random.default_rng(33).standard_normal(n)
    th = _airline(-0.4212, Theta)
    _, f1, f2, _, ie = elf_scalar(n, 0, 13, np.array([]), th, w, xitol=-1e-3)
    s, fact, *_ = flikam_scalar(n, 0, 13, np.array([]), th, 0.0, w, xitol=-1e-3)
    assert ie == 0
    assert _logelf_c(n, f1, f2) == pytest.approx(_logelf_c(n, s, fact), abs=1e-9)
