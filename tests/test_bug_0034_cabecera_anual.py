"""BUG-0034: the second field of an annual header is the offset of the time
axis of fue (C), not the last year. The writers echo it as read."""
import os
import subprocess
import sys

import pytest

import fue

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYN = os.path.join(ROOT, "bugs", "BUG-0034-repro", "SYN.inp")


def test_the_repro_is_closed():
    r = subprocess.run([sys.executable,
                        os.path.join(ROOT, "bugs", "BUG-0034-repro", "repro.py")],
                       capture_output=True, text=True, timeout=300,
                       env={**os.environ, "PYTHONPATH": os.path.join(ROOT, "src")})
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert "CLOSED" in r.stdout


def _header(path):
    lines = open(path, encoding="latin-1").read().split("\n")
    k = next(i for i, l in enumerate(lines) if "Number of observations" in l)
    return lines[k + 1].split()


def _with_header(tmp_path, header, name="X.inp"):
    txt = open(SYN, encoding="latin-1").read().replace(" 92  1 1714 SYN", header)
    p = tmp_path / name
    p.write_text(txt, encoding="latin-1")
    return str(p)


@pytest.mark.parametrize("header, field", [
    (" 92  1 1714 SYN", 1),         # art's
    (" 92 1714 1714 SYN", 1714),    # the starting year repeated: echoed, as in C
    (" 92 1805 1714 SYN", 1),       # the last year (0.1.22 and earlier): repaired
    (" 92 1714 SYN", 1),            # three tokens: no field to echo
])
def test_the_annual_field_is_read(tmp_path, header, field):
    ts, _ = fue.load(_with_header(tmp_path, header))
    assert ts.annual_field == field
    assert ts.start == (1714, 1) and ts.nobs == 92


@pytest.mark.parametrize("header, written", [
    (" 92  1 1714 SYN", "1"),
    (" 92 1714 1714 SYN", "1714"),
    (" 92 1805 1714 SYN", "1"),
])
def test_write_pre_echoes_it(tmp_path, header, written):
    _, model = fue.load(_with_header(tmp_path, header))
    model.fit()
    pre = str(tmp_path / "X.pre")
    model.write_pre(pre)
    assert _header(pre) == ["92", written, "1714", "SYN"]
    ts2, _ = fue.load(pre)
    assert ts2.start == (1714, 1) and ts2.annual_field == int(written)


def test_a_series_built_in_python_writes_one(tmp_path):
    import numpy as np
    ts0, m0 = fue.load(SYN)
    ts = fue.TimeSeries(np.asarray(ts0.data), freq=1, start=(1714, 1), name="SYN")
    assert ts.annual_field == 1
