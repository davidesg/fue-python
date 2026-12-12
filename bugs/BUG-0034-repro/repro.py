"""BUG-0034: the annual .pre written by the port carries the LAST year in the
second field of the header; fue (C) reads that field as the offset of the time
axis and draws its graphs from year 0.

Fixture: SYN.inp, SYNTHETIC: an IMA(1,1) in logs, annual 1714-1805 (n=92),
theta 0.5, sigma 0.15, numpy default_rng(34). Its header is the one art
writes: « 92  1 1714 SYN».

Three checks; the third needs fue (C) 1.14 in the PATH and is skipped without:
  1. .inp -> fit -> write_pre: the field comes back as read (1).
  2. a file with the last year there (as 0.1.22 wrote it) is rewritten with 1.
  3. fue (C) on the .pre of the port: the first tick of the residual graph is
     a year of the sample, not 0.

    python3 bugs/BUG-0034-repro/repro.py   # exits 1 while open
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
import fue                      # noqa: E402


def header(path):
    lines = open(path, encoding="latin-1").read().split("\n")
    k = next(i for i, l in enumerate(lines) if "Number of observations" in l)
    return lines[k + 1].split()


d = tempfile.mkdtemp()
abierto = []
try:
    inp = os.path.join(d, "SYN.inp")
    shutil.copy(os.path.join(HERE, "SYN.inp"), inp)
    _, model = fue.load(inp)
    model.fit()
    pre = os.path.join(d, "PRE.inp")
    model.write_pre(pre)
    h = header(pre)
    print("1. header written by write_pre:", " ".join(h))
    if h[1] != "1":
        abierto.append(f"write_pre writes {h[1]} in the annual field (read: 1)")

    old = os.path.join(d, "OLD.inp")
    txt = open(inp, encoding="latin-1").read().replace(" 92  1 1714 SYN", " 92 1805 1714 SYN")
    open(old, "w", encoding="latin-1").write(txt)
    _, model2 = fue.load(old)
    model2.fit()
    new = os.path.join(d, "NEW.inp")
    model2.write_pre(new)
    h2 = header(new)
    print("2. a file with the last year, rewritten:", " ".join(h2))
    if h2[1] != "1":
        abierto.append("a file carrying the last year is rewritten with it")

    if shutil.which("fue"):
        subprocess.run(["fue", "PRE"], cwd=d, capture_output=True)
        eps = os.path.join(d, "APRE.eps")
        tick = None
        if os.path.exists(eps):
            m = re.search(r"Td \((\d+)\) Tj", open(eps, encoding="latin-1").read())
            tick = int(m.group(1)) if m else None
        print("3. first x tick of the residual graph of fue (C):", tick)
        if tick is None or not 1700 <= tick <= 1810:
            abierto.append(f"fue (C) draws the .pre of the port from {tick}")
    else:
        print("3. fue (C) not in the PATH: skipped")
finally:
    shutil.rmtree(d, ignore_errors=True)

if abierto:
    print("OPEN:", "; ".join(abierto))
    sys.exit(1)
print("CLOSED")
