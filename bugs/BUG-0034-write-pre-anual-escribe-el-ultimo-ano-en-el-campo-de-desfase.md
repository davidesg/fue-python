---
id: BUG-0034
title: write_pre writes the LAST year in the second field of an annual header, which fue (C) reads as the axis offset; every graph drawn from that file starts at year 0
status: fixed
severity: medium
component: inp-writer
found_in: 0.1.22
fixed_in: unreleased (after 0.1.22)
reported: 2026-12-12
reporter: David / Claude — the sheets of a janus case on an annual series
tags:
  - inp-writer
  - annual
  - plots
references:
  - src/fue/report.py:1160-1165 (write_pre, annual branch)
  - src/fue/report.py:1336-1341 (the FUF writer, same branch)
  - fue-1.14/src/fue.c:333-339 (reader: annual second field = outyear)
  - fue-1.14/src/fue.c:1569-1593 (timeout = ornsop + outyear; axis from begyear - outyear)
  - fue-1.14/src/fue.c:1770-1776 (the C writer echoes outyear as read)
  - bugs/BUG-0034-repro/repro.py
---

## Summary

For an ANNUAL series the second field of the line «Number of observations and
starting date» is not a period: fue (C) reads it as `outyear`, an offset of the
time axis, and every `.inp` written by art carries `1` there
(` 92  1 1714 SYN`). The `.pre` written by the Python port puts the last year
of the sample there instead (` 92 1805 1714 SYN`, `outyear = begyear + nobs - 1`).
The estimation does not read the field, so the likelihood is the same; but
when fue (C) runs that file the residual graph is drawn from
`begyear - outyear = 1714 - 1805`, and the x axis of the page runs from 0 to
1800 with the data squeezed at the right.

## What the field is

It is a feature of fue (C), not a defect: for an annual series the second
field is the NUMBER OF YEARS ADDED BEFORE the first observation on the time
axis of the graphs, so that the analyst can make the ticks fall on round
years. With a series that starts in 1714:

    field 1    ticks 1720 1730 ... 1800     (what art writes)
    field 4    ticks 1710 1720 ... 1800     (the axis starts at the decade)
    field 14   ticks 1700 1720 ... 1800
    field 1805 ticks 0 200 ... 1800         (1805 years added: the port's value)

The defect is the port's alone: it did not keep the analyst's value and wrote
the last year of the sample in its place.

## Impact

Any annual `.pre` run by the C program, and any `.inp` built from a `.pre`
by hand (copying its header), draws a broken page. It was met when janus
`model_sheets` drew the sheet of a hand-built annual `.inp`: the sheet was useless until the header was corrected.
Monthly and quarterly series are not affected (their second field is the
starting period and both writers agree).

## Reproduction

    python3 bugs/BUG-0034-repro/repro.py   # exits 1 while open

The fixture is synthetic (`SYN.inp`: an IMA(1,1) in logs, annual 1714-1805,
n = 92). Before the fix:

    1. header written by write_pre: 92 1805 1714 SYN
    2. a file with the last year, rewritten: 92 1805 1714 SYN
    3. first x tick of the residual graph of fue (C): 0

The third check needs fue (C) 1.14 in the PATH and is skipped without it.

## Root cause

`report.py` (both writers, `write_pre` and the fuf one) took the annual field
for an end year, `outyear = begyear + ts.nobs - 1`, while the C program,
whose format the comment says it matches, reads the field as an offset of the
axis (`fue.c:333-339`) and writes back what it read (`fue.c:1770-1776`). The
reader of the port discarded the field.

## Fix

- `inp.py` keeps the field of a four-token annual header in
  `ts.annual_field` (1 by default, which is what art writes).
- `report.py`, both writers, echo `ts.annual_field`, as the C program does.
- One value is not echoed: the last year of the sample, which is what 0.1.22
  and earlier wrote. It is read as 1, so loading and rewriting one of those
  files repairs it: nobody asks for an axis padded with as many years as
  the last one.

Only the port changes; the C program is the reference and is not touched.
The likelihood never read the field.

## Validation

`repro.py` exits 0: the header comes back as read, an old file is repaired,
and fue (C) draws the `.pre` of the port from 1720.
`tests/test_bug_0034_cabecera_anual.py`.
