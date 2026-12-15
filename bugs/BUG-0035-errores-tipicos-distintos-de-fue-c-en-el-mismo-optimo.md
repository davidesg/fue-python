---
id: BUG-0035
title: from the same .inp, fue (Python) and fue C reach the same optimum and report standard errors up to a third apart
status: open
severity: medium
component: engine
found_in: 0.1.22
fixed_in:
reported: 2026-12-15
reporter: David / Claude — the sheets of a janus case drawn with the port
tags:
  - standard-errors
  - fdhess
  - homologation
references:
  - bugs/BUG-0015 (fdhess at the optimum)
---

## Summary

On a model with MA(2) factors of fixed frequency close to the unit circle and
several steps a few months apart, the port and fue C, started from the same
`.inp` with every parameter at zero, stop at the same optimum (estimates
within 2e-5, the same likelihood to 2e-8) and report different standard
errors for the omegas of the steps: up to 34 % apart.

```
iterations: fue C 151, port 145
same optimum: estimates within 1.9e-05, likelihood -70.12473056 (fue C -70.12473058)
  [ 1]   2.365538   s.e. fue C 0.312493   port 0.294783   6 %
  [ 2]  -0.857761   s.e. fue C 0.388753   port 0.277655   29 %
  [ 3]   1.585015   s.e. fue C 0.330038   port 0.308375   7 %
  [ 4]   0.737789   s.e. fue C 0.331395   port 0.310947   6 %
  [ 5]   0.960985   s.e. fue C 0.414887   port 0.298159   28 %
  [ 6]   0.254231   s.e. fue C 0.452796   port 0.299661   34 %
  [ 7]   1.781694   s.e. fue C 0.367207   port 0.307905   16 %
  [11]  -0.967863   s.e. fue C 0.017907   port 0.019036   6 %
```

The AR coefficients and the mean agree to 1 % or better.

## Impact

- A sheet of the model drawn with the port (`fue.page`, `fue-py`) shows
  standard errors that are not those of fue C's record. janus keeps the
  program fue as the engine of its sheets for this reason.
- The t statistic of a step moves between 0.6 and 0.8, or 2.3 and 3.2,
  with the program that estimated.
- It was found on a model of the HICP of the forecasting service, where the
  differences reach 40 %. In the same series without the fixed-frequency MA
  factors the two programs agree to the last printed digit (searches of
  about 25 iterations, the same in both).

## Reproduction

`bugs/BUG-0035-repro/repro.py`, with `SYN_meg_steps.inp` (synthetic) and
`SYN_meg_steps.fue-c.out` (the record of fue C 1.14 for it). Exits 1 while a
standard error is more than 5 % from fue C's.

## Root cause

Not studied. What is measured:

- the two searches are long (about 150 iterations) and do not take the same
  number of them, so they do not stop at the same point to the last digit:
  the estimates differ in the fifth decimal;
- both compute the covariance matrix from `fdhess` at the point where they
  stop (the `.out` says so);
- so a displacement of 2e-5 in the optimum moves these standard errors by a
  third. Either the finite-difference Hessian is that noisy in these
  directions, or the two programs do not compute it alike here: it is not
  known which.

In fue C alone, starting again from its own `.pre` (which is not what a
`.pre` is for) also changes these standard errors, by 15 to 25 % in the
model of the service.

## Fix

None yet. It touches the engine (the step of `fdhess`, the scale of the
parameters when differencing, or a notice when the Hessian is ill
conditioned), and the engine moves with fue C: study first.

## Validation

The repro exits 0.
