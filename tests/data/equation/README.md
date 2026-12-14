# The equation of fue C, as its battery has it

Fourteen runs of the battery of fue C (atsw-gui, `engines/fue/tests`), chosen
to cover every branch of the writer of the equation:

- `NAME.inp`: the input, from `tests/corpus/`;
- `NAME.tex`: the LaTeX file fue C writes for it, from `tests/golden/NAME/`;
- `estimates.json`: for each run, the estimates, their standard errors and
  the innovation variance as the `.out` of fue C prints them (in the order of
  the parameter vector), and the name of the residual series when the header
  of the `.inp` gives one.

`tests/test_equation.py` builds the equation from the `.inp` and those
estimates and requires the same file, byte for byte. With `FUE_C_TESTS` set
to the folder `engines/fue/tests` of a checkout of atsw-gui it does so for
every run of the battery.

`DELTA_dos` is the case of fue C's BUG-0004 (the standard errors of a delta
and of the omega of the next variable); `RIPC.3.1` and `R.2_2` have the first
regular AR coefficient fixed, the case of its BUG-0005. The files are those
of the program with both fixed.
