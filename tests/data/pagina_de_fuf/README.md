# The page of fuf's report, as the port must write it (BUG-0031)

`<id>.pagina` holds the rows of the table that atsw-gui's fuf draws on its
report (`<id>.pdf`, `engines/fuf/src/report.c`) for the input
`../tablas_de_fuf/<id>.inp`: date, level, its standard deviation, the change
over one period and over one year with theirs, and ERR, tab-separated, as
printed (two decimals, `-` where there is none). They are the fourteen cases
of `engines/fuf/tests/corpus`, read with `pdftotext -layout` from the PDF of
fuf built from atsw-gui a5d28f3 on Linux x86_64.

The rows are the design of the SPS page: the last L/2 + 1 observations, the
first L/2 forecasts one by one and, of the rest, only the ends of year.
