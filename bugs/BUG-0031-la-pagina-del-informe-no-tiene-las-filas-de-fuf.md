---
id: BUG-0031
title: The page of the forecast report has neither the rows nor the heads of fuf
status: fixed
severity: medium
component: report_forecast
found_in: 0.1.22
fixed_in: unreleased (after 0.1.22)
reported: 2026-11-30
reporter: David / Claude — homologating the SPS report with fuf C
tags: [fuf, sps, homologacion]
references: [BUG-0027, BUG-0028]
---

## Summary

La página HTML del informe (`write_forecast_report`, la que escribe `fuf-py`)
es la página del SPS que dibuja fuf en C (`engines/fuf/src/report.c` de
atsw-gui), pero no elegía las mismas filas ni llevaba su cabecera. fuf pone
las últimas L/2 + 1 observaciones, las L/2 primeras previsiones una a una y,
del resto, solo los fines de año. El porte ponía `freq + 1` observaciones,
`freq` previsiones y la ÚLTIMA previsión. Las dos reglas dan la misma página
solo con dos años de horizonte y origen en diciembre.

## Impact

Sobre los catorce casos del corpus de fuf, la tabla de la página coincidía
celda a celda en diez. En `IPC_ES_m02` (origen 11/2023) la última fila era
11/2025 en lugar de 12/2024; en `S.3` (origen 3/2025), 3/2027 en lugar de
12/2026; en `forecast_RIPC.2` (un año de horizonte) salían 25 filas en lugar
de 13. En `IPC_ES_m01_ar1` tres niveles observados diferían en el segundo
decimal (100.58 frente a 100.57): fuf deshace la transformación del dato y el
porte escribía el dato crudo. La cabecera y los rótulos de las columnas eran
otros, y faltaban la división por mil o por un millón de lo que no cabe en
una columna y la opción `-full`.

## Reproduction

`python bugs/BUG-0031-repro/repro.py` (sale con 1 mientras las fechas de la
página no sean las de fuf en los tres casos).

## Root cause

`_table_data` tomaba `freq` como medida de la página; en fuf la medida es el
horizonte (`L / 2`), y la fila de cierre es un fin de año, no el final del
horizonte.

## Fix

`_table_data(model, fr, full=False)` sigue a `report_write_pdf`: las filas,
el hueco antes del primer fin de año, el nivel observado tomado de la
transformación deshecha cuando hay logaritmos, y la escala («thousands»,
«millions», …) de lo que está en las unidades de la serie. La plantilla lleva
la cabecera de fuf (nombre de la serie, «Series brief description» o el
título dado, «Base/Unit · Data Source · Forecast Origin») y sus rótulos
(LEVEL, LOG RATE OF CHANGE o CHANGE, DATE, VALUE, Std, MONT o QUART, ANNUAL,
ERR). `fuf-py -full` y `write_forecast_report(..., full=True)` listan todas
las previsiones. El pie con σ², AIC y BIC queda, como añadido del porte.

## Validation

`tests/test_bug_0031_pagina_como_fuf.py`: las filas de los catorce casos
contra las que dibuja fuf (`tests/data/pagina_de_fuf`), iguales carácter a
carácter en Linux x86_64 con glibc y el motor en C.
