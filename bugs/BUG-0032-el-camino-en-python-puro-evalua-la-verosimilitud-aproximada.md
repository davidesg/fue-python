---
id: BUG-0032
title: The pure-Python path evaluates the approximate likelihood under eml
status: fixed
severity: high
component: cast_us
found_in: 0.1.22
fixed_in: unreleased (after 0.1.22)
reported: 2026-11-30
reporter: David / Claude — homologating the SPS report with fuf C
tags: [fuf, sps, homologacion, verosimilitud, python-puro]
references: [BUG-0015, BUG-0027, BUG-0030, BUG-0031]
---

## Summary

`fue.c` y `fuf.c` evalúan la verosimilitud EXACTA con `eml`, que es el método
por defecto: firman la tolerancia de las recursiones rápidas,
`xitol = (met == 1) ? -1.0e-3 : 1.0e-3`, y con tolerancia negativa ni `elf`
trunca la secuencia Ξ ni `flikam` pasa a las recursiones rápidas (es el
contrato de `TOLER` en AS 197: *«it should be negative if the exact likelihood
is desired»*). El camino compilado del porte lo hace igual (`fue_api.c`). El
camino en Python puro pasaba `+1e-3` siempre: con media móvil estimaba y
evaluaba la verosimilitud aproximada.

## Impact

- `fuf-py` (`forecast_fuf` → `eval_at_params`, siempre en Python puro, haya o
  no motor compilado): los residuos del `.out` no eran los de fuf C. Con media
  móvil, hasta 1.7e-2 (CPI_USA_model, residuos de desviación típica 44) y
  1.2e-5 (IPC_DE_model), y con ellos asimetría, curtosis y Jarque-Bera.
- `estimate_py` (la estimación de quien no tiene el motor compilado: la rueda
  `py3-none-any`): con media móvil no llegaba al óptimo de fue C. Medido
  contra el motor en C, antes → después:

  | modelo | Δ parámetros | Δ log L | Δ residuos |
  |---|---|---|---|
  | CPI_USA_model (16 par., MA(1)) | 4.3e-3 → 8.2e-4 | 8.6e-5 → 3.5e-8 | 1.0e-2 → 6.5e-4 |
  | IPC_DE_model (15 par., MA(2)) | 4.0e-5 → 7.1e-9 | 9.1e-6 → 8.3e-8 | 3.9e-5 → 1.6e-8 |
  | IPC_ES_m01_ma1 (13 par., MA(1)) | 5.7e-5 → 1.7e-8 | 1.1e-5 → 8.2e-8 | 4.5e-5 → 2.5e-8 |
  | SMA (BUG-0030, MA(1) estacional) | 7.5e-5 → 5.8e-11 | 1.0e-3 → 2.8e-10 | 4.8e-4 → 6.8e-11 |
  | D.1 (15 par., sin MA) | 3.0e-9, no se mueve | | |

  El «~1e-3 por encima del de fue C» que BUG-0030 anotó en la serie SMA era
  esto.
- Coste: una estimación `eml` con media móvil tarda hasta el doble en Python
  puro (CPI_USA_model: 4.8 s → 8.5 s).

## Reproduction

`python bugs/BUG-0032-repro/repro.py` — tres entradas del corpus de fuf con
los residuos que lista fuf C (`tests/data/residuos_de_fuf`). Sale 1 mientras
los del porte disten más de 2e-7 del mayor residuo.

## Root cause

`cast_us.py`: `_estimate_core` fijaba `xitol = 1e-3` para `flikam_scalar` y
llamaba a `elf_scalar` con su valor por defecto (`1e-3`); `eval_at_params`,
igual.

## Fix

`_xitol(eml)` devuelve `-1e-3` con `eml` y `+1e-3` con `aml`, como `fue.c`, y
se pasa a `flikam_scalar` y a las dos llamadas de `elf_scalar`. Los valores
por defecto de `elf_scalar` y `flikam_scalar` no se tocan. El C no se toca.

## What is left: pi

Con el signo arreglado quedan diferencias de 1e-7 del mayor residuo (y una o
dos unidades del cuarto decimal de la tabla FORECAST REPORT en 4 de los 14
casos). La causa es π: `fue.c:85` y `fuf.c:85` escriben `const double PI =
3.141592654` para los armónicos (`cos k`, `sin k`) y los factores de
frecuencia fija; el porte usa `math.pi`. Medido: con el π de diez cifras el
porte lista los residuos de fuf C cifra a cifra y la misma tabla en los 14.

No se cambia aquí porque no es solo de fue: el lector de `.pre` del resto de
motores en C (`lib/fuepre/fue_pre_reader.c`, que usan drtran, drvarma y drvec)
escribe π con todas sus cifras, y drtran-python construye su serie
estacionaria con este mismo `cast_us_py`. Con el π de `fue.c` en el porte,
fuf-py igualaría a fuf C y drtran-python dejaría de igualar a drtran C. Es
una decisión de la suite (¿el π de `fue.c` y `fuf.c`, o el de los demás?), no
de este bug.

## Validation

`tests/test_bug_0032_verosimilitud_exacta.py`: los residuos del `.out` de
`fuf-py` son los de fuf C a 2e-7 del mayor en los 14 casos del corpus; `eml`
evalúa la suma de cuadrados exacta; el óptimo de `estimate_py` anula la
pendiente del objetivo exacto; Python puro y motor en C estiman lo mismo a
1e-6.
