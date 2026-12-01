---
id: BUG-0033
title: elf_scalar does not give the exact likelihood with a seasonal MA near 1
status: fixed
severity: medium
component: elfvarma
found_in: unreleased (after 0.1.22)
fixed_in: unreleased (after 0.1.22)
reported: 2026-12-01
reporter: David / Claude — running the whole suite of drtran-python in pure Python
tags: [verosimilitud, python-puro, homologacion, ma-estacional]
references: [BUG-0030, BUG-0032]
---

## Summary

En Python puro, `_estimate_core` busca el óptimo con `flikam_scalar` y da el
resultado (log L, σ², residuos) con `elf_scalar`. Los dos evalúan la
verosimilitud EXACTA con tolerancia negativa, así que en el mismo punto deben
dar el mismo número. Con una media móvil estacional cerca de 1 no lo dan: en el
modelo airline de ES_CPI (θ = −0.4212, Θ = 0.8147, 203 observaciones
estacionarias) distan 5.7e-4 en log L, y σ² cambia en la sexta cifra. El valor
de `flikam_scalar` es el que da fue C.

| evaluador | log L en el óptimo de fue C |
|---|---|
| fue C | −26.234052029 |
| `flikam_scalar` | −26.234052029 |
| `elf_scalar` | −26.233478793 |

## Impact

- Quien no tiene el motor compilado (la rueda `py3-none-any`) lee un log L, un
  σ², un AIC y un BIC que no son los de fue C, con los mismos parámetros.
- La puerta de mtram (drtran-python) compara la suma de los log L univariantes
  con el ajuste diagonal conjunto: en Python puro no cruza en ES_CPI airline +
  WTI (hueco de 5.73e-4) y se niega a seguir. Es
  `tests/test_walkthrough_mtram.py::test_the_gate_crosses_when_the_series_differ_in_seasonal_differencing`
  de drtran-python, que falla en Python puro y pasa con el motor en C.
- El tamaño depende de cuánto tarda en apagarse la media móvil dentro de la
  muestra. Medido sobre la misma serie (`elf_scalar` − `flikam_scalar`):

  | modelo | n | diferencia |
  |---|---|---|
  | MA(1), θ = 0.8 o 0.95 | 203 | < 1e-12 |
  | MA(1) estacional, Θ = 0.5 | 203 | 2.5e-11 |
  | MA(1) estacional, Θ = 0.81 | 203 | 3.7e-4 |
  | airline, Θ = 0.5 | 203 | 3.0e-11 |
  | airline, Θ = 0.81 | 203 | 5.7e-4 |
  | airline, Θ = 0.81 | 120 | 9.2e-3 |
  | airline, Θ = 0.81 | 60 | 5.6e-2 |
  | airline, Θ = 0.95 | 203 | 1.4e-1 |

## Reproduction

`python bugs/BUG-0033-repro/repro.py` — evalúa los dos en el óptimo de fue C
sobre `ES_CPI_airline.pre`. Sale 1 mientras disten más de 1e-8.

## Root cause

Un índice mal transcrito en el paso [7] de `elf` (`elfvarma.c`), la recursión
de H'H:

    (H'H)_{i,j} = (H'H)_{i-1,j-1} − Ξ_{n-i+1} Ξ_{n-j+1}

El C escribe `rxi[n-i+1] * rxi[n-j+1]` con `rxi` indexado desde 0; el porte,
con el mismo índice desde 0, escribía `rxi[n - i] * rxi[n - j]` (y la guarda
`n - i <= nlim` en vez de `n - i + 1 <= nlim`). El término restado era el de un
retardo antes. Como Ξ_k ≈ 0 para k cerca de n cuando la media móvil se apaga
dentro de la muestra, el error solo asoma si no se apaga: Θ estacional cerca de
1 o muestra corta. Por eso crecía con Θ^(n/s).

El C está bien: no se toca. El defecto es solo del porte.

## Fix

`elf_scalar` resta `rxi[n - i + 1] * rxi[n - j + 1]`, con la guarda del C.

## Validation

- El repro sale 0: `elf_scalar` y `flikam_scalar` coinciden a 6e-14 en el
  óptimo de fue C y dan su log L (−26.234052029).
- `tests/test_bug_0033_elf_exacta.py`: los dos evaluadores coinciden a 1e-9 en
  el airline con Θ = 0.5, 0.81 y 0.95 y n = 40, 60, 120 y 203 (sin el arreglo
  fallan las doce).
- La prueba de la puerta de drtran-python
  (`test_the_gate_crosses_when_the_series_differ_in_seasonal_differencing`)
  pasa en Python puro.
