---
id: BUG-0033
title: elf_scalar does not give the exact likelihood with a seasonal MA near 1
status: open
severity: medium
component: elfvarma
found_in: unreleased (after 0.1.22)
fixed_in:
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

Sin localizar. Lo que se sabe:

- El defecto está en `elf_scalar` (`elfvarma.py`): `flikam_scalar` coincide
  con fue C, y el ajuste diagonal de drtran, que usa otro código, también.
- No es la tolerancia: con `xitol` negativo la secuencia Ξ no se trunca, y el
  resultado no cambia entre −1e-3 y ±1e-12.
- La diferencia crece con Θ^(n/s) (Θ = 0.81 y n = 203 dan 0.03; Θ = 0.95 dan
  0.42), es decir, cuando la función de Green de la media móvil no se ha
  apagado al final de la muestra. Apunta a un término que `elf_scalar` da por
  terminado antes de n.
- BUG-0032 midió 2.8e-10 en la serie SMA de BUG-0030 tras su arreglo; no
  contradice esto si allí Θ^(n/s) es pequeño (no comprobado).

## Fix

Pendiente. Regla golden: mirar antes si `elf` del C tiene el mismo
comportamiento (fue C evalúa con `flikam`; no se ha comparado el `elf` del C en
este punto).

## Validation

Pendiente: el repro en 0, y la prueba de la puerta de drtran-python en Python
puro.
