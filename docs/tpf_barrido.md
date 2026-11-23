# Barrido de TPfractionFlash sobre las entradas existentes (2026-11-23)

TPF-v0.5.3 con GCA-v1.14.0.0 (ifx -O2), sobre `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/*.txt` y `~/Drive/Rxn/*/frac*` (89 entradas). "Funciona": termina sin error, con resultados y sin NaN. TPF calcula solo el primer bloque de cada archivo.

| modelo | funcionan | con problemas |
|---|---|---|
| GCA | 35 | 7 |
| PC-SAFT | 10 | 0 |
| PR (3) | 1 | 0 |
| SRK/PR (2) | 2 | 4 |
| ilegible (9XÈ[sÝ½Ü) | 0 | 1 |
| ilegible (?) | 1 | 3 |
| γ-φ (-1) | 8 | 0 |
| γ-φ (-2) | 2 | 0 |
| γ-φ (-3) | 5 | 3 |
| γ-φ (-4) | 2 | 0 |
| γ-φ (-5) | 5 | 0 |

## Con problemas

| entrada | modelo | código | forrtl | resultados | NaN | "No VLE" |
|---|---|---|---|---|---|---|
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/HF + H2O.txt` | GCA | 174 | 174 | 9 | 1 | 1 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/MMH - entrada antigua.txt` | GCA | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/Castier (1989).txt` | SRK/PR (2) | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/Termodinámica para IQ. TP6.txt` | SRK/PR (2) | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/Guía 2, Problema 23.txt` | GCA | 0 |  | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/CPA examples.txt` | SRK/PR (2) | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/vanillin-CPA.txt` | SRK/PR (2) | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/GasNatural.txt` | GCA | 174 | 174 | 4 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/HMF.txt` | GCA | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/CO2 + éster (PR).txt` | ilegible (?) | 59 | 59 | 0 | 0 | 0 |
| `~/Dropbox/Fortran/TPfractionFlash/Archivos de entrada/Formic acid.txt` | GCA | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/GLY + DoOOH/fraccionamiento producto 373 K.xlsx` | ilegible (9XÈ[sÝ½Ü) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/GLY + DoOOH/fraccionamiento producto 393 K.xlsx` | ilegible (?) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/GLY + DoOOH/fraccionamiento.xlsx` | ilegible (?) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/1-HxOH + EtOOH + EtOO-Hx + H2O/frac.NRTL Schmitt.txt` | γ-φ (-3) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/1-PeOH + EtOOH + EtOO-Pe + H2O/frac.NRTL Toikka.txt` | γ-φ (-3) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/1-PeOH + EtOOH + EtOO-Pe + H2O/frac.NRTL Senina.txt` | γ-φ (-3) | 59 | 59 | 0 | 0 | 0 |
| `~/Drive/Rxn/EtOH + EtOOH + EtOOEt + H2O/frac.GCA.txt` | GCA | 59 | 59 | 0 | 0 | 0 |

Códigos: 59 = error de lectura (formato de entrada viejo); 174 = violación de segmento; 0 sin resultados = la entrada no llega a calcular ningún punto.

El conjunto de regresión de la GCA (19 entradas) está en `test/tpf/` (ver `test/tpf/referencia/LEEME.txt`).
