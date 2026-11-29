#!/usr/bin/env python3
"""Herramientas para las salidas de regr.x (ref/gca_nueva) y regr_gca.x (test).

  compara.py interno  ref.txt [...]             -> chequeos de consistencia de cada archivo:
                                                   (a) misma cantidad, distintas banderas
                                                   (b) pasada inversa vs. directa
  compara.py regresion ref.txt nuevo.txt [rtol] [ignorar]
                                                -> compara dos archivos (rtol por defecto 0 = bit a bit);
                                                   ignorar: cantidades separadas por coma (p. ej. ArV3);
                                                   Cantidad:rtol da una tolerancia propia a esa cantidad
"""
import sys


def leer(nombre):
    """Devuelve {(pasada, punto, iTemp, iDer): {cantidad: [valores...]}}."""
    bloques, actual = {}, None
    for linea in open(nombre):
        if linea.startswith('#') or not linea.strip():
            continue
        if linea[0] in 'DR' and 'punto' in linea:
            t = linea.split()
            clave = (t[0], int(t[2]), int(t[3].split('=')[1]), int(t[4].split('=')[1]))
            actual = bloques.setdefault(clave, {})
            continue
        t = linea.split()
        actual.setdefault(t[0], []).extend(float(x) for x in t[1:])
    # With iTemp = 0 and iDer = 1, GCAEOS_Ar / gca_Ar do not calculate ArVn (the array keeps
    # whatever the caller had): it is undefined and is not compared.
    for k, blk in bloques.items():
        if k[2] == 0 and k[3] == 1:
            blk.pop('ArVn', None)
    return bloques


def reldif(a, b):
    if len(a) != len(b):
        return float('inf')
    return max((abs(x - y) / max(abs(x), abs(y), 1e-300) for x, y in zip(a, b)), default=0.0)


def interno(nombre):
    b = leer(nombre)
    ok = True
    for p in sorted({k[1] for k in b}):
        full = b[('D', p, 2, 2)]
        for k, blk in b.items():
            if k[1] != p or k == ('D', p, 2, 2):
                continue
            for q, v in blk.items():
                d = reldif(full[q], v)
                if d != 0.0:
                    ok = False
                    print(f'  punto {p}: {q} con {k[0]} iTemp={k[2]} iDer={k[3]} difiere de (2,2): rel = {d:.3e}')
    print(f'{nombre}: {"OK, sin diferencias" if ok else "HAY DIFERENCIAS"}')
    return ok


def regresion(ref, nuevo, rtol=0.0, ignorar=()):
    a, b = leer(ref), leer(nuevo)
    ok = a.keys() == b.keys()
    if not ok:
        print('  los bloques no coinciden')
    # Entries Quantity:rtol give that quantity its own tolerance
    tol_q = {s.split(':')[0]: float(s.split(':')[1]) for s in ignorar if ':' in s}
    ignorar = tuple(s for s in ignorar if ':' not in s)
    peor = 0.0
    for k in a.keys() & b.keys():
        for q in a[k].keys() | b[k].keys():
            if q in ignorar:
                continue
            d = reldif(a[k].get(q, []), b[k].get(q, []))
            peor = max(peor, d if q not in tol_q else 0.0)
            if d > tol_q.get(q, rtol):
                ok = False
                print(f'  {k} {q}: rel = {d:.3e}')
    extra = f', sin {",".join(ignorar)}' if ignorar else ''
    extra += ''.join(f', {q} con rtol {r:g}' for q, r in tol_q.items())
    print(f'{nuevo} vs {ref}: {"OK" if ok else "FALLA"} (máx. dif. relativa = {peor:.3e}{extra})')
    return ok


if __name__ == '__main__':
    if sys.argv[1] == 'interno':
        r = all([interno(f) for f in sys.argv[2:]])
    else:
        r = regresion(sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 0.0,
                      tuple(sys.argv[5].split(',')) if len(sys.argv) > 5 else ())
    sys.exit(0 if r else 1)
