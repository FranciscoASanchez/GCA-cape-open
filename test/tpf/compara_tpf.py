#!/usr/bin/env python3
"""Compara salidas de tpf (nuevo) con las de referencia de TPfractionFlash.

Uso: compara_tpf.py salida_nueva.txt referencia.txt
Empareja los puntos por orden. Por punto compara T, P, beta, y, Zv, x, Zl y ln K.
Informa la máxima diferencia relativa (sobre max(|ref|, 1e-6) para composiciones; absoluta
para ln K) y
cuenta los puntos con 'No VLE' o sin convergencia en cada archivo. El ln K de los
componentes en traza (x = y = 0) se informa aparte: TPF lo actualiza con el ln phi de la
iteración anterior, así que depende del camino de convergencia.
"""
import re, sys

num = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?'

def lee(f):
    txt = open(f, encoding='latin-1').read().splitlines()
    pts, i = [], 1
    while i < len(txt):
        l = txt[i]
        if 'No VLE' in l:
            v = re.findall(num, l)
            pts.append({'novle': True, 'T': float(v[0]), 'P': float(v[1])})
            i += 1; continue
        if 'y = [' in l:
            a, b = l.split('y = [')
            cab = [float(t) for t in re.findall(num, a)]
            y, zv = b.split(']'); y = [float(t) for t in re.findall(num, y)]; zv = float(zv)
            x, zl = txt[i+1].split('x = [')[1].split(']'); x = [float(t) for t in re.findall(num, x)]; zl = float(zl)
            lk = [float(t) for t in re.findall(num, txt[i+2].split('ln(K) = [')[1].split(']')[0])]
            nc = 'No convergence' in (txt[i+4] if i+4 < len(txt) else '')
            pts.append({'novle': False, 'T': cab[0], 'P': cab[1], 'beta': cab[2], 'y': y, 'x': x, 'Zv': zv, 'Zl': zl, 'lnK': lk, 'noconv': nc})
            i += 3; continue
        i += 1
    return pts

nuevo, ref = lee(sys.argv[1]), lee(sys.argv[2])
peor = {'T': 0, 'P': 0, 'x,y': 0, 'Z': 0, 'lnK': 0, 'lnK traza': 0}
distintos = 0
for a, b in zip(nuevo, ref):
    if a['novle'] or b['novle']:
        if a['novle'] != b['novle']: distintos += 1
        continue
    r = lambda u, v, s=1e-12: abs(u - v)/max(abs(v), s)
    peor['T'] = max(peor['T'], r(a['T'], b['T']))
    peor['P'] = max(peor['P'], r(a['P'], b['P']))
    peor['Z'] = max(peor['Z'], r(a['Zv'], b['Zv']), r(a['Zl'], b['Zl']))
    for u, v in zip(a['x'] + a['y'], b['x'] + b['y']):
        peor['x,y'] = max(peor['x,y'], abs(u - v)/max(abs(v), 1e-6))
    for k, (u, v) in enumerate(zip(a['lnK'], b['lnK'])):
        clave = 'lnK traza' if (b['x'][k] == 0 and b['y'][k] == 0) else 'lnK'
        peor[clave] = max(peor[clave], abs(u - v))
nv = lambda p: sum(1 for q in p if q['novle'])
nc = sum(1 for q in nuevo if not q['novle'] and q['noconv'])
print(f"puntos nuevo/ref {len(nuevo):4d}/{len(ref):4d}  NoVLE nuevo/ref {nv(nuevo):3d}/{nv(ref):3d}  distinto estado {distintos:2d}  sin conv. {nc:2d}  "
      + "  ".join(f"{k} {v:7.1e}" for k, v in peor.items()))
