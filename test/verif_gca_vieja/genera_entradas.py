#!/usr/bin/env python3
"""Genera entradas equivalentes para la GCA vieja (GCA-v1.13.6.2, formato GC3) y para gca_model.

Diferencia de formato: la vieja lee en PARMOL una línea nUnit y, por compuesto, una
línea extra (PMM, Peneloux, coeficientes de Cp). Tsat = omega = 0 para que la vieja no
reajuste d_c (igual se copian los d_c de la vieja a la nueva en el driver).

Sistemas:
  A  1-PrOH + n-C6        -OH_1 (2 sitios, sm iguales) -> rama analítica 2 sitios simétrica
  B  anisol + benceno     AO- y C=C (1 sitio c/u) con asociación cruzada definida por el
                          usuario -> rama analítica 2 sitios con sm DISTINTOS
  C  HAc + n-C6           -COOH (1 sitio, autoasociación) -> rama analítica 1A
  D  C6H6 + 1-PrOH + anisol (la de la regresión, NST = 4) -> rama general (control)
"""

sistemas = {
    'A': dict(
        NG=3, NGA=1,
        own_att=[], own_att_bin=[],
        att=['1 1  2 1  23 1  60*0  1-PrOH', '1 2  2 4  60*0  n-C6'],
        own_as=[], own_as_bin=[],
        ass=['3 1  60*0  1-PrOH', '60*0  n-C6'],
        comp=[('Propanol', 536.80, 51.073, 4.03296231970025, 60.10),
              ('Hexane', 507.60, 29.850, 0.0, 86.18)]),
    'B': dict(
        NG=2, NGA=2,
        own_att=['171  1.2080  600.00  614185  -0.5459  -.2000  ACOCH3'], own_att_bin=[],
        att=['163 5  171 1  60*0  Anisol', '163 6  60*0  C6H6'],
        own_as=[], own_as_bin=['1  17  1  20  1800.0  0.9'],
        ass=['17 1  20 1  60*0  Anisol', '20 1  60*0  C6H6'],
        comp=[('Anisol', 645.60, 41.845, 5.06387159683323, 108.14),
              ('Benzene', 562.05, 48.330, 4.38226936705599, 78.11)]),
    'C': dict(
        NG=3, NGA=1,
        own_att=[], own_att_bin=[],
        att=['45 1  60*0  HAc', '1 2  2 4  60*0  n-C6'],
        own_as=[], own_as_bin=[],
        ass=['6 1  60*0  HAc', '60*0  n-C6'],
        comp=[('AcOH', 591.95, 57.103, 0.0, 60.05),
              ('Hexane', 507.60, 29.850, 0.0, 86.18)]),
    'D': dict(
        NG=5, NGA=3,
        own_att=['171  1.2080  600.00  614185  -0.5459  -.2000  ACOCH3'],
        own_att_bin=['23  171  0.9  0  0  0'],
        att=['163 6  60*0  C6H6', '1 1  2 1  23 1  60*0  1-PrOH', '163 5  171 1  60*0  MeOPh'],
        own_as=[], own_as_bin=['2  3  1  16  2012.0  1'],
        ass=['20 1  60*0  C6H6', '3 1  60*0  1-PrOH', '17 1  20 1  60*0  MeOPh'],
        comp=[('Benzene', 562.05, 48.330, 4.38226936705599, 78.11),
              ('Propanol', 536.80, 51.073, 4.03296231970025, 60.10),
              ('Anisol', 645.60, 41.845, 5.06387159683323, 108.14)]),
}


def escribir(nombre, s, viejo):
    L = []
    nc = len(s['comp'])
    L.append(f"{nc}  {s['NG']}  {s['NGA']}")
    L.append(f"{len(s['own_att'])}  {len(s['own_att_bin'])}  NOWNII NOWNIJ")
    L += s['att'] + s['own_att'] + s['own_att_bin']
    if s['NGA'] > 0:
        L.append(f"{len(s['own_as'])}  {len(s['own_as_bin'])}  ANOWNII ANOWNIJ")
        L += s['ass'] + s['own_as'] + s['own_as_bin']
    if viejo:
        L.append('1   nUnit (atm)')
    for (nom, Tc, Pc, dc, M) in s['comp']:
        L.append(nom)
        L.append(f'{Tc}  {Pc}  0.0  0.0  0.0  {dc}')
        if viejo:
            L.append(f'{M}  0  0  0  0  0  0  0  0')
    open(nombre, 'w').write('\n'.join(L) + '\n')


for k, s in sistemas.items():
    escribir(f'viejo_{k}.txt', s, True)
    escribir(f'nuevo_{k}.txt', s, False)
