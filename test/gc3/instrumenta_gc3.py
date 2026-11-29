#!/usr/bin/env python3
"""Writes an instrumented copy of GC3 that dumps the inputs and outputs of PITON and
SRKPUR to unit 77 (file fort.77), with full precision. The original source is not
modified. Used to validate the ported routines with exactly the data that GC3 uses.

Usage: instrumenta_gc3.py GC3-1.5.3.1.f90 output.f90

Dump records (one tag line followed by data lines; see the blocks below for NTOPI and DSUB):
  PITON_IN   N NF ISTAT / Z(1:N) / BETA(1:NF) / VEC(1:N*NF) / IS(1:N)
  PITON_OUT  ITER / BETA(1:NF) / XVL(1:N,1:NF) column by column / IS(1:N)
  SRKPUR     N / T P / ISOLC(1:N) / FUGAR(1:N) / FX(i,i) (ln phi of pure liquid i) /
             TMELT HMELT vMelt Ptr ACpMelt BCpMelt (internal units of GC3), each (1:N)
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
text = open(src, encoding='latin-1', newline='').read()
nl = '\r\n' if '\r\n' in text else '\n'


def block(lines):
    return nl.join('\t' + l for l in lines) + nl


piton_in = block([
    "write (77, '(A)') 'PITON_IN'",
    "write (77, *) N, NF, ISTAT",
    "write (77, '(300ES25.16)') Z(1:N)",
    "write (77, '(300ES25.16)') BETA(1:NF)",
    "write (77, '(300ES25.16)') VEC(1:N*NF)",
    "write (77, *) IS(1:N)",
])
piton_out = block([
    "write (77, '(A)') 'PITON_OUT'",
    "write (77, *) ITER",
    "write (77, '(300ES25.16)') BETA(1:NF)",
    "write (77, '(300ES25.16)') XVL(1:N,1:NF)",
    "write (77, *) IS(1:N)",
])
srkpur = block([
    "write (77, '(A)') 'SRKPUR'",
    "write (77, *) N",
    "write (77, '(300ES25.16)') T, P",
    "write (77, *) ISOLC(1:N)",
    "write (77, '(300ES25.16)') FUGAR(1:N)",
    "write (77, '(300ES25.16)') (FX(I77,I77), I77 = 1, N)",
    "write (77, '(300ES25.16)') TMELT(1:N), HMELT(1:N), vMelt(1:N), Ptr(1:N), ACpMelt(1:N), BCpMelt(1:N)",
])


def insert(text, anchor, new, before=True, count=1):
    k = text.find(anchor)
    if k < 0 or text.find(anchor, k + 1) >= 0 and count == 1:
        sys.exit(f'anchor not found or not unique: {anchor!r}')
    return text[:k] + new + text[k:] if before else text[:k + len(anchor)] + new + text[k + len(anchor):]


ntopi_in = block([
    "write (77, '(A)') 'NTOPI_IN'",
    "write (77, *) N, NF, ISOLPC",
    "write (77, '(300ES25.16)') T, P, GNUL",
    "write (77, '(300ES25.16)') ZZ(1:N)",
    "write (77, '(300ES25.16)') XVL(1:N,1:NF)",
    "write (77, '(300ES25.16)') SFAS(1:NF)",
    "write (77, '(300ES25.16)') FUGAR(1:N)",
    "write (77, *) ISOLC(1:N)",
])
ntopi_out = block([
    "write (77, '(A)') 'NTOPI_OUT'",
    "write (77, *) NEWFS",
    "write (77, '(300ES25.16)') GTOT, GNORM",
    "write (77, '(300ES25.16)') VECT(1:N*(NF-1))",
    "write (77, '(300ES25.16)') SFAS(1:NF)",
    "write (77, '(300ES25.16)') ZVAL(1:NF)",
    "write (77, *) indF(1:NF)",
    "write (77, *) ISOLC(1:N)",
])
dsub_in = block([
    "write (77, '(A)') 'DSUB_IN'",
    "write (77, *) N, NF, ISTAT",
    "write (77, '(300ES25.16)') T, P, GNUL, GLIM",
    "write (77, '(300ES25.16)') ZZ(1:N)",
    "write (77, '(300ES25.16)') XVL(1:N,1:NF)",
    "write (77, '(300ES25.16)') SFAS(1:NF)",
    "write (77, '(300ES25.16)') FUGAR(1:N)",
    "write (77, *) IS(1:N)",
])
dsub_out = block([
    "write (77, '(A)') 'DSUB_OUT'",
    "write (77, *) NF, ISTAT",
    "write (77, '(300ES25.16)') GMIN, GNORM",
    "write (77, '(300ES25.16)') XVL(1:N,1:NF)",
    "write (77, '(300ES25.16)') SFAS(1:NF)",
    "write (77, '(300ES25.16)') ZVAL(1:NF)",
    "write (77, *) indF(1:NF)",
])

# NTOPI: inputs at its first executable statement; all its RETURNs go to one exit that
# writes the outputs
text = insert(text, '      NEWFS=0' + nl, ntopi_in, before=False)
a = text.find('SUBROUTINE NTOPI')
e = text.find(nl + '\tEND', a)
region = text[a:e].replace('RETURN', 'GOTO 9977')
region += nl + '9977\tCONTINUE' + nl + ntopi_out + '\tRETURN'
text = text[:a] + region + text[e:]
# DSUB: inputs at its first executable statement (not at label 5, the restart point),
# outputs after the final message
text = insert(text, '\tM=4' + nl + '\tLMAX=4' + nl, dsub_in, before=True)
text = insert(text, '\tWRITE(IOUT,460)GMIN,GNORM' + nl, dsub_out, before=False)
# PITON: inputs at its first executable statement, outputs before its RETURN
text = insert(text, '      IOUT=0' + nl, piton_in, before=False)
text = insert(text, '  160 CONTINUE' + nl, piton_out, before=False)
# SRKPUR: dump right after label 48 (reached by GOTO 48 or by falling through), before the
# selection of the pure trial phase. I77 is integer by the implicit typing (I-N).
text = insert(text, '48\t  SMAX=0.D0' + nl, srkpur, before=False)
open(dst, 'w', encoding='latin-1', newline='').write(text)
print('instrumented copy written:', dst)
