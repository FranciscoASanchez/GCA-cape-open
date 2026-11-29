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
  SRKPUR_Z   Zcomp_pure(1:N) (Z of the pure liquids)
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
    "write (77, '(A)') 'SRKPUR_Z'",
    "write (77, '(300ES25.16)') Zcomp_pure(1:N)",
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
pure_in = block([
    "write (77, '(A)') 'PURE_IN'",
    "write (77, *) N, NF, ISOLPC",
    "write (77, '(300ES25.16)') T, P",
    "write (77, '(300ES25.16)') FR(1:N)",
    "write (77, '(300ES25.16)') ZZ(1:N)",
    "write (77, '(300ES25.16)') ZFRAC(1:N,1:NF)",
    "write (77, '(300ES25.16)') ZVAL(1:NF)",
    "write (77, '(300ES25.16)') OLDY(1:N,1:N)",
    "write (77, *) LIST(1:N+2)",
    "write (77, *) NOTRY(1:N)",
    "call DUMPDC77 (N)",
])
pure_out = block([
    "write (77, '(A)') 'PURE_OUT'",
    "write (77, '(300ES25.16)') Y(1:N)",
    "write (77, '(300ES25.16)') YV1",
    "write (77, *) JPUR",
    "write (77, *) LIST(1:N+2)",
    "write (77, '(300ES25.16)') OLDY(1:N,1:N)",
])
murml_in = block([
    "write (77, '(A)') 'MURML_IN'",
    "write (77, *) N",
    "write (77, '(300ES25.16)') T, P",
    "write (77, '(300ES25.16)') FR(1:N)",
    "write (77, '(300ES25.16)') yVal(1:N)",
])
murml_out = block([
    "write (77, '(A)') 'MURML_OUT'",
    "write (77, '(300ES25.16)') FUN",
    "write (77, '(300ES25.16)') yVal(1:N)",
    "write (77, *) NACT",
])
onedir_in = block([
    "write (77, '(A)') 'ONEDIR_IN'",
    "write (77, *) N, NF, ISTAT",
    "write (77, '(300ES25.16)') T, P",
    "write (77, '(300ES25.16)') FR(1:N)",
    "write (77, '(300ES25.16)') ZFRAC(1:N,1:NF)",
])
onedir_out = block([
    "write (77, '(A)') 'ONEDIR_OUT'",
    "write (77, '(300ES25.16)') RESV",
    "write (77, '(300ES25.16)') YBEST(1:N)",
])


def insert_after_line(text, prefix, new):
    k = text.find(prefix)
    if k < 0 or text.find(prefix, k + 1) >= 0:
        sys.exit(f'anchor not found or not unique: {prefix!r}')
    e = text.find(nl, k) + len(nl)
    return text[:e] + new + text[e:]


# PURE (with the state kept in its local arrays OLDY and LIST between calls)
text = insert_after_line(text, '\tJPUR=0', pure_in)
text = insert_after_line(text, '\t  YV1=-1', pure_out)
text = insert_after_line(text, '240\tWRITE(IOUT,250)(Y(I),I=1,N)', pure_out)
# Each trial phase evaluated by PURE (volume root and ln phi)
text = insert_after_line(text, '\t      CALL SRK (1,MV,IC,T,P,Z,YTEST,FA,FP,FX)', block([
    "write (77, '(A)') 'PURE_TRIAL'", "write (77, *) K, MV, IC",
    "write (77, '(300ES25.16)') Z, YTEST(1:N)/SUM", "write (77, '(300ES25.16)') FA(1:N)"]))
# Minimization of tm (MURML with FSTAB) in the main program
call_murml = '\tCALL MURML (NCM*(NFM-1), N, 1, 10, xLAM, 1.D-12, FUN, yVal, GRAD, XMAT, WORK, FSTAB)'
text = insert(text, call_murml, murml_in, before=True)
text = insert_after_line(text, call_murml, murml_out)
# ONEDIR: inputs after RESV = 0; all its RETURNs go to one exit that writes the outputs
text = insert_after_line(text, '\tRESV=0.', onedir_in)
a = text.find('SUBROUTINE ONEDIR')
e = text.find(nl + '\tEND', a)
region = text[a:e].replace('RETURN', 'GOTO 9978')
region += nl + '9978\tCONTINUE' + nl + onedir_out + '\tRETURN'
text = text[:a] + region + text[e:]
# PITON: inputs at its first executable statement, outputs before its RETURN
text = insert(text, '      IOUT=0' + nl, piton_in, before=False)
text = insert(text, '  160 CONTINUE' + nl, piton_out, before=False)
# SRKPUR: dump right after label 48 (reached by GOTO 48 or by falling through), before the
# selection of the pure trial phase. I77 is integer by the implicit typing (I-N).
text = insert(text, '48\t  SMAX=0.D0' + nl, srkpur, before=False)
# Second-order split (MURML with PHASN) in the main program: state before and after, with
# VBEST/GMIN (COMMON /OPTIM1/, where PHASN starts from) dumped by an auxiliary subroutine
call_split = '        CALL MURML (NCM*(NFM-1), M, 1, 10, XLAM, GLIM, FUN, YVAL, GRAD, XMAT, WORK, PHASN)'
text = insert(text, call_split, "\t        CALL DUMPSPLIT77 ('SPLIT_IN', N, XLAM, 0D0)" + nl, before=True)
text = insert_after_line(text, call_split, "\t        CALL DUMPSPLIT77 ('SPLIT_OUT', N, XLAM, FUN)" + nl)
text += nl.join(['', '\tSUBROUTINE DUMPSPLIT77 (TAG, N, XLAM, FUN)', '\tIMPLICIT REAL*8 (A-H, O-Z)',
                 '\tinteger, parameter :: NCM = 30, NFM = 4', '\tCHARACTER(*) TAG',
                 '\tCOMMON /KEEP/ T,P,GNUL,ZZ(NCM),FR(NCM),XVL(NCM,NFM),SFAS(NFM),ZVAL(NFM),indF(NFM),NF,ND',
                 '\tCOMMON /SOLID/ FUGAR(NCM),ZLOG(NCM),Zcomp_pure(NCM),ISol(NCM),IStat',
                 '\tCOMMON /OPTIM1/ VBEST(NCM*NFM),GMIN', '\tCOMMON /LIMIT/ EPSV',
                 "\twrite (77, '(A)') TAG", '\twrite (77, *) N, NF, ISTAT',
                 "\twrite (77, '(300ES25.16)') T, P, GNUL, EPSV, XLAM, FUN, GMIN",
                 "\twrite (77, '(300ES25.16)') ZZ(1:N)", "\twrite (77, '(300ES25.16)') SFAS(1:NF)",
                 "\twrite (77, '(300ES25.16)') VBEST(1:N*NF)", "\twrite (77, '(300ES25.16)') XVL(1:N,1:NF)",
                 '\twrite (77, *) ISOL(1:N)', "\twrite (77, '(300ES25.16)') FUGAR(1:N)", '\tEND', ''])
# d_c used by the old GCA (after the refit of PARMOL; COMMON /MOL/ of GCA-v1.13.6.2), to
# check differences caused by finding 18
text += nl.join(['', '	SUBROUTINE DUMPDC77 (N)', '	IMPLICIT REAL*8 (A-H, O-Z)', '	parameter (NCM = 30)',
                 '	COMMON/MOL/DC(NCM),D(NCM),DT(NCM),HA(NCM),HB(NCM)',
                 "	write (77, '(300ES25.16)') DC(1:N)", '	END', ''])
open(dst, 'w', encoding='latin-1', newline='').write(text)
print('instrumented copy written:', dst)
