!===============================================================================
!  llv_test: (P, H) and (P, S) flashes of a binary at its liquid-liquid-vapour temperature
!  (narrow-boiling: at fixed P the three phases of a binary have no degree of freedom; H and S
!  jump at T_LLV). Binary of components 2 and 7 of MeOH_HC_eteres (test/gc3/entradas), z =
!  0.4711/0.5289, at 1 atm: two liquids below T_LLV, liquid and vapour above. T_LLV is located by
!  bisection on the phase set of TP flashes; then H and S at 1/4, 1/2 and 3/4 of the jump, from
!  0.8 T_LLV and 1.1 T_LLV: three phases at T_LLV (within 1e-8) and H (S) = Hspec (Sspec) expected.
!  (Found with apps/gc3hs: the combination of the ends of the bracket had four phases.)
!  Usage: llv_test GCTHREE.DAT (of MeOH_HC_eteres)
!===============================================================================
program llv_test

	use thermo_models,    only: pr, NCM, thermo_model, atm2bar
	use gca_tools,        only: gca_load_legacy
	use multiphase_types, only: phase_set, multiflash_options, MF_OK
	use multiflash,       only: flash_tp_multi
	use flash_spec,       only: flash_ph, flash_ps, ph_enthalpy, ps_entropy
	implicit none

	type(thermo_model) :: model
	type(phase_set)    :: ps, psa, psb
	type(multiflash_options) :: op
	character(512) :: arg
	integer  :: u, ulog, imodel, NC, sflag, info, k, m, sp, nfail
	real(pr) :: z(NCM), P, Ta, Tb, Tm, T, X(2,2), Xs, Xr, Cp, errT, errX, errTm, errXm

	call get_command_argument (1, arg)
	open (newunit = u, file = trim(arg), status = 'old')
	open (newunit = ulog, status = 'scratch')
	read (u, *) imodel, NC, sflag
	call gca_load_legacy (model, NC, u, ulog, info)
	if (info /= 0) stop 'error reading the GCA data'
	z = 0; z(2) = 0.4711_pr; z(7) = 0.5289_pr
	P = atm2bar
!	T_LLV: two liquids at Ta, a vapour at Tb
	Ta = 320; Tb = 345
	do k = 1, 60
	  Tm = (Ta + Tb)/2
	  call flash_tp_multi (model, NC, Tm, P, z(:NC), ps, info, op)
	  if (any(ps%kind(:ps%NF) == -1)) then
	    Tb = Tm
	  else
	    Ta = Tm
	  endif
	  if (Tb - Ta < 1E-11_pr*Tm) exit
	enddo
	call flash_tp_multi (model, NC, Ta, P, z(:NC), psa, info, op)
	call flash_tp_multi (model, NC, Tb, P, z(:NC), psb, info, op)
	call ph_enthalpy (model, NC, Ta, P, psa, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), X(1,1), Cp)
	call ph_enthalpy (model, NC, Tb, P, psb, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), X(1,2), Cp)
	call ps_entropy (model, NC, Ta, P, psa, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), X(2,1))
	call ps_entropy (model, NC, Tb, P, psb, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), X(2,2))
	write (*, '("  binary LLV at 1 atm: T_LLV ", F12.6, " K, jump of H ", F10.2, " J/mol, of S ", F9.4, " J/(mol K)")') &
	  Tm, X(1,2) - X(1,1), X(2,2) - X(2,1)
	nfail = 0; errTm = 0; errXm = 0
	do sp = 1, 2
	  do m = 1, 3
	    Xs = X(sp,1) + (X(sp,2) - X(sp,1))*m/4.0_pr
	    do k = 1, 2
	      T = Tm*merge(0.8_pr, 1.1_pr, k == 1)
	      if (sp == 1) then
	        call flash_ph (model, NC, P, z(:NC), Xs, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op)
	      else
	        call flash_ps (model, NC, P, z(:NC), Xs, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), T, ps, info, op)
	      endif
	      errX = 1
	      if (info == MF_OK) then
	        if (sp == 1) then
	          call ph_enthalpy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Xr, Cp)
	        else
	          call ps_entropy (model, NC, T, P, ps, model%gca%MW(:NC), model%gca%CpCoef(:,:NC), Xr)
	        endif
	        errX = abs(Xr - Xs)/(X(sp,2) - X(sp,1))
	      endif
	      errT = abs(T/Tm - 1)
	      errTm = max(errTm, errT); errXm = max(errXm, errX)
	      if (info /= MF_OK .or. ps%NF /= 3 .or. errT > 1E-8_pr .or. errX > 1E-8_pr) then
	        nfail = nfail + 1
	        write (*, '("    ", A, " at ", I0, "/4 from ", F8.2, ": info ", I0, " phases ", I0, " T ", F12.6, " rel. error ", ES9.2)') &
	          merge('PH', 'PS', sp == 1), m, Tm*merge(0.8_pr, 1.1_pr, k == 1), info, ps%NF, T, errX
	      endif
	    enddo
	  enddo
	enddo
	write (*, '("  binary LLV: PH and PS 12 flashes, fail ", I0, ", max |T/T_LLV - 1| ", ES9.2, ", max rel. error of H, S ", ES9.2)') &
	  nfail, errTm, errXm
	if (nfail > 0) then
	  write (*, '("  FAILED")')
	  error stop 1
	endif

endprogram llv_test
