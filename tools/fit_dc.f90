!	Fits d_c of every compound of a database (tools/build_compounds.py prepare) and computes its acentric
!	factor with the model (at 0.7 Tc_crit with Pc_crit if the line has them). Usage: fit_dc fit_db.csv data_dir out.tsv
!	For each line, the compound is loaded alone with gca_load_db, which fits d_c to (Tsat_K, Psat_atm) if
!	the line has them (with the Tc_K of the line). Then omega = -1 - log10(Psat(0.7 Tc)/Pc), with Tc_K and
!	Pc_atm of the line, and Psat(Tsat) is recomputed as a check of the fit.
!	Output (tab-separated): name, info (0 ok; else the error of the load or of psat_pure), d_c,
!	omega, Psat(Tsat)/Psat_atm - 1 (0 without saturation point) and the same with the d_c given in the
!	line instead of the fitted one (to tell whether a given d_c reproduces the saturation point).
program fit_dc

	use thermo_models, only: pr, thermo_model, atm2bar
	use gca_model,     only: gca_invalidate_cache
	use gca_database,  only: db_record, db_header, db_open, db_next, gca_load_db
	use saturation,    only: psat_pure
	implicit none

	type(thermo_model) :: model
	type(db_header)    :: hdr
	type(db_record)    :: rec
	character(512) :: db, dir, out
	character(64)  :: key(1)
	integer  :: u, uo, info, inf, bad, n, nfail
	real(pr) :: P, omega, chk, chk0, dc_fit, Tcx, Pcx

	call get_command_argument (1, db)
	call get_command_argument (2, dir)
	call get_command_argument (3, out)
	call db_open (db, u, hdr, info)
	if (info /= 0) error stop 'cannot open the database'
	open (newunit = uo, file = out, status = 'replace', action = 'write')
	n = 0; nfail = 0
	do
	  call db_next (u, hdr, rec, inf)
	  if (inf < 0) exit
	  n = n + 1
	  key(1) = rec%CAS
	  if (len_trim(key(1)) == 0) key(1) = rec%name
	  omega = 0; chk = 0; chk0 = 0
	  if (inf /= 0) then
	    info = 100
	  else
	    call gca_load_db (model, db, 1, key, dir, info, bad)
	  endif
	  if (info == 0 .and. rec%Tc_crit > 0 .and. .not. (rec%Pc_crit > 0)) then
!	    Tc of the line only a reference of d(T) and no critical pressure: omega not computed (0, as in
!	    the input files of those compounds)
	    omega = 0
	  elseif (info == 0) then
!	    acentric factor of the model, with the Tc and Pc of the line (or the critical point, if the Tc of
!	    the line is only a reference of d(T))
	    Tcx = rec%Tc; Pcx = rec%Pc
	    if (rec%Tc_crit > 0) then
	      Tcx = rec%Tc_crit; Pcx = rec%Pc_crit
	    endif
	    P = Pcx*atm2bar*10**(-1.3_pr)
	    call psat_pure (model, 1, 1, 0.7_pr*Tcx, P, inf)
	    if (inf /= 0) then
	      info = 200 + inf
	    else
	      omega = -1 - log10(P/(Pcx*atm2bar))
	    endif
	  endif
	  dc_fit = model%gca%dc(1)
	  if (info == 0 .and. rec%Tsat > 0) then
	    P = rec%Psat*atm2bar
	    call psat_pure (model, 1, 1, rec%Tsat, P, inf)
	    if (inf /= 0) then
	      info = 300 + inf
	    else
	      chk = P/(rec%Psat*atm2bar) - 1
	    endif
	    if (rec%dc > 0) then
!	      the same with the d_c of the line
	      model%gca%dc(1) = rec%dc
	      call gca_invalidate_cache (model%gca)
	      P = rec%Psat*atm2bar
	      call psat_pure (model, 1, 1, rec%Tsat, P, inf)
	      chk0 = huge(1.0_pr)
	      if (inf == 0) chk0 = P/(rec%Psat*atm2bar) - 1
	    endif
	  endif
	  if (info /= 0) nfail = nfail + 1
	  write (uo, '(A, A, I0, A, ES24.16, A, F10.6, 2(A, ES10.2))') trim(rec%name), char(9), info, char(9), &
	    dc_fit, char(9), omega, char(9), chk, char(9), chk0
	enddo
	close (uo)
	print '(I0, A, I0, A)', n, ' compounds, ', nfail, ' failed'

endprogram fit_dc
