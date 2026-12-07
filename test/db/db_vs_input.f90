!	Model read from the compound database (gca_load_db) against the same model read from the input file
!	(gca_load_legacy). Usage: db_vs_input input_file database_file
!	The database has the compounds of the input file (tools/legacy_to_db.py). Checks:
!	  1. compounds requested by name (or CAS where the input gives it), same order: d_c and A^r with all
!	     its derivatives at several (T, V, n) identical bit by bit;
!	  2. the same compounds in reverse order: the same values with the components permuted (relative
!	     difference <= 1e-12: sums in another order);
!	  3. a compound absent from the database: DB_ERR_NOT_FOUND with its index.
!	Exit status 1 if a check fails.
program db_vs_input

	use thermo_models, only: pr, NCM, thermo_model, thermo_Ar
	use gca_tools,     only: gca_load_legacy
	use gca_database,  only: gca_load_db, DB_ERR_NOT_FOUND
	implicit none

	type(thermo_model) :: m1, m2, m3
	character(512) :: inp, db, line
	character(40)  :: keys(NCM), rkeys(NCM)
	integer  :: u, ulog, ios, NC, info, bad, i, k, ip, perm(NCM), nfail
	real(pr) :: T, V, n(NCM), r1(NCM*NCM + 4*NCM + 8), r2(NCM*NCM + 4*NCM + 8), dmax, dperm
	integer  :: nv

	call get_command_argument (1, inp)
	call get_command_argument (2, db)
	open (newunit = u, file = inp, status = 'old', action = 'read')
!	GC3 ("model NC solid") or TPF (title, then "model NC")
	read (u, '(A)') line
	read (line, *, iostat = ios) k, NC
	if (ios /= 0) read (u, *) k, NC
	open (newunit = ulog, status = 'scratch')
	call gca_load_legacy (m1, NC, u, ulog, info, '../')
	close (u)
	if (info /= 0) stop 'error reading the input file'

	do i = 1, NC
	  keys(i) = m1%gca%CAS(i)
	  if (len_trim(keys(i)) == 0) keys(i) = m1%gca%cName(i)
	enddo
	nfail = 0

!	1. Same order
	call gca_load_db (m2, db, NC, keys(:NC), '../', info, bad)
	if (info /= 0) then
	  write (*, '("  load from the database: info ", I0, ", compound ", I0)') info, bad
	  stop 1
	endif
	dmax = maxval(abs(m2%gca%dc(:NC) - m1%gca%dc(:NC)))
	do ip = 1, 6
	  call point (ip, T, V, n)
	  call ar_all (m1, [(i, i = 1, NC)], r1, nv)
	  call ar_all (m2, [(i, i = 1, NC)], r2, nv)
	  dmax = max(dmax, maxval(abs(r2(:nv) - r1(:nv))))
	enddo
	call report ('same order: d_c and A^r (all derivatives), max |difference|', dmax, 0.0_pr)

!	2. Reverse order
	do i = 1, NC
	  perm(i) = NC + 1 - i
	  rkeys(i) = keys(perm(i))
	enddo
	call gca_load_db (m3, db, NC, rkeys(:NC), '../', info, bad)
	if (info /= 0) stop 'error loading in reverse order'
	dperm = 0
	do ip = 1, 6
	  call point (ip, T, V, n)
	  call ar_all (m1, [(i, i = 1, NC)], r1, nv)
	  call ar_all (m3, perm(:NC), r2, nv)
	  dperm = max(dperm, maxval(abs(r2(:nv) - r1(:nv))/max(1.0_pr, abs(r1(:nv)))))
	enddo
	call report ('reverse order: A^r, max relative difference', dperm, 1E-12_pr)

!	3. Absent compound
	rkeys(:NC) = keys(:NC)
	rkeys(min(2, NC)) = 'no such compound'
	call gca_load_db (m3, db, NC, rkeys(:NC), '../', info, bad)
	call report ('absent compound reported', merge(0.0_pr, 1.0_pr, info == DB_ERR_NOT_FOUND .and. bad == min(2, NC)), 0.0_pr)

	if (nfail > 0) then
	  write (*, '("db_vs_input: FAILED (", I0, ")")') nfail
	  stop 1
	endif
	write (*, '("db_vs_input: OK")')

contains

!	Points: T, molar volume between dense liquid and gas, composition
	subroutine point (ip, T, V, n)
		integer, intent(in)   :: ip
		real(pr), intent(out) :: T, V, n(NCM)
		integer :: j
		T = 250 + 60*ip
		do j = 1, NC
		  n(j) = 1 + mod(7*j + 3*ip, 5)
		enddo
		n(:NC) = n(:NC)/sum(n(:NC))*(0.5_pr + ip)              ! also with sum(n) /= 1
		V = sum(n(:NC))*0.05_pr*3.0_pr**(ip - 1)                 ! L
	endsubroutine point

!	A^r and all its derivatives of model mm with the compounds in order ord (ord(i): compound of mm that
!	is compound i of the input), in the order of the input
	subroutine ar_all (mm, ord, r, nv)
		type(thermo_model), intent(inout) :: mm
		integer, intent(in)   :: ord(:)
		real(pr), intent(out) :: r(:)
		integer, intent(out)  :: nv
		real(pr) :: Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM), np(NCM)
		integer  :: a, b
		do a = 1, NC
		  np(ord(a)) = n(a)
		enddo
		call thermo_Ar (mm, NC, 2, 2, T, V, np(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn(:NC), ArVn(:NC), ArTn(:NC), &
		                Arn2(:NC,:NC), ArV3)
		r(1:7) = [Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3]
		nv = 7
		do a = 1, NC
		  r(nv+1:nv+3) = [Arn(ord(a)), ArVn(ord(a)), ArTn(ord(a))]
		  nv = nv + 3
		  do b = 1, NC
		    nv = nv + 1
		    r(nv) = Arn2(ord(a), ord(b))
		  enddo
		enddo
		nv = nv + 1
		r(nv) = mm%gca%dc(ord(1))
	endsubroutine ar_all

	subroutine report (what, val, tol)
		character(*), intent(in) :: what
		real(pr), intent(in)     :: val, tol
		character(4) :: s
		s = 'ok'
		if (.not. (val <= tol)) then
		  s = 'FAIL'
		  nfail = nfail + 1
		endif
		write (*, '(2X, A, T80, ES10.3, "  (tol ", ES8.1, ")  ", A)') what, val, tol, s
	endsubroutine report

endprogram db_vs_input
