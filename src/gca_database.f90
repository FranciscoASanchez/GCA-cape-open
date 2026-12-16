!===============================================================================
!  gca_database: GCA-EOS model built from a compound database (one line per compound) instead of
!  an input file: the user names the compounds (CAS number or name) and the database gives their
!  data and group configuration.
!
!  Database file (text, comma-separated values; fields with commas between double quotes, "" for a
!  quote inside them; lines starting with # are comments; the first other line is the header).
!  Columns, found by the name of the header (any order, case-insensitive; other columns, such as
!  references and notes, are ignored):
!    CAS            CAS number (may be empty)
!    name           name (required; up to 40 characters are kept)
!    formula        molecular formula (only for the listing)
!    MW             molar mass [g/mol] (required)
!    Tc_K           critical temperature [K] of d(T): the T_c of the pair (d_c, T_c) (required)
!    Pc_atm         critical pressure [atm] (required: guesses of saturation, K-factors of Wilson)
!    omega          acentric factor (a property: d_c is NOT fitted to it, unlike the input files)
!    Tc_crit_K, Pc_crit_atm  critical point [K], [atm] when Tc_K is only the reference temperature of
!                   d(T), far from it (heavy compounds of the author's papers: Tc_K and Pc_atm are then
!                   those of the input files, and the model uses them as always); informative, not used
!                   by the model (empty: Tc_K and Pc_atm are the critical point)
!    dc             critical diameter [cm/mol^(1/3)] (empty or 0: estimated from Tc and Pc)
!    Tsat_K, Psat_atm  saturation point to fit d_c (empty: d_c as given)
!    c_Peneloux     volume translation [cm3/mol] (empty: 0)
!    groups         attractive groups: "id:count id:count ..." (id: line of FOR010.DAT) (required)
!    assoc_groups   associating groups, same form (id: line of FOR014.DAT)
!    PD_A ... PD_G  ideal-gas Cp coefficients of Passut-Danner, as in the input files (empty: none)
!  Pressures in atm and these columns as in the input files of TPF/GC3, so that a model read from the
!  database is the same, bit by bit, as the one read from the input file with the same data.
!
!  The model is built by writing the selected compounds with the input format of TPF/GC3 in a
!  scratch file and reading it with gca_load_legacy (the tested reader, with the fit of d_c).
!===============================================================================
module gca_database

	use thermo_models, only: pr, NCM, thermo_model, atm2bar
	use gca_model,     only: NGM, NGAM, cas_in_line
	use gca_tools,     only: gca_load_legacy
	use saturation,    only: psat_pure
	implicit none

	private
	public :: db_record, db_header, db_open, db_next, gca_load_db, DB_LINE_LEN, &
	          DB_ERR_FILE, DB_ERR_NOT_FOUND, DB_ERR_RECORD

	integer, parameter :: DB_LINE_LEN = 8192
	integer, parameter :: NFIELDM = 80           ! maximum number of columns
	integer, parameter :: FIELD_LEN = 512        ! maximum length of a field
	integer, parameter :: DB_ERR_FILE = -3       ! database missing, unreadable or without the required columns
	integer, parameter :: DB_ERR_NOT_FOUND = -4  ! a compound is not in the database
	integer, parameter :: DB_ERR_RECORD = -5     ! invalid data in the line of a requested compound

!	One compound of the database
	type db_record
	  character(16) :: CAS = ''
	  character(64) :: name = '', formula = ''
	  real(pr)      :: MW = 0, Tc = 0, Pc = 0, omega = 0, dc = 0, Tsat = 0, Psat = 0, Pen = 0, Cp(7) = 0
	  real(pr)      :: Tc_crit = 0, Pc_crit = 0            ! critical point if Tc is only a reference of d(T)
	  logical       :: has_Cp = .false.
	  integer       :: nGr = 0, grp(2,NGM) = 0          ! attractive groups: (id, count)
	  integer       :: nAs = 0, asg(2,NGAM) = 0         ! associating groups: (id, count)
	end type db_record

!	Column of each field in the database (0: absent)
	type db_header
	  integer :: CAS = 0, name = 0, formula = 0, MW = 0, Tc = 0, Pc = 0, omega = 0, dc = 0, Tsat = 0, Psat = 0, Pen = 0
	  integer :: groups = 0, assoc = 0, Cp(7) = 0, Tc_crit = 0, Pc_crit = 0
	end type db_header

contains

!-------------------------------------------------------------------------------
!	Opens the database and reads its header. info: 0 ok, DB_ERR_FILE.
	subroutine db_open (file, u, hdr, info)
		character(*), intent(in)     :: file
		integer, intent(out)         :: u, info
		type(db_header), intent(out) :: hdr
		character(DB_LINE_LEN) :: line
		character(FIELD_LEN) :: f(NFIELDM)
		integer :: ios, nf, k
		character(4), parameter :: PD = 'ABCD'
		info = DB_ERR_FILE
		open (newunit = u, file = file, status = 'old', action = 'read', iostat = ios)
		if (ios /= 0) return
		call next_line (u, line, ios)
		if (ios /= 0) then
		  close (u)
		  return
		endif
		call csv_split (line, nf, f)
		do k = 1, nf
		  select case (upper(f(k)))
		  case ('CAS');            hdr%CAS = k
		  case ('NAME');           hdr%name = k
		  case ('FORMULA');        hdr%formula = k
		  case ('MW');             hdr%MW = k
		  case ('TC_K');           hdr%Tc = k
		  case ('PC_ATM');         hdr%Pc = k
		  case ('TC_CRIT_K');      hdr%Tc_crit = k
		  case ('PC_CRIT_ATM');    hdr%Pc_crit = k
		  case ('OMEGA');          hdr%omega = k
		  case ('DC');             hdr%dc = k
		  case ('TSAT_K');         hdr%Tsat = k
		  case ('PSAT_ATM');       hdr%Psat = k
		  case ('C_PENELOUX');     hdr%Pen = k
		  case ('GROUPS');         hdr%groups = k
		  case ('ASSOC_GROUPS');   hdr%assoc = k
		  case ('PD_A');           hdr%Cp(1) = k
		  case ('PD_B');           hdr%Cp(2) = k
		  case ('PD_C');           hdr%Cp(3) = k
		  case ('PD_D');           hdr%Cp(4) = k
		  case ('PD_E');           hdr%Cp(5) = k
		  case ('PD_F');           hdr%Cp(6) = k
		  case ('PD_G');           hdr%Cp(7) = k
		  end select
		enddo
		if (hdr%name == 0 .or. hdr%MW == 0 .or. hdr%Tc == 0 .or. hdr%Pc == 0 .or. hdr%groups == 0) then
		  close (u)
		  return
		endif
		info = 0
	endsubroutine db_open

!-------------------------------------------------------------------------------
!	Next compound of an open database. info: 0 ok; -1 end of file; 1 invalid data (rec%CAS and
!	rec%name are still those of the line, to report it).
	subroutine db_next (u, hdr, rec, info)
		integer, intent(in)          :: u
		type(db_header), intent(in)  :: hdr
		type(db_record), intent(out) :: rec
		integer, intent(out)         :: info
		character(DB_LINE_LEN) :: line
		character(FIELD_LEN) :: f(NFIELDM)
		integer :: ios, nf, k
		logical :: bad
		call next_line (u, line, ios)
		info = -1
		if (ios /= 0) return
		call csv_split (line, nf, f)
		bad = .false.
		rec%CAS = field(hdr%CAS)
		rec%name = field(hdr%name)
		rec%formula = field(hdr%formula)
		rec%MW = num(hdr%MW)
		rec%Tc = num(hdr%Tc)
		rec%Pc = num(hdr%Pc)
		rec%Tc_crit = num(hdr%Tc_crit)
		rec%Pc_crit = num(hdr%Pc_crit)
		rec%omega = num(hdr%omega)
		rec%dc = num(hdr%dc)
		rec%Tsat = num(hdr%Tsat)
		rec%Psat = num(hdr%Psat)
		rec%Pen = num(hdr%Pen)
		rec%has_Cp = .false.
		do k = 1, 7
		  if (len_trim(field(hdr%Cp(k))) > 0) rec%has_Cp = .true.
		  rec%Cp(k) = num(hdr%Cp(k))
		enddo
		call parse_groups (field(hdr%groups), NGM, rec%nGr, rec%grp, bad)
		call parse_groups (field(hdr%assoc), NGAM, rec%nAs, rec%asg, bad)
		if (len_trim(rec%CAS) > 0) then
		  if (cas_in_line('x ' // rec%CAS) /= rec%CAS) bad = .true.      ! form and check digit
		endif
		if (len_trim(rec%name) == 0 .or. .not. (rec%MW > 0) .or. .not. (rec%Tc > 0) .or. .not. (rec%Pc > 0) &
		    .or. rec%nGr == 0 .or. rec%dc < 0 .or. (rec%Tsat > 0 .and. .not. (rec%Psat > 0))) bad = .true.
		info = 0
		if (bad) info = 1

	contains

		character(FIELD_LEN) function field (k)
			integer, intent(in) :: k
			field = ''
			if (k > 0 .and. k <= nf) field = f(k)
		endfunction field

!		Number in column k (empty: 0; not a number: bad)
		real(pr) function num (k)
			integer, intent(in) :: k
			integer :: ios2
			character(FIELD_LEN) :: s
			num = 0
			s = field(k)
			if (len_trim(s) == 0) return
			read (s, *, iostat = ios2) num
			if (ios2 /= 0) bad = .true.
		endfunction num

	endsubroutine db_next

!-------------------------------------------------------------------------------
!	Loads a GCA model with the compounds keys(1:NC) (CAS numbers or names, case-insensitive; the first
!	line of the database that matches) of the database file db_file. data_dir: directory of the group
!	databases FOR010.DAT ... FOR015.DAT (as gca_load_legacy). d_c is fitted only for compounds with a
!	saturation point (Tsat_K, Psat_atm).
!	info: 0 ok; > 0 the fit of d_c failed for that compound; -1 error reading the group databases; -2
!	more compounds or groups than the dimensions; DB_ERR_FILE; DB_ERR_NOT_FOUND or DB_ERR_RECORD, with
!	bad = index of the compound. has_Cp(NC) (optional, out): the compound has Cp coefficients.
!	export_file (optional): also writes the system as an input file of GC3 (first line "model NC solid")
!	that gca_load_legacy reads back into the same model: each compound with its name (blanks as _) and
!	CAS, and as saturation point its own one or, without it, (0.7 Tc, Psat of the model), so that d_c is
!	fitted back to itself (to the tolerance of the fit) and omega stays a property (with Tsat = 0 and
!	omega > 0 the input files fit d_c to omega). The user edits that point (or d_c with Tsat = 0 and
!	omega = 0), the parameters of the system (NOWNII, NOWNIJ) or anything else. info = DB_ERR_FILE if the
!	file cannot be written or the saturation point fails.
	subroutine gca_load_db (model, db_file, NC, keys, data_dir, info, bad, has_Cp, export_file)
		type(thermo_model), intent(inout) :: model
		character(*), intent(in)          :: db_file, data_dir
		integer, intent(in)               :: NC
		character(*), intent(in)          :: keys(NC)
		integer, intent(out)              :: info, bad
		logical, intent(out), optional    :: has_Cp(NC)
		character(*), intent(in), optional :: export_file

		type(db_header) :: hdr
		type(db_record) :: rec, sel(NCM)
		logical  :: found(NCM), invalid(NCM)
		integer  :: u, us, ulog, inf, i, k, NG, NGA, idG(NGM*NCM), idA(NGAM*NCM)

		bad = 0
		info = -2
		if (NC < 1 .or. NC > NCM) return
		call db_open (db_file, u, hdr, info)
		if (info /= 0) return
		found = .false.; invalid = .false.
		do
		  call db_next (u, hdr, rec, inf)
		  if (inf < 0) exit
		  do i = 1, NC
		    if (found(i)) cycle
		    if (matches(keys(i), rec)) then
		      found(i) = .true.
		      invalid(i) = inf /= 0
		      sel(i) = rec
		    endif
		  enddo
		  if (all(found(:NC))) exit
		enddo
		close (u)
		do i = 1, NC
		  if (.not. found(i)) then
		    info = DB_ERR_NOT_FOUND; bad = i
		    return
		  endif
		  if (invalid(i)) then
		    info = DB_ERR_RECORD; bad = i
		    return
		  endif
		enddo

!		Groups of the system (sorted ids; the reader sorts them too)
		NG = 0; NGA = 0
		do i = 1, NC
		  do k = 1, sel(i)%nGr
		    call add_id (sel(i)%grp(1,k), NG, idG)
		  enddo
		  do k = 1, sel(i)%nAs
		    call add_id (sel(i)%asg(1,k), NGA, idA)
		  enddo
		enddo
		info = -2
		if (NG > NGM .or. NGA > NGAM) return

!		Input of TPF/GC3 in a scratch file (17 significant digits: every number is read back exactly)
		open (newunit = us, status = 'scratch', action = 'readwrite', form = 'formatted', recl = DB_LINE_LEN)
		write (us, '(I0, 1X, I0)') NG, NGA
		write (us, '(A)') '0 0'
		do i = 1, NC
		  call write_groups (sel(i)%nGr, sel(i)%grp, NG)
		enddo
		if (NGA > 0) then
		  write (us, '(A)') '0 0'
		  do i = 1, NC
		    call write_groups (sel(i)%nAs, sel(i)%asg, NGA)
		  enddo
		endif
		write (us, '(A)') '1'
		do i = 1, NC
		  write (us, '("C", I0)') i                ! name and CAS are set after reading
		  write (us, '(6ES25.16E3)') sel(i)%Tc, sel(i)%Pc, sel(i)%omega, sel(i)%Tsat, sel(i)%Psat, sel(i)%dc
		  write (us, '(9ES25.16E3)') sel(i)%MW, sel(i)%Pen, sel(i)%Cp
		enddo
		rewind (us)
		open (newunit = ulog, status = 'scratch')
		call gca_load_legacy (model, NC, us, ulog, info, data_dir, fit_omega = .false.)
		close (ulog)
		close (us)
		do i = 1, NC
		  model%gca%cName(i) = sel(i)%name
		  model%gca%CAS(i) = sel(i)%CAS
		  if (present(has_Cp)) has_Cp(i) = sel(i)%has_Cp
		enddo
		if (info == 0 .and. present(export_file)) call export (export_file)

	contains

!		Input file of GC3 with the selected compounds (see the header)
		subroutine export (file)
			character(*), intent(in) :: file
			integer  :: ue, ios, j
			real(pr) :: Ts, Ps
			character(64) :: nm
			character(512) :: line
			open (newunit = ue, file = file, status = 'replace', action = 'write', iostat = ios)
			if (ios /= 0) then
			  info = DB_ERR_FILE
			  return
			endif
			write (ue, '(A, I0, A)') '1 ', NC, ' 0'//achar(9)//'!model, NC, solid (written by the GCA-EoS compound database)'
			write (ue, '(A)') ''
			write (ue, '(I0, 1X, I0, A)') NG, NGA, achar(9)//'!NG, NGA'
			write (ue, '(A)') '0 0'//achar(9)//'!NOWNII, NOWNIJ (own interaction parameters of the system)'
			do i = 1, NC
			  call write_groups_to (ue, sel(i)%nGr, sel(i)%grp, NG, sel(i)%name)
			enddo
			if (NGA > 0) then
			  write (ue, '(A)') '0 0'//achar(9)//'!ANOWNII, ANOWNIJ'
			  do i = 1, NC
			    call write_groups_to (ue, sel(i)%nAs, sel(i)%asg, NGA, sel(i)%name)
			  enddo
			endif
			write (ue, '(/, A, /)') '1'//achar(9)//'!(atm) = pure compound pressure units'
			do i = 1, NC
			  Ts = sel(i)%Tsat
			  Ps = sel(i)%Psat
			  if (.not. (Ts > 0)) then
!			    saturation point of the model at 0.7 Tc (the one of omega), with the d_c just loaded
			    Ts = 0.7_pr*sel(i)%Tc
			    Ps = sel(i)%Pc*atm2bar*10**(-1 - max(sel(i)%omega, 0.0_pr))
			    call psat_pure (model, NC, i, Ts, Ps, ios)
			    if (ios /= 0) then
			      info = DB_ERR_FILE
			      close (ue, status = 'delete')
			      return
			    endif
			    Ps = Ps/atm2bar
			  endif
			  nm = sel(i)%name
			  do j = 1, len_trim(nm)
			    if (nm(j:j) == ' ') nm(j:j) = '_'
			  enddo
			  write (ue, '(/, A, 1X, A)') trim(nm), trim(sel(i)%CAS)
!			  (the reader takes the values in free format: the rest of the line is a comment)
			  write (ue, '(A)') trim(g(sel(i)%Tc)) // '  ' // trim(g(sel(i)%Pc)) // '  ' // trim(g(sel(i)%omega)) // '  ' // &
			    trim(g(Ts)) // '  ' // trim(g(Ps)) // '  ' // trim(g(model%gca%dc(i))) // achar(9) // &
			    '!Tc(K) Pc(atm) omega Tsat(K) Psat(atm) dc'
			  line = trim(g(sel(i)%MW)) // '  ' // trim(g(sel(i)%Pen))
			  do j = 1, 7
			    line = trim(line) // '  ' // trim(g(sel(i)%Cp(j)))
			  enddo
			  write (ue, '(A)') trim(line) // achar(9) // '!M(g/mol) Peneloux(cm3/mol) Cp: A..G of Passut-Danner'
			enddo
			write (ue, '(A)') ''
			close (ue)
		endsubroutine export

!		Shortest decimal form of x that is read back exactly (F format between 1e-4 and 1e8, else ES)
		function g (x) result (s)
			real(pr), intent(in) :: x
			character(40) :: s
			character(12) :: fmt
			real(pr) :: y
			integer  :: d, ios
			s = '0'
			if (x == 0) return
			do d = 0, 25
			  if (abs(x) >= 1E-4_pr .and. abs(x) < 1E8_pr) then
			    write (fmt, '("(F0.", I0, ")")') d
			  else
			    write (fmt, '("(ES30.", I0, "E3)")') d
			  endif
			  write (s, fmt) x
			  s = adjustl(s)
			  read (s, *, iostat = ios) y
			  if (ios == 0 .and. y == x) exit
			enddo
		endfunction g

		subroutine write_groups_to (ue, n, gr, NGsys, name)
			integer, intent(in) :: ue, n, gr(:,:), NGsys
			character(*), intent(in) :: name
			integer :: v(2*NGsys)
			character(1024) :: line
			v = 0
			v(:2*n) = reshape(gr(:,:n), [2*n])
			write (line, '(*(I0, :, 1X))') v
			write (ue, '(A)') trim(line) // achar(9) // '!' // trim(name)
		endsubroutine write_groups_to

		subroutine add_id (id, n, ids)
			integer, intent(in)    :: id
			integer, intent(inout) :: n, ids(:)
			integer :: j
			if (any(ids(:n) == id)) return
			n = n + 1
			ids(n) = id
			do j = n, 2, -1                        ! insertion in order
			  if (ids(j-1) < ids(j)) exit
			  ids(j-1:j) = ids(j:j-1:-1)
			enddo
		endsubroutine add_id

!		Pairs (id, count) completed with zeros to the 2 NGsys integers that the reader reads per compound
		subroutine write_groups (n, g, NGsys)
			integer, intent(in) :: n, g(:,:), NGsys
			integer :: v(2*NGsys)
			v = 0
			v(:2*n) = reshape(g(:,:n), [2*n])
			write (us, '(*(I0, :, 1X))') v
		endsubroutine write_groups

	endsubroutine gca_load_db

!-------------------------------------------------------------------------------
!	Key (CAS or name) of a requested compound and a record
	logical function matches (key, rec)
		character(*), intent(in)    :: key
		type(db_record), intent(in) :: rec
		matches = .false.
		if (len_trim(key) == 0) return
		if (len_trim(rec%CAS) > 0) matches = trim(adjustl(key)) == trim(rec%CAS)
		if (.not. matches) matches = upper(adjustl(key)) == upper(rec%name)
	endfunction matches

!	Groups "id:count id:count ..." (blank, tab or ; between pairs)
	subroutine parse_groups (s, nmax, n, g, bad)
		character(*), intent(in) :: s
		integer, intent(in)      :: nmax
		integer, intent(out)     :: n, g(:,:)
		logical, intent(inout)   :: bad
		integer :: i, j, c, ios
		character(len(s)) :: w
		n = 0
		g = 0
		i = 1
		do while (i <= len_trim(s))
		  if (index(' ;' // achar(9), s(i:i)) > 0) then
		    i = i + 1
		    cycle
		  endif
		  j = i
		  do while (j <= len_trim(s))
		    if (index(' ;' // achar(9), s(j:j)) > 0) exit
		    j = j + 1
		  enddo
		  w = s(i:j-1)
		  i = j
		  c = index(w, ':')
		  if (c < 2 .or. n == nmax) then
		    bad = .true.
		    return
		  endif
		  n = n + 1
		  read (w(:c-1), *, iostat = ios) g(1,n)
		  if (ios /= 0) bad = .true.
		  read (w(c+1:), *, iostat = ios) g(2,n)
		  if (ios /= 0 .or. g(1,n) < 1 .or. g(2,n) < 1) bad = .true.
		  if (any(g(1,:n-1) == g(1,n))) bad = .true.         ! repeated group
		enddo
	endsubroutine parse_groups

!	Next line that is not empty nor a comment (without the UTF-8 mark at the start of the file)
	subroutine next_line (u, line, ios)
		integer, intent(in)       :: u
		character(*), intent(out) :: line
		integer, intent(out)      :: ios
		do
		  read (u, '(A)', iostat = ios) line
		  if (ios /= 0) return
		  if (line(1:3) == achar(239) // achar(187) // achar(191)) line = line(4:)
		  line = adjustl(line)
		  if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
		  if (verify(line, ' ,' // achar(9) // achar(13)) == 0) cycle      ! only separators
		  return
		enddo
	endsubroutine next_line

!	Fields of a line of comma-separated values (each without surrounding blanks)
	subroutine csv_split (line, nf, f)
		character(*), intent(in)  :: line
		integer, intent(out)      :: nf
		character(*), intent(out) :: f(:)
		integer   :: i, k, n
		logical   :: inq
		character :: c
		f = ''
		nf = 1; k = 0; inq = .false.
		n = len_trim(line)
		i = 1
		do while (i <= n)
		  c = line(i:i)
		  if (inq) then
		    if (c == '"') then
		      if (i < n .and. line(min(i+1, n):min(i+1, n)) == '"') then
		        call put ('"')
		        i = i + 1
		      else
		        inq = .false.
		      endif
		    else
		      call put (c)
		    endif
		  elseif (c == '"') then
		    inq = .true.
		  elseif (c == ',') then
		    if (nf == size(f)) exit
		    nf = nf + 1
		    k = 0
		  elseif (c /= achar(13)) then
		    call put (c)
		  endif
		  i = i + 1
		enddo
		do i = 1, nf
		  f(i) = adjustl(f(i))
		enddo
	contains
		subroutine put (ch)
			character, intent(in) :: ch
			k = k + 1
			if (k <= len(f)) f(nf)(k:k) = ch
		endsubroutine put
	endsubroutine csv_split

	function upper (s) result (u)
		character(*), intent(in) :: s
		character(len(s)) :: u
		integer :: i
		u = s
		do i = 1, len(s)
		  if (u(i:i) >= 'a' .and. u(i:i) <= 'z') u(i:i) = achar(iachar(u(i:i)) - 32)
		enddo
	endfunction upper

endmodule gca_database
