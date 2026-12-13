!===============================================================================
!  gcaeos_capi: C interface (ISO_C_BINDING) of the GCA-EoS package: model, phase properties and
!  flashes, in SI units. Prototypes in capi/gcaeos.h (the library is built in capi/).
!
!  Instances: gcaeos_create loads a model (GC3/TPF input file) and returns an opaque handle; each
!  instance holds its model, pure-solid data, options and the memories of its flashes (no global
!  state: one instance per material, unit or thread). gcaeos_destroy frees it.
!
!  Constructs beyond Fortran 90 (only in this boundary layer, see CLAUDE.md):
!    - bind(C, name = '...'): the routine is callable from C with that name; value: the argument is
!      passed by value (C semantics); arguments without value are pointers in C.
!    - type(c_ptr), c_loc, c_f_pointer: the handle is the C address of an instance allocated here
!      (allocate on a Fortran pointer); c_f_pointer turns the address back into the instance.
!    - optional in a bind(C) routine (Fortran 2018): the C caller passes NULL for an output it
!      does not want.
!    - !DEC$ ATTRIBUTES DLLEXPORT: Intel directive that exports the routine from the Windows DLL
!      (other compilers ignore it).
!  The core (models and algorithms) is called with its own units: T [K], P [bar], V [L].
!
!  Units at this interface: T [K], P [Pa], V [m3/mol], H [J/mol], S and Cp [J/(mol K)];
!  compositions in mole fractions (normalized here); molar mass [g/mol].
!  Return codes: 0 ok; > 0 the code of the algorithm (MF_* of multiphase_types, FLASH_* of
!  flash_lv); < 0 errors of this interface (GCAEOS_ERR_*).
!===============================================================================
module gcaeos_capi

	use iso_c_binding
	use thermo_models,    only: pr, NCM, thermo_model, thermo_critical, atm2bar, thermo_Ar
	use gca_tools,        only: gca_load_legacy
	use fugacity,         only: lnphi_TP
	use multiphase_types, only: NPM, KIND_SOLID, solid_data, phase_set, multiflash_options, multiflash_memory
	use multiflash,       only: flash_tp_multi
	use flash_spec,       only: flash_ph, flash_ps
	use flash_lv,         only: flash_beta, flash_lv_memory
	use ideal_gas,        only: ideal_gas_h, ideal_gas_s, ideal_gas_cp
	use enthalpy,         only: partial_entropy
	use saturation,       only: psat_pure
	use gca_database,     only: gca_load_db, db_open, db_next, db_header, db_record, DB_ERR_FILE, DB_ERR_NOT_FOUND
	implicit none

	private
	public :: gcaeos_create_db, gcaeos_export_db, gcaeos_db_list, gcaeos_has_cp
	public :: gcaeos_create, gcaeos_destroy, gcaeos_version, gcaeos_num_compounds, gcaeos_compound, gcaeos_phase_properties, &
	          gcaeos_flash_tp, gcaeos_flash_ph, gcaeos_flash_ps, gcaeos_flash_tvf, gcaeos_flash_pvf

	character(*), parameter :: VERSION_STR = '0.1.0'
	integer, parameter :: GCAEOS_ERR_HANDLE = -1        ! null handle
	integer, parameter :: GCAEOS_ERR_FILE = -2          ! input file not found or not readable
	integer, parameter :: GCAEOS_ERR_DATA = -3          ! invalid data in the input file
	integer, parameter :: GCAEOS_ERR_ARG = -4           ! invalid argument (index, composition, T, P, phase)
	integer, parameter :: GCAEOS_ERR_SPACE = -5         ! output arrays too small (more phases than max_phases)
	integer, parameter :: GCAEOS_ERR_ROOT = -6          ! the model found no volume root
	integer, parameter :: GCAEOS_ERR_NOT_FOUND = -7     ! a compound is not in the compound database

	real(pr), parameter :: R_J = 8.314462618_pr       ! J/(mol K)
	real(pr), parameter :: R_L = 0.08314472_pr        ! L bar/(mol K), that of the GCA (volume from Zph)
	real(pr), parameter :: PA_PER_BAR = 1E5_pr
	real(pr), parameter :: PA_PER_ATM = 101325._pr

!	One instance of the package
	type gcaeos_instance
	  type(thermo_model)       :: model
	  integer                  :: NC = 0
	  logical                  :: has_solid = .false.
	  logical                  :: has_Cp(NCM) = .false.    ! compound with ideal-gas Cp coefficients
	  type(solid_data)         :: sol
	  type(multiflash_options) :: op
	  type(multiflash_memory)  :: mem             ! memory of the multiphase flashes (mode 1)
	  type(flash_lv_memory)    :: mem_lv          ! memory of the vapour-fraction flashes (mode 1)
	end type gcaeos_instance

contains

!-------------------------------------------------------------------------------
!	Volume translation (Peneloux) of the reported properties: V = V_EoS + sum_i x_i c_i, with c_i the
!	constant of the input file (cm3/mol, after M; same sign convention as the Z of GC3 and TPF). With
!	constant c_i, G = G_EoS + P sum_i n_i c_i, so ln phi_i gains c_i P/(R T) (all phases alike: the
!	equilibrium does not change), H gains P sum_i x_i c_i, and S and Cp do not change. The algorithms work
!	with the untranslated EoS; the translation is applied only at this interface.
!	pen_term(i) = c_i P/(R T), dimensionless (P in Pa, T in K).
	function pen_term (inst, NC, T, P) result (cPRT)
		type(gcaeos_instance), intent(in) :: inst
		integer, intent(in)  :: NC
		real(pr), intent(in) :: T, P
		real(pr) :: cPRT(NC)
		cPRT = inst%model%gca%Pen(:NC)*1E-6_pr*P/(R_J*T)
	endfunction pen_term

!	Instance from the address given to C (null if the handle is null)
	function get_instance (handle) result (inst)
		type(c_ptr), intent(in) :: handle
		type(gcaeos_instance), pointer :: inst
		inst => null()
		if (c_associated(handle)) call c_f_pointer (handle, inst)
	endfunction get_instance

!	Null-terminated C string -> Fortran string
	function c_to_f (cs) result (fs)
		character(kind=c_char), intent(in) :: cs(*)
		character(512) :: fs
		integer :: i
		fs = ' '
		do i = 1, 512
		  if (cs(i) == c_null_char) exit
		  fs(i:i) = cs(i)
		enddo
	endfunction c_to_f

!-------------------------------------------------------------------------------
!	int gcaeos_create (const char *input_file, const char *data_dir, void **handle)
!	Loads a model from an input file in the format of GC3 (GCTHREE.DAT: first line "model NC solid",
!	the GCA data of TPF/GC3 with the refit of d_c, and the block of pure solids if solid = 1; the
!	lines of points, if any, are ignored). data_dir: directory of the group databases
!	FOR010.DAT ... FOR015.DAT, with its final separator ("" for the current directory).
	integer(c_int) function gcaeos_create (input_file, data_dir, handle) bind(C, name = 'gcaeos_create')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_create
		character(kind=c_char), intent(in) :: input_file(*), data_dir(*)
		type(c_ptr), intent(out)           :: handle
		type(gcaeos_instance), pointer :: inst
		integer  :: u, ulog, ios, imodel, NC, sf, info, NSC, ids(NCM)
		real(pr) :: aux(NCM)

		handle = c_null_ptr
		open (newunit = u, file = trim(c_to_f(input_file)), status = 'old', action = 'read', iostat = ios)
		if (ios /= 0) then
		  gcaeos_create = GCAEOS_ERR_FILE
		  return
		endif
		read (u, *, iostat = ios) imodel, NC, sf
		if (ios /= 0 .or. imodel /= 1 .or. NC < 1 .or. NC > NCM) then
		  close (u)
		  gcaeos_create = GCAEOS_ERR_DATA
		  return
		endif
		allocate (inst)
		open (newunit = ulog, status = 'scratch')
		call gca_load_legacy (inst%model, NC, u, ulog, info, trim(c_to_f(data_dir)))
		close (ulog)
		inst%NC = NC
!		Pure solids (block of GC3; units K, atm, J/mol, cm3/mol)
		inst%sol%can_form = .false.; inst%sol%Tfus = 1; inst%sol%Ptr = 0; inst%sol%dHfus = 0; inst%sol%dvfus = 0
		inst%sol%ACp = 0; inst%sol%BCp = 0
		inst%has_solid = sf > 0
		if (inst%has_solid .and. ios == 0) then
		  read (u, *, iostat = ios) NSC
		  if (ios == 0 .and. NSC >= 1 .and. NSC <= NC) then
		    read (u, *, iostat = ios) ids(:NSC)
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%Tfus(ids(:NSC)) = aux(:NSC)
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%Ptr(ids(:NSC)) = aux(:NSC)*atm2bar
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%dHfus(ids(:NSC)) = aux(:NSC)
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%dvfus(ids(:NSC)) = aux(:NSC)/1000
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%ACp(ids(:NSC)) = aux(:NSC)
		    read (u, *, iostat = ios) aux(:NSC); inst%sol%BCp(ids(:NSC)) = aux(:NSC)
		    inst%sol%can_form(ids(:NSC)) = .true.
		  endif
		endif
		close (u)
		if (info /= 0 .or. ios /= 0) then
		  deallocate (inst)
		  gcaeos_create = GCAEOS_ERR_DATA
		  return
		endif
		inst%mem%mode = 1
		inst%mem_lv%mode = 1
		inst%has_Cp(:NC) = any(inst%model%gca%CpCoef(:,:NC) /= 0, dim = 1)
		handle = c_loc(inst)
		gcaeos_create = 0
	endfunction gcaeos_create

!-------------------------------------------------------------------------------
!	int gcaeos_create_db (const char *db_file, const char *data_dir, const char *compounds,
!	                      void **handle, int *bad)
!	Loads a model with compounds of the compound database db_file (format: src/gca_database.f90).
!	compounds: CAS numbers or names separated by ";" or new lines, in the order of the model. data_dir as
!	gcaeos_create. bad (out, may be NULL): index (1..NC) of the compound that caused the error, 0 if none.
!	Return code: 0; GCAEOS_ERR_FILE (database missing, or without the required columns);
!	GCAEOS_ERR_NOT_FOUND (a compound is not in the database); GCAEOS_ERR_DATA (invalid data of a compound,
!	the group databases, more compounds or groups than allowed, or the fit of d_c to its saturation
!	point failed).
	integer(c_int) function gcaeos_create_db (db_file, data_dir, compounds, handle, bad) bind(C, name = 'gcaeos_create_db')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_create_db
		character(kind=c_char), intent(in) :: db_file(*), data_dir(*), compounds(*)
		type(c_ptr), intent(out)           :: handle
		integer(c_int), intent(out), optional :: bad
		type(gcaeos_instance), pointer :: inst
		character(64) :: keys(NCM + 1)
		integer :: NC, info, ib

		handle = c_null_ptr
		if (present(bad)) bad = 0
		call split_keys (compounds, NC, keys)
		gcaeos_create_db = GCAEOS_ERR_DATA
		if (NC > NCM) return
		gcaeos_create_db = GCAEOS_ERR_ARG
		if (NC < 1) return

		allocate (inst)
		call gca_load_db (inst%model, trim(c_to_f(db_file)), NC, keys(:NC), trim(c_to_f(data_dir)), info, ib, &
		                  inst%has_Cp(:NC))
		if (info /= 0) then
		  deallocate (inst)
		  select case (info)
		  case (DB_ERR_FILE);      gcaeos_create_db = GCAEOS_ERR_FILE
		  case (DB_ERR_NOT_FOUND); gcaeos_create_db = GCAEOS_ERR_NOT_FOUND
		  case default;            gcaeos_create_db = GCAEOS_ERR_DATA
		  end select
		  if (info > 0) ib = info                     ! the fit of d_c failed for that compound
		  if (present(bad)) bad = ib
		  return
		endif
		inst%NC = NC
		inst%has_solid = .false.
		inst%sol%can_form = .false.; inst%sol%Tfus = 1; inst%sol%Ptr = 0; inst%sol%dHfus = 0; inst%sol%dvfus = 0
		inst%sol%ACp = 0; inst%sol%BCp = 0
		inst%mem%mode = 1
		inst%mem_lv%mode = 1
		handle = c_loc(inst)
		gcaeos_create_db = 0
	endfunction gcaeos_create_db

!-------------------------------------------------------------------------------
!	int gcaeos_export_db (const char *db_file, const char *data_dir, const char *compounds,
!	                      const char *out_file, int *bad)
!	Writes the system of the compounds (as gcaeos_create_db) as an input file of GC3 that gcaeos_create
!	reads back into the same model (see gca_load_db): to edit d_c, its saturation point or the parameters
!	of the system. Return code and bad: as gcaeos_create_db; GCAEOS_ERR_FILE also if the file cannot be
!	written.
	integer(c_int) function gcaeos_export_db (db_file, data_dir, compounds, out_file, bad) bind(C, name = 'gcaeos_export_db')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_export_db
		character(kind=c_char), intent(in) :: db_file(*), data_dir(*), compounds(*), out_file(*)
		integer(c_int), intent(out), optional :: bad
		type(thermo_model), allocatable :: model
		character(64) :: keys(NCM + 1)
		integer :: NC, info, ib

		if (present(bad)) bad = 0
		call split_keys (compounds, NC, keys)
		gcaeos_export_db = GCAEOS_ERR_DATA
		if (NC > NCM) return
		gcaeos_export_db = GCAEOS_ERR_ARG
		if (NC < 1) return
		allocate (model)
		call gca_load_db (model, trim(c_to_f(db_file)), NC, keys(:NC), trim(c_to_f(data_dir)), info, ib, &
		                  export_file = trim(c_to_f(out_file)))
		gcaeos_export_db = 0
		if (info /= 0) then
		  select case (info)
		  case (DB_ERR_FILE);      gcaeos_export_db = GCAEOS_ERR_FILE
		  case (DB_ERR_NOT_FOUND); gcaeos_export_db = GCAEOS_ERR_NOT_FOUND
		  case default;            gcaeos_export_db = GCAEOS_ERR_DATA
		  end select
		  if (info > 0) ib = info
		  if (present(bad)) bad = ib
		endif
	endfunction gcaeos_export_db

!-------------------------------------------------------------------------------
!	Keys of the compounds (CAS numbers or names) of a C string: split at ";" and line ends (also of a
!	string longer than 512 characters). NC = NCM + 1 if there are more than NCM.
	subroutine split_keys (compounds, NC, keys)
		character(kind=c_char), intent(in) :: compounds(*)
		integer, intent(out)       :: NC
		character(64), intent(out) :: keys(NCM + 1)
		character :: ch
		integer   :: i, k
		NC = 1; keys = ''; k = 0; i = 1
		do
		  ch = compounds(i)
		  if (ch == c_null_char) exit
		  if (ch == ';' .or. ch == achar(10) .or. ch == achar(13)) then
		    if (len_trim(keys(NC)) > 0) then
		      if (NC == NCM + 1) return
		      NC = NC + 1
		    endif
		    k = 0
		  elseif (k < len(keys(1))) then
		    if (.not. (k == 0 .and. (ch == ' ' .or. ch == achar(9)))) then
		      k = k + 1
		      keys(NC)(k:k) = ch
		    endif
		  endif
		  i = i + 1
		enddo
		if (len_trim(keys(NC)) == 0) NC = NC - 1
	endsubroutine split_keys

!-------------------------------------------------------------------------------
!	int gcaeos_db_list (const char *db_file, char *buf, int len)
!	Compounds of the database, one line per compound: CAS <tab> name <tab> formula <tab> status, with
!	status "ok", "no Cp" (without ideal-gas Cp coefficients: the enthalpy and entropy would lack the
!	ideal-gas part) or "invalid" (missing or wrong data). The text (null-terminated) is written to buf if
!	it fits in len characters. Return code: the length needed (with the null), or GCAEOS_ERR_FILE.
	integer(c_int) function gcaeos_db_list (db_file, buf, buflen) bind(C, name = 'gcaeos_db_list')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_db_list
		character(kind=c_char), intent(in)  :: db_file(*)
		character(kind=c_char), intent(out) :: buf(*)
		integer(c_int), value :: buflen
		type(db_header) :: hdr
		type(db_record) :: rec
		character(:), allocatable :: text, s
		integer :: u, info, i, n

		call db_open (trim(c_to_f(db_file)), u, hdr, info)
		gcaeos_db_list = GCAEOS_ERR_FILE
		if (info /= 0) return
		text = ''
		do
		  call db_next (u, hdr, rec, info)
		  if (info < 0) exit
		  s = 'ok'
		  if (.not. rec%has_Cp) s = 'no Cp'
		  if (info /= 0) s = 'invalid'
		  text = text // trim(rec%CAS) // achar(9) // trim(rec%name) // achar(9) // trim(rec%formula) // achar(9) // &
		         s // achar(10)
		enddo
		close (u)
		n = len(text)
		gcaeos_db_list = n + 1
		if (buflen < n + 1) return
		do i = 1, n
		  buf(i) = text(i:i)
		enddo
		buf(n + 1) = c_null_char
	endfunction gcaeos_db_list

!-------------------------------------------------------------------------------
!	int gcaeos_has_cp (void *handle, int i): 1 if compound i (1..NC) has ideal-gas Cp coefficients, 0 if
!	not (its enthalpy and entropy lack the ideal-gas part), < 0 error.
	integer(c_int) function gcaeos_has_cp (handle, i) bind(C, name = 'gcaeos_has_cp')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_has_cp
		type(c_ptr), value :: handle
		integer(c_int), value :: i
		type(gcaeos_instance), pointer :: inst
		inst => get_instance(handle)
		gcaeos_has_cp = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		gcaeos_has_cp = GCAEOS_ERR_ARG
		if (i < 1 .or. i > inst%NC) return
		gcaeos_has_cp = merge(1, 0, inst%has_Cp(i))
	endfunction gcaeos_has_cp

!-------------------------------------------------------------------------------
!	void gcaeos_destroy (void *handle)
	subroutine gcaeos_destroy (handle) bind(C, name = 'gcaeos_destroy')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_destroy
		type(c_ptr), value :: handle
		type(gcaeos_instance), pointer :: inst
		inst => get_instance(handle)
		if (associated(inst)) deallocate (inst)
	endsubroutine gcaeos_destroy

!-------------------------------------------------------------------------------
!	int gcaeos_version (char *buf, int len): version string (null-terminated, truncated to len - 1)
	integer(c_int) function gcaeos_version (buf, len) bind(C, name = 'gcaeos_version')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_version
		character(kind=c_char), intent(out) :: buf(*)
		integer(c_int), value :: len
		call f_to_c (VERSION_STR, buf, len)
		gcaeos_version = 0
	endfunction gcaeos_version

!	Fortran string -> null-terminated C string of at most len characters (with the null)
	subroutine f_to_c (fs, cs, len)
		character(*), intent(in) :: fs
		character(kind=c_char), intent(out) :: cs(*)
		integer(c_int), intent(in) :: len
		integer :: i, n
		if (len < 1) return
		n = min(len_trim(fs), len - 1)
		do i = 1, n
		  cs(i) = fs(i:i)
		enddo
		cs(n + 1) = c_null_char
	endsubroutine f_to_c

!-------------------------------------------------------------------------------
!	int gcaeos_num_compounds (void *handle): number of compounds (< 0: error)
	integer(c_int) function gcaeos_num_compounds (handle) bind(C, name = 'gcaeos_num_compounds')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_num_compounds
		type(c_ptr), value :: handle
		type(gcaeos_instance), pointer :: inst
		inst => get_instance(handle)
		gcaeos_num_compounds = GCAEOS_ERR_HANDLE
		if (associated(inst)) gcaeos_num_compounds = inst%NC
	endfunction gcaeos_num_compounds

!-------------------------------------------------------------------------------
!	int gcaeos_compound (void *handle, int i, char *name, char *cas, int len, double *mw, double *tc,
!	                     double *pc, double *omega)
!	Compound i (1..NC): name and CAS number (null-terminated, at most len characters with the null;
!	the CAS is empty if the input does not give it after the name), molar mass
!	[g/mol], critical temperature [K] and pressure [Pa], acentric factor (those of the input file;
!	Tc is also the one of d(T) of the GCA). Outputs may be NULL.
	integer(c_int) function gcaeos_compound (handle, i, name, cas, len, mw, tc, pc, omega) bind(C, name = 'gcaeos_compound')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_compound
		type(c_ptr), value :: handle
		integer(c_int), value :: i, len
		character(kind=c_char), intent(out), optional :: name(*), cas(*)
		real(c_double), intent(out), optional :: mw, tc, pc, omega
		type(gcaeos_instance), pointer :: inst
		real(pr) :: Tcs(NCM), Pcs(NCM), oms(NCM)
		inst => get_instance(handle)
		gcaeos_compound = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		gcaeos_compound = GCAEOS_ERR_ARG
		if (i < 1 .or. i > inst%NC) return
		call thermo_critical (inst%model, inst%NC, Tcs(:inst%NC), Pcs(:inst%NC), oms(:inst%NC))
		if (present(name)) call f_to_c (inst%model%gca%cName(i), name, len)
		if (present(cas)) call f_to_c (inst%model%gca%CAS(i), cas, len)
		if (present(mw)) mw = inst%model%gca%MW(i)
		if (present(tc)) tc = Tcs(i)
!		(the input gives Pc in atm; thermo_critical converts with the atm -> bar factor of the model)
		if (present(pc)) pc = Pcs(i)/atm2bar*PA_PER_ATM
		if (present(omega)) omega = oms(i)
		gcaeos_compound = 0
	endfunction gcaeos_compound

!-------------------------------------------------------------------------------
!	int gcaeos_phase_properties (void *handle, double T, double P, const double *x, int phase,
!	    int *root, double *Zph, double *V, double *lnphi, double *dlnphi_dT, double *dlnphi_dP,
!	    double *dlnphi_dn, double *H, double *S, double *Cp)
!	Properties of a fluid phase of composition x(NC) at T [K], P [Pa]. phase: -1 vapour-like root,
!	+1 liquid-like root, 0 the root of lowest Gibbs energy. root (out): the root returned (-1, +1),
!	or the opposite of the requested one (times 2: -2, +2) if the requested root does not exist.
!	Outputs (each may be NULL): Zph; V [m3/mol]; lnphi(NC); dlnphi_dT(NC) [1/K]; dlnphi_dP(NC) [1/Pa];
!	dlnphi_dn(NC*NC): n dln phi_i/dn_j at dlnphi_dn[i + NC*j] (C indices from 0; symmetric);
!	H [J/mol] and S [J/(mol K)] (reference: the pure ideal gases at T, and P = 1 atm for S; the
!	ideal-gas enthalpy of Passut-Danner with its constant A); Cp [J/(mol K)] at constant composition
!	(analytic: ideal gas plus residual from ArT2, ArTV, ArV2).
	integer(c_int) function gcaeos_phase_properties (handle, T, P, x, phase, root, Zph, V, lnphi, dlnphi_dT, dlnphi_dP, &
	                                                 dlnphi_dn, H, S, Cp) bind(C, name = 'gcaeos_phase_properties')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_phase_properties
		type(c_ptr), value :: handle
		real(c_double), value :: T, P
		real(c_double), intent(in) :: x(*)
		integer(c_int), value :: phase
		integer(c_int), intent(out), optional :: root
		real(c_double), intent(out), optional :: Zph, V, lnphi(*), dlnphi_dT(*), dlnphi_dP(*), dlnphi_dn(*), H, S, Cp
		type(gcaeos_instance), pointer :: inst
		integer  :: NC, lab(2), IC, k, iTyp
		real(pr) :: y(NCM), Pb, Zr(2), lp(NCM), dT(NCM), dP(NCM), dn(NCM,NCM), cZ, Hgi(NCM), Sgi(NCM), sbar(NCM)
		real(pr) :: lny(NCM), pt(NCM)

		inst => get_instance(handle)
		gcaeos_phase_properties = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		NC = inst%NC
		gcaeos_phase_properties = GCAEOS_ERR_ARG
		if (.not. (T > 0 .and. P > 0) .or. phase < -1 .or. phase > 1) return
		if (any(x(:NC) < 0) .or. sum(x(:NC)) <= 0) return
		y(:NC) = x(:NC)/sum(x(:NC))
		Pb = P/PA_PER_BAR
		Zr = 0
		if (present(dlnphi_dn)) then
		  call lnphi_TP (inst%model, NC, T, Pb, y(:NC), phase, 0, Zr, lab, IC, lp(:NC), dlnphi_dT = dT(:NC), &
		                 dlnphi_dP = dP(:NC), dlnphi_dn = dn(:NC,:NC))
		else
		  call lnphi_TP (inst%model, NC, T, Pb, y(:NC), phase, 0, Zr, lab, IC, lp(:NC), dlnphi_dT = dT(:NC), dlnphi_dP = dP(:NC))
		endif
		gcaeos_phase_properties = GCAEOS_ERR_ROOT
		if (IC /= 1 .and. IC /= -1) return
!		Root returned: the requested one, or the other one (phase /= 0, IC = -1), or that of lowest G
		if (phase /= 0) then
		  k = 1 + (phase + 1)/2                      ! Zph(1) vapour-like, Zph(2) liquid-like
		  iTyp = phase
		  if (IC == -1) iTyp = -phase            ! (Z_TP returns the other root in the requested place)
		else
		  k = 1 + (IC + 1)/2
		  iTyp = IC
		endif
		cZ = Zr(k)
		if (present(root)) then
		  root = iTyp
		  if (phase /= 0 .and. IC == -1) root = 2*iTyp
		endif
!		Peneloux translation of Z, V, ln phi and its derivatives in T and P, and H (see pen_term); the
!		residual properties of the EoS (S, Cp, H through dT) are taken before it
		pt(:NC) = pen_term(inst, NC, T, P)
		if (present(Zph)) Zph = cZ + dot_product(y(:NC), pt(:NC))
		if (present(V)) V = cZ*R_L*T/Pb/1000 + dot_product(y(:NC), inst%model%gca%Pen(:NC))*1E-6_pr
		if (present(lnphi)) lnphi(:NC) = lp(:NC) + pt(:NC)
		if (present(dlnphi_dT)) dlnphi_dT(:NC) = dT(:NC) - pt(:NC)/T
		if (present(dlnphi_dP)) dlnphi_dP(:NC) = dP(:NC)/PA_PER_BAR + pt(:NC)/P
		if (present(dlnphi_dn)) dlnphi_dn(:NC*NC) = reshape(dn(:NC,:NC), [NC*NC])
		if (present(H) .or. present(Cp)) then
		  call ideal_gas_h (NC, T, inst%model%gca%MW(:NC), inst%model%gca%CpCoef(:,:NC), Hgi(:NC))
		  if (present(H)) H = dot_product(y(:NC), Hgi(:NC)) - R_J*T**2*dot_product(y(:NC), dT(:NC)) &
		                      + P*dot_product(y(:NC), inst%model%gca%Pen(:NC))*1E-6_pr
		endif
		if (present(S)) then
		  call ideal_gas_s (NC, T, inst%model%gca%MW(:NC), inst%model%gca%CpCoef(:,:NC), Sgi(:NC))
		  lny(:NC) = log(max(y(:NC), tiny(1.0_pr)))
		  call partial_entropy (NC, T, Pb, Sgi(:NC), lny(:NC), lp(:NC), dT(:NC), sbar(:NC))
		  S = 0
		  do k = 1, NC
		    if (y(k) > 0) S = S + y(k)*sbar(k)
		  enddo
		endif
		if (present(Cp)) Cp = phase_cp()
		gcaeos_phase_properties = 0

	contains

!		Molar heat capacity at constant composition: Cp^gi + Cp^R, with A^r(T, V, n) of the model at the
!		volume of the phase (n = y, 1 mol): Cv^R = -T ArT2, Cp^R = Cv^R - T (dP/dT)_V^2/(dP/dV)_T - R.
!		Evaluated in the units of the model (bar L) and expressed in units of its R (R_L), then times R_J,
!		as H^R = -R_J T^2 sum y dln phi/dT: Cp^R = dH^R/dT exactly.
		real(pr) function phase_cp ()
			real(pr) :: Vl, Ar, ArV, ArT, ArTV, ArV2, ArT2, ArV3, Arn(NCM), ArVn(NCM), ArTn(NCM), Arn2(NCM,NCM)
			real(pr) :: dPdT, dPdV, Cpgi(NCM)
			Vl = cZ*R_L*T/Pb
			call thermo_Ar (inst%model, NC, 0, 2, T, Vl, y(:NC), Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn(:NC), ArVn(:NC), &
			                ArTn(:NC), Arn2(:NC,:NC), ArV3)
			dPdT = R_L/Vl - ArTV
			dPdV = -R_L*T/Vl**2 - ArV2
			call ideal_gas_cp (NC, T, inst%model%gca%MW(:NC), inst%model%gca%CpCoef(:,:NC), Cpgi(:NC))
			phase_cp = dot_product(y(:NC), Cpgi(:NC)) + R_J*(-T*ArT2 - T*dPdT**2/dPdV - R_L)/R_L
		endfunction phase_cp


	endfunction gcaeos_phase_properties

!-------------------------------------------------------------------------------
!	Multiphase flashes. Common arguments of the result:
!	  max_phases: size of the output arrays (phases); nphases (out): number of phases;
!	  kind(max_phases) (out): -1 vapour-like, +1 liquid-like, 0 fluid (supercritical isotherm),
!	    2 pure solid (to ask gcaeos_phase_properties for a fluid phase, phase = kind: -1 and +1 give
!	    the same root, 0 the root of lowest Gibbs energy, the only one);
!	  beta(max_phases) (out): phase amounts per mol of feed;
!	  x(NC*max_phases) (out): mole fractions, phase k (from 0) at x[i + NC*k] (a pure solid: 1 for
!	    its component); Zph(max_phases) (out, may be NULL): compressibility factors (0 for solids).
!	A component absent from the feed (z_i = 0) has x_ik = 0. Return code: 0 ok, MF_* of
!	multiphase_types (1 not converged, 2 cycle limit, 3 model failure, 4 more phases than allowed,
!	5 invalid feed, 6 jump of H or S at one T), or GCAEOS_ERR_*.

!	int gcaeos_flash_tp (void *handle, double T, double P, const double *z, int max_phases,
!	                     int *nphases, int *kind, double *beta, double *x, double *Zph)
	integer(c_int) function gcaeos_flash_tp (handle, T, P, z, max_phases, nphases, kind, beta, x, Zph) &
	                                         bind(C, name = 'gcaeos_flash_tp')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_flash_tp
		type(c_ptr), value :: handle
		real(c_double), value :: T, P
		real(c_double), intent(in) :: z(*)
		integer(c_int), value :: max_phases
		integer(c_int), intent(out) :: nphases, kind(*)
		real(c_double), intent(out) :: beta(*), x(*)
		real(c_double), intent(out), optional :: Zph(*)
		type(gcaeos_instance), pointer :: inst
		type(phase_set) :: ps
		integer :: info
		nphases = 0
		inst => get_instance(handle)
		gcaeos_flash_tp = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		gcaeos_flash_tp = GCAEOS_ERR_ARG
		if (.not. (T > 0 .and. P > 0)) return
		if (inst%has_solid) then
		  call flash_tp_multi (inst%model, inst%NC, T, P/PA_PER_BAR, z(:inst%NC), ps, info, inst%op, inst%sol, mem = inst%mem)
		else
		  call flash_tp_multi (inst%model, inst%NC, T, P/PA_PER_BAR, z(:inst%NC), ps, info, inst%op, mem = inst%mem)
		endif
		gcaeos_flash_tp = put_result(inst, ps, info, T, P, max_phases, nphases, kind, beta, x, Zph)
	endfunction gcaeos_flash_tp

!	int gcaeos_flash_ph (void *handle, double P, const double *z, double H, double *T, int max_phases,
!	                     int *nphases, int *kind, double *beta, double *x, double *Zph)
!	H [J/mol of feed]; T (in: estimate, <= 0 for 300 K; out: result) [K].
	integer(c_int) function gcaeos_flash_ph (handle, P, z, H, T, max_phases, nphases, kind, beta, x, Zph) &
	                                         bind(C, name = 'gcaeos_flash_ph')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_flash_ph
		type(c_ptr), value :: handle
		real(c_double), value :: P, H
		real(c_double), intent(in) :: z(*)
		real(c_double), intent(inout) :: T
		integer(c_int), value :: max_phases
		integer(c_int), intent(out) :: nphases, kind(*)
		real(c_double), intent(out) :: beta(*), x(*)
		real(c_double), intent(out), optional :: Zph(*)
		gcaeos_flash_ph = flash_state_c('H', handle, P, z, H, T, max_phases, nphases, kind, beta, x, Zph)
	endfunction gcaeos_flash_ph

!	int gcaeos_flash_ps (void *handle, double P, const double *z, double S, double *T, int max_phases,
!	                     int *nphases, int *kind, double *beta, double *x, double *Zph)
!	S [J/(mol of feed K)]; T as gcaeos_flash_ph.
	integer(c_int) function gcaeos_flash_ps (handle, P, z, S, T, max_phases, nphases, kind, beta, x, Zph) &
	                                         bind(C, name = 'gcaeos_flash_ps')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_flash_ps
		type(c_ptr), value :: handle
		real(c_double), value :: P, S
		real(c_double), intent(in) :: z(*)
		real(c_double), intent(inout) :: T
		integer(c_int), value :: max_phases
		integer(c_int), intent(out) :: nphases, kind(*)
		real(c_double), intent(out) :: beta(*), x(*)
		real(c_double), intent(out), optional :: Zph(*)
		gcaeos_flash_ps = flash_state_c('S', handle, P, z, S, T, max_phases, nphases, kind, beta, x, Zph)
	endfunction gcaeos_flash_ps

!	(P, H) or (P, S) flash
	integer function flash_state_c (spec, handle, P, z, X, T, max_phases, nphases, kind, beta, xo, Zph)
		character, intent(in) :: spec
		type(c_ptr), intent(in) :: handle
		real(c_double), intent(in) :: P, X, z(*)
		real(c_double), intent(inout) :: T
		integer(c_int), intent(in) :: max_phases
		integer(c_int), intent(out) :: nphases, kind(*)
		real(c_double), intent(out) :: beta(*), xo(*)
		real(c_double), intent(out), optional :: Zph(*)
		type(gcaeos_instance), pointer :: inst
		type(phase_set) :: ps
		integer  :: info
		real(pr) :: Tw, HE
		nphases = 0
		inst => get_instance(handle)
		flash_state_c = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		flash_state_c = GCAEOS_ERR_ARG
		if (.not. (P > 0)) return
		Tw = T
		if (.not. (Tw > 0)) Tw = 300
		if (spec == 'H') then
!		  H of the EoS: the Peneloux term P sum_i z_i c_i does not depend on T nor on the split (see pen_term)
		  HE = X
		  if (sum(z(:inst%NC)) > 0) HE = X - P*dot_product(z(:inst%NC), inst%model%gca%Pen(:inst%NC))*1E-6_pr/sum(z(:inst%NC))
		  if (inst%has_solid) then
		    call flash_ph (inst%model, inst%NC, P/PA_PER_BAR, z(:inst%NC), HE, inst%model%gca%MW(:inst%NC), inst%model%gca%CpCoef(:,:inst%NC), &
		                   Tw, ps, info, inst%op, inst%sol, inst%mem)
		  else
		    call flash_ph (inst%model, inst%NC, P/PA_PER_BAR, z(:inst%NC), HE, inst%model%gca%MW(:inst%NC), inst%model%gca%CpCoef(:,:inst%NC), &
		                   Tw, ps, info, inst%op, mem = inst%mem)
		  endif
		else
		  if (inst%has_solid) then
		    call flash_ps (inst%model, inst%NC, P/PA_PER_BAR, z(:inst%NC), X, inst%model%gca%MW(:inst%NC), inst%model%gca%CpCoef(:,:inst%NC), &
		                   Tw, ps, info, inst%op, inst%sol, inst%mem)
		  else
		    call flash_ps (inst%model, inst%NC, P/PA_PER_BAR, z(:inst%NC), X, inst%model%gca%MW(:inst%NC), inst%model%gca%CpCoef(:,:inst%NC), &
		                   Tw, ps, info, inst%op, mem = inst%mem)
		  endif
		endif
		T = Tw
		flash_state_c = put_result(inst, ps, info, Tw, P, max_phases, nphases, kind, beta, xo, Zph)
	endfunction flash_state_c

!	Result of a multiphase flash in the arrays of the caller (Z of the fluid phases with the Peneloux
!	translation; T [K], P [Pa] of the result)
	integer function put_result (inst, ps, info, T, P, max_phases, nphases, kind, beta, x, Zph)
		type(gcaeos_instance), intent(in) :: inst
		integer, intent(in) :: info, max_phases
		type(phase_set), intent(in) :: ps
		real(pr), intent(in) :: T, P
		integer(c_int), intent(out) :: nphases, kind(*)
		real(c_double), intent(out) :: beta(*), x(*)
		real(c_double), intent(out), optional :: Zph(*)
		integer  :: k, NC
		real(pr) :: pt(NCM)
		NC = inst%NC
		pt(:NC) = pen_term(inst, NC, T, P)
		put_result = info
		nphases = 0
		if (ps%NF > max_phases) then
		  put_result = GCAEOS_ERR_SPACE
		  return
		endif
		nphases = ps%NF
		do k = 1, ps%NF
		  kind(k) = ps%kind(k)
		  beta(k) = ps%beta(k)
		  x((k-1)*NC+1:k*NC) = ps%y(:NC,k)
		  if (present(Zph)) Zph(k) = ps%Z(k) + dot_product(ps%y(:NC,k), pt(:NC))
		  if (present(Zph) .and. ps%kind(k) == KIND_SOLID) Zph(k) = 0
		enddo
	endfunction put_result

!-------------------------------------------------------------------------------
!	Vapour-fraction flashes (two phases, liquid and vapour: the flash of TPfractionFlash, without a
!	stability test; for bubble and dew points, vf = 0 and 1):
!	int gcaeos_flash_tvf (void *handle, double T, const double *z, double vf, double *P,
!	                      double *x, double *y, double *Zl, double *Zv)
!	int gcaeos_flash_pvf (void *handle, double P, const double *z, double vf, double *T,
!	                      double *x, double *y, double *Zl, double *Zv)
!	vf: vapour fraction (mol of vapour per mol of feed, 0..1); P [Pa] or T [K] (in: estimate, <= 0 for
!	none: then the estimate with the K-factors of Wilson; out: result); x(NC), y(NC) (out): liquid and
!	vapour; Zl, Zv (may be NULL). A trivial solution (x = y) is returned as not converged (1).
!	Return code: 0 ok, FLASH_* of flash_lv (1 not converged, 2 model failure, 3 initialization
!	failed, 4 T above the largest Tc), or GCAEOS_ERR_*.
	integer(c_int) function gcaeos_flash_tvf (handle, T, z, vf, P, x, y, Zl, Zv) bind(C, name = 'gcaeos_flash_tvf')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_flash_tvf
		type(c_ptr), value :: handle
		real(c_double), value :: T, vf
		real(c_double), intent(in) :: z(*)
		real(c_double), intent(inout) :: P
		real(c_double), intent(out) :: x(*), y(*)
		real(c_double), intent(out), optional :: Zl, Zv
		gcaeos_flash_tvf = flash_vf_c('T', handle, T, P, z, vf, x, y, Zl, Zv)
	endfunction gcaeos_flash_tvf

	integer(c_int) function gcaeos_flash_pvf (handle, P, z, vf, T, x, y, Zl, Zv) bind(C, name = 'gcaeos_flash_pvf')
		!DEC$ ATTRIBUTES DLLEXPORT :: gcaeos_flash_pvf
		type(c_ptr), value :: handle
		real(c_double), value :: P, vf
		real(c_double), intent(in) :: z(*)
		real(c_double), intent(inout) :: T
		real(c_double), intent(out) :: x(*), y(*)
		real(c_double), intent(out), optional :: Zl, Zv
		gcaeos_flash_pvf = flash_vf_c('P', handle, T, P, z, vf, x, y, Zl, Zv)
	endfunction gcaeos_flash_pvf

	integer function flash_vf_c (spec, handle, T, P, z, vf, x, y, Zl, Zv)
		character, intent(in) :: spec
		type(c_ptr), intent(in) :: handle
		real(c_double), intent(inout) :: T, P
		real(c_double), intent(in) :: z(*), vf
		real(c_double), intent(out) :: x(*), y(*)
		real(c_double), intent(out), optional :: Zl, Zv
		type(gcaeos_instance), pointer :: inst
		integer  :: info, NC
		real(pr) :: Tw, Pw, zn(NCM), K(NCM), Zf(2), pt(NCM)
		inst => get_instance(handle)
		flash_vf_c = GCAEOS_ERR_HANDLE
		if (.not. associated(inst)) return
		NC = inst%NC
		flash_vf_c = GCAEOS_ERR_ARG
		if (vf < 0 .or. vf > 1 .or. any(z(:NC) < 0) .or. sum(z(:NC)) <= 0) return
		zn(:NC) = z(:NC)/sum(z(:NC))
		Tw = T; Pw = P/PA_PER_BAR
!		A single component present: saturation (any vapour fraction), with psat_pure
		if (count(zn(:NC) > 0) == 1) then
		  flash_vf_c = saturation_pure(inst, NC, spec, maxloc(zn(:NC), 1), T, P, x, y, Zl, Zv)
		  return
		endif
		if (spec == 'T') then
		  if (.not. (Tw > 0)) return
		  if (.not. (Pw > 0)) Pw = wilson_estimate(inst, NC, spec, Tw, Pw, zn(:NC), vf)
		else
		  if (.not. (Pw > 0)) return
		  if (.not. (Tw > 0)) Tw = wilson_estimate(inst, NC, spec, Tw, Pw, zn(:NC), vf)
		endif
		call flash_beta (inst%model, NC, spec, Tw, Pw, zn(:NC), vf, K(:NC), x(:NC), y(:NC), Zf, info, mem = inst%mem_lv)
		T = Tw; P = Pw*PA_PER_BAR
		pt(:NC) = pen_term(inst, NC, T, P)              ! Peneloux translation of Z
		if (present(Zv)) Zv = Zf(1) + dot_product(y(:NC), pt(:NC))
		if (present(Zl)) Zl = Zf(2) + dot_product(x(:NC), pt(:NC))
!		Trivial solution (both phases with the same composition: e.g. a bubble point asked above the
!		cricondenbar of the mixture): not a solution of the vapour-fraction flash
		if (info == 0 .and. maxval(abs(log(max(K(:NC), tiny(1.0_pr)))), mask = zn(:NC) > 0) < 1E-4_pr) info = 1
		flash_vf_c = info
	endfunction flash_vf_c

!-------------------------------------------------------------------------------
!	Saturation of pure component i (the vapour-fraction flash of a feed with a single component):
!	spec = 'T': P = psat(T); spec = 'P': T with ln(psat(T)/P) = 0 by the secant method in 1/T, from
!	the estimate of T (or that of Wilson) and 1.02 times it. x = y = pure i; Z of both roots.
!	Return code: 0, or FLASH_NO_CONV (1) if psat_pure or the secant fail (e.g. above the critical
!	point of the model).
	integer function saturation_pure (inst, NC, spec, i, T, P, x, y, Zl, Zv) result (info)
		type(gcaeos_instance), intent(inout) :: inst
		integer, intent(in)   :: NC, i
		character, intent(in) :: spec
		real(c_double), intent(inout) :: T, P
		real(c_double), intent(out) :: x(*), y(*)
		real(c_double), intent(out), optional :: Zl, Zv
		real(pr) :: zi(NCM), Ps, Ta, Tb, fa, fb, Tn, Zr(2), lp(NCM)
		integer  :: inf, it, lab(2), IC
		info = 1
		zi(:NC) = 0; zi(i) = 1
		if (spec == 'T') then
		  Ps = P/PA_PER_BAR
		  if (.not. (Ps > 0)) Ps = wilson_estimate(inst, NC, 'T', T, Ps, zi(:NC), 0.0_pr)
		  call psat_pure (inst%model, NC, i, T, Ps, inf)
		  if (inf /= 0) return
		  Tb = T
		else
		  Ta = T
		  if (.not. (Ta > 0)) Ta = wilson_estimate(inst, NC, 'P', Ta, P/PA_PER_BAR, zi(:NC), 0.0_pr)
		  Tb = 1.02_pr*Ta
		  fa = ln_ratio(Ta); fb = ln_ratio(Tb)
		  do it = 1, 50
		    if (fa == huge(1.0_pr) .or. fb == huge(1.0_pr) .or. fa == fb) return
		    Tn = 1/(1/Tb - fb*(1/Tb - 1/Ta)/(fb - fa))
		    Ta = Tb; fa = fb
		    Tb = Tn
		    fb = ln_ratio(Tb)
		    if (abs(fb) < 1E-12_pr) exit
		  enddo
		  if (.not. (abs(fb) < 1E-10_pr)) return
		  Ps = P/PA_PER_BAR
		endif
		T = Tb; P = Ps*PA_PER_BAR
		x(:NC) = zi(:NC); y(:NC) = zi(:NC)
		Zr = 0
		call lnphi_TP (inst%model, NC, Tb, Ps, zi(:NC), 0, 0, Zr, lab, IC, lp(:NC))
		lp(:NC) = pen_term(inst, NC, Tb, P)           ! Peneloux translation of Z
		if (present(Zv)) Zv = Zr(1) + lp(i)
		if (present(Zl)) Zl = Zr(2) + lp(i)
		info = 0
	contains
!		ln(psat(T)/P) (huge if psat_pure fails)
		real(pr) function ln_ratio (Tx)
			real(pr), intent(in) :: Tx
			real(pr) :: Px
			integer  :: inf2
			ln_ratio = huge(1.0_pr)
			if (.not. (Tx > 0)) return
			Px = P/PA_PER_BAR
			call psat_pure (inst%model, NC, i, Tx, Px, inf2)
			if (inf2 == 0 .and. Px > 0) ln_ratio = log(Px*PA_PER_BAR/P)
		endfunction ln_ratio
	endfunction saturation_pure

!-------------------------------------------------------------------------------
!	Estimate of T (spec = 'P', P given) or P (spec = 'T', T given) [bar] of a vapour-fraction flash
!	with the K-factors of Wilson, ln K_i = ln(Pc_i/P) + 5.373 (1 + omega_i)(1 - Tc_i/T): the root of
!	the Rachford-Rice function sum_i z_i (K_i - 1)/(1 + vf (K_i - 1)) (increasing in T, decreasing
!	in P) by bisection in ln T on [50, 3000] K or ln P on [1e-6, 1e4] bar.
	real(pr) function wilson_estimate (inst, NC, spec, T, P, z, vf) result (est)
		type(gcaeos_instance), intent(in) :: inst
		integer, intent(in)   :: NC
		character, intent(in) :: spec
		real(pr), intent(in)  :: T, P, z(NC), vf
		real(pr) :: Tc(NC), Pc(NC), om(NC), lo, hi, mid
		integer  :: it
		call thermo_critical (inst%model, NC, Tc, Pc, om)
		if (spec == 'P') then
		  lo = log(50.0_pr); hi = log(3000.0_pr)
		else
		  lo = log(1E-6_pr); hi = log(1E4_pr)
		endif
		do it = 1, 60
		  mid = (lo + hi)/2
		  if ((rr(mid) > 0) .eqv. (spec == 'P')) then
		    hi = mid
		  else
		    lo = mid
		  endif
		enddo
		est = exp((lo + hi)/2)
	contains
		real(pr) function rr (lnv)
			real(pr), intent(in) :: lnv
			real(pr) :: K(NC), Tx, Px
			Tx = T; Px = P
			if (spec == 'P') then
			  Tx = exp(lnv)
			else
			  Px = exp(lnv)
			endif
			K = exp(min(log(Pc/Px) + 5.373_pr*(1 + om)*(1 - Tc/Tx), 300.0_pr))
			rr = sum(z*(K - 1)/(1 + vf*(K - 1)))
		endfunction rr
	endfunction wilson_estimate

endmodule gcaeos_capi
