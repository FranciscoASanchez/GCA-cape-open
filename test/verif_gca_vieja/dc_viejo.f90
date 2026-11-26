!-------------------------------------------------------------------------------
!  dc_viejo.f90: d_c ajustados por el PARMOL de la GCA vieja (GCA-v1.14) al leer una
!  entrada de TPfractionFlash. Imprime d_c con precisión completa.
!  Uso: ./dc_viejo.x entrada_TPF.txt
!-------------------------------------------------------------------------------
program dc_viejo
	implicit none
	integer, parameter :: NCMv = 30
	character(256) :: f
	integer  :: model, NC, NG, NGA, NST, i
	real(8)  :: DC, D, DT, HA, HB
	COMMON /MOL/ DC(NCMv), D(NCMv), DT(NCMv), HA(NCMv), HB(NCMv)
	call get_command_argument(1, f)
	open (21, file = trim(f), status = 'old'); open (23, status = 'scratch')
	read (21, *)
	read (21, *) model, NC
	read (21, *) NG, NGA
	call PARGR (NC, NG, NGA, NST, 21, 23)
	call PARMOL (NC, NG, NST, 21, 23)
	do i = 1, NC
	  write (*, '(I3, ES24.16)') i, DC(i)
	enddo
end program dc_viejo
