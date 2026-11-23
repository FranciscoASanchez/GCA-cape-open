! Copia de strlen (en GC3 la provee thermopack); solo para enlazar la GCA vieja.
integer function strlen(st)
	implicit none
	character(*) :: st
	integer      :: i
	i = len(st)
	do while (st(i:i) == ' ')
	  i = i - 1
	enddo
	strlen = i
end function strlen
