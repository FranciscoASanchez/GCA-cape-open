module GCAEOS_parameters

	implicit none

	integer, parameter           :: pr =8, NCM = 30, NGM = 30, NSM = 24, NGAM = 14, zz = 10_pr
	real(pr), parameter          :: Rgas = 0.08314472_pr, RGC = 82.05_pr

	integer                      :: NG, NGA, NST
	
	real(pr), dimension(NCM)     :: TC, PC, omega, Tsat, Psat
	character(10), dimension(NCM):: cName

	integer, dimension(NCM,NGM)  :: ny
	real(pr), dimension(NGM)     :: EPX, gstr, g1, g2, q, Tspl, Tstr
	real(pr), dimension(NGM,NGM) :: alpha, d2gdT2, dgdT, g, kstr, kp
	character(10), dimension(NGM):: GName

	real(pr)                     :: b_gc
	real(pr), dimension(NCM)     :: d, dc, dt, dt2, HA, HB

	integer                      :: sigma(NSM,NCM)
	real(pr), dimension(NSM)     :: Xs
	real(pr), dimension(NSM,NSM) :: d2DeldT2, dDeldT, Delta, eps_R, kappa
	character(10),dimension(NGAM):: GAName

endmodule

SUBROUTINE GCAEOS_Ar ( NC, iDer, iTemp, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3)
!       self, NC, NG, NST, n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2&
!       )
    
!-----------------------------------------------------------------------

!	iDer = 1: derivadas 1ª respecto del número de moles
!	     = 2:     "     2ª
!
!	iTemp = 1: derivadas respecto de T
!
!-----------------------------------------------------------------------
	use GCAEOS_parameters
	implicit none
!
   
	character*20 :: versGCA = '2.0'
	integer, parameter :: maxIt = 200
	real(pr), parameter ::  pi = dacos(-1.0_pr), macheps = epsilon(1.0_pr)

!
	integer, intent(in)  :: NC, iDer, iTemp
	real(pr), intent(in) :: n(NC)                        !! Moles vector [mol]
	real(pr), intent(in) :: T                           !! Temperature [K]
	real(pr), intent(in) :: V                           !! Volume [L]
!                                                         
	real(pr), intent(out) :: Ar               !! Residual Helmholtz [bat L]
	real(pr), intent(out) :: ArV              !! \(\frac{\partial A^\mathrm{R}}{\partial V}\) [bar]
	real(pr), intent(out) :: ArT              !! \(\frac{dAr}{dT}\) [bar L/K]
	real(pr), intent(out) :: Artv             !! \left(\ \frac{\partial^2\ A^{\mathrm{R}}}{\partial\ V\ \partial\ T}\ \right)_{\bf{n}} [bar/K]
	real(pr), intent(out) :: ArV2             !! \(\frac{d^2A^\mathrm{R}}{\partial V^2}\)
	real(pr), intent(out) :: ArV3             !! \(\frac{d^2A^\mathrm{R}}{\partial V^2}\)
	real(pr), intent(out) :: ArT2             !! \(\frac{d^2A^\mathrm{R}}{\partial T^2}\)
	real(pr), intent(out) :: Arn(NC)          !! \(\frac{\partial A^\mathrm{R}}{\partial n_i}\)
	real(pr), intent(out) :: ArVn(NC)         !! \(\frac{\partial^2 A^\mathrm{R}}{\partial V \partial n_i}\)
	real(pr), intent(out) :: ArTn(NC)         !! \(\frac{\partial^2 A^\mathrm{R}}{\partial T \partial n_i}\)
	real(pr), intent(out) :: Arn2(NC,NC)      !! \(\frac{\partial^2 A^\mathrm{R}}{\partial n_i \partial n_j}\)
      
!	Internal variables
	integer                      :: i, in, j, k, NC1
	real(pr)                     :: dFV, dFVdV, dFV3, DFDNI, dHEL, dPdni, dPdT, dPdV, F, ntot, rho, RT, RG_ratio, V2, V3, V4, Vgc
	real(pr), dimension(NC)      :: dPdn, dFdn, MS, DFDNT
	real(pr), dimension(NC,NC)   :: dFdnn

!	Internal variables used exclusively by the attractive term
	real(pr)                     :: argu, aa, AAH, ajk, akj, alf, Arn2_att(NC,NC), ArTV_att, arg, D2, d2AdT2a, D2ARG, d2Q, d2tau, D3, D4, D5, D6, D7, dAdTa, daKJ, darg, daT, dCrt, ddel, delI, delIK, dFdTa, dFV2att, dFV3att, dFVatt, dH2T, dH4T, dH5T, DH6T, dnom, dP, dPdTat, DQ_p, Fatt, H2, H2_p, H2H4, H2H8, H3H5, H3ij, H3kj, H4, H5, H6, H7ij, H7H6, H7kj, H8, H8ij, H9ij, H9kj, H10ij, H10kj, H11, H12, H20, H21, H30, H30TT, H31, H31TT, H32, H33, H34, H35, H36, Hder, HEL, HEL2, HEL2k, HEL3K, HEL4k, HEL5k, HEL6k, HEL7K, HEL9, HEL10, HEL11k, HEL12k, HEL13k, HEL14k, HELP, HELP1, HELPi, HELPi1, HELPi2, HELPT, qt, PSij, PSik, PTij, PSkj, tau, tet, thetaA, thetaE, thetaU, xMSi, xMSk, xSum
	real(pr), dimension(NG)      :: dH2dT, dH4dT, dH5dT, dH6dT, HELP2, HELP4, HELP5, HELP6, HELP11, HELP12, HELP13, HELP14, nyT, theta
	real(pr), dimension(NC,NG)   :: dH3dT, dH7dT, HELP8, PS
	real(pr), dimension(NG,NG)   :: Aat_jk, DeltaAat_jk, E, HELP3, HELP7, HELP9, HELP10

!	Internal variables used exclusively by the association term
	integer, dimension(NST)      :: pivot_vector
	real(pr)                     :: ArTV_assoc = 0, aux_d2fn = 0, d2AdT2as = 0, d2FasdT2 = 0, dAdTassoc = 0, dFasdT = 0, dFVas = 0, dFVVas = 0, dFV3as = 0, dPdTas = 0, dFdnas = 0, DFDNTAS = 0, dPdnas = 0, Fas = 0, Sum_S
	real(pr), dimension(NST)     :: aux, d2Fassoc_dsdT, dXs_dT, dXs_dV, d2Xs_dV2, sm, sm_Xs
	real(pr), dimension(NST,NC)  :: dXs_dn
	real(pr), dimension(NST,NST) :: dXs_ds, H
	
!	Internal variables used exclusively by the free-volume term	

	real(pr)                     :: d2Fdn2_fv, d2AdT2fv, d2FfvdT2, D2YDT2, dAdTfv, dFV2fv, dFV3fv, dFVr, delDT, dia, diaT, diav, dla, dFdnr, dFdTr, dFfvdT, dl1, dl1ik, dl1Tn, dl2, dl2ik, dl2Tn, dl3, dl3ik, dl3Tn, dlam1k, dlam2k, dlam3k, dPrep, dPdTr, dYdni, dYdnk, dYdT, dYdTni, dYdV, dYdV3, dYdVT, dYdVV, dYik, Ffv, FfvTT(5), G_Y, Gp_Y, Gpp_Y, lambda1, lambda2, lambda3, ln_Y, Prep, R0, R1, R2, R3, R4, R5, R6, R20, R21, R25, R30, R30T, R31, R31T, R33, R34, T2LAM1, T2LAM2, T2LAM3, Tlam1, Tlam1I, Tlam2, Tlam2I, Tlam3, Tlam3I, Y, Y2, Y3, xDT
	real(pr),dimension(NC)       :: dlam1, dlamT1, dlam2, dlamT2, dlam3, dlamT3, dYdn, dYdTn, dYVdn
	



	RG_ratio = RGAS/RGC                                 ! [bar*L/(atm*cm3)]
	VGC = 1000*V                                        ! [cm3]
!	Total number of moles:
	Ntot = sum(n(:NC))
	V2 = Vgc*Vgc                                        ! [cm6]
	V3 = Vgc*V2                                         ! [cm9]
	rho = NTOT / VGC                                    ! [mol/cm3]
	RT = T*Rgc                                          ! [atm cm3/mol]
	dPdV = 0; dPdT = 0; dPdn = 0; dPdTat = 0
	ArTn = 0; ArT2 = 0
!
	NyT(:NG) = matmul(n(:NC),dfloat(ny(:NC,:NG)))       !ñ_j = \sum_{i=1}^{NC} {n_i \nu_{ji}}
!	total number of surface area moles:
	qT = dot_product(NyT(:NG),q(:NG))                   !\tilde q
!	Surface fraccion of each group
	theta(:NG) = q(:NG)/qT*NyT(:NG)
!
!	Association contribution
	Xs(:NST) = 1; dXs_dV(:NST) = 0;  dXs_dT(:NST) = 0; dXs_ds(:NST,:NST) = 0;
	sm_Xs(:NST) = 0; sm(:NST) = 0
	if (NST > 0) then

	  sm(:NST) = matmul(dfloat(sigma(:NST,:NC)),n(:NC))
!	  Initialize non-bonded fraction with 3 direct substitution steps
	  do i = 1, 3
	    do j = 1, NST

	      aux(j) = 1_pr/(1 + sum(sm(:NST)*Xs(:NST)*Delta(:NST,j)/Vgc) )

	    enddo
	    Xs(:NST) = aux(:NST)
	  enddo
!
	endif
! 	Total number of moles of association sites:
	Sum_S = sum(sm(:NST))
!
!     Free-volume contribution:
	lambda1 = 0; lambda2 = 0; lambda3 = 0
	DO 3 I=1,NC

	  DIA = D(I)
	  DLA = n(I)*DIA
	  lambda1 = lambda1+DLA                             !\lambda_1
	  DLA = DLA*DIA                                     
	  lambda2 = lambda2+DLA                             !\lambda_2
	  lambda3 = lambda3+DLA*DIA                         !\lambda_3

3	enddo
!
!-----------------------------------------------------------------------
!
!	Attractive contribution
	
	DNOM = QT/RT/Vgc
	DFVatt = 0; dFV2att = 0; dFV3att = 0
	dFVas = 0; dFVVas = 0; dFV3as = 0
	DO 35 K=1,NG
	                                                    !According to the Skjold-Jørgensen paper, these are some of the variables:
	  HEL2K  = 0                                        !H2_k = \sum_{j=1}^{NG} {\theta_j \tau_{jk}  \frac{\tilde q g_{jk}\rho}{TR} }
	  HEL4K  = 0                                        !H4_k = \sum_j^{NG} {\theta_j \tau_{jk} }
	  HEL5K  = 0                                        !H5_k = \frac{1}{H4_k} \frac{\partial H2_k}{\partial V} = \sum_{j=1}^{NG} {\theta_j \tau_{jk} \left( \frac{\tilde q  g_{jk}\rho}{TR} \right) \left(\frac{\alpha_{jk}\tilde q \Delta g_{jk}\rho}{TR}  \right)  }
	  HEL6K  = 0                                        !H6_k = \frac{1}{H4_k} \frac{\partial H4_k}{\partial V}
	  HEL11K = 0
	  HEL12K = 0
!	  New moments for 3rd derivative of F^{\mathrm{att}}:
	  HEL13k = 0
	  HEL14k = 0
	  DO 5 J = 1, NG

	    AAH = g(J,K)*DNOM                               !g_{jk} \frac{Qt}{VRT} = - \frac{A^\mathrm{att}_{j,k}}{RT}
	    ARGU = alpha(J,K)*(g(J,K) - g(k,k))*DNOM        !\alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT}
	    Aat_jk(J,K)=AAH
	    DeltaAat_jk(j,k) = argu
	    E(J,K)=DEXP(ARGU)                               !\tau_{jk}
	    IF (theta(J) >= macheps) then

	      thetaE = theta(J)*E(J,K)                      !\theta_j \tau_{jk}
	      HEL4K = HEL4K + thetaE
	      thetaA = thetaE*AAH                           !\theta_j \tau_{jk} g_{jk} \frac{\tilde q}{VRT}
	      HEL2K = HEL2K + thetaA
	      thetaA = thetaA*ARGU
	      HEL5K = HEL5K + thetaA
	      thetaA = thetaA*ARGU
	      HEL11K = HEL11K + thetaA
	      thetaE = thetaE*ARGU                          !\theta_j \tau_{jk} \alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT}
	      HEL6K = HEL6K + thetaE                        !
	      thetaE = thetaE*ARGU                          !\theta_j \tau_{jk} * \left( \alpha_{jk} \Delta g_{jk} \frac{\tilde q}{VRT} \right)^2
	      HEL12K = HEL12K + thetaE

	      thetaE = thetaE * ARGU
	      HEL14K = HEL14K + thetaE  ! H14
	      thetaA = thetaA * ARGU
	      HEL13K = HEL13K + thetaA  ! H13
	      
	    endif

5	  enddo
	  HEL2K = HEL2K/HEL4K
	  HEL5K = HEL5K/HEL4K
	  HEL6K = HEL6K/HEL4K
	  HEL11K = HEL11K/HEL4K
	  HEL12K = HEL12K/HEL4K
	  HEL13K = HEL13K/HEL4K
 	  HEL14K = HEL14K/HEL4K
	  IF (NYT(K) >= macheps) then

	    dFVatt = dFVatt + NyT(K)*Q(K)*(HEL2K + HEL5K - HEL2K*HEL6K) ! mean + variance
	    dFV2att = dFV2att - (zz/2)*NYT(K)*Q(K)*((2*HEL2K*HEL6K**2 - HEL2K*(HEL12K + 2*HEL6K) - 2*HEL5K*HEL6K) + HEL11K + 2*HEL5K)/V2
	    dFV3att = dFV3att + (zz/2)*NYT(K)*Q(K)*( (HEL13K + 3*HEL11K + 6*HEL5K) - 3*HEL11K*HEL6K - HEL2K*(HEL14K + 3*HEL12K + 6*HEL6K)  &
	                                           + 6*HEL2K*HEL6K*HEL12K + 6*HEL2K*HEL6K**2 - 6*HEL2K*HEL6K**3 - 3*HEL12K*HEL5K         &
	                                           - 6*HEL5K*HEL6K + 6*HEL5K*HEL6K**2 )/V3
	    
	  endif
	  HELP2(K) = HEL2K                                  ! H2K/H4K
	  HELP4(K) = HEL4K                                  ! H4K
	  HELP5(K) = HEL5K                                  ! H5K/H4K
	  HELP6(K) = HEL6K                                  ! H6K/H4K
	  HELP11(K)= HEL11K
	  HELP12(K)= HEL12K
	  HELP13(k) = HEL13k
	  HELP14(k) = HEL14k
	  
35	enddo
!
!	DFV and DFVDV are the first and second derivatives of Ar/RT with respect to volume
!
	dFVatt = (zz/2)*dFVatt/Vgc                          ! \frac{\partial F^\mathrm{att}}{\partial V}
	dFV2att = dFV2att - 2*dFVatt/Vgc                    ! \frac{\partial^2 F^\mathrm{att}}{\partial V^2}
	dFV3att = dFV3att - 3*dFV2att/Vgc !-2*dFVatt/V2  ! \frac{\partial^3 F^\mathrm{att}}{\partial V^3}
!                                                         
!	Free-volume contribution                            
	b_gc = PI*lambda3/6                                 ! net co-volume, B = \frac{ nb^{\mathrm{vdw}} }{ 4 } [cm3]
	Y = 1_pr/(1 - b_gc/Vgc)
	Y2 = Y*Y
	Y3 = Y2*Y
	dYdV3 = Y / Vgc
	DYDV = -Y2*b_gc/V2                                  ! \frac{\partial Y}{\partial V}
! 	DYDVV = 2*DYDV**2/Y - 2*DYDV/Vgc                    ! \frac{\partial^2 Y}{\partial V^2}
	DYDVV = 2*Y3* b_gc / V3
!	dYdV3 = -6 * Y3*Y * b_gc / V3/Vgc                   ! \frac{\partial^3 Y}{\partial V^3}
	dYdV3 = -6 * dYdV3**4 * b_gc
!
!	DFVR is the repulsive contribution of DFV
	R1 = 3*lambda1*lambda2/lambda3
	R2 = lambda2**3/lambda3**2
	R6 = 2*Y - 1 - 1_pr/Y
	G_Y = (R1 + R2*R6 + ntot/Y)                         ! G(Y) = 3\frac{\lambda_1 \lambda_2}{\lambda_3} +  \frac{\lambda_2^3}{\lambda_3^2} (2Y - 1 - \frac{1}{Y}) + \frac{n_{\mathrm{tot}}}{Y}
	dFVR = G_Y*DYDV                                     ! \frac{\partial F^{\mathrm{fv}}}{\partial V}
! 	                                                    
	Prep = -RT*DFVR	                                    ! P^{\mathrm{fv}} = - RT \frac{ \partial F^{\mathrm{fv}} }{\partial V} [atm]
                                                          
!	Here the responsive contribution is added:         
	DFV = DFVatt + DFVR                                 ! \frac{\partial F^{\mathrm{att+rep}}}{\partial V}
	R33 = 2 + 1_pr/Y2
	Gp_Y = R2*R33 - ntot/Y2                             ! G'(Y)
	dFV2fv = DFVR*DYDVV/DYDV + Gp_Y*DYDV**2             ! \frac{\partial^2 F^{\mathrm{fv}}}{\partial V^2}
	Gpp_Y  = 2*(ntot - R2) / Y3                         ! G"(Y)
	dFV3fv = Gpp_Y * DYDV**3 + 3*Gp_Y*DYDV*DYDVV + G_Y*dYdV3  ! \frac{\partial^3 F^{\mathrm{fv}}}{\partial V^3}

	DFVDV = dFV2att + dFV2fv                            ! \frac{\partial^2 F^\mathrm{att+rep}}{\partial V^2}
	dFV3 = dFV3fv + dFV3att                             ! \frac{\partial^3 F^\mathrm{att+rep}}{\partial V^3}
!
!	Association contribution
	if (NST > 0) then
!
!	  General case for NST sites with any associating scheme:

!	  Calling general calculation of Xs
	  call OptiNewton (maxIt, NST, sm(:NST), Delta(:NST,:NST), 1_pr/Vgc, Xs(:NST), H(:NST,:NST), pivot_vector, in)
!
!	  Number of moles of non-bonded sites
	  sm_Xs(:NST) = sm(:NST)*Xs(:NST)
	    
!	  Vector -dg/dv provisionally stored in dXs_dV:
	  dXs_dV(:NST) = -sm(:NST)*matmul( Delta(:NST,:NST), sm_Xs(:NST) )/V2
	  call LUBksb (H(:NST,:NST), NST, NST, pivot_vector, dXs_dV(:NST))

	  do i = 1, NST
        
!       Vector -h provisionally stored in d2Xs_dV2 
	    d2Xs_dV2(i) = sm(i)*sum(    sm_Xs(:NST)*( 2*Delta(:NST,i)/V2 ) + 2*sm(:NST)*dXs_dV(:NST)*( - Delta(:NST,i)/Vgc)    )/Vgc  &

	                   - 2*sm(i)*dXs_dV(i)**2/Xs(i)**3

	  enddo
	  call LUBksb (H(:NST,:NST), NST, NST, pivot_vector, d2Xs_dV2(:NST)) 


!	  Association contribution to d(Ar/RT)/dV y d2(Ar/RT)/dV2:
	  dFVas = (Sum_S - sum(sm_Xs(:NST)))/Vgc/2
	  dFVVas = -(dFVas + dot_product(sm(:NST), dXs_dV(:NST))/2)/Vgc
	  dFV3as = -2*dFVVas/Vgc - sum( sm(:NST)*d2Xs_dV2(:NST)   )/Vgc/2
!
	endif
!	write (2, '(6(G, A))') dFV2att, "	", dFV2fv, "	", dFV3fv, "	", dFV3att, "	", dFVVas, "	", dFV3as
!
!	Agregado de la contribución asociativa
	dFV = dFV + dFVas                                   ! \frac{\partial F}{\partial V}
	dFVdV = dFVdV + dFVVas                              ! \frac{\partial^2 F}{\partial V^2}
	dFV3 = dFV3 + dFV3as
!-------------------------------------------------------------------------------------
!
!	Energía residual de Helmholtz:
!	Contribución atractiva
	Fatt = -(ZZ/2)*sum(NYT(:NG)*Q(:NG)*HELP2(:NG)) ! F^{\mathrm{att}}
!	
!	Contribución asociativa
	if (NST > 0) then
	  
	  Fas = dot_product(sm(:NST), dlog(Xs(:NST))) + (Sum_S - sum(sm_Xs(:NST)))/2 ! F^{\mathrm{assoc}}
	
	endif
!	
!	Contribución repulsiva
	ln_Y = dlog(Y)
	R4 = Y2 - Y - ln_Y
	R34 = Y - 1
	if (R34 <= macheps) then

! 	  By def., Y > 1 at any pressure bc v > b. However, Y - 1 may be <= 0 due to round off.
!       The following expression is a 1st order Taylor expansion of Y - 1 that's allways > 0:
	  R34 = b_gc*Y/Vgc

	endif
	Ffv = R1*R34 + R2*R4 + nTOT*ln_Y                    ! F^{\mathrm{fv}}
	F = Ffv + Fatt + Fas                                ! [mol]
                                                          
	Ar = RT*F * RG_ratio                                ! [bar L]
	ArV = RT*DFV*1000 * RG_ratio                        ! [bar]
	ArV2 = RT*DFVDV*1000000 * RG_ratio                  ! [bar/L]
	ArV3 = RT*dFV3*1E9_pr * RG_ratio                    ! [bar/L^2]
!
!
!
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!---------------------------------------------------------------------------------------------
!	Derivatives with respect to T, n, and cross with also V
!
	DO 22 I=1,NC

	  XSUM=0
	  DO 2 K=1,NG

	    PS(I,K)=0                                       ! PS_{ik} = \nu_{ik} q_k    
	    if (NY(I,K) /= 0) then

	      PS(I,K)=DFLOAT(NY(I,K))*Q(K) 	
	      XSUM=XSUM+PS(I,K)

	    endif

2	   enddo
	   MS(I)=XSUM                                       ! MS_i = \sum_{k=1}^{NG}{\nu_{ki} q_k} 

22	enddo
!
!
!     Auxiliary variables for calculating ln(coef.fug.)i and its derivatives
!	with respect to T, P and number of moles of compound j
!
!     Attractive contribution
	DO 6 I=1,NC

	  XMSI=MS(I)
	  DO 61 K=1,NG

	    HEL3K = 0; HEL7K = 0; HEL9 = 0; HEL10 = 0
	    DO 23 J=1,NG

	      if (ny(i,j) > 0) then

	        TAU=E(J,K)
	        AJK=Aat_jk(J,K)                             !g_{jk}*DNOM          
	        PSIJ=PS(I,J)*TAU
	        HEL7K=HEL7K+PSIJ                            !H7ik
	        PTIJ=PSIJ*DeltaAat_jk(j,k)                  ! DLOG(TAU)
	        PSIJ=PSIJ*AJK
	        HEL3K=HEL3K+PSIJ                            !H3ik
	        HEL10=HEL10+PTIJ
	        HEL9=HEL9+PTIJ*AJK

	      endif
!
23	    enddo
	    H4=HELP4(K)
	    HEL3K=HEL3K/H4
	    HEL7K=HEL7K/H4
	    HEL9=HEL9/H4
	    HEL10=HEL10/H4
	    HELP3(I,K)=HEL3K                                !H3ik/H4k
	    HELP7(I,K)=HEL7K                                !H7ik/H4k
	    HELP9(I,K)=HEL9
	    HELP10(I,K)=HEL10
	    HELP8(I,K)=HEL7K-XMSI*(1-HELP6(K))

61	  enddo

6	enddo
!
	if (iTemp > 0) then
!
!	  Derivatives of the attractive term with respect to T
	  DADTA = 0; DH3DT(:NC,:NG)=0; DH7DT(:NC,:NG)=0; DHEL=0
	  d2AdT2a = 0;  
	  DO 300 J=1,NG

	    H30=0; H31=0; H32=0; H33=0; H34=0; H35=0; H36=0
	    H30TT = 0; H31TT = 0                           ! Moments for Y" and N" (denominator and numerator 2nd derivatives)
	    AA = g(J,J)
	    DAT = dgdT(J,J)                                !\frac{\operator{d}g_{jj}}{\operator{d}T}
	    DO 301 K=1,NG

	      TAU=E(K,J)
	      TET=theta(K)
	      DAKJ=dgdT(K,J)                               !\frac{\operator{d}g_{kj}}{\operator{d}T} 
	      ARG=DeltaAat_jk(k,j) !=DLOG(TAU)
	      AKJ=g(K,J)
	      DDEL=DAKJ-DAT
	      DARG=0                                       !\frac{\partial (\alpha \Delta \tilde a )_{kj}}{\partial T}  = \frac{\tau'_{kj}}{\tau_{kj~}}
		D2ARG = 0                                    !\frac{\partial^2 (\alpha \Delta \tilde a )_{kj}}{\partial T^2}
	      DCRT=DABS(AKJ-AA)
	      ALF=alpha(K,J)
	      if (DCRT > 1.E-2_pr) then

	        DARG=ARG*(DDEL/(AKJ-AA)-1_pr/T)
	        ! Delta_g'' = g_kj'' - g_jj'' ; DDEL = g_kj' - g_jj'
	        if (itemp > 1) D2ARG = ALF * DNOM * ( (d2gdT2(K,J) - d2gdT2(J,J)) - 2*DDEL/T + 2*(AKJ-AA)/T**2 )

	      endif
	      thetaU=TAU*TET
	      HELPI=TAU*DARG                               !HELPi = \tau'_{kj}
	      HELP=thetaU*DARG                             !HELP = \theta_k \tau'_{kj}
	      H30=H30+HELP                                 !H30_j = H4_{T,j}
	      HELPI1=HELPI*AKJ*DNOM
	      HELP1=HELP*AKJ*DNOM                          !HELP1 = \theta_k \tau'_{kj} g_{kj} {\tilde q}/V  ; DNOM contains also 1/(RT), but it's treated as constant.
	      H31=H31+HELP1                                !H31 = H2a_{T,j}
	      H32=H32+HELP*ARG
	      H33=H33+HELP1*ARG
	      HEL2=thetaU*DAKJ*DNOM                        !HEL2 = \theta_k \tau_{kj} g'_{kj} {\tilde q}/V
	      HELPI2=TAU*DAKJ*DNOM
	      H34=H34+HEL2                                 !H34 = H2b_{T,j}
	      H35=H35+HEL2*ARG
	      H36=H36+thetaU*DDEL*ALF*DNOM

	      ! \tau" = \tau  (ARG" + ARG'^2)
	      D2TAU = DARG**2 + D2ARG                           !\frac{\tau"}{\tau}
	      ! --- 2nd order moments ---	
	      H30TT = H30TT + thetaU * D2TAU                    ! H30_{TT,j} = \sum_k { \theta_k \tau"_{kj} } = H4_{T2,j}
	      

	      !  (\tau g)" = \tau" g + 2 \tau' g' + \tau g"
	      H31TT = H31TT + thetaU * (D2TAU * AKJ + 2*DARG * DAKJ + d2gdT2(K,J))*dnom  ! H31TT = \sum_k { \theta_k * (\tau_{kj} g_{kj})" {\tilde q}/V }

	      DO 302 I=1,NC

	        if (ny(i,k) /= 0) then

	          PSIK=PS(I,K)
	          DH3DT(I,J)=DH3DT(I,J)+HELPI1*PSIK+HELPI2*PSIK  !d(H3ij/H4j)/dT
	          DH7DT(I,J)=DH7DT(I,J)+HELPI*PSIK               !d(H7ij/H4j)/dT

	        endif

302	      enddo

301	    enddo
	    H2=HELP2(J)                                    
	    H4=HELP4(J)                                    !Denominator
	    H5=HELP5(J)
	    DH2T=(H31+H34)/H4                              !\frac{H2_{T,j}}{H4_j}
	    DH4T=H30/H4
	    DH5T=(H33+H35+H31)/H4
	    H6=HELP6(J)
	    DH6T=-H6/T+(H32+H36)/H4
	    DH2DT(J)=DH2T                                  !\frac{H2_{T,j}}{H4_j}
	    DH4DT(J)=DH4T                                  !\frac{H4_{T,j}}{H4_j}
	    DH5DT(J)=DH5T                                  !d(H5j/H4j)/dT
	    DH6DT(J)=DH6T                                  !d(H6j/H4j)/dT

! 	    For (dA/dT)att
	    DADTA = DADTA + NYT(J)*Q(J)*(DH2T - DH4T*H2)   !\sum_j { ñ_j q_j \left( \frac{H2_{T,j}}{H4_j} - \frac{H2_j H4_{T,j}}{H4_j^2} \right) }
!
!	    (dP/dT)att = -RT*(d2(F)att/dVdT) - R*(d(F)att/dV)
	    HEL = DH5T + DH2T - DH2T*H6 - H2*DH6T - (H5+H2 - 2*H2*H6)*DH4T
	    DHEL = DHEL + HEL*NYT(J)*Q(J)    !- 2*V/(ZZ*RT)*(dP/dT)att
	    if (itemp > 1) then

	      H2_p = H2/dnom                                 !Pure numerator: \sum_k {\theta_k \tau_{kj} g_{kj}}, because H2 includes ({\tilde q}/VRT)
	      ! Derivada primera del cociente (N*/Y)'
	      ! DH2T already includes (N/Y)' + (N/Y)/T bc of DNOM,
	      ! hence, we calculate tue "pure" in order to simplify:
! 	      DQ_p = (H31 + H34)/H4/DNOM - (H2_p/H4)*DH4T
! 	      DQ_p = DH2T - (H2/H4)*DH4T

	      ! Derivada segunda del cociente (N*/Y)''
	      ! Q'' = (N''/Y) - (N/Y)(Y''/Y) - 2*(Y'/Y)*Q'
! 	      D2Q = (H31TT/H4) - (H2/H4)*(H30TT/H4) - 2*DH4T * DQ_p
	      d2Q = H31TT/H4 - 2*DH2T*DH4T - H2*H30TT/H4 + 2*H2*DH4T**2 !/H4

	      d2AdT2a = d2AdT2a + NYT(J)*Q(J)*D2Q
	    
	    endif


300	  enddo
	  dAdTa  = -(ZZ/2)*RT*dAdTa                        ! \frac{\partial A^{\mathrm{att}}}{\partial T}  [atm L/K]
	  dPdTat = -(ZZ/2)*RT/Vgc*DHEL                     ! \frac{\partial P^{\mathrm{att}}}{\partial T}  [atm/K]
	  ArTV_att = -dPdTat                               ! \frac{\partial^2 A^{\mathrm{att}}}{\partial T \partial V}  [atm L/K]
	  if (itemp > 1) d2AdT2a = -(ZZ/2)*RT*d2AdT2a ! \frac{\partial^2 A^{\mathrm{att}}}{\partial T^2}  [atm L/K2]
! 	  write (2, *) Fatt*RT, "	", dAdTa, "	", d2AdT2a
!
!--------------------------------------------------------------------------

	endif
	dXs_dn(:NST,:NC) = 0
	dPdTas = 0
306	if (NST > 0) then

!	  Contribución asociativa a d(Ar/RT)/dV y d2(Ar/RT)/dV2
	  if (iDer == 2 .OR. iTemp >= 1) then
!
!  	    Calculation of the number of associating site moles derivatives of the non-bonded fraction. This is required for the
!  	    calculation of d2[ln(phi_k)]/[dni dnj], and for d[ln(phi_k)]/dT and dP
	    do i = 1, NST
	
	      if (sm(i) >= macheps) dXs_ds(i,:NST) = -sm(i)*Xs(:NST)*Delta(i,:NST)/Vgc/nTot
	      dXs_ds(i,i) = dXs_ds(i,i) + (1_pr/Xs(i) - 1 - dot_product( sm_Xs(:NST), Delta(i,:NST) )/Vgc)/nTot

	    enddo
!
	    do i = 1,NST

	      dXs_ds(:NST,i) = -dXs_ds(:NST,i)
	      call LUBksb (H(:NST,:NST), NST, NST, pivot_vector(:NST), dXs_ds(:NST,i))

	    enddo
	    
	    dXs_dn(:NST,:NC) = matmul(dXs_ds(:NST,:NST),dfloat(sigma(:NST,:NC)))
	    dFasdT = 0
	    if (iTemp > 0) then
!
!	      Calculation of the temperature derivative of the Helmholtz free energy:
	      aux(:NST) = matmul( dDeldT(:NST,:NST), sm_Xs(:NST) )/Vgc
! 	      d(Ar/RT)assoc/dT
	      dFasdT = -dot_product( aux(:NST),sm_Xs(:NST) )/2
! 	      (dAr/dT)assoc
	      dAdTassoc = RT*dFasdT + Rgc*Fas

	      if (itemp > 1) then

!	        Vector -dg/dT provisionally stored in dXs_dT:
		  dXs_dT(:NST) = sm(:NST)*aux(:NST)
	        call LUBksb (H(:NST,:NST), NST, NST, pivot_vector, dXs_dT(:NST))
	        aux(:NST) = 2*matmul( dDeldT(:NST,:NST), sm(:NST)*dXs_dT(:NST) ) + matmul( d2DeldT2(:NST,:NST), sm_Xs(:NST) )
	        d2FasdT2 = -dot_product( aux(:NST),sm_Xs(:NST) )/Vgc/2
	        d2AdT2as = 2*Rgc*dFasdT + RT*d2FasdT2
! 	        write (2, *) Fas*RT, "	", dAdTassoc, "	", d2AdT2as

	      endif

!	      (dP/dT)Vn = -(d2A/dTdV)n
!	      (d2A/dTdV)n = RT (d2(A/RT)/dTdV)n + R (d(A/RT)/dV)Tn
!	      dFVasoc = d(Aasoc/(nRT))/dv = d(Aasoc/RT)/dV
	      dPdTas = - Rgc*dFVas
	      do i = 1, NST  
! 
	        dPdTas = dPdTas + RT*sm_Xs(i)*SUM( sm_Xs(:NST)*dDeldT(i,:NST)*(dXs_dV(:NST)/Xs(:NST) - 1_pr/Vgc/2) )/Vgc
	     
	      enddo
	      ArTV_assoc = -dPdTas
	      do k = 1, NST

	        aux(:NST) = sm(:NST)*dXs_ds(:NST,k)
	        aux(:NST) = matmul( dDeldT(:NST,:NST), aux(:NST) )
	        d2Fassoc_dsdT(k) = dot_product( sm_Xs(:NST), aux(:NST) )
	        d2Fassoc_dsdT(k) = -(d2Fassoc_dsdT(k) + Xs(k)*dot_product( sm_Xs(:NST), dDeldT(:NST,k) ))/Vgc   ! \frac{\partial^2 F^{\mathrm{assoc}}}{\partial s_k \partial T}

	      enddo	      
!
	    endif

	  endif

	endif
!
!	Repulsive contribution
	TLAM1=0; TLAM2=0; TLAM3=0
	T2LAM1=0; T2LAM2=0; T2LAM3=0
	DO 9 I=1,NC

	  DIA=D(I)
	  if (iTemp > 0) then
	    
!	    d(d)/dT & aux. var. for \partial(\lambda_k)/{\partial T}
	    DIAT=DT(I)
	    DELDT=DIAT
	    XDT=n(I)*DIAT
	    DLAMT1(I)=DELDT
	    TLAM1=TLAM1+XDT
	    DELDT=2*DELDT*DIA
	    DLAMT2(I)=DELDT
	    XDT=XDT*DIA
	    TLAM2=TLAM2+XDT
	    DLAMT3(I)= 3*DELDT*DIA/2
	    TLAM3=TLAM3+XDT*DIA
	    if (iTemp > 1) then
!	      Second derivatives
	      T2LAM1 = T2LAM1 + n(I)*dT2(i)
	      T2LAM2 = T2LAM2 + n(I)*(DIAT**2 + DIA*dT2(i))
	      T2LAM3 = T2LAM3 + n(I)*(2*DIA*DIAT**2 + DIA**2*dT2(i))
	    endif
!
	  endif
311	  continue
	  DLAM1(I)=DIA/lambda1                              ! \frac{1}{\lambda_1} \frac{\partial \lambda_1}{ \partial n_i} 
	  DIAV=DIA*DIA                                      
	  DLAM2(I)=DIAV/lambda2                             ! \frac{1}{\lambda_2} \frac{\partial \lambda_2}{ \partial n_i} 
	  DLAM3(I)=DIAV*DIA                                 
                                                          
9	enddo                                               
                                            
	if (iTemp > 0) then
!                                                         
	  TLAM2=2*TLAM2
	  TLAM3=3*TLAM3
	  DYDT=Y2*pi*TLAM3/Vgc/6                            !\frac{\partial Y}{\partial T}
	  TLAM3=TLAM3/lambda3                               !d(lambda1)/dT / lambda1
	  TLAM2=TLAM2/lambda2                               !d(lambda2)/dT / lambda2
	  TLAM1=TLAM1/lambda1                               !d(lamdda3)/dT / lambda3
	  DYDVT=DYDV*TLAM3 + 2*DYDV*DYDT/Y                  !\frac{\partial^2 Y}{\partial V \partial T}
	  if (iTemp > 1) then

	  ! Aplicamos los factores de las potencias
	    T2LAM2 = 2*T2LAM2
	    T2LAM3 = 3*T2LAM3
	    D2YDT2 = 2*(DYDT**2)/Y + Y2*(PI/Vgc/6)*T2LAM3   !\frac{\partial^2 Y}{\partial T^2}

	    T2LAM3 = T2LAM3 / lambda3
	    T2LAM2 = T2LAM2 / lambda2
	    T2LAM1 = T2LAM1 / lambda1                       !d2(lambda1)/dT2 / lambda1

	  endif
!
	endif
312	continue
	DO 98 I = 1, NC

	  DYDN(I)=Y2*pi*DLAM3(I)/Vgc/6                      !dY/dni
	  if (iTemp /= 0) then
!
	    DYDTN(I) = 2*DYDN(I)/Y*DYDT + DLAMT3(I)/DLAM3(I)*DYDN(I) !d2Y/dTdni
!
	  endif
298	  DYVDN(I) = (2*DYDV/Y - 1_pr/Vgc)*DYDN(I)	    !d2Y/dVdni
	  DLAM3(I) = DLAM3(I)/lambda3       		    ! \frac{1}{\lambda_3} \frac{\partial \lambda_3}{ \partial n_i} 

98	enddo
	R0 = lambda2/lambda3
	R1 = R0*lambda1
	R3 = R0**2 * lambda2
	if (iTemp > 0) then

	  R30 = TLAM1 + TLAM2 - TLAM3
	  R31 = 3*TLAM2 - 2*TLAM3

! 	  d(A/RT)fv/dT
	  dFfvdT = 3*R1*R30*R34 + 3*R1*DYDT + R3*R6*DYDT + R3*R31*R4 + nTOT/Y*DYDT !   \frac{\partial F^{\mathrm{att}} }{\partial T} [mol/K]
! 	  (dAr/dT)fv
	  dAdTfv = Rgc*(T*dFfvdT + Ffv) !   \frac{\partial A^{\mathrm{fv}} }{\partial T}  [atm L/K]
	  ArT = (dAdTfv + dAdTa + dAdTassoc) * RG_ratio  ! [bar L/K]

  	  if (iTemp > 1) then

	    R30T = (T2LAM1 - TLAM1**2) + (T2LAM2 - TLAM2**2) - (T2LAM3 - TLAM3**2)
	    R31T = 3*(T2LAM2 - TLAM2**2) - 2*(T2LAM3 - TLAM3**2)

!	    Term A: d/dT (3*R1*R30*R34)
!	    hint: d(R1)/dT = R1*R30 y d(R34)/dT = DYDT
	    FfvTT(1) = 3*(R1*R30*R30*R34 + R1*R30T*R34 + R1*R30*DYDT)

! 	    Term B: d/dT (3*R1*DYDT)
	    FfvTT(2) = 3*(R1*R30*DYDT + R1*D2YDT2)

! 	    Term C: d/dT (R3*R31*R4)
!	    hint: d(R3)/dT = R3*R31 y d(R4)/dT = R6*DYDT
	    FfvTT(3) = R3*R31*R31*R4 + R3*R31T*R4 + R3*R31*R6*DYDT

! 	    Term D: d/dT (R3*R6*DYDT)
! 	    hint: d(R6)/dT = R33*DYDT
	    FfvTT(4) = R3*R31*R6*DYDT + R3*R33*DYDT**2 + R3*R6*D2YDT2

!	    Termino E: d/dT (ntot/Y * DYDT)
	    FfvTT(5) = ntot * (D2YDT2/Y - (DYDT/Y)**2)

	    d2FfvdT2 = sum(FfvTT) !
	    d2AdT2fv = 2*Rgc*dFfvdT + RT*d2FfvdT2
	    ArT2 = (d2AdT2fv + d2AdT2a + d2AdT2as)*RG_ratio

	  endif
!
!	  (dP/dT)rep = -R*d(F)rep/dV - R*T*d2(F)rep/dVdT
	  DPDTR=Prep/T + DYDVT/DYDV*Prep - RT*DYDV*(3*R1*R30 + R3*R31*R6 + R3*R33*DYDT - nTOT/Y2*DYDT)   ! \(  \frac{\partial P^\mathrm{fv}}{\partial T} \) [atm/K]
	  DPDT = DPDTR + dPdTat + dPdTas     ! \left(  \frac{\partial P^{\mathrm{R}}}{\partial T} \right) [atm/K]
	  ArTV = -dPdT * RG_ratio*1000       ! \left(\ \frac{\partial^2\ A^{\mathrm{R}}}{\partial\ V\ \partial\ T}\ \right)_{\bf{n}} [bar/K]
	  DPDT = nTOT*Rgc/Vgc + DPDT         ! \(  \frac{\partial P}{\partial T} \) [atm/K]
! 	  write (2, *) Ffv*RT, "	", dAdTfv, "	", d2AdT2fv

	endif
314	continue
!-------------------------------------------------------------------------------
!
!
!	Calculation of dF/dn(i), d2FdVdn(i), d2FdTdn(i) and d2F/dn(i)dn(j)
	DO 8 I = 1, NC

	  dFdnas = 0; dPdnas=0; dFdnTas=0; DFDTA=0; DFDNI=0; DPDNI=0
	  DYDNI=DYDN(I)
	  XMSI=MS(I)
	  NC1=I
	  DO 54 K = NC1,NC

	    DFDNN(I,K) = 0

54	  enddo
	  if (iTemp /= 0) then
!
	    TLAM1I=DLAMT1(I)/lambda1
	    TLAM2I=DLAMT2(I)/lambda2
	    TLAM3I=DLAMT3(I)/lambda3
	    DYDTNI=DYDTN(I)
!
	  endif
299	  CONTINUE
!
!  Contribucion atractiva
	  DO 50 J = 1,NG

	    TET=theta(J)
	    PSIJ=PS(I,J)
	    H3IJ=HELP3(I,J)
	    H7IJ=HELP7(I,J)
	    H2=HELP2(J)
	    H4=HELP4(J)
	    H5=HELP5(J)
	    H6=HELP6(J)
	    H8IJ=HELP8(I,J)
	    if (iDer > 1 .OR. iTemp > 0) then
!
	      H12=HELP12(J)
	      H10IJ=HELP10(I,J)
	      H9IJ=HELP9(I,J)
	      H11=HELP11(J)
	      H21=NYT(J)*Q(J)
	      H20=H5+H2-H2*H6

	    endif
51	    HDER=-H2*(H7IJ-XMSI*(1 - H6))+H3IJ+XMSI*H5
	    DELI=-(HDER*TET+PSIJ*H2)
	    DFDNI=DFDNI+DELI                 !2./zz*d(F)att/dni
	    if (iTemp > 0) then
!
	      DH2T=DH2DT(J)
	      DH4T=DH4DT(J)
	      DH5T=DH5DT(J)
	      DH6T=DH6DT(J)
	      HELPT=PSIJ*(DH2T-H2*DH4T)+TET*(DH3DT(I,J)/H4+XMSI*DH5T-(H3IJ+XMSI*H5)*DH4T)
	      HELPT=HELPT-TET*H8IJ*(DH2T-2*H2*DH4T)-TET*H2*(DH7DT(I,J)/H4-DH4T*XMSI+DH6T*XMSI)
	      DFDTA=DFDTA-DELI/T-HELPT         !2./zz*d2(F)att/dnidT
!
	    endif
316	    CONTINUE
	    if (iDer > 1 .OR. iTemp > 0) then
!
	      DP = -PSIJ*H20
	      DP = DP - H21/QT*(XMSI*(3*H5 + H2 + H11)+H9IJ+H3IJ)
	      DP = DP + H21/QT*(H6*(H3IJ + 2*XMSI*H5) + H2*(H10IJ + XMSI*H12) + H7IJ*(H5 + H2) + 3*XMSI*H2*H6)
	      DP = DP - H21/QT*2*(H7IJ*H2*H6 + XMSI*H2*H6*H6)
	      DPDNI = DPDNI + (ZZ/2)*DP*RT/Vgc      !-R*T*d2(F)att/dVdni
!
	      if (iDer > 1) then

	        H3H5 = (H3IJ + XMSI*H5)/QT
	        H2H8 = H2*H8IJ/QT
	        H7H6 = TET*H2*(H7IJ + H6*XMSI)
	        H8=TET*H8IJ
	        H2H4=TET*H2
	        DO 53 K=NC1,NC

	          XMSK=MS(K)
	          PSKJ=PS(K,J)
	          H9KJ=HELP9(K,J)
	          H3KJ=HELP3(K,J)
	          H7KJ=HELP7(K,J)
	          H10KJ=HELP10(K,J)
	          D2=(H3KJ+XMSK*H5)/QT
	          D3=XMSK/QT*(H9IJ+H3IJ)
	          D4=(H7KJ-XMSK*(1 - H6))/QT
	          D5=(H9KJ+XMSK*(H11+H5))/QT
	          D6=(H10KJ+XMSK*H12)/QT
	          D7=XMSK*H10IJ/QT
	          DELIK=-(PSIJ*D2+(PSKJ-TET*XMSK)*H3H5)
	          DELIK=DELIK+(PSKJ-TET*XMSK)*H2H8-D4*H7H6+D2*H8-DELI*D4
	          DELIK=DELIK+H2H4*(D7+XMSI*D6)-TET*(D3+XMSI*D5)
	          DFDNN(I,K) = DFDNN(I,K) + DELIK             !2/zz*d2(F)att/dnidnj

53	        enddo

	      endif

	    endif

50	  enddo
	  if (iDer == 2) then

	    dFdnn(i,NC1:NC) = dFdnn(i,NC1:NC)*(zz/2)                ! \( n \frac{\partial^2 A^\mathrm{att}/RT}{\partial n_i \partial n_j} \) [-]
	    Arn2_att(i,NC1:NC) = RT*dFdnn(i,NC1:NC) * RG_ratio/Ntot ! \( \frac{\partial^2 A^\mathrm{att}}{\partial n_i \partial n_j} \) [bar L/mol^2] 

	  endif
!  	  Contribución asociativa
	  if (maxval(sigma(:NST,i)) > 0) then

!  	    Coeficiente de fugacidad:
	    do j = 1, NST
!
!  	      dF/dn(i)  = SUM(sigma(j,i)*ln(Xs(j), j=1..NST) = ln [PROD( Xs(j)^sigma(j,i), j=1..NST)]
	      dFdnas = dFdnas + dlog(Xs(j))*dfloat(sigma(j,i))

	    enddo
! 	    dFdnas = dlog(dFdnas)
	    if (iTemp > 0 .OR. iDer == 2) then
!
!	      dPasoc/dn(i) = -RT d2F/(dn(i)dV)
	      dPdnas = -RT*sum(dfloat(sigma(:NST,i))*dXs_dV(:NST)/Xs(:NST))

	    endif
!
!	    d2(F)ass/dnidT
	    if (iTemp > 0) then

! 	      dFdnTas = sum(dfloat(sigma(:NST,i))*dXs_dT(:NST)/Xs(:NST))
	      dFdnTas = dot_product( dfloat(sigma(:NST,i)), d2Fassoc_dsdT(:NST) )
	      
	    endif
	    if (iDer == 2) then
	      do k = NC1, NC

	        aux_d2fn = sum(dfloat(sigma(:NST,i))*dXs_dn(:NST,k)/Xs(:NST))
!
!	        d2(F)att/dnidnj+d2(F)asoc/dnidnj
	        dFdnn(i,k) = dFdnn(i,k) + aux_d2fn
!
	      enddo
	    endif

	  endif
!
!  Contribucion repulsiva
	  DL1 = DLAM1(I)
	  DL2 = DLAM2(I)
	  DL3 = DLAM3(I)
	  R2 = DL1 + DL2 - DL3
	  R20 = R2 + DYDNI/R34
	  R20 = R20*R1*3
	  R5 = 3*DL2 - 2*DL3
	  DFDNR = R34*R20 + R3*R4*R5 + R3*R6*DYDNI + DLOG(Y) + nTOT/Y*DYDNI                                      !d(F)rep/dni
	  if (iTemp > 0) then

	    DL1TN = TLAM1I - TLAM1*DL1
	    DL2TN = TLAM2I - TLAM2*DL2
	    DL3TN = TLAM3I - TLAM3*DL3
	    DFDTR = DYDT*R20 + R34*R30*R20 + 3*R34*R1*(DL1TN + DL2TN - DL3TN + (DYDTNI-DYDT*DYDNI/R34)/R34)
	    DHEL = R31*R4*R5 + DYDT*R6*R5 + R4*(3*DL2TN - 2*DL3TN) + R6*R31*DYDNI + R33*DYDT*DYDNI + R6*DYDTNI
	    DFDTR = DFDTR + R3*DHEL+DYDT/Y - nTOT/Y*(DYDNI*DYDT/Y - DYDTNI) !d2(F)rep/dnidT
!
!	    d2(A^R/RT)/dn(i)dT:
	    DFDNT(I)=DFDTA*(ZZ/2) + DFDTR + dFdnTas ! \left( \frac{\partial^2 F}{\partial n_i \partial T} \right)_{V,\bold \mathbf{n} \setminus n_i}


	  endif
317	  CONTINUE

	  if (iDer > 1 .OR. iTemp > 0) then
!
!	    -R*T*d2(F)rep/dnidV
	    DPREP = Prep*DYVDN(I)/DYDV - DYDV*RT*(3*R1*R2 + R3*R6*R5 + R3*R33*DYDNI + 1_pr/Y - nTOT/Y2*DYDNI)
!	    dP/dni
	    DPDN(I) = DPDNI + DPREP + dPdnas
	    ArVn(i) = -DPDN(I)*RG_ratio*1000 ! [bar/mol]
	    dPdn(i) =  RT/V + dPdn(i)

	    if (iDer > 1) then
!
	      DO 56 K = NC1, NC

	        DYDNK=DYDN(K)
	        DLAM2K=DLAM2(K)
	        DLAM1K=DLAM1(K)
	        DLAM3K=DLAM3(K)
	        R21=DLAM1K+DLAM2K-DLAM3K
	        R25=3*DLAM2K-2*DLAM3K
	        d2Fdn2_fv=R20*(DYDNK+R34*R21)
	        DL1IK=DLAM1K*DL1
	        DL2IK=DLAM2K*DL2
	        DL3IK=DLAM3K*DL3
	        DYIK=DYDNI*DYDNK
	        d2Fdn2_fv=d2Fdn2_fv + 3*R34*R1*( -DL1IK - DL2IK + DL3IK) - 3*R1*(DYIK/R34 - 2*DYIK/Y)
	        d2Fdn2_fv=d2Fdn2_fv+R4*R5*R25*R3
	        d2Fdn2_fv=d2Fdn2_fv+R3*R5*R6*DYDNK+R3*R4*(2*DLAM3K*DL3 - 3*DLAM2K*DL2)
	        d2Fdn2_fv=d2Fdn2_fv+R3*R25*R6*DYDNI+R3*(R33+2*R6/Y)*DYIK
!	        d2(F)rep/dnidnj
	        d2Fdn2_fv = d2Fdn2_fv + (DYDNI + DYDNK)/Y + nTOT*DYIK/Y2
!
!	        d2(A^r/RT)/dn(i)dn(k):
	        DFDNN(I,K)=DFDNN(I,K)+d2Fdn2_fv         ! n_{\mathrm tot} \left(\frac{\partial^2 F}{\partial n_i \partial n_j} \right)_{T,V, \bf{n} \setminus \lbrace{n_i, n_j \rbrace} !!(dFdnn_at + dFdnn_as) + dFdnn_rep
	        Arn2(i,k) = RT*dFdnn(i,k)*RG_ratio/nTot ! \left(\frac{\partial^2 A^\mathrm{R}}{\partial n_i \partial n_j} \right)_{T,V,\bf{n} \setminus \lbrace{n_i, n_j \rbrace} [bar L/mol^2]
	        dFdnn(k,i) = dFdnn(i,k)
	        Arn2(k,i) = Arn2(i,k)

56 	      enddo
!
	    endif

	  endif
!	  d(A^r/RT)/dn(i):
	  DFDN(I) = DFDNI*(ZZ/2) + DFDNR + dFdnas
	  Arn(i) = RT*dFdn(i)*RG_ratio ![bar L/mol]
	  if (iTemp > 0 .and. iDer > 0) then
	    ArTn(i) = RT*(dFdnT(i) + dFdn(i)/T)*RG_ratio
	  endif

8	enddo

99	RETURN

ENDSUBROUTINE
!-----------------------------------------------------------------------
!
!	The PARAGC subroutine evaluates the temperature-dependent parameters.
!
!	d = diameters of "soft" spheres
!	g(i,i) and k(i,j) = energy and interaction parameters
!	Δ(i,j) = association strength
!
!	input: T (K)
!	       NC
!	       t_deriv = 0..2
!
SUBROUTINE GCA_T_parameters (T, NC, t_deriv)
!
	use GCAEOS_parameters
	IMPLICIT none

	
	integer, intent(in)  :: NC, t_deriv
	real(pr), intent(in) :: T
	
	integer              :: i, j, NG1
	real(pr)             :: arg, d2kij, darg, dHEL, dkij, help, k_ij, T2, Tr
!
!	"Soft" sphere diameter:
	DO 1 I = 1, NC

	  ARG=-2*TC(I)/T/3
	  DARG=DEXP(ARG)
	  if (t_deriv > 0) then

	    DT(I)=DC(I)*DARG*0.12_pr*ARG/T*1.065655_pr
	    if (t_deriv > 1) then
	      T2 = T*T
	      dT2(i) = -2*dT(i)*(3*T - Tc(i))/T2/3
	    endif

	  endif
	  D(I)=DC(I)*(1 - 0.12_pr*DARG)*1.065655_pr

1	enddo
!	Specific variables of the attractive term
	DO 2 I = 1, NG

	  if (T < Tspl(i)) then

	    TR = T/TSTR(I)
	    if (t_deriv > 0) then

	      DgDT(I,I) = GSTR(I)*(G1(I)/TSTR(I) + G2(I)/T)
		if (t_deriv > 1) d2gdT2(i,i) = -gStr(i)*g2(i)/T2

	    endif
5	    g(I,I) = GSTR(I)*(1 + G1(I)*(TR - 1) + G2(I)*DLOG(TR))

	  else

	    g(I,I) = GSTR(I)/4 * (TSPL(I)/T)**EPX(I)
	    if (t_deriv > 0) then

	      DgDT(I,I) = -EPX(I)*g(I,I)/T
	      if (t_deriv > 1) d2gdT2(i,i) = -(1 + epx(i))*dgdT(i,i)/T

	    endif

	  endif

2	enddo

!	If there is only 1 group, we don't need k(i,j)
	if (NG > 1) then
	  DO 3 I = 1, NG - 1

	    NG1=I+1
	    DO 30 J = NG1, NG

	      TR=T/(TSTR(I)+TSTR(J))*2
	      k_ij=Kstr(I,J)*(1 + Kp(I,J)*DLOG(TR))
	      HELP=DSQRT(g(I,I)*g(J,J))
	      g(I,J)=HELP*k_ij
	      if (t_deriv > 0) then

	        DKIJ=Kstr(I,J)*Kp(I,J)/T
	        dHEL = (g(I,I)*DgDT(J,J) + g(J,J)*DgDT(I,I))/2
	        DgDT(I,J)=DKIJ*HELP + k_ij/HELP*dHEL
	        DgDT(J,I)=DgDT(I,J)
	        if (t_deriv > 1) then
              
	          d2kij = -DKIJ/T
	          d2gdT2(i,j) = d2kij*HELP + dkij*(2*dHEL)/HELP - k_ij*dHEL**2/HELP**3 + k_ij*(d2gdT2(i,i)*g(j,j) + 2*dgdT(i,i)*dgdT(j,j) + g(i,i)*d2gdT2(j,j) )/HELP/2
	          d2gdT2(j,i) = d2gdT2(i,j)

		  endif

	      endif
	      g(J,I)=g(I,J)

30	    enddo

3	  enddo
	endif
!
	
	Delta(:NST,:NST) = 0; dDeldT(:NST,:NST) = 0; d2DeldT2(:NST,:NST) = 0
	if (NST > 0) then
	  do i = 1,NST
	    do j = i,NST

	      Delta(i,j) = kappa(i,j)*(dexp(eps_R(i,j)/T) - 1)
	      Delta(j,i) = Delta(i,j)
	      if (t_deriv > 0) then

	        dDeldT(i,j) = -(Delta(i,j) + kappa(i,j))*eps_R(i,j)/T2
	        dDeldT(j,i) = dDeldT(i,j)
	        if (t_deriv > 1) then

		    d2DeldT2(j,i) = -dDeldT(j,i)*(2_pr/T + eps_R(j,i)/T2)
		    d2DeldT2(i,j) = d2DeldT2(j,i)

		  endif

	      endif

	    enddo
	  enddo
	endif
!
	RETURN
ENDsubroutine GCA_T_parameters
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!
!	La subrutina PARMOL lee los parámetros moleculares de cada componente:
!	Tc, en K
!	Pc, en atm
!	omega (factor acéntrico
!	Tsat, en K
!	Psat, en atm
!	dc, en cm/mol^1/3
!	PM (peso molec), en g/mol o lb/mol-lb
!	c (Peneloux), en cm3/mol
!	A, B, C, D, E, F (coef de Passut&Danner para Hgi, en BTU/mol-lb/ºR
!
!
SUBROUTINE GCA_PARMOL (NC, inputFile, outputFile)
!
	use GCAEOS_parameters
	implicit none
!
	integer, intent(in) :: NC, inputFile, outputFile

	integer                      :: i, id(NGM), IER, IGP, IGZ, ij, iter_dc_fit, j, k, l, m, n, NG1, NST1, sigma_bak(NST,NC)

	real(pr)                     :: d1, DCOLD, del, dFdD, dlc, dPdD, F1, F2, fCrt, P1, P2, PCOLD, Pfit, Pin, T, TCOLD, Tin, Z(2)
	real(pr), dimension(NGM)     :: NYOLD, EXPOL, GSTOL, G1OL, G2OL, TSTROL, TsplOL, Qol
	real(pr), dimension(NGM,NGM) :: XKIJOL, XK1OL, ALFOL
!
	real(pr), dimension(NST,NST) :: eps_R_bak, kappa_bak

!
!  	Antoine's constants initiation
	HA(:NC) = 0D0
	HB(:NC) = 0D0
	
	DO I = 1, NC

	  read (inputFile, *) CNAME(I)
	  read (inputFile, *) TC(I), PC(I), OMEGA(I), TSAT(I), PSat(I), DC(I)
! 	  read (inputFile, *) PMM(I), Pen(i), HHA(I), HHB(I), HHC(I), HHD(I), HHE(i), HHF(i), HHG(i)
	  if (dc(I) == 0) then

	    DC(I)=7.337449944_pr*TC(I)/PC(I)
	    DC(I)=DC(I)**.3333333333D0

	  end if


!
!	Save the information of component "1", bc, in order to adjust dc(i), this subr. overwrites this information.
! 	nyOld(:NG) = ny(1,:NG)
! ! 	DO 8 I=1,NG
! !
! ! 	  NYOLD(I)=NY(1,I)
! !
! ! 8	enddo
! !
! !
! !	Storing associative group variables I understand that it is perhaps wasteful to store the ENTIRE package of variables, but it is also very simple... and secure.
! 	sigma_bak(:NST,:NC) = sigma(:NST,:NC)
! 	kappa_bak(:NST,:NST) = kappa(:NST,:NST)
! 	eps_R_bak(:NST,:NST) = eps_R(:NST,:NST)
! !
! !	Storage of molecular variables (repulsive term)
! 	TCOLD=TC(1)
! 	PCOLD=PC(1)
! 	DCOLD=DC(1)
! 	DO 3 I=1,NC
!
! !	  Adjust dc(i) to reproduce the vapor pressure data
! 	  NG1=0
! 	  if (I == 2) DCOLD=DC(1)
! 	  DO 400 J=1,NG
!
! !	    Storage of attractive group variables
! 	    if (NY(I,J) > 0) then
!
! 	      NG1=NG1+1
! 	      NY(1,NG1)=NY(I,J)
! 	      ID(NG1)=J
! 	      GSTOL(NG1)=GSTR(NG1)
! 	      G1OL(NG1)=G1(NG1)
! 	      G2OL(NG1)=G2(NG1)
! 	      TSTROL(NG1)=TSTR(NG1)
! 	      TSPLOL(NG1)=TSPL(NG1)
! 	      EXPOL(NG1)=EPX(NG1)
! 	      QOL(NG1)=Q(NG1)
! 	      GSTR(NG1)=GSTR(J)
! 	      G1(NG1)=G1(J)
! 	      G2(NG1)=G2(J)
! 	      TSTR(NG1)=TSTR(J)
! 	      TSPL(NG1)=TSPL(J)
! 	      EPX(NG1)=EPX(J)
! 	      Q(NG1)=Q(J)
!
! 	    endif
!
! 400	  enddo
!         DO 401 J=1,NG1
!
! 	    IJ=ID(J)
! 	    DO 4010 K=1,NG1
!
! 	      IK=ID(K)
! 	      XKIJOL(J,K)=kstr(J,K)
! 	      kstr(J,K)=kstr(IJ,IK)
! 	      XK1OL(J,K)=AKIJ(J,K)
! 	      AKIJ(J,K)=AKIJ(IJ,IK)
! 	      ALFOL(J,K)=alpha(J,K)
! 	      alpha(J,K)=alpha(IJ,IK)
!
! 4010	    enddo
!
! 401	  enddo
! !
! !
! !	  Transfer to position "1" of associative parameters
! 	  m = 0
! 	  do k = 1,NST
!
! 	    if (sigma_bak(k,i) /= 0) then
!
! 	      n = m
! 	      m = m + 1
! 	      sigma(m,1) = sigma_bak(k,i)
!
! 	      do l = k,NST
!
! 	        if (sigma_bak(l,i) /= 0) then
!
! 	          n = n + 1
! 	          kappa(m,n) = kappa_bak(k,l)
! 	          kappa(n,m) = kappa(m,n)
! 	          eps_R(m,n) = eps_R_bak(k,l)
! 	          eps_R(n,m) = eps_R(m,n)
!
! 	        endif
!
! 	      enddo
!
! 	    endif
!
! 	  enddo
! 	  NST1 = m
! !
! !
! !	  Load the properties of compound "i" into the first position.
! !	  Molecular and repulsive parameters:
! 	  TC(1)=TC(I)
! 	  PC(1)=PC(I)
! 	  DC(1)=DC(I)
! 	  if ((TSAT(I) > .1_pr) .OR. (omega(i) > 1E-8_pr)) then
!
! 	    T=TSAT(I)
! 	    P1=PSat(I)
! 	    PFIT=P1
! 	    if (Tsat(i) < 1e-7_pr) then
!
! 	      T=7*TC(I)/10
! 	      P1=PC(I)*DEXP(-(1 + OMEGA(I))*2.3026_pr)
! 	      PFIT=P1
!
! 	    endif
! 7	    CALL GCA_T_parameters (T, 1, NG1, NST1, 0)
! 	    IGP=1
! 	    IGZ=0
!
! !	    dc tuning loop
! 	    fCrt = 1.0
! 	    iter_dc_fit = 0
! 	    do while(fCrt >= 1E-8_pr)
!
! 	      iter_dc_fit = iter_dc_fit + 1
! 5	      D1=D(1)
!
! 	      CALL PSAT (T, P1, Z, 1, NG1, NST1, 1, IGP, IGZ, IER)
! 	      if (iter_dc_fit == 3) IGZ=5
! 	      F1 = P1 - PFIT
! 	      FCRT = DABS(F1)
!
! 	      P2 = P1
! 	      D(1) = D1 + 1e-4_pr
! 	      CALL PSAT (T, P2, Z, 1, NG1, NST1, 1, IGP, IGZ, IER)
! 	      F2 = P2 - PFIT
! 	      DFDD = (F2 - F1)/1e-4_pr
! 	      DPDD = (P2 - P1)/1e-4_pr
! 	      if (DFDD == 0) then
! 	        write (*, *) "comp = ", i
! 	        stop
! 	      endif
! 	      DEL = -F1/DFDD
! 	      DLC = DEL/D(1)
! 	      if (DLC >  .05_pr) DEL= .05_pr*D(1)
! 	      if (DLC < -.05_pr) DEL=-.05_pr*D(1)
! 	      D(1) = D1 + DEL
! 	      P2 = P1 + DEL*DPDD
! 	      Z(2)=Z(2)/P1*P2
! 	      P1 = P2
!
! 	    enddo
! !-----------------------------------------------------------------------
! !
! !	    New critical diameter value of compound "i":
! 4	    DC(I)=D(1) / (1 - 12*DEXP(-2*TC(I)/30/T)/100) / 1.065655_pr
! 	    TIN=TSAT(I)
! 	    PIN=PS(I)
!
! 	  endif
	  Tin = Tsat(i)
	  Pin = Psat(i)
	  if (TSAT(I) < 1.D-1) TIN=7*TC(I)/10
	  if (TSAT(I) < 1.D-1) PIN=PC(I)*DEXP(-(1 + OMEGA(I))*2.3026_pr)
	  HB(I)=DLOG(PC(I)/PIN)/(1_pr/TC(I) - 1_pr/TIN)
	  HA(I)=DLOG(PC(I))-HB(I)/TC(I)
	  enddo
!
!	  Reassignment of attractive group parameters:
! 	  DO 402 J = 1, NG1
!
! 	    GSTR(J)=GSTOL(J)
! 	    G1(J)=G1OL(J)
! 	    G2(J)=G2OL(J)
! 	    TSTR(J)=TSTROL(J)
! 	    TSPL(J)=TSPLOL(J)
! 	    EPX(J)=EXPOL(J)
! 	    Q(J)=QOL(J)
! 	    DO 4020 K=1,NG1
!
! 	      kstr(J,K)=XKIJOL(J,K)
! 	      AKIJ(J,K)=XK1OL(J,K)
! 	      alpha(J,K)=ALFOL(J,K)
!
! 4020	    enddo
!
! 402	  enddo
!
! 3	enddo
! !
! !	Reassignment of associative configuration and parameters
! 	sigma(:NST,:NC) = sigma_bak(:NST,:NC)
! 	kappa(:NST,:NST) = kappa_bak(:NST,:NST)
! 	eps_R(:NST,:NST) = eps_R_bak(:NST,:NST)
! !
! !	Reassignment of molecular parameters of component 1:
!       TC(1)=TCOLD
!       PC(1)=PCOLD
!       DC(1)=DCOLD
!
! !	Dispersive group configuration reassignment of component 1
! 	ny(1,:NG) = nyOld(:NG)
! ! 	do i = 1,NG
! !
! ! 	  ny(1,i) = nyOld(i)
! !
! ! 	enddo                                          ~/Dropbox/Fortran/Codigo_GPEC/GPEC_2/src
!
! !	if (nUnit == 1) then
! !
! ! 	  write (outputFile, 10)
! !
! ! 	elseif (nUnit == 0) then
! !
! ! 	  write (outputFile, 12)
! !
! ! 	endif
! ! 	write (outputFile, 13)
	write (outputFile, 10)
 	do i = 1,NC

 	  write (outputFile, 11) CName(i),TC(I),PC(I),OMEGA(I),TSAT(I),PSat(I),DC(I) !,PMM(i),Pen(i)
 ! 	  PC(I)=1.01325*PC(I)  !  atm a bar para GPEC
! 	  dcb(i) = dc(i)

 	enddo

	RETURN
   10 FORMAT(//,X,'Pure component properties',//,3X,'Compound',6X,'Tc(K)',1X,'Pc(atm)',3X,'omega',2X,'Tsat(K)',2X,'Psat(atm)',2X, 'dc(cm/mol^1/3)',3X,"M(g/mol)",3X,"c(cm3/mol)")
   11 FORMAT(4X,A10,1X,2F7.1,3X,F6.4,F9.2,2X,F8.4,5X,F8.4,7X,F6.2,8X,F6.2)
ENDSUBROUTINE GCA_PARMOL
!-----------------------------------------------------------------------
! SUBROUTINE PSAT (T, PS, Z, NC, IC, IGP, IGZ, IER)
! !
! !  Esta subrutina provee las presiones de vapor de compuestos puros.
! !  Los volumenes de las fases son obtenidos llamando a ZMAX.
! !
! !  Mensajes de error (Valores de iEr)
! !      1    : ningún error
! !     -1    : solución trivial (vL = vV)
! !
! 	IMPLICIT none
! 	use GCAEOS_parameters
!
! 	real*8 LAMBDA
! 	DIMENSION X(NCM),Z(2)
!
! 	integer, intent(in) :: IC, IGP, IGZ, NC
! 	integer, intent(out):: IER
! 	real(pr), intent(in) :: T
! 	real(pr), intent(inout) :: Ps, Z(2)
!
! 	integer :: IGOLD, k
! 	real(pr) :: AttL, AttV, CSL, CSV, eta_L, eta_V, epsP = 1E-10_pr, Pcrt, xny, Zcr
!
! 	COMMON/EXTREM/IEXT(2)
! !
! !
! !
! 	IGOLD=IGZ
! 	if (IGZ > 1) IGZ=-1
! 	IER = 1
! 	x(:NC) = 0
! 	X(IC) = 1
! 	if (IGP == 0) PS = DEXP(HA(IC) + HB(IC)/T)
! !
! !-----------------------------------------------------------------------
! !
! !  Cálculo de iterativo de la presion de vapor.
! !  Utiliza el criterio de igualdad de energia libre (Gvap = Glí­q)
! 	Pcrt = 1.
! !	do while(PCRT > EPSP)
!
! 3	  CALL ZMAX (Z, 1, T, PS, X, IGZ, NC, NG, NST, IF)
! 	  if (IEXT(1) /= 0) then
!
! 	    PS=PS*.75D0
! 	    GOTO 3
!
! 	  endif
! 20	  if (IEXT(2) /= 0) then
!
! 	    PS=PS*1.25D0
! 	    GOTO 3
!
! 	  endif
! 21	  ZCR=DABS(Z(1)-Z(2))
! !
! !  Fase supercritica:
! 	  if (ZCR < 1.D-6) IER=-1
! 	  if (IER < 0) GOTO 99
! !
! !  Contribución repulsiva de la energia de Helm. (fase vapor y lí­quida)
! 	    eta_V = PS/T/R/Z(1)*b ! \eta = \frac{b}{v}
! 	    eta_L = PS/T/R/Z(2)*b
! 	    CSV = 3*eta_V/(1 - eta_V) + eta_V/(1 - eta_V)**2
! 	    CSL = 3*eta_L/(1 - eta_L) + eta_L/(1 - eta_L)**2
! !
! !  Contribución atractiva de la energia de Helm. (fase vapor y lí­quida)
! 	    ATTV=0
! 	    ATTL=0
! 	    DO 2 K=1,NG
!
! 	      XNY=DFLOAT(NY(IC,K))
! 	      if (XNY >= 1D-10) then
!
! 	        ATTV=ATTV+XNY*Q(K)*HELP2(1,K)
! 	        ATTL=ATTL+XNY*Q(K)*HELP2(2,K)
!
! 	      endif
!
! 2	    enddo
! 	    ATTV=ATTV*ZZ/2.D0
! 	    ATTL=ATTL*ZZ/2.D0
! !
! !  Contribución asociativa de la energia de Helm. (fase vapor y lí­quida)
! 	    AasocL = 0D0
! 	    AasocV = 0D0
! 	    if (NST > 0) then
!
! !	      Vapor:
! 	      AasocV =  dot_product(sm(:NST),dlog(Xs(1,:NST))) + (Sum_S - sum(sm_Xs(1,:NST)))*.5D0
! !	      Lí­quido:
! 	      AasocL =  dot_product(sm(:NST),dlog(Xs(2,:NST))) + (Sum_S - sum(sm_Xs(2,:NST)))*.5D0
!
! 	    endif
! !
! 	    F = CSV - ATTV - CSL + ATTL - DLOG(Z(1)/Z(2)) - AasocL + AasocV
! 	    PNY=-F/(Z(1)-Z(2))*PS
! 	    PCRT=DABS(PNY-PS)
! 	    PLIM=(PS-PNY)/PS
! 	    if (PLIM > .1D0) PNY=.9D0*PS
! 	    if (PLIM < -.1D0) PNY=1.1D0*PS
! 	    Z(2)=Z(2)*PNY/PS
! 	    PS=PNY
!
! 	if (PCRT > EPSP) GOTO 3
! !	  else
! !
! !  Si la fase es supercritica sale del lazo.
! !	    exit
!
! !	  endif
! 99	  CONTINUE
!
! !	enddo
! 	IGZ=IGOLD
! 	RETURN
!
! ENDsubroutine PSAT
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!
!	La subrutinas PARGR lee los parámetros grupales dispersivos y aso-
!	ciativos
!
!
!
SUBROUTINE GCA_PARGR (NC, inputFile, outputFile)
!
	use GCAEOS_parameters
	IMPLICIT none

	integer, intent(in) :: NC, inputFile, outputFile

	real(8), dimension(:), allocatable :: X, X1, X2, Xa, Xa1, Xa2
	integer, dimension(:), allocatable :: spaces, MAssoc
!	integer, allocatable               :: aux_ny(:,:) 

	integer  :: aux_ny(NCM,NGM), i, i2, ii, it, ID(NGM), IDI, IDJ, IGROUP(NGM), IDG(NCM,NGM+1), INI, INJ, INT(2*(NGM+1)), ioS, iOwn, j, j2, jOwn, k, kk, l, m1, m2, maxIndex, NGroup, NGroupA, NOWNII, NOWNIJ, NNY(NCM,NGM+1), nyAss(NCM,NGAM), strlen
	real(pr) :: abs_AX, AX, AK, alf1, alf2, cabs, DAX, DTR, TR, XK
!
!	Energí­a y volumen de asociación con 4 subí­ndices: sólo están en esta subrutina.
	real(pr), dimension(NSM,NGAM,NSM,NGAM) :: enAs, volAs

	character(10) :: string
!
!	Comprobación de errores:
	if (NC > NCM) then

	  write (*, *) 'Error: número de compuestos máximo sobrepasado'
	  stop

	elseif (NG > NGM) then

	  write (*, *) 'Error: número máximo de grupos atractivos sobrepasado'
	  stop

	elseif (NGA > NGAM) then

	  write (*, *) 'Error: número máximo de grupos asociativos sobrepasado'
	  stop

	endif
!
! 	Count number of groups in database:
	NGROUP = 0
	NGroupA = 0
	OPEN (UNIT = 10, FILE = 'FOR010.DAT', STATUS = 'OLD')
	do
	  read (10, *, iostat = ios)
	  if (ios /= 0) exit
	  NGROUP = NGROUP + 1
	enddo
	close (unit = 10)
	allocate (X(NGROUP), X1(NGROUP), X2(NGROUP), spaces(NG))

	if (NGA > 0) then

	  OPEN (UNIT = 14, FILE = 'FOR014.DAT', STATUS = 'OLD')
	  do
	    read (14, *, iostat = ios)
	    if (ios /= 0) exit
	    NGROUPA = NGROUPA + 1
	  enddo
	  close (unit = 14)
	  allocate (Xa(NGROUPA), Xa1(NGROUPA), Xa2(NGROUPA), Massoc(NGROUPA))

	endif
!
      read (inputFile, *) NOWNII, NOWNIJ
!
	call group_reading (inputFile, NGROUP, NC, NGM, NG, ny(:NC,:NG), iGroup)
!	NY(:NC,:NG) = aux_ny(:NC,:NG)
!-----------------------------------------------------------------------
!
!	Lectura parametros grupales atractivos puros del banco de datos
	I=0
	J=1
	OPEN (UNIT = 10, FILE = 'FOR010.DAT', STATUS = 'OLD')
!	do while(iGroup(j) > i)

!	  I=I+1
!	  do while(j <= NG)

11	    READ (10, *) (X(K),K=1,5) , k, string
	    i = i + 1
	  if (IGROUP(J) /= I) GOTO 11

	    ID(J)=I
	    Q(J)=X(1)
	    TSTR(J)=X(2)
	    GSTR(J)=X(3)
	    G1(J)=X(4)
	    G2(J)=X(5)
	    GName(j) = string
	    spaces(j) = strlen(GName(j)) !non-blanc spaces in the name
	    J=J+1
	    if (J <= NG) GOTO 11

!	  enddo

!	enddo
	CLOSE (UNIT = 10)
!-----------------------------------------------------------------------
!
!	Lectura parametros grupales atractivos puros ingresados por el usuario
	if (NOWNII > 0) then	!EQ.0) GOTO 12

	  DO 13 I = 1,NOWNII

	    read (inputFile, *) IOWN, (X(J), J = 1,5), string
	    DO 1300 J=1,NG
	      if (IGROUP(J) == iOwn) then	!NE.IOWN) GOTO 13

	        Q(J)=X(1)   		! area q del grupo
	        TSTR(J)=X(2)		! temperatura t* del grupo
	        GSTR(J)=X(3)		! parametro g* del grupo
	        G1(J)=X(4)		! parametro g' del grupo
	        G2(J)=X(5)		! parametro g'' del grupo
	        GName(j) = string	! name
	        spaces(j) = strlen(GName(j))

	      endif
1300	    enddo

13	  enddo

	endif
!-----------------------------------------------------------------------
!
!	Halla temperatura de spline con Newton
12	write (outputFile, 105) (J, J = 1,NC)
	write (outputFile, '(X,86("-"),<NC>("-----"))')
	do I = 1,NG

	  if (G1(I) < -1.D-4) then	!GT.-1.D-4) GOTO 18

	    TR=1 - 1_pr/G1(I)
	    IT=0
	    abs_AX = 1
	    do while(abs_AX > 1E-15_pr)

!	      Función a ser igualada a 0 = AX(Tspl)
16	      AX = 1 + G1(I)*(TR - 1) + G2(I)*DLOG(TR) - 1_pr/4
!	      Derivada de dicha función: d(AX)/d(Tspl)
	      DAX=G1(I)+G2(I)/TR
!	      Cociente de Newton:
	      DTR=-AX/DAX
	      TR=TR+DTR
	      IT=IT+1
!	    if (TR < 0.D0 .OR. IT > 10) GOTO 18
	      abs_AX=DABS(AX)
!	      if (AX > 1.D-15) GOTO 16
	      if (TR >= 0 .AND. it <= 10) then

	        TSPL(I) = TR*TSTR(I)
	        EPX(I) = -4*(G1(I)*TR+G2(I))
!	        GOTO 15

	      else

!	        Si Ts está dando < 0 o no converge, Ts = 1000.
	        TSPL(I)=1000_pr
	        epx(i) = 0
	        exit

	      endif

	    enddo

	  else
!
!  Si g' > 0, no puede haber una Ts > 0 (o difí­cilmente la haya)
18	   TSPL(I)=1000_pr
	   epx(i) = 0

	  endif
15	  write (outputFile, 106)ID(I), GName(i), TSTR(I), Q(I), GSTR(I), G1(I), G2(I), Tspl(i), epx(i), (NY(J,I), J = 1, NC)

	enddo
14	continue
!-----------------------------------------------------------------------
105	FORMAT(///, X, 'Pure group atractive parameters:', /, 91X, 'Group configuration per component', /, 3X, &
&	       'No', 3X, "Name", 9X, 'T*(K)', 5X, 'q', 3X, 'g*(atm cm6/mol2)', 5X, 'g`', 8X, 'g"', 6X, "Ts(K)", 4X,        &
&	       "exp", X, <NC>I5)
106	FORMAT(2X, I3, 3X, A10, X, F7.2, F8.4, 4X, F10.1, 2X, 2F10.5, 3X, F7.2, 2X, F5.2, <NC>I5)

!  Lectura parametros de interaccion binaria grupales atractivos del banco de datos
      I=0
      J=0
!
!          -------        -------       -------
!	do while(j <= NG)

29	    J=J+1
!
	if (J > NG) GOTO 28

!	  do while(i <= iGroup(j))	! > i)

20	    I=I+1
	    II=NGROUP+1-I

	    OPEN (UNIT=11, FILE='FOR011.DAT', STATUS='OLD', access = 'sequential')
	    open (unit = 12, file = 'FOR012.DAT', STATUS='OLD', access = 'sequential')
	    OPEN (UNIT=13, FILE='FOR013.DAT', STATUS='OLD', access = 'sequential')
	    READ(11, *) (X(K),K=1,II)
	    READ(12, *) (X1(K),K=1,II)
	    READ(13, *) (X2(K),K=1,NGROUP)
111	    FORMAT(8F11.5)

	  if (IGROUP(J) /= I) GOTO 20
!	  enddo
	  kstr(J,J)=X(1)
	  kp(J,J)=0
	  L=0
	  K=0

27	    L=L+1

	  if (L > NG) GOTO 29

25	      K=K+1
	    if (IGROUP(L) /= K) GOTO 25

	    CABS=DABS(88.888_pr-X2(K))
	    if (CABS < 1.E-3_pr) X2(K)=0
	    alpha(J,L)=X2(K)
!
!          -------        -------       -------
!
	  if (K <= I) GOTO 27

	  KK=K-I+1
	  CABS=DABS(88.888_pr-X(KK))
	  IF (CABS > 1.E-3_pr) GOTO 400
	  kstr(J,L)=1
	  kp(J,L)=0
	  write (outputFile, 130) IGROUP(J), GName(j)(:spaces(j)), IGROUP(L), GName(l)(:spaces(l))
130	  FORMAT(/, ' Binary interaction parameters of groups ',I3,' (', A, ")  and ", I3,' (', A, ') are not available in the database.',/ &
&	          , ' Standard (predictive) values will be used unless they are specified by the user.')
! 130	  FORMAT(/, ' Los parámetros de interacción binaria entre los grupos ',I3,' (', A, ")  y ", I3,' (', A, ') no están disponibles.',/ &
! &	          , ' Se usarán valores estándar a menos que estos sean ingresador por el usuario')
	  GOTO 401
400	  kstr(J,L)=X(KK)
	  kp(J,L)=X1(KK)
401	  kp(L,J)=kp(J,L)
	  kstr(L,J)=kstr(J,L)
	  GOTO 27

28	CONTINUE
	CLOSE (UNIT=11)
	CLOSE (UNIT=12)
	CLOSE (UNIT=13)
!-----------------------------------------------------------------------
!
!	Lectura parametros de interaccion binaria grupales atractivos
!     ingresados por el usuario
      if (NOWNIJ > 0) then	!EQ.0) GOTO 33
	  DO 21 I=1,NOWNIJ

	    read (inputFile, *) IDI, IDJ, XK, AK, ALF1, ALF2
	    DO 22 J=1,NG

	      if (IGROUP(J) == IDI) INI=J
	      if (IGROUP(J) == IDJ) INJ=J

22	    enddo
	    kstr(INI,INJ)=XK		! (k*)ij
	    kstr(INJ,INI)=XK		! (k*)ji
	    kp(INI,INJ)=AK		! (k')ij
	    kp(INJ,INI)=AK		! (k')ji
	    alpha(INI,INJ)=ALF1		! (alfa)ij
	    ALphA(INJ,INI)=ALF2		! (alfa)ji

21	  enddo
	endif
!-----------------------------------------------------------------------
!
!	Impresión de parámetros binarios
33	write (outputFile, 115) GName(:NG)
115	FORMAT (/,1X,'Binary interaction parameter at T* matrix, [k*]', //, 18X, <NG>A10)
116	FORMAT (3X, A10, 2X, '|',<NG>(F8.4, 2X),'|')
	do i = 1, NG

	  write (outputFile, 116) GName(i), kstr(I,:I)

	enddo
	write (outputFile, 117) GName(:NG)
117	FORMAT(/,1X,'Binary interaction parameter temperature dependence matrix, [k`]', //, 18X, <NG>A10)
	do i = 1,NG

	  write (outputFile, 116)  GName(i), kp(I,:I)

	enddo
	write (outputFile, 118) GName(:NG)
118	FORMAT(/,1X,'Binary dumping factors matrix, [alpha]', //, 18X, <NG>A10)
	write (outputFile, '(3X, A10, 2X, "| -------  ", <NG-1>(F8.4, 2X), "|")') GName(1), ALphA(1,2:NG)
	DO 23 I = 2, NG - 1

	  write (outputFile, 119)  GName(i), ALphA(I,:I-1), ALphA(I,I+1:NG)

23	enddo
119	format (3X, A10, 2X, '|', <I-1>(F8.4, 2X), " -------  ", <NG-I>(F8.4, 2X), '|')
	write (outputFile, '(3X, A10, 2X, "|", <NG-1>(F8.4, 2X), " -------  |")') GName(NG), ALphA(NG,1:NG-1)
!-----------------------------------------------------------------------
!
	NST = 0
	if (NGA > 0) then

	  deallocate (spaces)
	  allocate (spaces(NGA))
	  iGroup = 0
	  read (inputFile, *) NOWNII, NOWNIJ ! The same but now for the assoc contr.
!
	  call group_reading (inputFile, NGROUPA, NC, NGAM, NGA, nyAss(:NC,:NGA), iGroup)
!	  NYASS(:NC,:NGA) = aux_ny(:NC,:NGA)

	  open (unit = 14, file = "FOR014.DAT", access = "sequential", status = "old")
	  open (unit = 15, file = "FOR015.DAT", access = "sequential", status = "old")
	  X(1) = maxval(iGroup(:NGA))
	  maxIndex = X(1)
	  i2 = 0
! 	  Reading of the sites per group in the database. "i" is a group desired for the user, and "i2" represents
!	  a database group.
	  i = 1
	  do i2 = 1, NGROUPA !(databse group)

! 	    if (i > NGA) exit

	    read (14, *) Xa(i2), string !it's necessary to read _all_ de database, in order of being being able to
	                                !run over each row of the interaction matrix.
	    if (i2 == iGroup(i)) then

	      MAssoc(i) = Xa(i2)
	      GAName(i) = string
	      spaces(i) = strlen(GAName(i))
	      i = i + 1

	    endif

	  enddo
	  write (outputFile, 217) NGA
217	  FORMAT(//,X,"Number of associating groups =",I3)
!
	  write (outputFile, 218)
218	  FORMAT(/,X,'Associating group configuration ',/,34X,'Compound No')

	  write (outputFile, '("   No.  Name", 7X,  "No of sites ",<NC>(I4,X))')((I), I=1,NC)
!
	  write (outputFile, '(X,29("-"),<NC>(5("-")))')
	  DO I=1,NGA

	    write (outputFile, 219) iGroup(i), GAName(i), MAssoc(I), (nyass(j,i), J=1,NC)
219	    FORMAT(2X, I3, 3X, A10, 4X, I3, 6X, <NC>(I4,X))

	  END DO

! 	  Reading of the binary association database
	  i = 1
	  j = 1
	  do i2 = 1, NGROUPA !(databse group)

	    do k = 1, Xa(i2)

	      j = i
	      do j2 = i2, NGROUPA !(databse group)

	        if (j2 == i2) then

	          do l = k, Xa(j2)

	            read (15, *) Xa1(:2)
	            if (i2 == iGroup(i) .AND. j2 == iGroup(j)) then

	               if (dabs(Xa1(1) - 88.888D0) < 1D-3) then
	                 write (outputFile, 130) IGROUP(i), GAName(i)(:spaces(i)), IGROUP(j), GAName(j)(:spaces(j))
	                 Xa1(1) = 0
	                 Xa1(2) = 0
	               endif
	               enAs(k,i,l,j) = Xa1(1)
	               enAs(l,j,k,i) = Xa1(1)
	               volAs(k,i,l,j) = Xa1(2)
	               volAs(l,j,k,i) = Xa1(2)

	            endif

	          enddo

	        else

	          do l = 1, Xa(j2)

	            read (15, *) Xa1(:2)
	            if (i2 == iGroup(i) .AND. j2 == iGroup(j)) then

	               if (dabs(Xa1(1) - 88.888_pr) < 1E-3_pr) then
	                 write (outputFile, 130) IGROUP(i), GAName(i)(:spaces(i)), IGROUP(j), GAName(j)(:spaces(j))
	                 Xa1(1) = 0
	                 Xa1(2) = 0
	               endif
	               enAs(k,i,l,j) = Xa1(1)
	               enAs(l,j,k,i) = Xa1(1)
	               volAs(k,i,l,j) = Xa1(2)
	               volAs(l,j,k,i) = Xa1(2)

	            endif

	          enddo

	        endif
	        if (j2 == iGroup(j)) then

	          j = j + 1 !time to assign in user matrix

	        endif

	      enddo

	    enddo
	    if (i2 == iGroup(i)) then

	      i = i + 1 !time to assign in user matrix
	      j = i

	    endif
	    if (i2 == maxIndex) exit !it's not necessary to continue reading

	  enddo
	  close (unit = 14); close (unit = 15)
!
!  Read user specified association parameters
	  do i2 = 1, NOWNII

	    read (inputFile, *) iOwn, j, string
	    do i = 1, NGA

	      if (iGroup(i) == iOwn) then

	        MAssoc(i) = j
	        GAName(i) = string

	      endif

	    enddo

	  enddo
	  do i2 = 1, NOWNIJ

	    read (inputFile, *) k, iOwn, l, jOwn, Xa1(:2)
	    do i = 1, NGA
	      if (iGroup(i) == iOwn) then

	        do j = i, NGA
	          if (iGroup(j) == jOwn) then

	            enAs(k,i,l,j) = Xa1(1)
	            enAs(l,j,k,i) = Xa1(1)
	            volAs(k,i,l,j) = Xa1(2)
	            volAs(l,j,k,i) = Xa1(2)

	          endif
	        enddo

	      endif
	    enddo

	  enddo

!  Conversion de variables a notacion por sitio "m" (y no, por sitio
!  "k" en el grupo "i")
	  m1 = 0
	  m2 = 0
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      m2 = m1
	      m1 = m1 + 1      	!Defino actual sitio "k" como sitio "m1"
	      do j = i,NGA      !esta definicion solo es valida gracias a que hasta ahora, solo ha habido
	        if (i == j) then  !un tipo de sitio en cada grupo.
	          do l = k,Massoc(j)

	            m2 = m2 + 1 !defino actual sitio "l" como sitio "m2"
	            eps_R(m1,m2) = enAs(k,i,l,j)
	            eps_R(m2,m1) = eps_R(m1,m2)
	            kappa(m1,m2) = volAs(k,i,l,j)
	            kappa(m2,m1) = kappa(m1,m2)

	          enddo
	        else
	          do l = 1,Massoc(j)

	            m2 = m2 + 1  !defino actual sitio "l" como sitio "m2"
	            eps_R(m1,m2) = enAs(k,i,l,j)
	            eps_R(m2,m1) = eps_R(m1,m2)
	            kappa(m1,m2) = volAs(k,i,l,j)
	            kappa(m2,m1) = kappa(m1,m2)

	          enddo
	        endif
	      enddo

	    enddo
	  enddo
	  NST = sum(Massoc(:NGA))
!
        m1 = 0
!  Reasignación en notación 1..NST:
	  do i = 1,NC

	    m1 = 0
	    do j = 1,NGA
	      do k = 1, MAssoc(j)

	        m1 = m1 + 1
	        sigma(m1,i) = nyAss(i,j)

	      enddo
	    enddo

	  enddo
!
!  Impresion parametros asociativos
!
	  write (outputFile, '(/, X, "Associating energy matrix, [epsilon/R] (K)", /)')

	  write (outputFile, 220) ((GAName(i), k = 1, MAssoc(i)), i = 1, NGA)
	  write (outputFile, 221) ((k, k = 1, MAssoc(i)), i = 1, NGA)
220	  FORMAT (23X, <NST>(A10, 1X) )
221	  format (23X, <NST>(I1, 10X))

!  Escritura de parámetros energéticos de asociación en forma de matriz
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      write (outputFile, 222) GAName(i), k, ((enAs(k,i,l,j), l = 1, MAssoc(j)), j = 1,i)

	    enddo
	  enddo
222	  format(3X, A10, X, I2,' |',<NST>(2X,F7.1,2X),'|')
!  Escritura del volumen de asociación
	  write (outputFile, '(/," Associating volume matrix, [kappa] (cm3/mol)", /)')
	  write (outputFile, 220) ((GAName(i), k = 1, MAssoc(i)), i = 1, NGA)
	  write (outputFile, 221) ((k, k = 1, MAssoc(i)), i = 1, NGA)
	  do i = 1,NGA
	    do k = 1,Massoc(i)

	      write (outputFile, 223) GAName(i), k, ((volAs(k,i,l,j), l = 1, Massoc(j)), j = 1, i)

	    enddo
	  enddo
223	  format(3X, A10, X, I2,' |',<NST>(X,G10.4),' |')

	endif
!-----------------------------------------------------------------------


100	FORMAT(20I3)
101	FORMAT(5F10.2)
102	FORMAT(I3,5F10.2)

! ! 119	FORMAT(2I3, 4F10.2)
120	FORMAT(1X,90("-"))

	RETURN
ENDsubroutine  GCA_PARGR
!------------------------------------------------------------------------------
program test

  use GCAEOS_parameters
  implicit none
  
  integer, parameter :: inputFile = 1, outputFile = 2

  integer :: i, ios, j, NC, n_deriv, t_deriv
  real(pr) :: Ar, ArV, ArT, ArTV, ArV2, ArV3, ArT2, T, V
  real(pr), dimension(:), allocatable :: Arn, ArVn, ArTn, n
  real(pr), dimension(:,:), allocatable :: Arn2
  
  open (unit = inputFile, file = 'input.txt', status = "old", access = "sequential")
  open (unit = outputFile, file = 'output.txt')
  read (inputFile, *) NC, NG, NGA
  call GCA_PARGR (NC, inputFile, outputFile)
  call GCA_PARMOL (NC, inputFile, outputFile)
  allocate (n(NC), Arn(NC), ArVn(NC), ArTn(NC), Arn2(NC,NC))
  n_deriv = 2
  t_deriv = 2
  do !while (ios /= 0)

    read (inputFile, *, iostat = ios) T, V, n(:NC)

    if (ios /= 0) exit

    call GCA_T_parameters (T, NC, t_deriv)
    call GCAEOS_Ar ( NC, n_deriv, t_deriv, T, V, n, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2, ArV3)
    write (outputFile, *)
    write (outputFile, *) "Ar = 	", Ar
    write (outputFile, *) "ArV =	", ArV
    write (outputFile, *) "ArT =	", ArT
    write (outputFile, *) "ArTV=	", ArTV
    write (outputFile, *) "ArV2=	", ArV2
    write (outputFile, *) "ArV3=	", ArV3
    write (outputFile, *) "ArT2=	", ArT2
    write (outputFile, '(A, <NC>(A, G))') "Arn= ", ("	", Arn(i), i = 1, NC)
    write (outputFile, '(A, <NC>(A, G))') "ArVn=", ("	", ArVn(i), i = 1, NC)
    write (outputFile, '(A, <NC>(A, G))') "ArTn=", ("	", ArTn(i), i = 1, NC)
    write (outputFile, '(A, <NC>(A, G))') "Arn2=", ("	", Arn2(i,1), i = 1, NC)
    do j = 2, NC
      write (outputFile, '(A, <NC>(A, G))') ".", ("	", Arn2(i,j), i = 1, NC)
    enddo

  enddo
  stop
  
endprogram test
!   
  
!--------------------------------------------------------------------------------
!
!
!	Halla la solución del sistema
!	                                 U · x = b
!                                      =   -   -
!
!	por sustitición hacia atrás, complementando la subrutina LUDcmp que
!	descompone a A en U*L.
!	indx es el vector de pivoteo para b.
!
      SUBROUTINE LUBksb(A,n,np,indx,b)
      INTEGER n,np,indx(n)
      REAL*8 a(np,np),b(n)
      INTEGER i,ii,j,ll
      REAL*8 sum
      ii=0
      do i=1,n

        ll=indx(i)
        sum=b(ll)
        b(ll)=b(i)
        if (ii.ne.0)then

          do j=ii,i-1

            sum=sum-a(i,j)*b(j)

	    enddo

        else if (sum.ne.0.d0) then

          ii=i

        endif
        b(i)=sum

	enddo
      do i=n,1,-1

        sum=b(i)
        do j=i+1,n
          sum=sum-a(i,j)*b(j)
	  enddo
        b(i)=sum/a(i,i)

	enddo
      return
      ENDsubroutine
!--------------------------------------------------------------------------------
!
!	LUDcmp halla la matriz U tal que
!
!	                         A = U · L
!	                         =   =   =
!	Donde U es una matriz "diagonal superior" y L "diagonal inferior
!	con sus elementos diagonales unitarios".
!
      SUBROUTINE LUDcmp(a,n,np,indx,d)
      INTEGER n,np,indx(n),NMAX
      REAL*8 d,a(np,np),TINY
      PARAMETER (NMAX=500,TINY=1.0e-20)
      INTEGER i,imax,j,k
      REAL*8 aamax,dum,sum,vv(NMAX)
      d = 1.D0
!      write(*,*)"Segunda linea de LUDcmp -------------------------"
!      do lil = 1, N
!	  write(*,'("| ",<N>(E15.8,X)," |")')A(lil,:N)
!	enddo
      do i=1,n

        aamax=0.D0
        do j=1,n

          if (abs(a(i,j)).gt.aamax) aamax=dabs(a(i,j))

	  enddo
	  if(aamax.EQ.0.d0)then

	    write(*,'(/,"Matriz singular en LUDcmp",/)')
!	    stop

	  endif
        vv(i)=1.D0/aamax
	enddo
      do j=1,n

        do i=1,j-1

          sum=a(i,j)
          do k=1,i-1

            sum=sum-a(i,k)*a(k,j)

	    enddo
          a(i,j)=sum

	  enddo
        aamax=0.D0
        do i=j,n

          sum=a(i,j)
          do k=1,j-1

            sum = sum - a(i,k)*a(k,j)

	    enddo
          a(i,j)=sum
          dum=vv(i)*dabs(sum)
! 	    imax = 1
          if (dum.ge.aamax) then

            imax=i
            aamax=dum

          endif

	  enddo
        if (j.ne.imax)then

          do k=1,n

!		write(50,*)k
            dum=a(imax,k)
            a(imax,k)=a(j,k)
            a(j,k)=dum
	    enddo
          d=-d
          vv(imax)=vv(j)

        endif
        indx(j)=imax
        if(a(j,j).eq.0.d0)a(j,j)=TINY
        if(j.ne.n)then

          dum=1./a(j,j)
          do i=j+1,n

            a(i,j)=a(i,j)*dum

	    enddo
        endif

	enddo
!
      return
      ENDsubroutine
!
!--------------------------------------------------------------------------------
!-------------------------------------------------------------------
!
! Function to count blanck spaces at the end of a string.
!
integer function strlen(st)

    integer        :: i
    character      :: st*(*)

    i = len(st)
    do while (st(i:i) == ' ')
      i = i - 1
    enddo
    strlen = i
    return
end function strlen
!
!---
!------------------------------------------------------------------------------
!
!  This subroutine reads group configuration per compound and sorts them ascending.
!
!  It works for any "contribution".
!
subroutine group_reading (inputFile, database_size, NC, NGM, NG, ny, iGroup)

	implicit none
	integer                                :: i, ii, ij, iTop, j, j1, j2, jj

	integer, intent(in)                    :: database_size, inputFile, NC, NG, NGM
	integer, dimension(2*(NG+1))           :: idg_ny
	integer, dimension(NC,NGM+1)           :: idG, NNy

	integer, dimension(NGM), intent(out)   :: iGroup
	integer, dimension(NC,NG), intent(out) :: ny


	idg_ny = 0
	iGroup(:NGM) = database_size + 1
	DO 1 I = 1, NC

	  read (inputFile, *) (idg_ny(J), J = 1, 2*NG)
	  DO 2 J = 1, NG + 1

	    IDG(I,J) = idg_ny(2*J - 1)  !identified which is the group J in compound I
	    NNY(I,J) = idg_ny(2*J)      !number of groups J in compound I. Note that variable NNY is different fron NY, but related.

2	  enddo

	  II = 1
	  IJ = 1

!  Sorts ascending the attractive group ID numbers.

7	  if (idG(i,ij) /= 0) then !idG(i,ij) = 0 at the end of the read.

	      if (idG(i,ij) <= iGroup(ii)) then

	        if (idG(i,ij) /= iGroup(ii)) then

	          iTop = NGM - II
	          if (iTop /= 0) then

	            DO 6 J = 1, ITOP

	              J1 = NGM - J ! exchanges iGroup(j) with j+1
	              J2 = J1+1
	              IGROUP(J2)=IGROUP(J1)

6	            enddo

	          endif
8	          IGROUP(II)=IDG(I,IJ)

	        endif
5	        IJ=1+IJ

	      endif
4	      II = 1 + II

	    if (II <= NGM) goto 7

	  endif

1	enddo
!
!  Generate compound group contribution for the NG groups.
!  Result is stored in NY matrix.
!
	DO 10 I = 1, NC
	  DO 31 J = 1, NG

	    NY(I,J) = 0
	    JJ = 1
9	    if (idG(i,jj) /= 0) then

	      do while (jj <= NG)

	        if (idG(i,jj) == iGroup(j)) then

!	          Number of j groups in the I-th compound
	          NY(I,J) = NNY(I,JJ)
	          exit

	        else

32	          JJ = JJ + 1

	        endif

	      enddo

	    endif

31	  enddo
10 	enddo
!-----------------------------------------------------------------------
	return
endsubroutine group_reading
!---------------------------------------------------------------------------------------------
!
!
!	OptiNewton halla el valor máximo de la función Q :
!
!	                          Qmax = A/RT|assoc,eq.
!
!---------------------Francisco, 14/07/2011------durante v-1.8.0---------
!	Cálculo de la fraccion no asociada, como se muestra en el libro
!	"Thermodynamic models: Fundamentals & computational aspects" de Mollerup & Michelsen y
!	en M.Michelsen Ind.Eng.Chem.Res. 45(2006)8449-8453.
!
!	Siendo Lmáx = Aas/RT|eq:
!		cuando grad(Lmax,X) = 0, se obtiene la formula general de cál-
!		culo de las fracciones no asociadas.
!
!	Siendo que se trata de una optimizacion de L iterando sobre X, se re-
!	suelve por Newton-Raphson.
!           H (X(u + 1) - X(u)) + g = 0
!
!	Pasos:
!     calcular/estimar X
!     Calcula g
!     calcula H
!     resolver DX: X = X + DX
!   1 si L no aumenta,
!           X = X + alfa·DX    #alfa = 0.5
!           ir a 1
!     fin
!
!	El cálculo de las derivadas con respecto a V de la fracción no aso-
!	ciada Xs, están basadas en la modificación de A.E.Andreatta (ver Tesis
!	PhD y T.M.Soria y col. Fluid Phase Equilib. 302(2011)1-9) al traba-
!	jo de S.P.Tan y col. Ind.Eng.Chem.Res. 43(2004)203-208.
subroutine OptiNewton (maxit, NTS, sm, Delta, rho, X, H, indx, in)
!
	implicit real*8 (a-h, o-z)
!
!  Número máximo de iteraciónes
!  parameter(maxit = 1000)
!
!  Parámetros de entrada de asociación
	dimension delta(NTS,NTS),sm(NTS)
!
!  Parámetros de salida e intermedios
	dimension X(NTS), Xnew(NTS), g(NTS), H(NTS,NTS), minXindx(1), indx(NTS)
!
!  Parámetros auxiliares
	dimension Xold(NTS), DX(NTS), A(NTS,NTS), gnew(NTS), Hnew(NTS,NTS)
!
!  Cálculo inicial.
	call Qfunction (NTS, X, sm, rho, Delta, Q, g, H)
	im = 0
!
!  Comienzo del lazo de convergencia
	do in = 1, maxit
!
!  Valores de variables auxiliares
	  im = 1 + im
! 	  A = H
	  DX = -g
!
!  Resolviendo sistema de ecuaciones lineales
	  call LUDcmp (H, NTS, NTS, indx, d)
	  call LUBksb (H, NTS, NTS, indx, DX)
!	  Reiniciando alfa
	  alpha = 1
!
!	  Calculando nuevo X
1	  do i = 1, NTS
	    Xnew(i) = X(i) + alpha*DX(i)
!
!	    Si una fracción es negativa de disminuye pero no se hace 0
	    if (Xnew(i) <= 0) then
	      Xnew(i) = X(i)/5
	    endif
	  enddo
!
!	  Salida del lazo de convergencia si el error es menos que una tolerancia.
	  if (maxval(dabs(alpha*DX)) <= 1.d-15)exit
!
!	  Nuevo valor de Q:
2	  call Qfunction (NTS, Xnew, sm, rho, Delta, Qnew, gnew, Hnew)
!
!	  Aumentó Q?
	  if (Qnew > Q*(1 + 1.D-14)) then

3	    Q = Qnew
	    X = Xnew
	    g = gnew
	    H = Hnew

	  else

!	    Si no lo hizo, disminuye a la 1/3 del paso.
	    alpha = alpha/3.
	    im = im + 1
	    goto 1

	  endif
	enddo
!
	return
	stop
100	format(5(F10.8,2X))
	endsubroutine
!---------------------------------------------------------------------------------------------
!
!
!	La subrutina Qfunction calcula el valor de la función Q, su gra-
!	diente y Hessiano para el cálculo de segundo orden de la fracción
!	no asociada, según lo sugerido por M. L. Michelsen, IECR 2002, 45,
!	8449-8453.
!
subroutine Qfunction (NTS, X, sm, rho, Delta, Q, g, H)
!
!	Q = Sum(sm(k)·(ln X(k) - X(k) + 1) - 1/2·Sum(Sum(sm(k)·sm(l)·Delta(k,l)·X(l)/V),l=1,NST),k=1,NST)
!
!	  = Q1 + Q2
!
!	g(k) = sm(k)/X(k) - sm(k) - Sum(sm(k)*sm(l)*Delta(k,l)*X(l)/V),l=1,NST)
!
!	  = sm(k)/X(k) - sm(k) - SUMA
!
!	"H"(k,l) = -(sm(k) + SUMA)/X(k)*d(k,l) - sm(k)*sm(l)*Delta(k,l)/V
!
!	Donde: sm(k)      = es la cantidad de moles de sitios "k"
!	       X(k)       = es la fracción de sitio "k" no asociada
!	       Delta(k,l  = fuerza de asociación entre sitios "k" y "l"
!	       NST        = número de sitios totales
!	       d(k,l)	= delta de Kronocker, = 1 si "l" = "k", sino = 0.
!	       g(k)       = gradiente de Q en la dirección "k"
!	      "H"(k,l)   = hessiano k,l
!	nota1: tomo a rho = 1/V donde V = vol total. Asume que son iguales porque los moles están normalizados (creo).
!
!	Francisco, febrero de 2010.
!
!	---------------------------------------
!	Siendo que cada vez que se corta un cálculo, el programa corta casi siempre en esta subrutina.
!	Eso indica que esta es un cuello de botella, por eso, comprimí­ el cálculo de las variables
!	Q, g y H en la menor cantidad de lazos posible. v-1.9.18
!
	implicit real*8 (a-h,o-z)
	real(8), parameter :: macheps = epsilon(1.D0)
	dimension X(NTS), sm(NTS), Delta(NTS,NTS), g(NTS), H(NTS,NTS)
!
!	Iniciación
	Q1 = 0
	Q2 = 0
	g = 0
	H = 0
!
!	Cálculo de Q1, gradiente y hessiano:
	do k = 1,NTS
	  if (sm(k) > 2*macheps) then

	    do l = 1,NTS

	      if (Delta(l,k) > 0 .AND. sm(l) > 2*macheps) then
	        H(l,k) = -sm(k)*sm(l)*Delta(l,k)*rho
!	        Nota: g(k) aún NO ES el gradiente_k. Fran 18/02/2010.
	        g(k) = g(k) - H(l,k)*X(l)
	        Q2 = Q2 + H(l,k)*X(k)*X(l)/2
	      endif

	    enddo
	    H(k,k) = H(k,k) - (sm(k) + g(k))/X(k)
!	    Para evitar elementos nulos en la diagonal.
	    if (H(k,k) == 0.0D0) H(k,k) = 1.0D-20
	    Q1 = Q1 + sm(k)*(dlog(X(k)) - X(k) + 1)
!
!	    Ahora sí­, g es el gradiente_k:
	    g(k) = sm(k)/X(k) - sm(k) - g(k)

	  else

! 	    Trace site, deactivated from calculation although they have their
!	    own X at infinite dilution:
	    H(k,k) = 1
	    X(k) = 	1D0/(1 + sum(rho*sm(:NTS)*X(:NTS)*Delta(:NTS,k)) )

	  endif

	enddo
!
!	Cálculo de Q:
	Q = Q1 + Q2
!
	return
endsubroutine
!--------------------------------------------------------------------------------
