MODULE MieMultiLayers
!This is an adaptation (done by V.Akimkin) to 'modern' FORTRAN of the code n-mie4q.for written by N.V. Voshchinnikov
!Jan 2014 updates allow large size parameters x
USE Constants,  only : WP
implicit none
integer maxmax
 CONTAINs

!--------------------------------------------------------------------
! **********   shexqn2 - Spheres: n-layers
!                        Theory: exact
!                        Results: efficiency factors
! January 2014, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE shexqn2(n_l,ri_n,aa,x,qext,qsca,qabs,qbk,qpr,alb,g)
    implicit none
    integer, parameter :: n_layers=3, nterms=1000000 !Maximum (not actual/desired) number of layers and nterms
!    integer, parameter :: n_layers=3, nterms=10000 
    integer,    intent(IN)  :: n_l
    complex(WP), intent(IN) :: ri_n(n_l)
    real(WP),   intent(IN)  :: aa(n_l),x
    real(WP),   intent(OUT) :: qext,qsca,qabs,qbk,qpr,alb,g
    real(WP)    :: xx(n_layers),d1x(nterms)
    complex(WP) :: RA(nterms), RB(nterms), rd3x(nterms),rd1(nterms)
    complex(WP) :: rd3(nterms),sd1(nterms),sd3(nterms),rq(nterms)
    real(WP)    :: AX,ari,ari1
    complex(WP) :: rd11(nterms),rzetax(0:nterms)
    integer     :: i,j,NUM,NUM2,NUM1
    real(WP)    :: psix(0:nterms)
    complex(WP) :: rrd1(n_layers,nterms),rrd3(n_layers,nterms),srd1(n_layers,nterms),srd3(n_layers,nterms),rrq(n_layers,nterms)


        xx=0._WP;d1x=0._WP;RA=0._WP;RB=0._WP;rd3x=0._WP;rd1=0._WP;rd3=0._WP;sd1=0._WP;sd3=0._WP;rq=0._WP
        rd11=0._WP;rzetax=0._WP;psix=0._WP;rrd1=0._WP;rrd3=0._WP;srd1=0._WP;srd3=0._WP;rrq=0._WP;
        AX      = 1.0_WP / x
        xx(1)   = x * aa(1)
        xx(n_l) = x
        do i = 2, n_l - 1
            xx(i) = 0.0_WP
            do j = 1, i
                xx(i) = xx(i) + aa(j)
            end do
            xx(i) = x * xx(i)
        end do

        !d1(x), rd3(x), rc(x)
        NUM = NM(x)
        if(NUM.gt.nterms) then
            write(*,*) 'nterms, NUM=', nterms, NUM
            stop 'nterms must be larger than NUM'
        end if

        CALL AAx(AX,NUM,d1x)
        CALL d3psizx(x,NUM,d1x,rd3x,psix(0:NUM),rzetax(0:NUM))

        ari = abs(RI_n(1))
        do i = 2, n_l
            ari1 = abs(RI_n(i))
            if(ari1.gt.ari) ari = ari1
        end do

        NUM2=NM(ari*X)
        if(NUM2.gt.nterms) then
            write(*,*) 'nterms, NUM2=', nterms, NUM2
            stop 'nterms must be larger than NUM2'
        end if
        !write(*,*) "NUM,NUM2=",NUM,NUM2

        !rd11(m_1*x_1)
        CALL AA1(ri_n(1)*xx(1),NUM2,rd11)
        do i = 2, n_l
            !rd1(m_i*x_i-1), rd3(m_i*x_i-1)
            CALL d13z(ri_n(i)*xx(i-1),NUM2,rd1,rd3)
            do j = 1, NUM2
                rrd1(i,j) = rd1(j)
                rrd3(i,j) = rd3(j)
            end do
            !rd1(m_i*x_i), rd3(m_i*x_i)
            CALL d13z(ri_n(i)*xx(i),NUM2,rd1,rd3)
            do j = 1, NUM2
                srd1(i,j) = rd1(j)
                srd3(i,j) = rd3(j)
            end do
        end do

    do i = 2, n_l
        do j = 1, NUM2
            rd1(j) = rrd1(i,j)
            rd3(j) = rrd3(i,j)
            sd1(j) = srd1(i,j)
            sd3(j) = srd3(i,j)
        end do
        !rq(m_i*x_(i-1)/m_i*x_i)
        CALL rqz(ri_n(i)*xx(i-1),ri_n(i)*xx(i),xx(i-1),xx(i),NUM2,rd1,rd3,sd1,sd3,rq)
        do j = 1, NUM2
            rrq(i,j) = rq(j)
        end do
    end do
        CALL ABn2(n_l,RI_n,ax,NUM,NUM1,RA,RB,psix(0:NUM),rzetax(0:NUM),rrd1(1:n_l,1:NUM),rrd3(1:n_l,1:NUM), &
                  srd1(1:n_l,1:NUM),srd3(1:n_l,1:NUM),rrq(1:n_l,1:NUM),rd11(1:NUM))
        CALL QQ1(AX,NUM1,QEXT,QSCA,qbk,qpr,RA,RB)
        qabs=qext-qsca
        alb=qsca/qext
        g=(qext-qpr)/qsca
    END SUBROUTINE shexqn2


!--------------------------------------------------------------------
! NM-auxiliary function for AA1 & BESSEL
!    (number NM is calculated using X)
! see: Trudy Astronom. Observ. LGU V.28,P.14,1971
!    for X>1 value of NM was increased
! August 1989, AO LGU
!--------------------------------------------------------------------
    FUNCTION NM(x)
    implicit none
    real(WP) :: x
    integer  :: NM
        if(x.lt.1.0_WP) then
            NM=int(7.5_WP*x+9.0_WP)
        elseif(x.gt.1e2_WP) then
            NM=int(1.0625_WP*x+28.5_WP)
        else
            NM=int(1.25_WP*x+15.5_WP)
        endif
    END FUNCTION NM

!--------------------------------------------------------------------
! AAx-subroutine for calculations of the ratio of the derivative
!    to the function for Bessel functions of half order with
!    the real argument: J'(N)/J(N).
!    The calculations are given by the recursive expression
!    ``from top to bottom'' beginning from N=NUM.
!    RU-array of results.
!    A=1/X (X=2*PI*A(particle radius)/LAMBDA - size parameter).
! March 1999, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE AAx(a,NUM,RU)
    implicit none
    real(WP), intent(IN)  :: a
    integer,  intent(IN)  :: NUM
    real(WP), intent(OUT) :: RU(NUM)
    integer               :: j,i,i1
    real(WP)              :: s1
        RU(NUM)=(NUM+1.0_WP)*a
        DO j=1,NUM-1
            i=NUM-j
            i1=i+1
            s1=i1*a
            RU(i)=s1-1.0_WP/(RU(i1)+s1)
        enddo
    END SUBROUTINE AAx

!--------------------------------------------------------------------
! d3psizx-subroutine for calculations of the ratio of the derivative
!    to the function for Riccati-Bessel functions of half order with
!    the real argument: zeta'(N)/zeta(N)
!    and functions: psi(N), zeta(N).
!    The calculations are given by the recursive expression
!    ``from bottom to top'' beginning from N=0.
!    rd3x, psix, rzetax-arrays of results.
!    X - size parameter
! January 2014, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE d3psizx(x,NUM,d1x,rd3x,psix,rzetax)
    implicit none
    integer,     intent(IN)  :: NUM
    real(WP),    intent(IN)  :: x, d1x(NUM)
    complex(WP), intent(OUT) :: rd3x(NUM),rzetax(0:NUM)
    real(WP),    intent(OUT) :: psix(0:NUM)
    complex(WP)              :: s1,rpsizeta(NUM),rd30,rpsizeta0
    real(WP)                 :: ax,d10,a1
    integer                  :: i

        s1 = (0.0_WP,1.0_WP)
        ax = 1.0_WP / x

        !n=0
        rd30 = s1
        d10 = ax - 1.0_WP / (ax + d1x(1))
        rpsizeta0 = (1.0_WP - (cos(2.0_WP*x) + s1 * sin(2.0_WP*x))) / 2.0_WP
        psix(0) = sin(x)
        rzetax(0) = sin(x) - s1 * cos(x)

        !n=1
        rpsizeta(1) = rpsizeta0 * (ax - d10) * (ax - rd30)
        rd3x(1) = d1x(1) + s1 / rpsizeta(1)
        psix(1) = psix(0) * (ax - d10)
        rzetax(1) = rzetax(0) * (ax - rd30)

        maxmax=NUM
        do i = 2, NUM
            a1 = i * ax
            rpsizeta(i) = rpsizeta(i-1) * (a1 - d1x(i-1)) * (a1 - rd3x(i-1))
            rd3x(i) = d1x(i) + s1 / rpsizeta(i)
            psix(i) = psix(i-1) * (a1 - d1x(i-1))
            if(abs(rzetax(i-1)).gt.1e300_WP) then
                maxmax=i
                write(*,*) 'rzetax is too large, no further calculation'
                write(*,'(a,2i15,55e25.5e5)') 'd3psizx',i,NUM,psix(i),rzetax(i-1),a1,rd3x(i-1)
                return
            endif
            rzetax(i) = rzetax(i-1) * (a1 - rd3x(i-1))
        end do
    END SUBROUTINE d3psizx

!--------------------------------------------------------------------
! AA1-subroutine for calculations of the ratio of the derivative
!    to the function for Bessel functions of half order with
!    the complex argument: J'(N)/J(N).
!    The calculations are given by the recursive expression
!    ``from top to bottom'' beginning from N=NUM.
!    RU-array of results.
!    A=1/X (X=2*PI*A(particle radius)/LAMBDA - size parameter).
!    RI - complex refractive index.
! August 1989, AO LGU
!--------------------------------------------------------------------
    SUBROUTINE AA1(rx,NUM,RU)
    implicit none
    complex(WP), intent(IN)  :: rx
    integer,     intent(IN)  :: NUM
    complex(WP), intent(OUT) :: RU(NUM)
    complex(WP)              :: S,S1
    integer                  :: j,i,i1
        S = 1.0_WP / rx
        RU(NUM)=(NUM+1.0_WP)*S
        DO j=1,NUM-1
            i  = NUM - j
            i1 = i + 1
            S1 = i1 * S
            RU(i)=S1-1.0_WP/(RU(i1)+S1)
        enddo
    END SUBROUTINE AA1

!--------------------------------------------------------------------
! D13Z-subroutine for calculations of the ratios of the derivative
!    to the function for Riccati-Bessel functions of half order with
!    the complex argument: psi'(N)/psi(N), zeta'(N)/zeta(N).
!    The calculations are given by the recursive expression
!    ``from bottom to top'' beginning from N=0.
!    rd1, rd3-arrays of results.
!    rx - (refr. index) * (size parameter)
! January 2014, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE d13z(rx,NUM,rd1,rd3)
    implicit none
    complex(WP), intent(IN)  :: rx
    integer,     intent(IN)  :: NUM
    complex(WP), intent(OUT) :: rd1(NUM),rd3(NUM)
    complex(WP)              :: rpsizeta(NUM),s1,rd30,rd10,rx1,rpsizeta0,r1
    real(WP)                 :: x,y
    integer                  :: i

        s1 = (0.0_WP,1.0_WP)
        x = real(rx)
        y = aimag(rx)
        if(y.lt.-150._WP) stop '[d13z] too large y'
        rx1 = 1.0_WP / rx

        CALL AA1(rx,NUM,rd1)

        !n = 0
        rd30 = s1
        rd10 = rx1 - 1.0_WP / (rx1 + rd1(1))
        rpsizeta0 = (1.0_WP - (cos(2.0_WP*x) + s1 * sin(2.0_WP*x))*exp(-2.0_WP*y)) / 2.0_WP

        !n = 1
        rpsizeta(1) = rpsizeta0 * (rx1 - rd10) * (rx1 - rd30)
        rd3(1) = rd1(1) + s1 / rpsizeta(1)

        do i = 2, NUM
            r1 = i * rx1
            rpsizeta(i) = rpsizeta(i-1) * (r1 - rd1(i-1)) * (r1 - rd3(i-1))
            rd3(i) = rd1(i) + s1 / rpsizeta(i)
        end do
    END SUBROUTINE d13z

!--------------------------------------------------------------------
! RQZ-subroutine for calculations of the ratios of functions:
!    [psi(N,z1)/zeta(N,z1)]/[psi(N,z2)/zeta(N,z2)].
!    The calculations are given by the recursive expression
!    ``from bottom to top'' beginning from N=0.
!    rq-arrays of results.
!    rx1,rx2 - (refr. index) * (size parameters)
!    x1,x2 -  size parameters
! January 2014, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE rqz(rx1,rx2,x01,x02,NUM,rd1,rd3,sd1,sd3,rq)
    implicit none
    real(WP),    intent(IN)  :: x01,x02
    integer,     intent(IN)  :: NUM
    complex(WP), intent(IN)  :: rx1,rx2,rd1(NUM), rd3(NUM), sd1(NUM), sd3(NUM)
    complex(WP), intent(OUT) :: rq(NUM)
    real(WP)                 :: x1,y1,x2,y2,xx2
    complex(WP)              :: rq0,rd30,sd30,s1
    integer                  :: i

        s1 = (0.0_WP,1.0_WP)
        x1 = real(rx1)
        y1 = aimag(rx1)
        x2 = real(rx2)
        y2 = aimag(rx2)

        !n = 0
        rq0 = (exp(-s1*2.0_WP*x1)-exp(-2.0_WP*y1)) / (exp(-s1*2.0_WP*x2)-exp(-2.0_WP*y2)) * exp(-2.0_WP*(y2-y1))
        rd30 = 1.0_WP/rx1 - 1.0_WP / (1.0_WP/rx1 + rd3(1))
        sd30 = 1.0_WP/rx2 - 1.0_WP / (1.0_WP/rx2 + sd3(1))

        !n = 1
        xx2 = (x01/x02)**2
        rq(1) = rq0 * xx2 * ((rx2*sd1(1)+1.0_WP) * (1.0_WP-rx2*sd30)) / ((rx1*rd1(1)+1.0_WP) * (1.0_WP-rx1*rd30))

        DO i = 2, NUM
            rq(i) = rq(i-1)* xx2 * ((rx2*sd1(i)+i) * (i-rx2*sd3(i-1))) / ((rx1*rd1(i)+i) * (i-rx1*rd3(i-1)))
        end do
    END SUBROUTINE rqz


!--------------------------------------------------------------------
! ABn2-subroutine for calculations of the complex coefficients
!    A(N), B(N) for n-layered spheres.
!    n_l - number of layers
!    RI_n(i) - complex refractive indices for innermost layer (1),
!    layer2, ... (i = 1, n_l)
!    The coefficients are calculated up to the number NUM1.LE.NUM,
!    for which |A(N)**2+B(N)**2|.LE.10**(-40)
!    RA-array of coefficients A(N), RB-array of coefficients B(N)
! January 2014, AI SPbU
!--------------------------------------------------------------------
    SUBROUTINE ABn2(n_l,ri_n,ax,NUM,NUM1,RA,RB,psix,rzetax,rrd1,rrd3,srd1,srd3,rrq,rd11)
    implicit none
    integer,    intent(IN)  :: n_l,NUM
    complex(WP), intent(IN)  :: ri_n(n_l),rzetax(0:NUM),rrd1(n_l,NUM),rrd3(n_l,NUM)
    complex(WP), intent(IN)  :: srd1(n_l,NUM),srd3(n_l,NUM),rrq(n_l,NUM),rd11(1:NUM)
    real(WP),   intent(IN)  :: ax,psix(0:NUM)
    integer,    intent(OUT) :: NUM1
    complex(WP), intent(OUT) :: RA(NUM), RB(NUM)
    real(WP)                :: psi
    complex(WP)              :: rzet,rg1a,rg3a,rg1b,rg3b,sha(n_l),shb(n_l)
    integer                 :: i,j

        NUM1=NUM
        RA=0.0_WP
        RB=0.0_WP
        DO i = 1, NUM
            sha(1) = rd11(i)
            shb(1) = rd11(i)
            DO j = 2, n_l
                rg1a = ri_n(j) * sha(j-1) - ri_n(j-1) * rrd1(j,i)
                rg3a = ri_n(j) * sha(j-1) - ri_n(j-1) * rrd3(j,i)
                rg1b = ri_n(j-1) * shb(j-1) - ri_n(j) * rrd1(j,i)
                rg3b = ri_n(j-1) * shb(j-1) - ri_n(j) * rrd3(j,i)

                sha(j) = (rg3a * srd1(j,i) - rrq(j,i) * rg1a * srd3(j,i)) / (rg3a - rrq(j,i) * rg1a)
                shb(j) = (rg3b * srd1(j,i) - rrq(j,i) * rg1b * srd3(j,i)) / (rg3b - rrq(j,i) * rg1b)
            end do

            psi  = psix(i-1)
            rzet = rzetax(i-1)

            if(abs(rzet).gt.1e300_WP) write(*,'(a,i10,55e15.5)') "INSIDE ABn2-1",i,(sha(n_l) / ri_n(n_l) + i * ax)
            if(abs(rzet).gt.1e300_WP) write(*,'(a,55e15.5)') "INSIDE ABn2-2",rzetax(i),rzet
            if(abs(rzet).gt.1e300_WP) write(*,'(a,55e15.5)') "INSIDE ABn2-3",((sha(n_l) / ri_n(n_l) + i * ax) * rzetax(i) - rzet)
            if(i.gt.maxmax) stop 'Larger maxmax is needed'
            RA(i) = ((sha(n_l) / ri_n(n_l) + i * ax) * psix(i) - psi) / ((sha(n_l) / ri_n(n_l) + i * ax) * rzetax(i) - rzet)
            RB(i) = ((ri_n(n_l) * shb(n_l) + i * ax) * psix(i) - psi) / ((ri_n(n_l) * shb(n_l) + i * ax) * rzetax(i) - rzet)
            !RA(i) = ((sha(n_l) / ri_n(n_l) + i * ax) * psix(i) - psi) / (rzetax(i) *( (sha(n_l) / ri_n(n_l) + i * ax) - rzet)
            !RB(i) = ((ri_n(n_l) * shb(n_l) + i * ax) * psix(i) - psi) / ((ri_n(n_l) * shb(n_l) + i * ax) * rzetax(i) - rzet)
            if(abs(RA(i))+abs(RB(i)).le.1e-40_WP) then
                NUM1=i
                !write(*,*) "SKORO",NUM1
                return
            endif
        end do
    END SUBROUTINE ABn2

!     SUBROUTINE ABn2_modified(n_l,ri_n,ax,rzeta0,psi0,NUM,NUM1,RA,RB,psix,rzetax,rrd1,rrd3,srd1,srd3,rrq,rd11)
!     implicit none
!     integer,    intent(IN)  :: n_l,NUM
!     complex(WP), intent(IN)  :: ri_n(n_l),rzeta0,rzetax(NUM),rrd1(n_l,NUM),rrd3(n_l,NUM),srd1(n_l,NUM),srd3(n_l,NUM),rrq(n_l,NUM),rd11(1:NUM)
!     real(WP),   intent(IN)  :: ax,psi0,psix(NUM)
!     integer,    intent(OUT) :: NUM1
!     complex(WP), intent(OUT) :: RA(NUM), RB(NUM)
!     real(WP)                :: psi
!     complex(WP)              :: rzet,rg1a,rg3a,rg1b,rg3b,sha(n_l),shb(n_l)
!     integer                 :: i,j
!
!         NUM1=NUM
!         RA=0.0_WP
!         RB=0.0_WP
!         DO i = 1, NUM
!             sha(1) = rd11(i)
!             shb(1) = rd11(i)
!             DO j = 2, n_l
!                 rg1a = ri_n(j) * sha(j-1) - ri_n(j-1) * rrd1(j,i)
!                 rg3a = ri_n(j) * sha(j-1) - ri_n(j-1) * rrd3(j,i)
!                 rg1b = ri_n(j-1) * shb(j-1) - ri_n(j) * rrd1(j,i)
!                 rg3b = ri_n(j-1) * shb(j-1) - ri_n(j) * rrd3(j,i)
!
!                 sha(j) = (rg3a * srd1(j,i) - rrq(j,i) * rg1a * srd3(j,i)) / (rg3a - rrq(j,i) * rg1a)
!                 shb(j) = (rg3b * srd1(j,i) - rrq(j,i) * rg1b * srd3(j,i)) / (rg3b - rrq(j,i) * rg1b)
!             end do
!
!             if(i.eq.1) then
!                 psi  = psi0
!                 rzet = rzeta0
!             else
!                 psi  = psix(i-1)
!                 rzet = rzetax(i-1)
!             end if
!             if(abs(rzet).gt.1e300_WP) write(*,'(a,i10,55e15.5)') "INSIDE ABn2-1",i,(sha(n_l) / ri_n(n_l) + i * ax)
!             if(abs(rzet).gt.1e300_WP) write(*,'(a,55e15.5)') "INSIDE ABn2-2",rzetax(i),rzet
!             if(abs(rzet).gt.1e300_WP) write(*,'(a,55e15.5)') "INSIDE ABn2-3",((sha(n_l) / ri_n(n_l) + i * ax) * rzetax(i) - rzet)
!             if(i.gt.maxmax) stop 'Larger maxmax is needed'
!             RA(i) = ((sha(n_l) / ri_n(n_l) + i * ax) * psix(i) - psi) / ((sha(n_l) / ri_n(n_l) + i * ax) * rzetax(i) - rzet)
!             RB(i) = ((ri_n(n_l) * shb(n_l) + i * ax) * psix(i) - psi) / ((ri_n(n_l) * shb(n_l) + i * ax) * rzetax(i) - rzet)
!             if(abs(RA(i))+abs(RB(i)).le.1e-40_WP) then
!                 NUM1=i
!                 write(*,*) "SKORO",NUM1
!                 return
!             endif
!         end do
!     END SUBROUTINE ABn2_modified

!--------------------------------------------------------------------
! QQ1-subroutine for calculations of the efficiency factors for
!     extinction (QEXT), scattering (QSCA), backscattering (QBK)
!     and radiation pressure (QPR) for spherical particles.
! August 1989, AO LGU
!--------------------------------------------------------------------
    SUBROUTINE QQ1(A,NUM,QEXT,QSCA,QBK,QPR,RA,RB)
    implicit none
    real(WP),   intent(IN)  :: A
    integer,    intent(IN)  :: NUM
    complex(WP), intent(IN) :: RA(NUM),RB(NUM)
    real(WP),   intent(OUT) :: QEXT,QSCA,QBK,QPR
    integer                 :: i,N
    real(WP)                :: B,C,D
    complex(WP)             :: s,r
        B=2.0_WP*A*A
        C=0.0_WP
        D=0.0_WP
        s=(0.0_WP,0.0_WP)
        r=(0.0_WP,0.0_WP)
        N=1
        do i=1,NUM-1
            N=N+2
            r=r+(i+0.5_WP)*(-1)**i*(RA(i)-RB(i))
            s=s+i*(i+2.0_WP)/(i+1.0_WP)*(RA(i)*conjg(RA(i+1))+RB(i)*conjg(RB(i+1)))+n/i/(i+1.0_WP)*(RA(i)*conjg(RB(i)))
!             if(s.ne.s) then
!                 write(*,*) i,NUM,RA(i),RB(i),RA(i+1),RB(i+1),conjg(RA(i+1)),conjg(RB(i+1)),s,n
!                 pause
!             endif
            C=C+N*real(RA(i)+RB(i))
            D=D+N*real(RA(i)*conjg(RA(i))+RB(i)*conjg(RB(i)))
        enddo
        QEXT=B*C
        QSCA=B*D
        QBK=2.0_WP*B*real(r*conjg(r))
        QPR=QEXT-2.0_WP*B*real(s)
    END SUBROUTINE QQ1

END MODULE MieMultiLayers