MODULE EfficiencyFactors
USE Constants,  only : WP,pi
USE MieMultiLayers,  only : shexqn2
implicit none
integer, parameter      :: n_l=3
complex(WP),allocatable  :: ri_n(:)
real(WP),allocatable    :: aa(:),aaa(:),vv(:)
real(WP),allocatable    :: lambda_grid_RI(:)
complex(WP), allocatable :: refractive_index(:)
real(WP),allocatable    :: lambda_grid_RI2(:)
complex(WP), allocatable :: refractive_index2(:)

integer       :: nlam_RI, nlam_RI2
character(40) :: composition_line, composition_line2
 CONTAINs

    SUBROUTINE Read_Refractive_Index
    implicit none
    character(100), parameter :: RIfile0='./input/zubko.txt'
    character(100), parameter :: RIfile1='./input/draine.txt'
    character(100), parameter :: RIfile2='./input/warren.txt'
    
   
    !character(100), parameter :: RIfile='./input/Mix_Bruggeman_Dr03_f1.0.ri'
    !character(100), parameter :: RIfile='./input/Mix_Bruggeman_Dr03_f0.1.ri'
    integer       :: iRI, iRI2
    real(WP)      :: curn,curk, curn2,curk2
    
    ! core
 !!        open(9,file=RIfile0)  ! amC 
        open(9,file=RIfile1)   ! sil
         
        read(9,'(i4,a40)') nlam_RI, composition_line
        write(*,*) 'nlam_RI=', nlam_RI, ' composition:', composition_line
        allocate(refractive_index(nlam_RI))
        allocate(lambda_grid_RI(nlam_RI))
        do iRI = 1, nlam_RI
            read(9,*) lambda_grid_RI(iRI), curn, curk
            lambda_grid_RI(iRI) = lambda_grid_RI(iRI)    !! ZUBKO to cm ? 
            refractive_index(iRI) = cmplx(curn, curk, KIND(refractive_index))
            !write(*,'(i5,7e15.5)') iRI,lambda_grid_RI(iRI),refractive_index(iRI)
        enddo
        
      ! shell   
        open(19,file=RIfile2)  ! ice
        read(19,'(i4,a40)') nlam_RI2, composition_line2
        write(*,*) 'nlam_RI=', nlam_RI2, ' composition:', composition_line2
        allocate(refractive_index2(nlam_RI2))
        allocate(lambda_grid_RI2(nlam_RI2))
        do iRI2 = 1, nlam_RI2
            read(19,*) lambda_grid_RI2(iRI2), curn2, curk2
            lambda_grid_RI2(iRI2) = lambda_grid_RI2(iRI2)   !! ZUBKO  to cm ? 
            refractive_index2(iRI2) = cmplx(curn2, curk2, KIND(refractive_index2))
            !write(*,'(i5,7e15.5)') iRI,lambda_grid_RI(iRI),refractive_index(iRI)
        enddo
        !stop
    END SUBROUTINE Read_Refractive_Index

    SUBROUTINE Calculate_Q()
    implicit none
!   integer,  parameter :: nasize=1001, nlam=1000
   real(WP), parameter :: lmin=0.90001e-1_WP, lmax=1.0001e4_WP
!   real(WP), parameter :: amin=1.0001e-4_WP, amax=1.0001e5_WP
   
!    real(WP), parameter :: lmin=1.0001e-1_WP, lmax=1.0001e4_WP
!    real(WP), parameter :: amin=1.0001e-1_WP, amax=1.0001e1_WP

     integer,  parameter :: nasize=3, nlam=500
     real(WP), parameter :: amin=1.0001e-1_WP, amax=1.0001e1_WP
!!    integer,  parameter :: nasize=10, nlam=6
 
    !real(WP), parameter :: lmin=1e-2_WP, lmax=1e1_WP
    !real(WP), parameter :: amin=1e-5_WP, amax=1e1_WP
    !real(WP), parameter :: lmin=0.9e-5_WP, lmax=1e0_WP
    !real(WP), parameter :: lmin=1e-5_WP, lmax=1e0_WP
    
    !real(WP), parameter :: amin=1e-8_WP, amax=1e1_WP
    !real(WP), parameter :: amin=1e-7_WP, amax=1e-2_WP
    !real(WP), parameter :: amin=0.7937e-7_WP, amax=0.7937e-2_WP
  
    real(WP)            :: cursize, curlam, curx, x_max = 10000.01_WP, x_min = 3.0001e-4_WP
    complex(WP)         :: curRI, curRI2
    integer             :: iasize,ilam,ivv,jvv
    real(WP)            :: vvv,qext,qsca,qabs,qbk,qpr,alb,g
    real(WP)            :: qscaO,qabsO,gO
    real(WP),allocatable   :: qqsca(:,:), qqabs(:,:), qqg(:,:)
    real(WP)            :: sizes(1:1001)
 !   real(WP),allocatable   :: qqqsca(:,:), qqqabs(:,:)

    real(WP)            :: frac_Vc = 0.50_WP
 !!!   real(WP)            :: frac_Vc = 0.75_WP

    character*20 cbuf
    
        allocate(ri_n(1:n_l))
        allocate(vv(1:n_l))  !relative volumes of sub-spheres
        allocate(aa(1:n_l))  !width of the current sub-sphere (in units of the whole sphere radius)
        allocate(aaa(1:n_l)) !external radius of the current sub-sphere (in units of the whole sphere radius)
        allocate(qqsca(1:1001,1:1000))  !
        allocate(qqabs(1:1001,1:1000))
        allocate(qqg(1:1001,1:1000))
 
 !       allocate(qqqsca(1:nlam,1:nasize))  !
 !       allocate(qqqabs(1:nlam,1:nasize))

!        vv(1:n_l)=1._WP/n_l
!        vv(1) = 1._WP/4
        vv(1) = frac_Vc / 2
        vv(2) = vv(1)
!        vv(3) = 1._WP/2
        vv(3) = 1 - frac_Vc 
        if(SUM(vv).ne.1._WP) stop 'SUM(vv).ne.1'
        aa(1) = vv(1)**(1.000001_WP/3.000001_WP)
 !       print *, ' aa1', aa(1)
        aaa(1) = aa(1)
        do ivv = 2, n_l
            vvv = 0.000001_WP 
            do jvv = 1, ivv
                vvv = vvv + vv(jvv)
 !               print *, ' --------- jvv', jvv
            end do
            aaa(ivv) = vvv**(1.000001_WP/3.000001_WP)
            aa(ivv) = aaa(ivv) - aaa(ivv-1)
            print *, ' ivv=', ivv, aaa(ivv), aa(ivv)
        end do

        open (unit=76,file='./output/C.dat')
        call date_and_time(cbuf); write(76,*) TRIM(cbuf)
        open (unit=77,file='./output/Q.dat')
        call date_and_time(cbuf); write(77,*) TRIM(cbuf)
!        if(TRIM(mrule).eq.'Bruggeman') then
        write(77,"(a, f3.0, a, f3.0, a, a,a,a)") " Core-mantle ", (vv(1)+vv(2))*100, " :", vv(3)*100, ' // ', &
            TRIM(ADJUSTL(composition_line)), " : ", TRIM(ADJUSTL(composition_line2))
!        else
!                write(77,"(a,a,a)") " Composite grain: ", TRIM(ADJUSTL(composition_line)), " Garnett mixing rule"
!        endif
        write(77,*) "Computed by V.I. using V.A. code "
        write(77,"(i4,2(1pe10.3),a)") nasize, amin, amax," = NRAD, a_1 (micron), a_NRAD (micron)"
        write(77,"(i4,2(1pe10.3),a)") nlam, lmax, lmin," = NWAV, w_1 (micron), w_NWAV (micron)"

!        do iasize=1,nasize
!!        do iasize=250,nasize
!            cursize=amin*(amax/amin)**((iasize-1e0_WP)/(nasize-1e0_WP))
!            write(77,*)
!            write(77,"(1pe9.3,a)") cursize," = radius of porous grain(micron)"
!            write(77,"(a)") "w(micron)  Q_abs     Q_sca     g=<cos>"
!            do ilam=nlam,1,-1
!                curlam=lmin*(lmax/lmin)**((ilam-1e0_WP)/(nlam-1e0_WP))
!                curx=2._WP*pi*cursize/curlam
!                call Inter1D(refractive_index,lambda_grid_RI,nlam_RI,curlam,curRI,.true.)
!                ri_n(1:n_l)=curRI 
!                !The code can calculate the opacities for layered sphere, 
!                ! but here we assume the same refractive indices for all layers

!! added by V.I.
!                if (curx .lt. x_min) then
!                   qext = 0.0_WP; qsca = 0.0_WP; qabs = 0.0_WP; g = 0.0_WP 
!                else if (curx .lt. x_max) then
!                   call shexqn2(n_l,ri_n,aa,curx,qext,qsca,qabs,qbk,qpr,alb,g)
!                   qqsca(iasize,ilam) = qsca; qqabs(iasize,ilam) = qabs; qqg(iasize,ilam) = g
!                else
!                  !qext = 2.0_WP; qsca = 1.0_WP; qabs = 1.0_WP; g = 1.0_WP 
!                   qsca = qqsca(iasize-1,ilam); qabs = qqabs(iasize-1,ilam); g = qqg(iasize-1,ilam) 
!                   qqsca(iasize,ilam) = qsca; qqabs(iasize,ilam) = qabs; qqg(iasize,ilam) = g
!                endif
               
!                write(*,'(2i4,6(2x,a,e12.5),(4x,a5,2f8.4))') iasize,ilam,' a=',cursize,'  l=',curlam, &
!                                         '  x=',curx,'Qext=',qext,'Qsca=',qsca,'Qabs=',qabs,'n,k=',ri_n(1)
!                write(77,"(e9.3,1x,e9.3,1x,e9.3,2x,e8.2)") curlam, qabs,qsca,g
!            enddo
!        enddo
       
       do ilam=nlam,1,-1
          curlam = lmin * (lmax / lmin)**((ilam - 1.000001e0_WP) / (nlam - 1.000001e0_WP))
          call Inter1D (refractive_index, lambda_grid_RI, nlam_RI, curlam, curRI, .true.)
          call Inter1D (refractive_index2, lambda_grid_RI2, nlam_RI2, curlam, curRI2, .true.)
          
!!          print *, curlam, curRI, curRI2, 'lambdam m, m'

          ri_n(1) = curRI
          ri_n(2) = curRI
          ri_n(3) = curRI2
          
 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! homo ***********************
 !!!  ri_n(3) = curRI
          
          do iasize = 1, nasize  
              cursize = amin * (amax / amin)**((iasize - 1.000001e0_WP) / (nasize - 1.000001e0_WP))
              sizes (iasize) = cursize
              curx = 2.000001_WP * pi * cursize / curlam
!             HOMOGEN 
!             qsca = qqsca(iasize,ilam); qabs = qqabs(iasize,ilam); Qext = qqg(iasize,ilam) 
!             write(*,'(2i4,6(2x,a,e12.5),(4x,a5,2f8.4))') iasize,ilam,' a=',cursize,'  l=',curlam, &
!                                         '  x=',curx,'g=',qext,'Qsca=',qsca,'Qabs=',qabs,'n,k=',ri_n(1)
    
              if (curx .lt. x_min) then
                   qscaO = 0.000001_WP; qabsO = 0.000001_WP; gO = 0.000001_WP 
                 else if (curx .lt. x_max) then
!!                  print *, ' OK'
                   call shexqn2(n_l, ri_n, aa, curx, qext, qsca, qabs, qbk, qpr, alb, g)
                   qscaO = qsca; qabsO = qabs; gO = g
                 else
                   qscaO = qscaO; qabsO = qabsO; gO = gO 
                   !qext = 2.0_WP; qsca = 1.0_WP; qabs = 1.0_WP; g = 1.0_WP 
 !!                  qsca = qqsca(iasize-1,ilam); qabs = qqabs(iasize-1,ilam); g = qqg(iasize-1,ilam) 
 !!                  qqsca(iasize,ilam) = qsca; qqabs(iasize,ilam) = qabs; qqg(iasize,ilam) = g
             
             
             
             endif
               qqsca(iasize,ilam) = qscaO; qqabs(iasize,ilam) = qabsO; qqg(iasize,ilam) = gO
   
!               write(*,'(2i4,6(2x,a,e12.5),(4x,a5,2f8.4, 2f8.4))') iasize,ilam,' a=',cursize,'  l=',curlam, &
!                       '  x=',curx,'Qext=',qscaO+qabsO,'Qsca=',qscaO,'Qabs=',qabsO,'n,k=',ri_n(1),ri_n(3)
                                     
           end do
           print *, ' ready: lambda number', ilam  
           write (76,*) curlam, (pi*sizes(iasize)*sizes(iasize)*qqabs(iasize,ilam), iasize=1,nasize)
        end do
        
        do iasize = 1, nasize
            cursize = amin * (amax/amin)**((iasize - 1.000001e0_WP) / (nasize - 1.000001e0_WP))
            write(77,*)
            write(77,"(1pe9.3,a)") cursize," = radius of grain (micron)"
            write(77,"(a)") "w(micron)  Q_abs     Q_sca     g=<cos>"
            do ilam = nlam, 1, -1
               curlam = lmin * (lmax/lmin)**((ilam - 1.000001e0_WP)/(nlam - 1.000001e0_WP))
               curx = 2.000001_WP * pi * cursize / curlam

              qabsO = qqabs(iasize,ilam); qscaO = qqsca(iasize,ilam); gO = qqg(iasize,ilam)
            
              ! write(*,'(2i4,6(2x,a,e12.5),(4x,a5,2f8.4))') iasize,ilam,' a=',cursize,'  l=',curlam, &
              !         '  x=',curx,'Qext=',qscaO+qabsO,'Qsca=',qscaO,'Qabs=',qabsO 
               write(77,"(1pe9.3,1x,1pe9.3,1x,1pe9.3,1x,1pe9.2)") curlam, qabsO, qscaO, gO
            end do
        end do
 
    END SUBROUTINE Calculate_Q

    SUBROUTINE Inter1D(F_array,Xgrid,NP,X0,F0,extrapolation)
    implicit none
    integer,     intent(IN) :: NP
    complex(WP), intent(IN) :: F_array(NP)
    real(WP),    intent(IN) :: Xgrid(NP),X0
    complex(WP), intent(OUT):: F0
    logical,     intent(IN) :: extrapolation
    real(WP)    :: X1,X2
    complex(WP) :: F1,F2,dfdx
    integer     :: ixleft,ixright
        call FindInArray(Xgrid,NP,X0,ixleft,ixright)
        X1=Xgrid(ixleft); F1=F_array(ixleft)
        X2=Xgrid(ixright); F2=F_array(ixright)
        if(ixleft.ne.ixright) then
            dfdx=(F2-F1)/(X2-X1)
        else
            dfdx=0._WP
        endif
        F0=F1+(X0-X1)*dfdx
        if(.not.extrapolation.and.X0.le.X1) F0=F1
        if(.not.extrapolation.and.X0.ge.X2) F0=F2
    END SUBROUTINE Inter1D
    
    SUBROUTINE FindInArray(x_array,nx,x,ileft,iright)
    !Finds ileft and iright=ileft+1 in an input array x_array(1:nx): x_array(ileft)<x<=x_array(iright)
    implicit none
    integer,  intent(IN)  :: nx
    real(WP), intent(IN)  :: x_array(nx),x
    integer,  intent(OUT) :: ileft,iright
    integer :: imiddle
    logical :: growing   
        growing = x_array (1) < x_array (2)
        iright=nx
        imiddle=( nx + 1 ) / 2
        ileft=1
        do while(iright-ileft.ge.2)
! V.I. change           if(x_array(imiddle).le.x) then
             if ((growing.and.x_array(imiddle).le.x).or. &
                (.not.growing.and.x_array(imiddle).ge.x)) then
                ileft=imiddle
            else
                iright=imiddle
            endif
            imiddle=(ileft+iright)/2
        enddo
    END SUBROUTINE FindInArray   


!     SUBROUTINE RunOne()
!     implicit none
!     integer  :: i,j,ix
!     real(WP) :: vvv,qext,qsca,qabs,qbk,qpr,alb,g,xcur
!     integer, parameter  :: nxtot=100
!     real(WP), parameter :: xmin=1e-2_WP,xmax=1e3_WP
!         allocate(ri_n(1:n_l))
!         allocate(aa(1:n_l))
!         allocate(aaa(1:n_l))
!         allocate(vv(1:n_l))
!         ri_n=-1e300_WP
!         ri_n(1) =(1.5910_WP,-0.92630_WP)
!         ri_n(2) =(1.5910_WP,-0.92630_WP)
!         ri_n(3) =(1.5910_WP,-0.92630_WP)
!         !ri_n(1) =(1.5910_WP,-0.92630_WP)
!         !ri_n(2) =(1.0000_WP,-0.00001_WP)
!         !ri_n(3) =(1.0000_WP,-0.00001_WP)
!         !ri_n(4) =(0.9856_WP,-0.34890_WP)
!         vv(1)=0.49_WP
!         vv(2)=0.49_WP
!         vv(3)=0.02_WP
!         !vv(2)=0.01_WP
!         !vv(3)=0.01_WP
!         !vv(4)=0.49_WP
!         if(SUM(vv).ne.1._WP) stop 'SUM(vv).ne.1'
!
!         aa(1) = vv(1)**(1.0_WP/3.0_WP)
!         aaa(1) = aa(1)
!         do i = 2, n_l
!             vvv = 0.0_WP
!             do j = 1, i
!                 vvv = vvv + vv(j)
!             end do
!             aaa(i) = vvv**(1.0_WP/3.0_WP)
!             aa(i) = aaa(i) - aaa(i-1)
!         end do
!
!         open(7,file='out.dat')
!         write (7,21)
!         write (7,30) n_l
!         write (7,301) (i, ri_n(i), i = 1, n_l)
!         write (7,302)
!         write (7,303) (i, vv(i), aa(i), i = 1, n_l)
!         write (7,41)
!         write (7,24)
!
!         do i = 1, n_l
!             ri_n(i) = conjg(ri_n(i))
!         end do
!
!         qext=-1e300_WP;qsca=-1e300_WP;qabs=-1e300_WP;qbk=-1e300_WP;qpr=-1e300_WP;alb=-1e300_WP;g=-1e300_WP
!         do ix=1,nxtot
!         !do ix=98,nxtot
!             write(*,*) ri_n
!             stop
!             xcur=xmin*(xmax/xmin)**((ix-1.0_WP)/(nxtot-1.0_WP))
!             call shexqn2(n_l,ri_n,aa,xcur,qext,qsca,qabs,qbk,qpr,alb,g)
!             write (7,'(1X,10(F12.4))') xcur,qext,qsca,qabs,qbk,qpr,alb,g
!             write (*,'(i5,1X,10(F12.4))') ix,xcur,qext,qsca,qabs,qbk,qpr,alb,g
!         enddo
!
!    21 FORMAT(3X,'SPHERES: n-layers',1X,'/',1x,'THEORY:  exact')
!    30 FORMAT(3x,'Number of layers=',i4/3x,'Refractive indices:')
!   301 FORMAT(6x,'i=',i2,',',3x,'m_i=',2F8.4,'*i')
!   302 FORMAT(3x,'Relative volume / thickness:')
!   303 FORMAT(6x,'i=',i2,',',3x,'V_i/V=',F7.4,',',3x,'d(a_i)/a=',F7.4)
!    41 FORMAT(1X,64('.'))
!    24 FORMAT(4X,'x_por',3X,'Qext',4X,'Qsca',4X,'Qabs',4X,'Qbk',5x,'Qpr',4X,'Albedo',3x,'g')
!     END SUBROUTINE RunOne

END MODULE EfficiencyFactors