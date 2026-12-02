PROGRAM check_mpas
!
!   PRGMMR: Ming Hu  ORG: GSL        DATE: 2026-05-12
!
! ABSTRACT:
!     This routine check MPAS field
! PROGRAM HISTORY LOG:
!
!   variable list
!
! USAGE:
! REMARKS:
!
! ATTRIBUTES:
!   LANGUAGE: FORTRAN 90 + EXTENSIONS
!$$$
!
!_____________________________________________________________________

  use mpi
  use module_ncio, only : ncio

  implicit none

  type(ncio) :: ncfile
  character(len=20) :: grid_type

! MPI variables
  integer :: npe, mype, mypeLocal,ierror

! MPAS grid
  integer :: ncells,nVertLevels,nVertLevelsP1
  real,allocatable  :: xlon_mpas(:)
  real,allocatable  :: ylat_mpas(:)
  integer,allocatable  :: landmask_mpas(:)
!
!
  real,allocatable  :: r4d2(:,:)
  real,allocatable  :: qva(:,:),qvb(:,:),thetaa(:,:),thetab(:,:)
  real,allocatable  :: prs(:,:)
  real,allocatable  :: qr(:,:),qs(:,:),qc(:,:),qi(:,:),qg(:,:)
  real,allocatable  :: w(:,:),wb(:,:)
  real,allocatable  :: u(:,:),ub(:,:)
!
  real :: pi2deg, aa,bb
  CHARACTER*180 file
!
  integer   :: n,i,j,ii,jj,k
!**********************************************************************
!
!            END OF DECLARATIONS....start of program
! MPI setup
!  call MPI_INIT(ierror)
!  call MPI_COMM_SIZE(mpi_comm_world,npe,ierror)
!  call MPI_COMM_RANK(mpi_comm_world,mype,ierror)

   pi2deg=180.0/3.1415926
   grid_type="RRFS_NA_3km"
!  if(mype==0) then
!
! get MPAS grid and land/water mask
!
     call ncfile%open("invariant.nc","r",0)
     call ncfile%get_dim("nCells",ncells)
     write(*,*) 'MPAS grid dimension=',ncells

     allocate(xlon_mpas(ncells))
     allocate(ylat_mpas(ncells))
     allocate(landmask_mpas(ncells))

     call ncfile%get_var("latCell",ncells,ylat_mpas)
     call ncfile%get_var("lonCell",ncells,xlon_mpas)
     call ncfile%get_var("landmask",ncells,landmask_mpas)   ! land-ocean mask (1=land ; 0=ocean/water)
     call ncfile%close()
     ylat_mpas=ylat_mpas*pi2deg
     xlon_mpas=xlon_mpas*pi2deg
     write(*,*) 'MPAS max/min lat=',maxval(ylat_mpas), minval(ylat_mpas)
     write(*,*) 'MPAS max/min lon=',maxval(xlon_mpas), minval(xlon_mpas)

     call ncfile%open("mpasout_analysis","r",0)
     call ncfile%get_dim("nVertLevels",nVertLevels)
     write(*,*) 'MPAS vertical grid dimension=',nVertLevels
     call ncfile%close()
!
     do n=1,ncells
           if ( (ylat_mpas(n) > 44.2 .and. ylat_mpas(n) < 44.9 ) .and.   &
                (xlon_mpas(n) > 296.6 .and. xlon_mpas(n) < 297.4)) then
                write(*,*) n,xlon_mpas(n),ylat_mpas(n)
           endif  
     enddo
     ! cehck 134365
     allocate(thetaa(nVertLevels,ncells))
     allocate(qva(nVertLevels,ncells))
     allocate(qvb(nVertLevels,ncells))
     allocate(prs(nVertLevels,ncells))
     allocate(w(nVertLevels+1,ncells))
     allocate(wb(nVertLevels+1,ncells))
     allocate(u(nVertLevels,ncells))
     allocate(ub(nVertLevels,ncells))
     call ncfile%open("mpasout_analysis","r",0)
       call ncfile%get_var("theta",nVertLevels,ncells,thetaa)
       call ncfile%get_var("qv",nVertLevels,ncells,qva)
       call ncfile%get_var("pressure_base",nVertLevels,ncells,qvb)
       call ncfile%get_var("pressure_p",nVertLevels,ncells,prs)
       call ncfile%get_var("w",nVertLevels+1,ncells,w)
       call ncfile%get_var("uReconstructZonal",nVertLevels,ncells,u)
     call ncfile%close()
     prs=prs+qvb

     allocate(thetab(nVertLevels,ncells))
     call ncfile%open("mpasout_bk","r",0)
       call ncfile%get_var("theta",nVertLevels,ncells,thetab)
       call ncfile%get_var("qv",nVertLevels,ncells,qvb)
       call ncfile%get_var("w",nVertLevels+1,ncells,wb)
       call ncfile%get_var("uReconstructZonal",nVertLevels,ncells,ub)
     call ncfile%close()

     if(1==1) then
        do k=1,nVertLevels
           write(*,*) 'w=',k,maxval(w(k,:)),minval(w(k,:))
           write(*,*) 'qva=',k,maxval(qva(k,:)),minval(qva(k,:))
           write(*,*) 'wb=',k,maxval(wb(k,:)),minval(wb(k,:))
           write(*,*) 'qvb=',k,maxval(qvb(k,:)),minval(qvb(k,:))
           write(*,*) 'thetaa=',k,maxval(thetaa(k,:)),minval(thetaa(k,:))
           write(*,*) 'thetab=',k,maxval(thetab(k,:)),minval(thetab(k,:))
           w(k,:)=w(k,:)-wb(k,:)
           qva(k,:)=qva(k,:)-qvb(k,:)
           thetaa(k,:)=thetaa(k,:)-thetab(k,:)
           u(k,:)=u(k,:)-ub(k,:)
           write(*,*) 'w - wb=',k,maxval(w(k,:)),minval(w(k,:))
           write(*,*) 'qv-qvb=',k,maxval(qva(k,:)),minval(qva(k,:))
           write(*,*) 'Ta-Tb=',k,maxval(thetaa(k,:)),minval(thetaa(k,:))
           write(*,*) 'ua-ub=',k,maxval(u(k,:)),minval(u(k,:))
        enddo
     endif

     stop
!     ii=1917140
!     do n=1,ncells
!        if ( (ylat_mpas(n) > 33.529-0.1 .and. ylat_mpas(n) < 33.549+0.1 ) .and.   &
!             (xlon_mpas(n) > 243.98-0.1 .and. xlon_mpas(n) < 244.09+0.1)) then
!          ii=n
!          write(*,*) n,xlon_mpas(n),ylat_mpas(n)
!
!          do k=1,nVertLevels
!            aa=thetaa(k,ii)*(prs(k,ii)/100000.0)**0.286
!            bb=thetab(k,ii)*(prs(k,ii)/100000.0)**0.286
!            write(*,'(i5,12f12.4)') k,qva(k,ii)*1000.0,qvb(k,ii)*1000.0,qva(k,ii)*1000.0-qvb(k,ii)*1000.0,&
!               aa,bb,aa-bb,prs(k,ii)
!             qva(k,ii)=qvb(k,ii) + (qva(k,ii)-qvb(k,ii))*0.6
!             thetaa(k,ii)=thetab(k,ii)+(thetaa(k,ii)-thetab(k,ii))*0.6
!          enddo
!        endif
!     enddo
!     call ncfile%open("mpasout_analysis_new","w",0)
!       call ncfile%replace_var("theta",nVertLevels,ncells,thetaa)
!       call ncfile%replace_var("qv",nVertLevels,ncells,qva)
!     call ncfile%close()
!     k=1
!     do n=134350,134379
!            ii=n
!            write(*,'(i10,10f12.4)') n,qva(k,ii)*1000.0,qvb(k,ii)*1000.0, &
!               thetaa(k,ii)*(prs(k,ii)/100000.0)**0.286,thetab(k,ii)*(prs(k,ii)/100000.0)**0.286,prs(k,ii)
!     enddo

     deallocate(thetaa)
     deallocate(qva)
     deallocate(thetab)
     deallocate(qvb)
     deallocate(w,wb)

     allocate(qr(nVertLevels,ncells))
     allocate(qs(nVertLevels,ncells))
     allocate(qc(nVertLevels,ncells))
     allocate(qi(nVertLevels,ncells))
     allocate(qg(nVertLevels,ncells))
!     allocate(u(nVertLevels,ncells))
     allocate(w(nVertLevels+1,ncells))
     call ncfile%open("mpasout_analysis","r",200)
       call ncfile%get_var("qr",nVertLevels,ncells,qr)
       call ncfile%get_var("qs",nVertLevels,ncells,qs)
       call ncfile%get_var("qc",nVertLevels,ncells,qc)
       call ncfile%get_var("qi",nVertLevels,ncells,qi)
       call ncfile%get_var("qg",nVertLevels,ncells,qg)
!       call ncfile%get_var("u",nVertLevels,ncells,u)
       call ncfile%get_var("w",nVertLevels+1,ncells,w)
     call ncfile%close()
     do n=1,ncells
          if ( (ylat_mpas(n) > 44.2 .and. ylat_mpas(n) < 44.9 ) .and.   &
               (xlon_mpas(n) > 296.6 .and. xlon_mpas(n) < 297.4)) then
          ii=n
          write(*,*) n,xlon_mpas(n),ylat_mpas(n)
          !if(maxval(qg(:,ii)*1000.0) > 10.0 .or. maxval(w(:,ii)) > 10.0 ) then
    !      if(maxval(qg(:,ii)*1000.0) > 10.0 ) then
          do k=1,nVertLevels
            write(*,'(i5,10f12.4)') k,qr(k,ii)*1000.0,qs(k,ii)*1000.0, &
               qc(k,ii)*1000.0,qi(k,ii)*1000.0, &
               qg(k,ii)*1000.0,w(k,ii),&
               prs(k,ii)
          enddo
    !      endif
        endif  ! Great Lakes
        enddo
     deallocate(prs)
     deallocate(qr)
     deallocate(qs)
     deallocate(qc)
     deallocate(qi)
     deallocate(qg)
!     deallocate(u)
     deallocate(w)
!
!  now MPAS lake mask has following categories
!  0=ocean, 1=lake, 2=land, 3=lake nearby FV3 lake, 4= lake not nearby Fv3 lake, 5 = great lakes

!     ylat_mpas=ylat_mpas/pi2deg
!     xlon_mpas=xlon_mpas/pi2deg
!     call write_mpas(ncells, lakemask_fv3, lakemask_mpas, index_i, index_j, xlon_mpas, ylat_mpas)
!
!  release memory
!
     deallocate(xlon_mpas)
     deallocate(ylat_mpas)
     deallocate(landmask_mpas)

     write(6,*) "=== CHECK MPAS SUCCESS ==="

!  endif ! mype==0

!  call MPI_FINALIZE(ierror)
!
END PROGRAM check_mpas
