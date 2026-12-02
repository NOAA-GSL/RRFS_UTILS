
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

! MPI variables
  integer :: npe, mype, mypeLocal,ierror

! MPAS grid
  integer :: ncells,nVertLevels,nVertLevelsP1
  real,allocatable  :: xlon_mpas(:)
  real,allocatable  :: ylat_mpas(:)
  integer,allocatable  :: landmask_mpas(:)
!
!
!  real,allocatable  :: r4d2(:,:)
!  real,allocatable  :: qva(:,:),qvb(:,:),thetaa(:,:),thetab(:,:)
  real,allocatable  :: prs(:,:),prsb(:,:),prsp(:,:)
!  real,allocatable  :: qr(:,:),qs(:,:),qc(:,:),qi(:,:),qg(:,:),u(:,:)
!  real,allocatable  :: w(:,:),wb(:,:)
!
  real :: pi2deg
  CHARACTER*180 file
!
  integer   :: n,i,j,ii,jj,k
!

!**********************************************************************

!
!            END OF DECLARATIONS....start of program
! MPI setup
!  call MPI_INIT(ierror)
!  call MPI_COMM_SIZE(mpi_comm_world,npe,ierror)
!  call MPI_COMM_RANK(mpi_comm_world,mype,ierror)

   pi2deg=180.0/3.1415926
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

     call ncfile%open("mpasout.nc","r",0)
     call ncfile%get_dim("nVertLevels",nVertLevels)
     write(*,*) 'MPAS vertical grid dimension=',nVertLevels
     call ncfile%close()
!
     allocate(prsb(nVertLevels,ncells))
     allocate(prsp(nVertLevels,ncells))
     allocate(prs(nVertLevels,ncells))
     call ncfile%open("mpasout.nc","r",200)
       call ncfile%get_var("pressure_base",nVertLevels,ncells,prsb)
       call ncfile%get_var("pressure_p",nVertLevels,ncells,prsp)
     call ncfile%close()
     prs=prsp+prsb
     do n=1,ncells
     do k=1,nVertLevels
       if( abs(prs(k,n)-78078.75) < 0.01 )then
                write(*,*) k,n,prs(k,n)
       endif
     enddo
     enddo
     write(*,*) prs(:,233669)

     do n=1,ncells
     do k=1,nVertLevels-1
       if( (prs(k,n) - prs(k+1,n)) < -1.0 )then
                write(*,*) k,n,prs(k,n),prsp(k,n),prsb(k,n)
                write(*,*) k,n,prs(k+1,n),prsp(k+1,n),prsb(k+1,n)
       endif
     enddo
     enddo
     write(*,*) prs(:,2338004)

     deallocate(prs)
     deallocate(prsb)
     deallocate(prsp)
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


