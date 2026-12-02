PROGRAM process_imssnow
!
!   PRGMMR: Ming Hu          ORG: GSL        DATE: 2026-11-25
!
! ABSTRACT: 
!     This appllication uses NESDIS SNOW/ICE data from a grib file to
!          update MPAS ice and snow fields 
! 
! PROGRAM HISTORY LOG:
!
! USAGE:
!   INPUT FILES:  imssnow
!   OUTPUT FILES: updated surface file
!

  use mpi
  use module_imssnow, only : type_imssnow
  use module_ncio, only: ncio

  implicit none
! MPI variables
  integer :: npe, mype, mypeLocal,ierror

  type(ncio) :: ncfile
  type(type_imssnow) :: imssnow
!
! grid
!
! RRFSgrid
  integer :: ncells
! RR in RLL
  real,allocatable  :: xlon(:)
  real,allocatable  :: ylat(:)
  integer,allocatable  :: landmask(:)

  real,allocatable :: xlandIMSRR(:)     !
  real,allocatable :: snowiceRR(:)    ! snow/ice in RR 
!  real,allocatable :: tmp4b(:,:)
!
!
  real :: pi2deg
  character(len=80) :: snowfile
  integer :: istatus
  integer :: id,ix,iy
!  character(len=40) :: thisfv3file
!
!**********************************************************************
!
!            END OF DECLARATIONS....start of program
! MPI setup
!  call MPI_INIT(ierror)
!  call MPI_COMM_SIZE(mpi_comm_world,npe,ierror)
!  call MPI_COMM_RANK(mpi_comm_world,mype,ierror)
!
!  
!
  mype=0
  pi2deg=180.0/3.1415926
  if(mype == 0) then
  mype0_section: block

     call ncfile%open("static.nc","r",0,istatus)
     if(istatus > 0) then
        write(*,*) "cannot open static.nc"
        exit mype0_section
     endif
     call ncfile%get_dim("nCells",ncells)
     write(*,*) 'grid dimension=',ncells

     allocate(xlon(ncells))
     allocate(ylat(ncells))
     allocate(landmask(ncells))

     call ncfile%get_var("latCell",ncells,ylat)
     call ncfile%get_var("lonCell",ncells,xlon)
     call ncfile%get_var("landmask",ncells,landmask)   ! land-ocean mask (1=land ; 0=ocean)
     call ncfile%close()
     ylat=ylat*pi2deg
     xlon=xlon*pi2deg
     write(*,*) 'max/min lat=',maxval(ylat), minval(ylat)
     write(*,*) 'max/min lon=',maxval(xlon), minval(xlon)
     write(*,*) 'max/min landmask=',maxval(landmask), minval(landmask)

     snowfile='imssnow2'
     call imssnow%init(snowfile,istatus)
     if(istatus > 0) then
        write(*,*) "cannot open snow file imssnow2"
        exit mype0_section
     endif
     call imssnow%read_imssnow()
!
! map to grid
!
      allocate(snowiceRR(ncells))
      allocate(xlandIMSRR(ncells))
      snowiceRR=0  ! pecentage
      xlandIMSRR=0
      call imssnow%map2grid(landmask,ncells,xlon,ylat,snowiceRR,xlandIMSRR)
      deallocate(xlon)
      deallocate(ylat)
      deallocate(landmask)
      write(6,*) 'get snow on grid=',maxval(snowiceRR),minval(snowiceRR)
      call imssnow%close()
!
!
!  trim snow cover field based on NESDIS snow cover data
!
      call update_snow_mpas(snowiceRR, xlandIMSRR, ncells)
!
      deallocate(snowiceRR)
      deallocate(xlandIMSRR)

      write(6,*) "=== RRFS SNOW/ICE ROCCESS SUCCESS ==="
  end block mype0_section
  endif !mype == 0
!
!  call MPI_FINALIZE(ierror)
!

END PROGRAM process_imssnow

