module module_mpas_meshes
!
!   PRGMMR: Ming Hu          ORG: GSL        DATE: 2026-11-20
!
! ABSTRACT:
!     This module includes tools to read in MPAS mesh information from static file and
!     and find the nearby meshes
!
!_____________________________________________________________________

  use module_ncio, only: ncio

  implicit none
!
  public :: type_mpas_meshes
!
!-------------------------------------------------------------------------

! set default to private
  private
  type :: type_mpas_meshes
      integer :: nCells
      integer :: maxEdges
      character(len=100) :: statusfile

      integer, pointer :: nEdgesOnCell(:) => null()
      integer, pointer :: cellsOnCell(:,:) => null()

    contains
      procedure :: init
      procedure :: get_n_ring_cells
      procedure :: close
  end type type_mpas_meshes
!
! constants
!
contains

  subroutine init(this,staticfile,iflag)
!                .      .    .                                       .
! subprogram:    init
! abstract:
! program history log:
!   input argument list:
!   output argument list:
!
    implicit none

    class(type_mpas_meshes)     :: this
    character(len=*),intent(in) :: staticfile
    integer,intent(inout)       :: iflag

    type(ncio) :: ncfile
    logical :: fileexist
    integer :: istatus
!
!  read status file
!
    iflag=0
    inquire(file=trim(staticfile),exist=fileexist)
    if(fileexist) then
      call ncfile%open(trim(staticfile),"r",0,istatus)
     if(istatus > 0) then
        write(*,*) "cannot open static.nc"
        iflag=1
        return
     endif
     call ncfile%get_dim("nCells",this%ncells)
     write(*,*) 'nCells =',this%ncells
     call ncfile%get_dim("maxEdges",this%maxEdges)
     write(*,*) 'maxEdges =',this%maxEdges
!
     allocate(this%nEdgesOnCell(this%nCells))
     call ncfile%get_var("nEdgesOnCell",this%ncells,this%nEdgesOnCell)
     allocate(this%cellsOnCell(this%maxEdges,this%nCells))
     call ncfile%get_var("cellsOnCell",this%maxEdges,this%ncells,this%cellsOnCell)
     call ncfile%close
!
    else
      iflag=1
      return
    endif

  end subroutine init

  subroutine close(this)
!                .      .    .                                       .
! subprogram:    close
!   prgmmr:
!
! abstract:
! program history log:
!   input argument list:
!   output argument list:
!
    implicit none

    class(type_mpas_meshes) :: this

    this%ncells=0
    this%maxEdges=0

    if(associated(this%nEdgesOnCell)) deallocate(this%nEdgesOnCell)
    if(associated(this%cellsOnCell))  deallocate(this%cellsOnCell)

  end subroutine close


subroutine get_n_ring_cells(this,startCell, nRings, maxnFound,foundCells, nFound)
!  results: foundCells, nFound
!    foundCells(1)=startCell
!    foundCells(2:nFound) are the cells found in nRinigs
!
    implicit none
    class(type_mpas_meshes) :: this
    integer, intent(in) :: startCell, nRings, maxnFound
    integer, dimension(maxnFound), intent(inout) :: foundCells
    integer, intent(inout) :: nFound

    integer :: nCells, maxEdges
    integer, pointer :: nEdgesOnCell(:)=> null()
    integer, pointer :: cellsOnCell(:,:)=> null()
    logical, dimension(:), allocatable :: visited
    integer :: ring, idxStart, idxEnd, idx, currCell, j, nbCell

    nCells=this%nCells
    maxEdges=this%maxEdges
    nEdgesOnCell=>this%nEdgesOnCell
    cellsOnCell=>this%cellsOnCell
!    write(6,*) 'max,min nEdgesOnCell=',maxval(nEdgesOnCell(:)),minval(nEdgesOnCell(:))
!    write(6,*) 'max,min cellsOnCell=',maxval(cellsOnCell(:,:)),minval(cellsOnCell(:,:))
!    do idx = 1, 24
!       write(*,'(10I10)') idx,(cellsOnCell(j,idx),j=1,nEdgesOnCell(idx))
!    enddo

    foundCells=-1
    allocate(visited(nCells))
    visited = .false.
    nFound = 1
    foundCells(1) = startCell
    visited(startCell) = .true.

    idxStart = 1
    idxEnd = 1

    do ring = 1, nRings
        do idx = idxStart, idxEnd
            currCell = foundCells(idx)
            do j = 1, nEdgesOnCell(currCell)
                nbCell = cellsOnCell(j, currCell)
                if (nbCell <= nCells) then
                    if (.not. visited(nbCell)) then
                        visited(nbCell) = .true.
                        nFound = nFound + 1
                        if(nFound > maxnFound) then
                           write(*,*) 'maxnFound is too small (maxnFound,nRings)=',maxnFound,nRings
                           stop 123
                        endif
                        foundCells(nFound) = nbCell
                    end if
                end if
            end do
        end do
        if (idxEnd == nFound) exit  ! No new cells added
        idxStart = idxEnd + 1
        idxEnd = nFound
    end do

    deallocate(visited)
    nullify(nEdgesOnCell,cellsOnCell)
end subroutine get_n_ring_cells

end module module_mpas_meshes
