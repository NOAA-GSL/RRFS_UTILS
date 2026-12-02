subroutine update_snow_mpas(snowiceRR,xland,ncells)
!$$$  documentation block
!                .      .    .                                       .
!   update_snowice_mpas: update snow ice based on ims observations
!   prgmmr: Ming Hu                 date: 2026-11-27
!
! program history log:
!
! 2009-07-27: make consistent of all land surface parameters and using fraction seac ice
! if ( fractional_seaice == 0 ) then
!    xice_threshold = 0.5
! else if ( fractional_seaice == 1 ) then
!    xice_threshold = 0.02
! endif
!
!
! For sea-ice:
!                     ivgtyp(i,j)=15     int IVGTYP / =15 for MODIS
!                     landmask(i,j)=2.   float LANDMASK
!                     isltyp(i,j)=16.    int ISLTYP
! 
! For water:
!                     ivgtyp(i,j)=17  / =17 and 21 for MODIS
!                     landmask(i,j)=0.
!                     isltyp(i,j)=14.
! 
 
!   input argument list:
!       snowRR: snow seaice  cover
!       ncells:  x dimension
!
! attributes:
!   language: f90
!
!$$$

  use module_ncio, only: ncio
  use module_mpas_meshes, only: type_mpas_meshes
  implicit none

  type(ncio) :: ncfile
  type(type_mpas_meshes) :: mpas_mesh
!
  integer,intent(in) :: ncells
  real,intent(in)    :: snowiceRR(ncells)
  real,intent(in)    :: xland(ncells)

! Declare local parameters

  character(len=120) :: flnm1
  character (len=5) :: lutype
  integer :: l, n
  
  real,allocatable :: tmp4b2d(:,:)
  real,allocatable :: tmp4b1d(:)
  real,allocatable :: pres1st(:)

  integer :: myncells,nsig
  integer :: nsig_soil
  real,allocatable::precip(:)
  real,allocatable::surftemp(:)
  real,allocatable::tskin(:)
  real,allocatable::t2m(:)
  real,allocatable::soiltemp(:,:)

  real,allocatable::snow(:)
  real,allocatable::snowh(:)
  real,allocatable::snowc(:)
  real,allocatable::seaice(:)

  real,allocatable::snowRRbk(:)
  real,allocatable::snowhRRbk(:)
  real,allocatable::snowcRRbk(:)
  real,allocatable::tskinRRbk(:)
  real,allocatable::soiltRRbk(:,:)
  real,allocatable::surftRRbk(:)
!  surface parameters
  integer,allocatable::landmask(:)
!
  logical,allocatable :: celltrimsnow(:)
!
  real    :: xice_threshold
  integer :: fractional_seaice
!
!  integer   :: num_seaice2water, num_water2seaice
  integer   :: numtrimsnow, numbuildsnow, numtrimsnow1mm,numTcorrection
!
  integer :: startCell, nRings, maxnFound, nFound
  integer, allocatable :: foundCells(:)
!
  real snowtr,snowhtr,snowctr,snowav,snowhav,snowcav,tskinav,tsnowav,surftempav,soilt1av,soilt2av,soilt3av
  real snowsum,snowhsum,snowcsum,tskinsum,tsnowsum,surftempsum,soilt1sum,soilt2sum,soilt3sum
  real rhosn, snowtrimsum, snowbuiltsum,numusetrim
  integer nsoil,ii,jj,itr,jtr,ist,iend,jst,jend,numnb, numbuildmin
  integer :: nxlocal,nylocal
!
  integer :: i,icell,j,k,istatus
  integer :: iii,jjj,num,numh,i4,j4
  real    :: newvalue, newvalueh
!
! =============================================================
!
  fractional_seaice=1 ! should always be =1 in RRFS
  if ( fractional_seaice == 0 ) then
    xice_threshold = 0.5
    write(*,*) ' do not use fraction sea ice'
  else if ( fractional_seaice == 1 ) then
    xice_threshold = 0.02 ! default RRFS min_seaice=1.0e-11, default WRF = 0.02
    write(*,*) ' use fraction sea ice'
  endif
!  
! prepare fields from MPASOUT (background)
!
  flnm1='mpasout.nc'
  call ncfile%open(trim(flnm1),"r",0)
  call ncfile%get_dim("nCells",myncells)
  if(nCells/=myncells) then
     write(6,*) 'Wrong dimension=',nCells,myncells
     call ncfile%close() 
     stop 1234
  endif
  call ncfile%get_dim("nVertLevels",nsig)
  call ncfile%get_dim("nSoilLevels",nsig_soil)
  write(*,*) 'nCells, nVertLevels, nSoilLevels=',nCells,nsig,nsig_soil

  allocate(tmp4b2d(nsig,nCells))
!
!-- calculate snow and graupal precipiation over surface
!  (note: remove liquid precip for snow trimming to work correctly)
!
  allocate(precip(nCells))
  precip=0.0
  call ncfile%get_var("qs",nsig,nCells,tmp4b2d)
  precip(:)=tmp4b2d(1,:)
  call ncfile%get_var("qg",nsig,nCells,tmp4b2d)
  precip(:)=precip(:)+tmp4b2d(1,:)
  write(6,*) ' max,min precipiation(qs+qg) on ground=',maxval(precip),minval(precip)
!
! read the 1st level pressure
!
  allocate(pres1st(nCells))
  call ncfile%get_var("pressure_base",nsig,nCells,tmp4b2d)
!  do k=1,nsig
!    write(*,*) 'k=',k,maxval(tmp4b2d(k,:)),minval(tmp4b2d(k,:))
!  enddo
  pres1st(:)=tmp4b2d(1,:)
  call ncfile%get_var("pressure_p",nsig,nCells,tmp4b2d)
  pres1st(:)=pres1st(:)+tmp4b2d(1,:)
!  do k=1,nsig
!    write(*,*) 'k=',k,maxval(tmp4b2d(k,:)),minval(tmp4b2d(k,:))
!  enddo
  write(6,*) ' max,min the 1st level pressure =',maxval(pres1st),minval(pres1st)
!
!  read the 1st level temperature
!
  allocate(surftemp(nCells))
  surftemp=0.0
  call ncfile%get_var("theta",nsig,nCells,tmp4b2d)
  do i=1,nCells
    surftemp(i)=tmp4b2d(1,i)*(pres1st(i)/100000.0)**0.286
  enddo
  write(6,*) ' max,min surface temperature =',maxval(surftemp),minval(surftemp)

  deallocate(pres1st)
  deallocate(tmp4b2d)
  allocate(tmp4b2d(nsig_soil,nCells))
  allocate(tmp4b1d(nCells))
!
  allocate(snow(nCells))
  allocate(snowh(nCells))
  allocate(snowc(nCells))
  allocate(seaice(nCells))
  allocate(tskin(nCells))
  allocate(t2m(nCells))
  allocate(landmask(nCells))
  snowh=0.0
  snow=0.0
  snowc=0.0
  seaice=0.0
  tskin=0.0
  t2m=0.0
  landmask=0
!  
! 2m temperature on land
  call ncfile%get_var("t2m",nCells,tmp4b1d)
  t2m(:)=tmp4b1d(:)
  write(6,*)' max,min 2-m temp (K)=',maxval(t2m),minval(t2m)

! skin temperature
  call ncfile%get_var("skintemp",nCells,tmp4b1d)
  tskin(:)=tmp4b1d(:)
  write(6,*)' max,min skin temp (K)=',maxval(tskin),minval(tskin)

! SNOW  [kg m^{-2}] snow water equivalent
  call ncfile%get_var("snow",nCells,tmp4b1d)
  snow(:)=tmp4b1d(:)
  write(6,*)' max,min snow water equivalent (kg m^{-2})=',maxval(snow),minval(snow)

! flag for snow on ground (=0 no snow; =1,otherwise)
  call ncfile%get_var("snowc",nCells,tmp4b1d)
  snowc(:)=tmp4b1d(:)
  write(6,*)' max,min flag for snow on ground=',maxval(snowc),minval(snowc)

! physical snow depth (m)
  call ncfile%get_var("snowh",nCells,tmp4b1d)
  snowh(:)=tmp4b1d(:)
  write(6,*)' max,min snow depth (m)=',maxval(snowh),minval(snowh)

! seaice: sea-ice flag (0=no seaice; =1 otherwise)
  call ncfile%get_var("seaice",nCells,tmp4b1d)
  seaice(:)=tmp4b1d(:)
  write(6,*)' max,min seaice (flag)=',maxval(seaice),minval(seaice)

! soil temperature
  allocate(soiltemp(nsig_soil,nCells))
  call ncfile%get_var("tslb",nsig_soil,nCells,tmp4b2d)
  do k=1,nsig_soil
     soiltemp(k,:)=tmp4b2d(k,:)
     write(6,*)' max,min TSLB=',k, maxval(soiltemp(k,:)),minval(soiltemp(k,:))
  enddo

  deallocate(tmp4b2d)
  deallocate(tmp4b1d)
  call ncfile%close()

  call ncfile%open("static.nc","r",0,istatus)
     call ncfile%get_var("landmask",ncells,landmask)   ! land-ocean mask (1=land ; 0=ocean)
  call ncfile%close()
  write(6,*)' max,min LANDMASK=',maxval(landmask),minval(landmask)
!!
write(6,*) '================================================='
!
! save the RR background snow in snowRRbk
!
  allocate(snowRRbk(nCells))
  allocate(snowhRRbk(nCells))
  allocate(snowcRRbk(nCells))
  allocate(tskinRRbk(nCells))
  allocate(surftRRbk(nCells))
  allocate(soiltRRbk(nsig_soil,nCells))

  snowRRbk=snow
  snowhRRbk=snowh
  snowcRRbk=snowc
  tskinRRbk=tskin
  soiltRRbk=soiltemp
  surftRRbk=surftemp
!
!  trim snow
!
  numtrimsnow=0
  numtrimsnow1mm=0
  numTcorrection=0
!  itr = 0
  allocate(celltrimsnow(nCells))
  celltrimsnow(:)=.false.
  do I=1,nCells
!-- check on snow temperature
    if(snowc(i) > 1.0e-5 .and. tskin(i) > 273.15) then
      tskin(i)=min(273.15,0.5*(tskin(i)+soiltemp(1,i)))
      numTcorrection=numTcorrection+1
!      write(*,*) 'Temperature inside snow is corrected ', i,tskin(i),tskinRRbk(i)
    endif
!
    if(landmask(i) == 1 ) then  ! on land
      if(snowiceRR(i) < 1.0e-12 .and. snow(i) > 1.0e-12 ) then 
!-- No snow in IMS but there is snow in RRFS
        if(precip(i) < 1.0e-12) then   ! no precip
!          write(6,*) 'trim snow',i,snow(i),snowh(i),precip(i),surftemp(i) 
          if(snow(i) > 1.)then 
            !-- use trimmed snow for future building only when it is > 1 mm
            numtrimsnow1mm=numtrimsnow1mm+1
            celltrimsnow(i)=.true.
          endif

          ! trim snow
          snow(i)   = 0.0
          snowh(i)  = 0.0
          snowc(i)  = 0.0
          numtrimsnow=numtrimsnow+1
        endif
      endif
    endif
  enddo
  write(*,*) 'number of Temperature inside snow is corrected ', numTcorrection
  write(*,*) 'trim snow number (total and 1mm) =', numtrimsnow,numtrimsnow1mm

  nRings=2
  maxnFound=100

  call mpas_mesh%init("static.nc",istatus)
  if(istatus==0) then
     allocate(foundCells(maxnFound))
  else
     write(*,*) 'problem in init for mpas mesh'
     stop 123
  endif
!  startCell=3
!  call mpas_mesh%get_n_ring_cells(startCell, nRings, maxnFound,foundCells, nFound)
!  write(6,*) nFound
!  write(6,*) foundCells(1:nFound)
!  call mpas_mesh%close()
  numbuildsnow=0
  snowbuiltsum=0
  numbuildmin=0
  numusetrim=0
  do I=1,nCells

      !tgs snow building
    if(landmask(i) == 1 ) then  ! on land
      if(snowiceRR(i) > 1.0e-12 .and. snow(i) < 1.0e-12 ) then   !  underforecasted snow
     ! Snow in IMS, but no snow in RRFS
        if(surftemp(i) < 300.0 ) then   
        !-- build only if T < 300K
        !   write(6,*) 'build snow at ',i,'precip,surftemp,snowiceRR',precip(i),surftemp(i),snowiceRR(i)
           numbuildsnow=numbuildsnow+1

           snowsum = 0.
           snowhsum = 0.
           snowcsum = 0.
           tskinsum = 0.
           tsnowsum = 0.
           soilt1sum = 0.
           soilt2sum = 0.
           soilt3sum = 0.
           surftempsum = 0.

           numnb=0
           itr=-1
           startCell=i
           call mpas_mesh%get_n_ring_cells(startCell, nRings, maxnFound,foundCells, nFound)
           !write(6,'(30I10)') startCell,nFound,foundCells(1:nFound)
           do ii=2,nFound
             icell=foundCells(ii) 
             if(landmask(icell) == 1) then  ! land
               if(celltrimsnow(icell)) then 
               !-- snow trimmed at the neighbor point
               !  print *,'trimmed snow at ii', icell
                 itr=icell
                 numnb=100
               endif
               if( numnb== 100) exit

               if(snowRRbk(icell) > 1.) then ! swe > 1 mm
                 numnb = numnb + 1
                 snowsum = snowsum + snowRRbk(icell)
                 snowhsum = snowhsum + snowhRRbk(icell)
                 snowcsum = snowcsum + snowcRRbk(icell) 
                 tskinsum = tskinsum + tskinRRbk(icell)
                 soilt1sum = soilt1sum + soiltRRbk(1,icell)
                 soilt2sum = soilt2sum + soiltRRbk(2,icell)
                 soilt3sum = soilt3sum + soiltRRbk(3,icell)
                 surftempsum = surftempsum + surftRRbk(icell)
               endif
             endif
           enddo
           !write(6,*) i,'numnb=',numnb,itr

           !-- compute averages for all neighbor land points
           if( (numnb.ge.1) .and. (numnb .ne. 100)) then
           !-- at least one neighbor with snow and no points with trimmed snow
             snowav=snowsum/numnb
             snowhav=snowhsum/numnb
             snowcav=snowcsum/numnb
             tskinav=tskinsum/numnb
             soilt1av=soilt1sum/numnb
             soilt2av=soilt2sum/numnb
             soilt3av=soilt3sum/numnb
             surftempav=surftempsum/numnb
!             write(6,*) 'snow neighbors found, numnb =',numnb, &
!               'snowsum,snowav,snowhav,snowcav,tskinav,tsnowav,soilt1av,soilt2av,soilt3av,surftempav', &
!                snowsum,snowav,snowhav,snowcav,tskinav,tsnowav,soilt1av,soilt2av,soilt3av,surftempav
           endif

           if(numnb == 100 .and. itr>0) then ! use point with trimmed snow
             if(snowhRRbk(itr) > 1.e-12) then
               numusetrim=numusetrim+1
!               write(6,*) 'trimmed snow at itr,jtr',itr,jtr,'is used to build snow at point i,j',i,j
!               write(6,*) 'snowtr, snowhtr, snowctr, tskin(itr,jtr), tsnow(itr,jtr)', &
!                           snowtr, snowhtr, snowctr,tskin(itr,jtr),tsnow(itr,jtr)
               rhosn=max(58.8,min(500.,snowRRbk(itr)/snowhRRbk(itr)))
               snow(i) = max(1.,snowRRbk(itr)) ! not less than 1 mm SWE
               snowh(i) = snowRRbk(itr)/rhosn
               snowc(i) = min(1.,snowRRbk(itr)/32.)
               tskin(i) = tskinRRbk(itr)
               soiltemp(1,i) = min(soiltRRbk(1,itr),272.)
               soiltemp(2,i) = min(soiltRRbk(2,itr),272.5)
               soiltemp(3,i) = min(soiltRRbk(3,itr),273.)
             else
             !tgs 22apr15 - this warning is OK in the cold-start run
             !-- This warning in the cycled run indicates a problem.
!               write(6,*) 'WARNING in snow build from the neighbor-point trimmed snow '
!               write(6,*) 'Set snow to min value,j,snowhtr',i,j,snowhtr
               numbuildmin=numbuildmin+1
               snow(i) = 1.0
               snowh(i) = 1.0/250. ! rhosn=250.,snowh[m]=snow[mm]/rhosn
               snowc(i) = min(1.,snowRRbk(itr)/32.) ! snowc=1 if snow=32mm 
               tskin(i) = min(tskinRRbk(itr),272.)
               soiltemp(1,i) = min(soiltRRbk(1,itr),272.)
               soiltemp(2,i) = min(soiltRRbk(2,itr),272.5)
               soiltemp(3,i) = min(soiltRRbk(3,itr),273.)
             endif
           else

             if(numnb.ge.1) then ! use neighbor's average
               if(snowhav > 1.e-12 .and. snowav > 1.e-12) then
!                 write(6,*)'build snow based on neighbor points ',numnb
                 rhosn=max(58.8,min(500.,snowav/snowhav))
                 snow(i) = max(1.,snowav)
                 snowh(i) = snow(i)/rhosn
                 snowc(i) = min(1.,snow(i)/32.)
                 tskin(i) = min(min(tskinav,tskin(i)),272.)
                 soiltemp(1,i) = min(min(soilt1av,soiltemp(1,i)),272.)
                 soiltemp(2,i) = min(min(soilt2av,soiltemp(2,i)),272.5)
                 soiltemp(3,i) = min(min(soilt3av,soiltemp(3,i)),273.)
               else
               !tgs 22apr15 - this warning is OK in the cold-start run
               !-- This warning in the cycled run indicates a problem.
!                 write(6,*) ' WARNING in snow build from the neighbors average '
!                 write(6,*) 'Set snow to min value - i,j,snowhav,rhosn',i,j,snowhav,rhosn
                 numbuildmin=numbuildmin+1
                 snow(i) = 1.0
                 snowh(i) = 1.0/250. ! rhosn=250.,snowh[m]=snow[mm]/rhosn
                 snowc(i) = min(1.,snow(i)/32.) ! snowc=1 if snow=32mm 
                 tskin(i) = min(tskin(i),272.)
                 soiltemp(1,i) = min(soiltemp(1,i),272.)
                 soiltemp(2,i) = min(soiltemp(2,i),272.5)
                 soiltemp(3,i) = min(soiltemp(3,i),273.)
               endif
             else ! no neighbors with snow
!               write(6,*) 'set snow to min value - 1mm of SWE'
               numbuildmin=numbuildmin+1
               snow(i) = 1.0  
               snowh(i) = 1.0/250. ! rhosn=250.,snowh[mm]=snow[mm]*1.e3/rhosn
               snowc(i) = min(1.,snow(i)/32.) ! snowc=1 if snow=32mm 
               tskin(i) = min(tskin(i),272.)
               soiltemp(1,i) = min(soiltemp(1,i),272.)
               soiltemp(2,i) = min(soiltemp(2,i),272.5)
               soiltemp(3,i) = min(soiltemp(3,i),273.)
             endif
           endif  !  if(numnb == 100) then
           snowbuiltsum=snowbuiltsum+snow(i)
!           write(6,*) 'BUILD - snow,snowh,snowc,tskin,tsnow,soiltemp1,soiltemp2,soiltemp3', &
!              i,j,snow(i,j),snowh(i,j),snowc(i,j),tskin(i,j),tsnow(i,j),soiltemp(i,j,1),soiltemp(i,j,2),soiltemp(i,j,3)       
        endif ! surftemp(i) < 300.0
      endif   ! snowiceRR > 1.e-12, underforecasted snow 
    endif !landmask(i) == 1 ! on land
  enddo       ! all cells
  write(*,*) 'building snow points number=',numbuildsnow
  call mpas_mesh%close()

  do i=1,nCells
! limit snow depth not to exceed 5.e4 mm (50 m)
    if(landmask(i) == 1 ) then  ! on land
      if((snowh(i) >= 1.0e-12 .and. snowh(i) <=50.) .and. (snow(i)  <=20000. .and. snow(i)  >=1.0e-12) ) then
      elseif(snowh(i) < 1.0e-12 .or. snow(i)  < 1.0e-12) then
!        write(6,*) 'Negative snow value i,snowh(i),snow(i)',i,snowh(i),snow(i)
        snowh(i)=0.0
        snow(i) = 0.0
        snowc(i)=0.0
      elseif(snowh(i) > 50. .or. snow(i)  > 20000.) then
!        write(6,*) 'Huge snow value i,snowh(i),snow(i)',i,snowh(i),snow(i)
          snow(i)=50.0
          snowh(i)=20000.0
!      newvalue=0.0
!      newvalueh=0.0
!      num=0
!      numh=0
!
!      startCell=i
!      call mpas_mesh%get_n_ring_cells(startCell, nRings, maxnFound,foundCells, nFound)
!      !write(6,'(30I10)') startCell,nFound,foundCells(1:nFound)
!
!      do ii=2,nFound
!         icell=foundCells(ii) 
!         !write(6,*) iii,jjj,snowh(iii,jjj),snow(iii,jjj)
!         newvalue=newvalue+snow(icell)
!         newvalueh=newvalueh+snowh(icell)
!         num=num+1
!      enddo
!      if(num > 0 .and. newvalue < 100000.0 .and. newvalueh < 2.e2) then
!        snow(i)=newvalue/num
!        snowh(i)=newvalueh/num
!      else
!        snow(i)=snow(icell)
!        snowh(i)=snowh(icell)
!      endif

!      write(6,*)'Corrected snow value i,snowh(i),snow(i)',i,snowh(i),snow(i)
      else
        write(6,*) '===>Error<===: strange point i,snowh(i),snow(i)',i,snowh(i),snow(i)
        snowh(i) = 0.0
        snow(i)  = 0.0
        snowc(i) = 0.0
      endif
    else
!  get rid of snow on water
      if(snow(i) > 1.0e-12) then    ! snow on open water
        snow(i)   = 0.0
        snowh(i)  = 0.0
        snowc(i)  = 0.0
      endif
    endif
  enddo
!
  write(6,*) 'SUMMARY on snow trim/build:'
  write(6,*) 'grid point with trimmed snow: ', numtrimsnow
  write(6,*) 'grid point with built snow: ', numbuildsnow
  write(6,*) 'grid point with built snow from the "trimmed" neighbor: ', numusetrim
  write(6,*) 'grid point with built min (=1 mm) snow: ', numbuildmin
!  write(6,*) 'total SWE trimmed:',snowtrimsum,'[mm]'
  write(6,*) 'total SWE built:',snowbuiltsum, '[mm]'
!
  deallocate(snowRRbk)
  deallocate(snowhRRbk)
  deallocate(snowcRRbk)
  deallocate(tskinRRbk)
  deallocate(surftRRbk)
  deallocate(soiltRRbk)

!
!           update mass core netcdf file with snow,snowh,snowc

  write(6,*) ' ================== '
  write(6,*) ' trim snow and replace ice '
  write(6,*) ' ================== '
!
  flnm1='mpasout.nc'
  call ncfile%open(trim(flnm1),"w",0)
  ! skin temperature
  write(6,*)' max,min skin temp (K)=',maxval(tskin),minval(tskin)
  call ncfile%replace_var("skintemp",nCells,tskin)

! SNOW  [kg m^{-2}] snow water equivalent
  write(6,*)' max,min snow water equivalent (kg m^{-2})=',maxval(snow),minval(snow)
  call ncfile%replace_var("snow",nCells,snow)

! flag for snow on ground (=0 no snow; =1,otherwise)
  write(6,*)' max,min flag for snow on ground=',maxval(snowc),minval(snowc)
  call ncfile%replace_var("snowc",nCells,snowc)

! physical snow depth (m)
  write(6,*)' max,min snow depth (m)=',maxval(snowh),minval(snowh)
  call ncfile%get_var("snowh",nCells,snowh)

! soil temperature
  do k=1,nsig_soil
     write(6,*)' max,min TSLB=',k, maxval(soiltemp(k,:)),minval(soiltemp(k,:))
  enddo
  call ncfile%get_var("tslb",nsig_soil,nCells,soiltemp)

  call ncfile%close()

  deallocate(soiltemp)
  deallocate(snow)
  deallocate(snowh)
  deallocate(snowc)
  deallocate(t2m)
  deallocate(tskin)
  deallocate(seaice)
  deallocate(landmask)
  deallocate(surftemp)
  deallocate(precip)

end subroutine update_snow_mpas
