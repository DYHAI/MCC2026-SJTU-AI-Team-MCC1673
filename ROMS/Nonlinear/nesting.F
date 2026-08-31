#include "cppdefs.h"
      MODULE nesting_mod

#ifdef NESTING
!
!svn $Id: nesting.F 840 2017-04-18 22:00:03Z arango $
!=======================================================================
!  Copyright (c) 2002-2017 The ROMS/TOMS Group                         !
!    Licensed under a MIT/X style license           Hernan G. Arango   !
!    See License_ROMS.txt                             John C. Warner   !
!=======================================================================
!                                                                      !
!  This module contains several routines  to process the connectivity  !
!  between nested grids. It process the contact region points between  !
!  data donor and data receiver grids.                                 !
!                                                                      !
!  The locations of the linear interpolation weights in the donor      !
!  grid with respect the receiver grid contact region at contact       !
!  point x(Irg,Jrg,Krg) are:                                           !
!                                                                      !
!                       8___________7   (Idg+1,Jdg+1,Kdg)              !
!                      /.          /|                                  !
!                     / .         / |                                  !
!  (Idg,Jdg+1,Kdg)  5/___________/6 |                                  !
!                    |  .        |  |                                  !
!                    |  .   x    |  |                                  !
!                    | 4.........|..|3  (Idg+1,Jdg+1,Kdg-1)            !
!                    | .         |  /                                  !
!                    |.          | /                                   !
!                    |___________|/                                    !
!  (Idg,Jdg,Kdg-1)   1           2                                     !
!                                                                      !
!                                        Suffix:   dg = donor grid     !
!                                                  rg = receiver grid  !
!                                                                      !
!  Routines:                                                           !
!  ========                                                            !
!                                                                      !
!  nesting          Public interface to time-stepping kernel           !
!                                                                      !
!  get_composite    Composite  grid, extract contact points donor data !
!  get_metrics      Extract grid spacing metrics, on_u and om_v.       !
!  get_refine       Refinement grid, extract contact points donor data !
!  put_composite    Composite  grid, fill contact points (interpolate) !
!  put_refine       Refinement grid, fill contact points (interpolate) !
!                                                                      !
!  bry_fluxes       Extracts horizontat advective fluxes the contact   !
!                     boundary of donor and receiver grids.            !
!  check_massflux   If refinement, check mass fluxes between coarse    !
!                     and fine grids for volume conservation. It is    !
!                     use only for debugging and diagnostics.          !
!  correct_tracer   Correct coarse grid tracer at the refinement grid  !
!                     boundary with the refined accumulated fluxes     !
!  do_twoway        Logical function to determine at which time-step   !
!                     the two-way exchange takes place.                !
!  fill_contact     Used to Fill grid metrics at contact points.       !
!  fine2coarse      Replace coarse grid state variables with the       !
!                     averaged fine grid values (two-way nesting)      !
!                                                                      !
!  get_contact2d    Get 2D field donor grid cell holding contact point !
!  get_contact3d    Get 3D field donor grid cell holding contact point !
!  get_persisted2d  Get 2D field persisted values on contact points    !
!  mask_hweights    Scale horizontal interpolation weights with masking!
!  put_contact2d    Set 2D field contact points, spatial interpolation !
!  put_contact3d    Set 3D field contact points, spatial interpolation !
!                                                                      !
!  put_refine2d     Interpolate (space-time) 2D state variables        !
!  put_refine3d     Interpolate (space-time) 3D state variables        !
!                                                                      !
!  z_weights        Set donor grid vertical indices (cell holding      !
!                     contact point) and vertical interpolation        !
!                     weights                                          !
!                                                                      !
!  WARNINGS:                                                           !
!  ========                                                            !
!                                                                      !
!  All the routines contained in this module are inside of a parallel  !
!  region, except the main driver routine "nesting",  which is called  !
!  serially several times from main2d or main3d to perform  different  !
!  tasks.  Notice that the calls to private "get_***"  and  "put_***"  !
!  routines need to be in separated  parallel loops because of serial  !
!  with partitions and  shared-memory rules.  Furthermore,  the donor  !
!  and receiver grids may have different tile partitions. There is no  !
!  I/O management inside the nesting routines.                         !
!                                                                      !
!  The connectivity between donor and receiver grids can be  complex.  !
!  The horizontal mapping between grids is static and done outside of  !
!  ROMS.  Only the time-dependent  vertical interpolation weights are  !
!  computed here.  The contact region points  I- and  J-cell  indices  !
!  between donor and receiver grids, and the horizontal interpolation  !
!  weights are read from  the input nesting connectivity NetCDF file.  !
!  It makes the nesting efficient and greatly simplifies parallelism.  !
!                                                                      !
!=======================================================================
!
      USE mod_kinds
      implicit none
!
      PUBLIC  :: nesting
      PUBLIC  :: bry_fluxes
# ifndef ONE_WAY
      PUBLIC  :: do_twoway
# endif
      PUBLIC  :: fill_contact
      PRIVATE :: check_massflux
# ifdef SOLVE3D
      PRIVATE :: correct_tracer
      PRIVATE :: correct_tracer_tile
# endif
      PRIVATE :: fine2coarse
      PRIVATE :: fine2coarse2d
# ifdef SOLVE3D
      PRIVATE :: fine2coarse3d
#  ifdef DISTRIBUTE
      PRIVATE :: fine2coarse3d_batch2
      PRIVATE :: fine2coarse3d_batchN
      PRIVATE :: fine2coarse3d_batch_uv
      PRIVATE :: build_sparse_plan_uv
      PRIVATE :: V449_owner
      PRIVATE :: build_sparse_plan
      PRIVATE :: build_sparse_plan3t
      PRIVATE :: sparse_assemble3d_t
      PRIVATE :: sparse_assemble3d_uv
      PRIVATE :: build_sparse_plan_uv3t
      PRIVATE :: V451_owner
      PRIVATE :: V447_owner
#  endif
# endif
      PRIVATE :: get_contact2d
# ifdef SOLVE3D
      PRIVATE :: get_contact3d
# endif
      PRIVATE :: get_composite
      PRIVATE :: get_metrics
      PRIVATE :: get_persisted2d
      PRIVATE :: get_refine
# if defined MASKING || defined WET_DRY
      PRIVATE :: mask_hweights
# endif
      PRIVATE :: put_composite
      PRIVATE :: put_refine
      PRIVATE :: put_refine2d
# ifdef SOLVE3D
      PRIVATE :: put_refine3d
      PRIVATE :: z_weights
# endif
!
! V436_KNIFE: sparse Alltoallv assembly state (fine2coarse3d_batchN)
      integer, save :: V436_cr=-1, V436_dg=-1, V436_rg=-1
      integer, save :: V436_NTg=0, V436_Nlev=0, V436_Npoints=0
      integer, save :: V436_nsend=0, V436_nrecv=0
      integer, allocatable, save :: V436_sndm(:), V436_sndidx(:)
      integer, allocatable, save :: V436_rcvm(:), V436_rcvidx(:)
      integer, allocatable, save :: V436_sndcnt(:), V436_snddsp(:)
      integer, allocatable, save :: V436_rcvcnt(:), V436_rcvdsp(:)
      real(r8), allocatable, save :: V436_sndbuf(:), V436_rcvbuf(:)
      integer, save :: V436_buflen=0
! V449_KNIFE: sparse Alltoallv state for fine2coarse u/v batch
      integer, save :: V449_cr=-1, V449_dg=-1, V449_rg=-1
      integer, save :: V449_Nlev=0, V449_Nu=0, V449_Nv=0
      integer, save :: V449_nsend=0, V449_nrecv=0
      integer, allocatable, save :: V449_sndm(:), V449_sndp(:)
      integer, allocatable, save :: V449_sndidx(:)
      integer, allocatable, save :: V449_rcvm(:), V449_rcvp(:)
      integer, allocatable, save :: V449_rcvidx(:)
      integer, allocatable, save :: V449_sndcnt(:), V449_snddsp(:)
      integer, allocatable, save :: V449_rcvcnt(:), V449_rcvdsp(:)
      real(r8), allocatable, save :: V449_sndbuf(:), V449_rcvbuf(:)
      integer, save :: V449_buflen=0
!
! V450_KNIFE: sparse Alltoallv state for get_contact3d tracers
      integer, save :: V447_cr=-1, V447_dg=-1, V447_rg=-1
      integer, save :: V447_NTg=0, V447_Nlev=0, V447_Npts=0
      integer, save :: V447_nsend=0, V447_nrecv=0
      integer, allocatable, save :: V447_sndm(:), V447_sndidx(:)
      integer, allocatable, save :: V447_rcvm(:), V447_rcvidx(:)
      integer, allocatable, save :: V447_sndcnt(:), V447_snddsp(:)
      integer, allocatable, save :: V447_rcvcnt(:), V447_rcvdsp(:)
      real(r8), allocatable, save :: V447_sndbuf(:), V447_rcvbuf(:)
      integer, save :: V447_buflen=0
! V451_KNIFE: sparse Alltoallv state for get_contact3d u/v
      integer, save :: V451_cr=-1, V451_dg=-1, V451_rg=-1
      integer, save :: V451_Nlev=0, V451_Nu=0, V451_Nv=0, V451_nseg=0
      integer, save :: V451_nsend=0, V451_nrecv=0
      integer, allocatable, save :: V451_sndm(:), V451_sndp(:)
      integer, allocatable, save :: V451_sndidx(:)
      integer, allocatable, save :: V451_rcvm(:), V451_rcvp(:)
      integer, allocatable, save :: V451_rcvidx(:)
      integer, allocatable, save :: V451_sndcnt(:), V451_snddsp(:)
      integer, allocatable, save :: V451_rcvcnt(:), V451_rcvdsp(:)
      real(r8), allocatable, save :: V451_sndbuf(:), V451_rcvbuf(:)
      integer, save :: V451_buflen=0

      integer, save :: V460_cr=-1, V460_dg=-1, V460_rg=-1
      integer, save :: V460_NTg=0, V460_Nlev=0
      integer, save :: V460_NptsR=0, V460_NptsU=0, V460_NptsV=0
      integer, save :: V460_nsendR=0, V460_nrecvR=0
      integer, save :: V460_nsendU=0, V460_nrecvU=0
      integer, save :: V460_nsendV=0, V460_nrecvV=0
      integer, allocatable, save :: V460_sndmR(:), V460_sndidxR(:)
      integer, allocatable, save :: V460_rcvmR(:), V460_rcvidxR(:)
      integer, allocatable, save :: V460_sndcntR(:), V460_snddspR(:)
      integer, allocatable, save :: V460_rcvcntR(:), V460_rcvdspR(:)
      integer, allocatable, save :: V460_sndmU(:), V460_sndidxU(:)
      integer, allocatable, save :: V460_rcvmU(:), V460_rcvidxU(:)
      integer, allocatable, save :: V460_sndcntU(:), V460_snddspU(:)
      integer, allocatable, save :: V460_rcvcntU(:), V460_rcvdspU(:)
      integer, allocatable, save :: V460_sndmV(:), V460_sndidxV(:)
      integer, allocatable, save :: V460_rcvmV(:), V460_rcvidxV(:)
      integer, allocatable, save :: V460_sndcntV(:), V460_snddspV(:)
      integer, allocatable, save :: V460_rcvcntV(:), V460_rcvdspV(:)
      real(r8), allocatable, save :: V460_sndbufR(:), V460_rcvbufR(:)
      real(r8), allocatable, save :: V460_sndbufU(:), V460_rcvbufU(:)
      real(r8), allocatable, save :: V460_sndbufV(:), V460_rcvbufV(:)
      integer, save :: V460_buflenR=0, V460_buflenU=0, V460_buflenV=0

      integer, save :: V461_cr=-1, V461_dg=-1, V461_rg=-1
      integer, save :: V461_NTg=0, V461_Nlev=0, V461_NptsWE=0
      integer, save :: V461_NptsSN=0, V461_blk=0
      integer, save :: V461_nsend=0, V461_nrecv=0
      integer, allocatable, save :: V461_sndm(:), V461_sndidx(:)
      integer, allocatable, save :: V461_rcvm(:), V461_rcvidx(:)
      integer, allocatable, save :: V461_sndcnt(:), V461_snddsp(:)
      integer, allocatable, save :: V461_rcvcnt(:), V461_rcvdsp(:)
      real(r8), allocatable, save :: V461_sndbuf(:), V461_rcvbuf(:)
      integer, save :: V461_buflen=0


!
!
!
      CONTAINS
!
      SUBROUTINE nesting (ng, model, isection)
!
!=======================================================================
!                                                                      !
!  This routine process the contact region points between composite    !
!  grids.  In composite grids, it is possible to have more than one    !
!  contact region.                                                     !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Data receiver grid number (integer)                   !
!     model      Calling model identifier (integer)                    !
!     isection   Governing equations time-stepping section in          !
!                  main2d or main3d indicating which state             !
!                  variables to process (integer)                      !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_ncparam
      USE mod_nesting
      USE mod_scalars

# ifdef SOLVE3D
!
      USE set_depth_mod, ONLY : set_depth
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, isection
!
!  Local variable declarations.
!
      logical :: LputFsur
      integer :: subs, tile, thread
      integer :: ngc
# ifdef SOLVE3D
!
!-----------------------------------------------------------------------
!  Process vertical indices and interpolation weigths associated with
!  depth.
!-----------------------------------------------------------------------
!
      IF (isection.eq.nzwgt) THEN
        DO tile=last_tile(ng),first_tile(ng),-1
          CALL z_weights (ng, model, tile)
        END DO
!$OMP BARRIER
        RETURN
      END IF
# endif

# if defined MASKING || defined WET_DRY
!
!-----------------------------------------------------------------------
!  If Land/Sea masking, scale horizontal interpolation weights to
!  account for land contact points. If wetting and drying, the scaling
!  is done at every time-step because masking is time dependent.
!-----------------------------------------------------------------------
!
      IF (isection.eq.nmask) THEN
        DO tile=last_tile(ng),first_tile(ng),-1
          CALL mask_hweights (ng, model, tile)
        END DO
!$OMP BARRIER
        RETURN
      END IF
# endif
!
!-----------------------------------------------------------------------
!  If refinement grid, process contact points.
!-----------------------------------------------------------------------
!
      IF (RefinedGrid(ng)) THEN
!
!  Extract grid spacing metrics (on_u and om_v) and load then to
!  REFINE(:) structure.  These metrics are needed to impose mass
!  flux at the finer grid physical boundaries.  It need to be done
!  separately because parallelism partions between all nested grid.
!
        IF (isection.eq.ndxdy) THEN
          DO tile=first_tile(ng),last_tile(ng),+1
            CALL get_metrics (ng, model, tile)
          END DO
!$OMP BARRIER
!
!  Extract and store donor grid data at contact points.
!
        ELSE IF (isection.eq.ngetD) THEN
          DO tile=first_tile(ng),last_tile(ng),+1
            CALL get_refine (ng, model, tile)
          END DO
!$OMP BARRIER
!
!  Fill refinement grid contact points variables by interpolating
!  (space, time) from extracted donor grid data.  The free-surface
!  needs to be processed first and in a separate parallel region
!  because of shared-memory applications.
!
        ELSE IF (isection.eq.nputD) THEN
          LputFsur=.TRUE.
          DO tile=first_tile(ng),last_tile(ng),+1
            CALL put_refine (ng, model, tile, LputFsur)
          END DO
!$OMP BARRIER
!
          LputFsur=.FALSE.
          DO tile=first_tile(ng),last_tile(ng),+1
            CALL put_refine (ng, model, tile, LputFsur)
          END DO
!$OMP BARRIER
!
!  If refinement, check mass flux conservation between coarser and
!  finer grids.
!
        ELSE IF (isection.eq.nmflx) THEN
          DO tile=first_tile(ng),last_tile(ng),+1
            CALL check_massflux (ng, model, tile)
          END DO

# ifndef ONE_WAY
!
!  Fine to coarse coupling: two-way nesting.
!
        ELSE IF (isection.eq.n2way) THEN

          ngc=CoarserDonor(ng)               ! coarse grid number

#  if defined SOLVE3D && !defined NO_CORRECT_TRACER
!
!  Correct coarse grid tracer values at the refinement grid, ng,
!  boundary with the refined accumulated fluxes (Hz*u*T/n, Hz*v*T/m).
!
          DO tile=first_tile(ngc),last_tile(ngc),+1
            CALL correct_tracer (ngc, ng, model, tile)
          END DO
!$OMP BARRIER
#  endif
!
!  Replace coarse grid 2D state variables with the averaged fine grid
!  values (two-way coupling).
!
          DO tile=last_tile(ngc),first_tile(ngc),-1
            CALL fine2coarse (ng, model, r2dvar, tile)
          END DO
!$OMP BARRIER
          IF (exit_flag.ne.NoError) RETURN

#  ifdef SOLVE3D
!
!  Update coarse grid depth variables. We have a new coarse grid
!  adjusted free-surface, Zt_avg1.
!
          DO tile=first_tile(ngc),last_tile(ngc),+1
            CALL set_depth (ngc, tile)
          END DO
!$OMP BARRIER
!
!  Replace coarse grid 3D state variables with the averaged fine grid
!  values (two-way coupling).
!
          DO tile=last_tile(ngc),first_tile(ngc),-1
            CALL fine2coarse (ng, model, r3dvar, tile)
          END DO
!$OMP BARRIER
          IF (exit_flag.ne.NoError) RETURN
#  endif
# else
!
!  Fine to coarse coupling (two-way nesting) is not activated!
!
        ELSE IF (isection.eq.n2way) THEN
# endif
        END IF
!
!-----------------------------------------------------------------------
!  Otherwise, process contact points in composite grid.
!-----------------------------------------------------------------------
!
      ELSE
!
!  Get composite grid contact points data from donor grid. It extracts
!  the donor grid cell data necessary to interpolate state variables
!  at each contact point.
!
        DO tile=first_tile(ng),last_tile(ng),+1
          CALL get_composite (ng, model, isection, tile)
        END DO
!$OMP BARRIER
!
!  Fill composite grid contact points variables by interpolating from
!  extracted donor grid data.
!
        DO tile=last_tile(ng),first_tile(ng),-1
          CALL put_composite (ng, model, isection, tile)
        END DO
!$OMP BARRIER

      END IF

      RETURN
      END SUBROUTINE nesting
!
      SUBROUTINE bry_fluxes (dg, rg, cr, model, tile,                   &
     &                       IminS, ImaxS, JminS, JmaxS,                &
     &                       ILB, IUB, JLB, JUB,                        &
     &                       scale, FX, FE,                             &
     &                       F_west, F_east, F_south, F_north,          &
     &                       Lassemble)
!
!=======================================================================
!                                                                      !
!  This routine extracts tracer horizontal advective fluxes (Hz*u*T/n, !
!  Hz*v*T/m) at the grid contact boundary (physical domain perimeter). !
!  The data source is either the coarse or finer grid.  These fluxes   !
!  are used for in two-way nesting.         b                          !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     dg         Donor grid number (integer)                           !
!     rg         Receiver grid number (integer)                        !
!     cr         Contact region number to process (integer)            !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     scale      Advective flux scale (floating-point)                 !
!     IminS      Advective flux, I-dimension Lower bound (integer)     !
!     ImaxS      Advective flux, I-dimension Upper bound (integer)     !
!     JminS      Advective flux, J-dimension Lower bound (integer)     !
!     JmaxS      Advective flux, J-dimension Upper bound (integer)     !
!     ILB        Western/Eastern   boundary flux Lower bound (integer) !
!     IUB        Western/Eastern   boundary flux Upper bound (integer) !
!     JLB        Southern/Northern boundary flux Lower bound (integer) !
!     JUB        Southern/Northern boundary flux Lower bound (integer) !
!     FX         Horizontal advetive flux in the XI-direction (array)  !
!     FE         Horizontal advetive flux in the ETA-direction (array) !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     F_west     Western  boundary advective flux (1D array)           !
!     F_east     Eastern  boundary advective flux (1D array)           !
!     F_south    Southern boundary advective flux (1D array)           !
!     F_north    Northerb boundary advective flux (1D array)           !
!     Lassemble  Optional: run mp_assemble (default .TRUE.)              !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_nesting
      USE mod_scalars

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      logical, intent(in), optional :: Lassemble
      integer, intent(in) :: dg, rg, cr, model, tile
      integer, intent(in) :: IminS, ImaxS, JminS, JmaxS
      integer, intent(in) :: ILB, IUB, JLB, JUB

      real(r8), intent(in) :: scale
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: FX(IminS:,JminS:)
      real(r8), intent(in) :: FE(IminS:,JminS:)

      real(r8), intent(inout) :: F_west (JLB:)
      real(r8), intent(inout) :: F_east (JLB:)
      real(r8), intent(inout) :: F_south(ILB:)
      real(r8), intent(inout) :: F_north(ILB:)
# else
      real(r8), intent(in) :: FX(IminS:ImaxS,JminS:JmaxS)
      real(r8), intent(in) :: FE(IminS:ImaxS,JminS:JmaxS)

      real(r8), intent(inout) :: F_west (JLB:JUB)
      real(r8), intent(inout) :: F_east (JLB:JUB)
      real(r8), intent(inout) :: F_south(ILB:IUB)
      real(r8), intent(inout) :: F_north(ILB:IUB)
# endif
!
!  Local variable declarations.
!
      integer :: Istr, Iend, Jstr, Jend
      integer :: Ib_east, Ib_west, Jb_north, Jb_south
      integer :: i, j, m

      logical :: DoAssemble

# ifdef DISTRIBUTE
      integer :: NptsWE, NptsSN, Npack

      real(r8), parameter :: Fspv = 0.0_r8
      real(r8), dimension((JUB-JLB+1)*2+(IUB-ILB+1)*2) :: Fpack
# endif
!
!-----------------------------------------------------------------------
!  Initialize local variables.
!-----------------------------------------------------------------------
!
      DoAssemble=.TRUE.
      IF (PRESENT(Lassemble)) THEN
        DoAssemble=Lassemble
      END IF
!
!  Set tile starting and ending indices.
!
      Istr=BOUNDS(rg)%Istr(tile)
      Iend=BOUNDS(rg)%Iend(tile)
      Jstr=BOUNDS(rg)%Jstr(tile)
      Jend=BOUNDS(rg)%Jend(tile)

# ifdef DISTRIBUTE
!
!  Initialize arrays to facilitate collective communications.
!
      NptsWE=JUB-JLB+1
      NptsSN=IUB-ILB+1
!
      F_west =Fspv
      F_east =Fspv
      F_south=Fspv
      F_north=Fspv
# endif
!
!-----------------------------------------------------------------------
!  If "rg" is the finer grid, extract advective tracer flux at its
!  physical domain boundaries (grid perimeter).
!-----------------------------------------------------------------------
!
!  Receiver finer grid number is greater than donor coaser grid number
!  because of refinement nesting layers.
!
      IF (rg.gt.dg) THEN
!
!  Western boundary.
!
        IF (DOMAIN(dg)%Western_Edge(tile)) THEN
          DO j=Jstr,Jend
            F_west(j)=FX(Istr,j)*scale
          END DO
        END IF
!
!  Eastern boundary.
!
        IF (DOMAIN(dg)%Eastern_Edge(tile)) THEN
          DO j=Jstr,Jend
            F_east(j)=FX(Iend+1,j)*scale
          END DO
        END IF
!
!  Southern boundary.
!
        IF (DOMAIN(dg)%Southern_Edge(tile)) THEN
          DO i=Istr,Iend
            F_south(i)=FE(i,Jstr)*scale
          END DO
        END IF
!
!  Northern boundary.
!
        IF (DOMAIN(dg)%Northern_Edge(tile)) THEN
          DO i=Istr,Iend
            F_north(i)=FE(i,Jend+1)*scale
          END DO
        END IF
!
!-----------------------------------------------------------------------
!  If "rg" is the coarser grid, extract coarser grid advective tracer
!  flux at the location of the finer grid physical domain boundaries
!  (grid perimeter).
!-----------------------------------------------------------------------
!
!  Receiver coarser grid number is smaller than donor finer grid number
!  because of refinement nesting layers.
!
      ELSE IF (rg.lt.dg) THEN
!
!  Western/Eastern boundaries.
!
        Ib_west=I_left(dg)
        Ib_east=I_right(dg)
        DO j=Jstr,Jend
          IF ((Istr.le.Ib_west).and.(Ib_west.le.Iend)) THEN
            F_west(j)=FX(Ib_west,j)*scale
          END IF
!
          IF ((Istr.le.Ib_east).and.(Ib_east.le.Iend)) THEN
            F_east(j)=FX(Ib_east,j)*scale
          END IF
        END DO
!
!  Southern/Northern boundaries.
!
        Jb_south=J_bottom(dg)
        Jb_north=J_top(dg)
        DO i=Istr,Iend
          IF ((Jstr.le.Jb_south).and.(Jb_south.le.Jend)) THEN
            F_south(i)=FE(i,Jb_south)*scale
          END IF
!
          IF ((Jstr.le.Jb_north).and.(Jb_north.le.Jend)) THEN
            F_north(i)=FE(i,Jb_north)*scale
          END IF
        END DO
      END IF

# ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  Gather and broadcast data from all nodes.
!  opt: pack 4 boundary fluxes into one assemble (cut MPI latency ×4)
!-----------------------------------------------------------------------
!
      IF (DoAssemble) THEN
        Npack=2*NptsWE+2*NptsSN
        DO i=1,NptsWE
          Fpack(i)=F_west(JLB+i-1)
          Fpack(NptsWE+i)=F_east(JLB+i-1)
        END DO
        DO i=1,NptsSN
          Fpack(2*NptsWE+i)=F_south(ILB+i-1)
          Fpack(2*NptsWE+NptsSN+i)=F_north(ILB+i-1)
        END DO
        CALL mp_assemble (dg, model, Npack, Fspv, Fpack(1:Npack))
        IF (exit_flag.ne.NoError) RETURN
        DO i=1,NptsWE
          F_west(JLB+i-1)=Fpack(i)
          F_east(JLB+i-1)=Fpack(NptsWE+i)
        END DO
        DO i=1,NptsSN
          F_south(ILB+i-1)=Fpack(2*NptsWE+i)
          F_north(ILB+i-1)=Fpack(2*NptsWE+NptsSN+i)
        END DO
      END IF
# endif

      RETURN
      END SUBROUTINE bry_fluxes
!
      SUBROUTINE check_massflux (ngf, model, tile)
!
!=======================================================================
!                                                                      !
!  If refinement, this routine check mass fluxes between coarse and    !
!  fine grids for mass and volume conservation. It is only used for    !
!  diagnostic purposes.                                                !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ngf          Finer grid number (integer)                         !
!     model        Calling model identifier (integer)                  !
!     tile         Domain tile partition (integer)                     !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     BRY_CONTACT  Updated Mflux in structure.                         !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_nesting
      USE mod_scalars

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ngf, model, tile
!
!  Local variable declarations.
!
# ifdef DISTRIBUTE
      integer :: ILB, IUB, JLB, JUB, NptsSN, NptsWE, my_tile
# endif
      integer :: Iedge, Ibc, Ibc_min, Ibc_max, Ibf, Io
      integer :: Jedge, Jbc, Jbc_min, Jbc_max, Jbf, Jo
      integer :: Istr, Iend, Jstr, Jend
      integer :: cjcr, cr, dg, half, icr, isum, jsum, m, rg
      integer :: tnew, told

# ifdef DISTRIBUTE
      real(r8), parameter :: spv = 0.0_r8
# endif
      real(r8) :: EastSum, NorthSum, SouthSum, WestSum
# ifdef NESTING_DEBUG
      real(r8) :: MFratio
# endif
!
!-----------------------------------------------------------------------
!  Check mass and volume conservation during refinement between coarse
!  and fine grids.
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested finer grid
!  "ngf". Notice that the donor grid is coarser than receiver grid.
!
        IF ((rg.eq.ngf).and.(DXmax(dg).gt.DXmax(rg))) THEN
!
!  Set tile starting and ending indices for donor coarser grid.
!
          Istr=BOUNDS(dg)%Istr(tile)
          Iend=BOUNDS(dg)%Iend(tile)
          Jstr=BOUNDS(dg)%Jstr(tile)
          Jend=BOUNDS(dg)%Jend(tile)
!
!  Set time rolling indices and conjugate region where the coarser
!  donor grid becomes the receiver grid.
!
          told=3-RollingIndex(cr)
          tnew=RollingIndex(cr)
          DO icr=1,Ncontact
            IF ((rg.eq.Rcontact(icr)%donor_grid).and.                   &
     &          (dg.eq.Rcontact(icr)%receiver_grid)) THEN
              cjcr=icr
              EXIT
            END IF
          END DO

# ifdef DISTRIBUTE
!
!  Set global size of boundary edges for coarse grid (donor index).
!
          my_tile=-1
          ILB=BOUNDS(dg)%LBi(my_tile)
          IUB=BOUNDS(dg)%UBi(my_tile)
          JLB=BOUNDS(dg)%LBj(my_tile)
          JUB=BOUNDS(dg)%UBj(my_tile)
          NptsWE=JUB-JLB+1
          NptsSN=IUB-ILB+1
!
!  If distributed-memory, initialize arrays used to check mass flux
!  conservation with special value (zero) to facilitate the global
!  reduction when collecting data between all nodes.
!
          BRY_CONTACT(iwest ,cjcr)%Mflux=spv
          BRY_CONTACT(ieast ,cjcr)%Mflux=spv
          BRY_CONTACT(isouth,cjcr)%Mflux=spv
          BRY_CONTACT(inorth,cjcr)%Mflux=spv
# endif
!
!  Set finer grid center (half) and offset indices (Io and Jo) for
!  coarser grid (I,J) coordinates.
!
          half=(RefineScale(ngf)-1)/2
          Io=half+1
          Jo=half+1
!
!-----------------------------------------------------------------------
!  Average finer grid western boundary mass fluxes and load them to the
!  BRY_CONTACT structure.
!-----------------------------------------------------------------------
!
          Ibc=I_left(ngf)
          Jbc_min=J_bottom(ngf)
          Jbc_max=J_top(ngf)-1            ! interior points, no top
!                                           left corner
# ifdef NESTING_DEBUG
          IF (DOMAIN(ngf)%SouthWest_Test(tile)) THEN
            IF (Master) THEN
              WRITE (300,10) 'Western Boundary Mass Fluxes: ',          &
     &                       cr, dg, rg, iif(rg), iic(rg), INT(time(rg))
              CALL my_flush (300)
            END IF
          END IF
!
# endif
          DO Jbc=Jstr,Jend
            IF (((Istr.le.Ibc).and.(Ibc.le.Iend)).and.                  &
     &          ((Jbc_min.le.Jbc).and.(Jbc.le.Jbc_max))) THEN
!
!  Sum finer grid western boundary mass fluxes within coarser grid cell.
!
              WestSum=0.0_r8
              Jedge=Jo+(Jbc-Jbc_min)*RefineScale(ngf)
              DO jsum=-half,half
                Jbf=Jedge+jsum
                WestSum=WestSum+BRY_CONTACT(iwest,cr)%Mflux(Jbf)
              END DO
              m=BRY_CONTACT(iwest,cr)%C2Bindex(Jbf)     ! pick last one
!
!  Load coarser grid western boundary mass flux that have been averaged
!  from finer grid. These values can be compared with the coarser grid
!  values REFINED(cr)%DU_avg2 to check if the mass flux between coarser
!  and finer grid is conserved.
!
              BRY_CONTACT(iwest,cjcr)%Mflux(Jbc)=WestSum

# ifdef NESTING_DEBUG
              IF (WestSum.ne.0) THEN
                MFratio=REFINED(cr)%DU_avg2(1,m,tnew)/WestSum
              ELSE
                MFratio=1.0_r8
              END IF
              WRITE (300,30) Jbc, REFINED(cr)%DU_avg2(1,m,tnew),        &
     &                       WestSum, MFratio
              CALL my_flush (300)
# endif
            END IF
          END DO
!
!-----------------------------------------------------------------------
!  Average finer grid eastern boundary mass fluxes and load them to the
!  BRY_CONTACT structure.
!-----------------------------------------------------------------------
!
          Ibc=I_right(ngf)
          Jbc_min=J_bottom(ngf)
          Jbc_max=J_top(ngf)-1            ! interior points, no top
!                                           right corner
# ifdef NESTING_DEBUG
          IF (DOMAIN(ngf)%SouthWest_Test(tile)) THEN
            IF (Master) THEN
              WRITE (300,10) 'Eastern Boundary Mass Fluxes: ',          &
     &                       cr, dg, rg, iif(rg), iic(rg), INT(time(rg))
              CALL my_flush (300)
            END IF
          END IF
!
# endif
          DO Jbc=Jstr,Jend
            IF (((Istr.le.Ibc).and.(Ibc.le.Iend)).and.                  &
     &          ((Jbc_min.le.Jbc).and.(Jbc.le.Jbc_max))) THEN
!
!  Sum finer grid eastern boundary mass fluxes within coarser grid cell.
!
              EastSum=0.0_r8
              Jedge=Jo+(Jbc-Jbc_min)*RefineScale(ngf)
              DO jsum=-half,half
                Jbf=Jedge+jsum
                EastSum=EastSum+BRY_CONTACT(ieast,cr)%Mflux(Jbf)
              END DO
              m=BRY_CONTACT(ieast,cr)%C2Bindex(Jbf)     ! pick last one
!
!  Load coarser grid eastern boundary mass flux that have been averaged
!  from finer grid. These values can be compared with the coarser grid
!  values REFINED(cr)%DU_avg2 to check if the mass flux between coarser
!  and finer grid is conserved.
!
              BRY_CONTACT(ieast,cjcr)%Mflux(Jbc)=EastSum

# ifdef NESTING_DEBUG
              IF (EastSum.ne.0) THEN
                MFratio=REFINED(cr)%DU_avg2(1,m,tnew)/EastSum
              ELSE
                MFratio=1.0_r8
              END IF
              WRITE (300,30) Jbc, REFINED(cr)%DU_avg2(1,m,tnew),        &
     &                       EastSum, MFratio
              CALL my_flush (300)
# endif
            END IF
          END DO
!
!-----------------------------------------------------------------------
!  Average finer grid southern boundary mass fluxes and load them to the
!  BRY_CONTACT structure.
!-----------------------------------------------------------------------
!
          Jbc=J_bottom(ngf)
          Ibc_min=I_left(ngf)
          Ibc_max=I_right(ngf)-1          ! interior points, no bottom
!                                           right corner
# ifdef NESTING_DEBUG
          IF (DOMAIN(ngf)%SouthWest_Test(tile)) THEN
            IF (Master) THEN
              WRITE (300,20) 'Southern Boundary Mass Fluxes: ',         &
     &                       cr, dg, rg, iif(rg), iic(rg), INT(time(rg))
              CALL my_flush (300)
            END IF
          END IF
!
# endif
          DO Ibc=Istr,Iend
            IF (((Ibc_min.le.Ibc).and.(Ibc.le.Ibc_max)).and.            &
     &          ((Jstr.le.Jbc).and.(Jbc.le.Jend))) THEN
!
!  Sum finer grid southern boundary mass fluxes within coarser grid
!  cell.
!
              SouthSum=0.0_r8
              Iedge=Io+(Ibc-Ibc_min)*RefineScale(ngf)
              DO isum=-half,half
                Ibf=Iedge+isum
                SouthSum=SouthSum+BRY_CONTACT(isouth,cr)%Mflux(Ibf)
              END DO
              m=BRY_CONTACT(isouth,cr)%C2Bindex(Ibf)    ! pick last one
!
!  Load coarser grid southern boundary mass flux that have been averaged
!  from finer grid. These values can be compared with the coarser grid
!  values REFINED(cr)%DU_avg2 to check if the mass flux between coarser
!  and finer grid is conserved.
!
              BRY_CONTACT(isouth,cjcr)%Mflux(Ibc)=SouthSum

# ifdef NESTING_DEBUG
              IF (SouthSum.ne.0) THEN
                MFratio=REFINED(cr)%DV_avg2(1,m,tnew)/SouthSum
              ELSE
                MFratio=1.0_r8
              END IF
              WRITE (300,30) Ibc, REFINED(cr)%DV_avg2(1,m,tnew),        &
     &                       SouthSum, MFratio
              CALL my_flush (300)
# endif
            END IF
          END DO
!
!-----------------------------------------------------------------------
!  Average finer grid northern boundary mass fluxes and load them to the
!  BRY_CONTACT structure.
!-----------------------------------------------------------------------
!
          Jbc=J_top(ngf)
          Ibc_min=I_left(ngf)
          Ibc_max=I_right(ngf)-1          ! interior points, no top
!                                           right corner
# ifdef NESTING_DEBUG
          IF (DOMAIN(ngf)%SouthWest_Test(tile)) THEN
            IF (Master) THEN
              WRITE (300,20) 'Northern Boundary Mass Fluxes: ',         &
     &                       cr, dg, rg, iif(rg), iic(rg), INT(time(rg))
              CALL my_flush (300)
            END IF
          END IF
!
# endif
          DO Ibc=Istr,Iend
            IF (((Ibc_min.le.Ibc).and.(Ibc.le.Ibc_max)).and.            &
     &          ((Jstr.le.Jbc).and.(Jbc.le.Jend))) THEN
!
!  Sum finer grid northern boundary mass fluxes within coarser grid
!  cell.
!
              NorthSum=0.0_r8
              Iedge=Io+(Ibc-Ibc_min)*RefineScale(ngf)
              DO isum=-half,half
                Ibf=Iedge+isum
                NorthSum=NorthSum+BRY_CONTACT(inorth,cr)%Mflux(Ibf)
              END DO
              m=BRY_CONTACT(inorth,cr)%C2Bindex(Ibf)    ! pick last one
!
!  Load coarser grid northern boundary mass flux that have been averaged
!  from finer grid. These values can be compared with the coarser grid
!  values REFINED(cr)%DU_avg2 to check if the mass flux between coarser
!  and finer grid is conserved.
!
              BRY_CONTACT(inorth,cjcr)%Mflux(Ibc)=NorthSum

# ifdef NESTING_DEBUG
              IF (NorthSum.ne.0) THEN
                MFratio=REFINED(cr)%DV_avg2(1,m,tnew)/NorthSum
              ELSE
                MFratio=1.0_r8
              END IF
              WRITE (300,30) Ibc, REFINED(cr)%DV_avg2(1,m,tnew),        &
     &                       NorthSum, MFratio
# endif
            END IF
          END DO

# ifdef DISTRIBUTE
!
!  Collect data from all nodes.
!
          CALL mp_assemble (dg, model, NptsWE, spv,                      &
     &                      BRY_CONTACT(iwest ,cjcr)%Mflux(JLB:))
          CALL mp_assemble (dg, model, NptsWE, spv,                      &
     &                      BRY_CONTACT(ieast ,cjcr)%Mflux(JLB:))
          CALL mp_assemble (dg, model, NptsSN, spv,                      &
     &                      BRY_CONTACT(isouth,cjcr)%Mflux(ILB:))
          CALL mp_assemble (dg, model, NptsSN, spv,                      &
     &                      BRY_CONTACT(inorth,cjcr)%Mflux(ILB:))
# endif
        END IF
      END DO

# ifdef NESTING_DEBUG
!
      CALL my_flush (300)
!
  10  FORMAT (/,1x,a,/,/,4x,'cr = ',i2.2,4x,'dg = ',i2.2,4x,'rg = ',    &
     &        i2.2,4x,'iif(rg) = ',i3.3,4x,'iic(rg) = ',i7.7,4x,        &
     &        'time(rg) = ',i7.7,/,/,2x,'Coarse',6x,'Coarse Grid',8x,   &
     &        'Fine Grid',11x,'Ratio',/,4x,'Jb',9x,'DU_avg2',9x,        &
     &        'SUM(DU_avg2)',/)
  20  FORMAT (/,1x,a,/,/,4x,'cr = ',i2.2,4x,'dg = ',i2.2,4x,'rg = ',    &
     &        i2.2,4x,'iif(rg) = ',i3.3,4x,'iic(rg) = ',i7.7,4x,        &
     &        'time(rg) = ',i7.7,/,/,2x,'Coarse',6x,'Coarse Grid',8x,   &
     &        'Fine Grid',11x,'Ratio',/,4x,'Ib',9x,'DV_avg2',9x,        &
     &        'SUM(DV_avg2)',/)
  30  FORMAT (4x,i4.4,3(3x,1p,e15.8))
# endif

      RETURN
      END SUBROUTINE check_massflux

# ifndef ONE_WAY
!
      FUNCTION do_twoway (nl, il, ng, istep) RESULT (doit)
!
!=======================================================================
!                                                                      !
!  This function determines if the two-way exchange between finer to   !
!  coarser grid is appropriate. In complex nesting applications with   !
!  telescoping grids, grid with RefineScale > 0 including finer grids  !
!  inside, the two-way feedback between finer and coarse grids needs   !
!  to be in the correct sequence.                                      !
!                                                                      !
!  This function is called from either main2d or main3d.               !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     nl         Latest time-stepped nested layer index (integer)      !
!     il         Current nested layer index in the two-way DO loop     !
!                  call from main2d or main3d (integer)                !
!     ng         Finer grid number to process in the fine to coarse    !
!                  feedback (integer)                                  !
!     istep      Current rime-step counter from STEP_LOOP in main2d    !
!                  or main3d (integer)                                 !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     doit       The value of the result is TRUE/FALSE if the exchage  !
!                  is required or not (logical)                        !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_nesting
      USE mod_scalars
!
!  Imported variable declarations.
!
      integer, intent(in) :: nl, il, ng, istep
!
!  Local variable declarations.
!
      logical :: doit

      integer :: dgc, dgf
!
!-----------------------------------------------------------------------
!  Determine if two-way exchage is required at the corrent time-step.
!-----------------------------------------------------------------------
!
      doit=.FALSE.
!
!  Chech if ng is a refined grid, RefineScale(ng) > 0.
!
      IF (RefinedGrid(ng).and.(RefineScale(ng).gt.0)) THEN
!
!  If telescoping grid, the sequence of exchanges when all the nested
!  grid reach the coarser grid (ng=1) time needs to be done in the
!  correct sequence: finest grid exchage first.
!
        IF (Telescoping(ng)) THEN
          dgc=coarserDonor(ng)                        ! for debbuging
          dgf=FinerDonor(ng)
          IF (TwoWayCounter(dgf).eq.RefineSteps(dgf)) THEN
            doit=.TRUE.
          END IF
!
!  If not telescoping, the exchange is in terms of the "istep" counter
!  but also at the right sequence.
!
        ELSE
          IF ((istep.eq.RefineSteps(ng)).and.(il.eq.nl)) THEN
            doit=.TRUE.
          END IF
        END IF
      END IF
!
!  Update two-way exchange counter between fine and coarse grids.
!
      IF (doit) THEN
        TwoWayCounter(ng)=TwoWayCounter(ng)+1
      END IF

      RETURN
      END FUNCTION do_twoway
# endif
!
      SUBROUTINE fill_contact (rg, model, tile,                         &
     &                         cr, Npoints, contact,                    &
     &                         gtype, mvname, SpValCheck,               &
     &                         LBi, UBi, LBj, UBj,                      &
     &                         Ac, Ar)
!
!=======================================================================
!                                                                      !
!  This routine is used during initialization to fill the contact      !
!  points of a specified grid metric array. We need to have metric     !
!  data in all the extended computational points of the grid. No       !
!  attempt is done here to interpolate such values since the are       !
!  read in "set_contact" from input contact points NetCDF file.        !
!  This routine just unpack data into global arrays and check if       !
!  all needed values are filled.                                       !
!                                                                      !
!  During allocation these special metric grid arrays are initialized  !
!  to "spval" to avoid resetting those values processed already from   !
!  the regular Grid NetCDF file.  That is, only those contact points   !
!  outside the physical grid are processed here.  This is a good way   !
!  to check if all the extra numerical points have been processed.     !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     rg         Receiver grid number (integer)                        !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     gtype      C-grid variable type (integer)                        !
!     mvname     Metrics variable name (string)                        !
!     SpValCheck Special value used to check if the contact point      !
!                  needs to be processed.                              !
!     LBi        Receiver grid, I-dimension Lower bound (integer)      !
!     UBi        Receiver grid, I-dimension Upper bound (integer)      !
!     LBj        Receiver grid, J-dimension Lower bound (integer)      !
!     UBj        Receiver grid, J-dimension Upper bound (integer)      !
!     Ac         Metric data at Contact points.                        !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     Ar         Updated metric grid array                             !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
!
!  Imported variable declarations.
!
      integer, intent(in) :: rg, model, tile
      integer, intent(in) :: cr, gtype, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
      real(r8), intent(in) :: SpValCheck
!
      character(len=*), intent(in) :: mvname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ac(:)
      real(r8), intent(inout) :: Ar(LBi:,LBj:)
# else
      real(r8), intent(in) :: Ac(Npoints)
      real(r8), intent(inout) :: Ar(LBi:UBi,LBj:UBj)
# endif
!
!  Local variable declarations.
!
      integer :: i, j, m
      integer :: Istr, Iend, Jstr, Jend
!
!-----------------------------------------------------------------------
!  Interpolate 2D data from donor grid to receiver grid contact points.
!-----------------------------------------------------------------------
!
!
!  Set starting and ending tile indices for the receiver grid.
!
      SELECT CASE (gtype)
        CASE (p2dvar)
          Istr=BOUNDS(rg) % IstrP(tile)
          Iend=BOUNDS(rg) % IendP(tile)
          Jstr=BOUNDS(rg) % JstrP(tile)
          Jend=BOUNDS(rg) % JendP(tile)
        CASE (r2dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
        CASE (u2dvar)
          Istr=BOUNDS(rg) % IstrP(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
        CASE (v2dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrP(tile)
          Jend=BOUNDS(rg) % JendT(tile)
      END SELECT
!
!  Interpolate.
!
      DO m=1,Npoints
        i=contact(cr)%Irg(m)
        j=contact(cr)%Jrg(m)
        IF (((Istr.le.i).and.(i.le.Iend)).and.                          &
     &      ((Jstr.le.j).and.(j.le.Jend))) THEN
!!        IF (Ar(i,j).gt.SpValCheck) THEN        ! Only process contact
            Ar(i,j)=Ac(m)                        ! points outside in the
!!        END IF                                 ! regular grid
        END IF
      END DO

      RETURN
      END SUBROUTINE fill_contact

# if defined MASKING || defined WET_DRY
!
      SUBROUTINE mask_hweights (ng, model, tile)
!
!=======================================================================
!                                                                      !
!  This routine scales the horizontal interpolation weights to account !
!  for Land/Sea masking in  the nested contact region.  If wetting and !
!  drying,  the scaling is done at every time step since the  Land/Sea !
!  masking is time dependent.                                          !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     rg         Receiver grid number (integer)                        !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     Lweight    Updated linear interpolation weights                  !
#  ifdef QUADRATIC_WEIGHTS
!     Qweight    Updated quadratic interpolation weights               !
#  endif
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_grid
      USE mod_nesting
      USE mod_scalars

#  ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, tile
!
!  Local variable declarations.
!
      integer :: cr, dg,  m, rg
      integer :: Istr, Iend, Jstr, Jend
      integer :: Idg, Idgp1, Jdg, Jdgp1
      integer :: NpointsR, NpointsU, NpointsV
#  ifdef DISTRIBUTE
      integer :: Lpoints, Qpoints
      integer :: LpointsR, LpointsU, LpointsV, NpackW, ip, q
      integer, save :: WFpackLen = 0
      real(r8), allocatable, save :: WFpack(:)
#  endif

      real(r8) :: cff
      real(r8) :: LWsum, LWsum_check, MaskLWsum
#  ifdef QUADRATIC_WEIGHTS
      real(r8) :: QWsum, QWsum_check, MaskQWsum
#  endif
#  ifdef DISTRIBUTE
      real(r8), parameter :: spv = 0.0_r8
#  endif
      real(r8), dimension(4) :: Lweight
#  ifdef QUADRATIC_WEIGHTS
      real(r8), dimension(9) :: Qweight
#  endif
#  ifdef DISTRIBUTE
      real(r8), allocatable :: LW(:,:)
#   ifdef QUADRATIC_WEIGHTS
      real(r8), allocatable :: QW(:,:)
#   endif
#  endif
!
!=======================================================================
!  If appropriate, scale horizontal interpolation weights to account
!  for Land/Sea masking.
!=======================================================================
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
        SCALE_WEIGHTS : IF (RefinedGrid(rg).and.                        &
     &                      (dg.eq.ng).and.(dg.lt.rg)) THEN
!
!  Scale interpolation weigths for RHO-contact points.
!
          Istr=BOUNDS(dg) % Istr(tile)
          Iend=BOUNDS(dg) % Iend(tile)
          Jstr=BOUNDS(dg) % Jstr(tile)
          Jend=BOUNDS(dg) % Jend(tile)
!
!-----------------------------------------------------------------------
!  Scale horizontal interpolation weigths for RHO-contact points.
!-----------------------------------------------------------------------
!
          NpointsR=Rcontact(cr)%Npoints

#  ifdef DISTRIBUTE
!
!  If distributed-memory, allocate and initialize working arrays
!  with special value (zero) to facilitate the global reduction
!  when collecting data between all nodes.
!
          NpointsU=Ucontact(cr)%Npoints
          NpointsV=Vcontact(cr)%Npoints
          LpointsR=4*NpointsR
          LpointsU=4*NpointsU
          LpointsV=4*NpointsV
          NpackW=LpointsR+LpointsU+LpointsV
          IF ((.not.allocated(WFpack)).or.(WFpackLen.lt.NpackW)) THEN
            IF (allocated(WFpack)) DEALLOCATE (WFpack)
            ALLOCATE (WFpack(NpackW))
            WFpackLen=NpackW
          END IF
          WFpack(1:NpackW)=spv

          Lpoints=4*NpointsR
          IF (.not.allocated(LW)) THEN
            allocate ( LW(4,NpointsR) )
          END IF
          LW=spv

#   ifdef QUADRATIC_WEIGHTS
          Qpoints=9*NpointsR
          IF (.not.allocated(QW)) THEN
            allocate ( QW(9,NpointsR) )
          END IF
          QW=spv
#   endif
#  endif
!
!  Scale interpolation weights.
!
          DO m=1,NpointsR
            Idg  =Rcontact(cr)%Idg(m)
            Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
            Jdg  =Rcontact(cr)%Jdg(m)
            Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
            IF (((Istr.le.Idg).and.(Idg.le.Iend)).and.                  &
     &          ((Jstr.le.Jdg).and.(Jdg.le.Jend))) THEN
!
!  Linear interpolation weights.
!
              MaskLWsum=GRID(dg)%rmask_full(Idg  ,Jdg  )+               &
     &                  GRID(dg)%rmask_full(Idgp1,Jdg  )+               &
     &                  GRID(dg)%rmask_full(Idgp1,Jdgp1)+               &
     &                  GRID(dg)%rmask_full(Idg  ,Jdgp1)
              IF (MaskLWsum.lt.4) THEN
#  ifdef WET_DRY
                Lweight(1)=Rcontact(cr)%LweightUnmasked(1,m)*           &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg  )
                Lweight(2)=Rcontact(cr)%LweightUnmasked(2,m)*           &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg  )
                Lweight(3)=Rcontact(cr)%LweightUnmasked(3,m)*           &
     &                     GRID(dg)%rmask_full(Idgp1,Jdgp1)
                Lweight(4)=Rcontact(cr)%LweightUnmasked(4,m)*           &
     &                     GRID(dg)%rmask_full(Idg  ,Jdgp1)
#  else
                Lweight(1)=Rcontact(cr)%Lweight(1,m)*                   &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg  )
                Lweight(2)=Rcontact(cr)%Lweight(2,m)*                   &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg  )
                Lweight(3)=Rcontact(cr)%Lweight(3,m)*                   &
     &                     GRID(dg)%rmask_full(Idgp1,Jdgp1)
                Lweight(4)=Rcontact(cr)%Lweight(4,m)*                   &
     &                     GRID(dg)%rmask_full(Idg  ,Jdgp1)
#  endif
                LWsum=SUM(Lweight)
                IF (LWsum.gt.0) THEN
                  cff=1.0_r8/LWsum
                  Lweight(1)=cff*Lweight(1)    ! using only water points
                  Lweight(2)=cff*Lweight(2)    ! in the interpolation of
                  Lweight(3)=cff*Lweight(3)    ! of contact points
                  Lweight(4)=cff*Lweight(4)
                ELSE
                  Lweight=0.0_r8               ! all the donor grid
                END IF                         ! corners are on land
                LWsum_check=SUM(Lweight)
#  ifdef DISTRIBUTE
                LW(1,m)=Lweight(1)
                LW(2,m)=Lweight(2)
                LW(3,m)=Lweight(3)
                LW(4,m)=Lweight(4)
              ELSE
                LW(1,m)=Rcontact(cr)%Lweight(1,m)   ! we need to load
                LW(2,m)=Rcontact(cr)%Lweight(2,m)   ! unscaled values
                LW(3,m)=Rcontact(cr)%Lweight(3,m)   ! to facilitate
                LW(4,m)=Rcontact(cr)%Lweight(4,m)   ! parallel reduction
#  else
                Rcontact(cr)%Lweight(1,m)=Lweight(1)
                Rcontact(cr)%Lweight(2,m)=Lweight(2)
                Rcontact(cr)%Lweight(3,m)=Lweight(3)
                Rcontact(cr)%Lweight(4,m)=Lweight(4)
#  endif
              END IF

#  ifdef QUADRATIC_WEIGHTS
!
!  Quadratic interpolation weights.
!
              MaskQWsum=GRID(dg)%rmask_full(Idg-1, Jdg-1)+              &
     &                  GRID(dg)%rmask_full(Idg  , Jdg-1)+              &
     &                  GRID(dg)%rmask_full(Idgp1, Jdg-1)+              &
     &                  GRID(dg)%rmask_full(Idg-1, Jdg  )+              &
     &                  GRID(dg)%rmask_full(Idg  , Jdg  )+              &
     &                  GRID(dg)%rmask_full(Idgp1, Jdg  )+              &
     &                  GRID(dg)%rmask_full(Idg-1, Jdgp1)+              &
     &                  GRID(dg)%rmask_full(Idg  , Jdgp1)+              &
     &                  GRID(dg)%rmask_full(Idgp1, Jdgp1)
              IF (MaskQWsum.lt.9) THEN
#   ifdef WET_DRY
                Qweight(1)=Rcontact(cr)%QweightUnmasked(1,m)*           &
     &                     GRID(dg)%rmask_full(Idg-1,Jdg-1)
                Qweight(2)=Rcontact(cr)%QweightUnmasked(2,m)*           &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg-1)
                Qweight(3)=Rcontact(cr)%QweightUnmasked(3,m)*           &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg-1)
                Qweight(4)=Rcontact(cr)%QweightUnmasked(4,m)*           &
     &                     GRID(dg)%rmask_full(Idg-1,Jdg  )
                Qweight(5)=Rcontact(cr)%QweightUnmasked(5,m)*           &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg  )
                Qweight(6)=Rcontact(cr)%QweightUnmasked(6,m)*           &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg  )
                Qweight(7)=Rcontact(cr)%QweightUnmasked(7,m)*           &
     &                     GRID(dg)%rmask_full(Idg-1,Jdgp1)
                Qweight(8)=Rcontact(cr)%QweightUnmasked(8,m)*           &
     &                     GRID(dg)%rmask_full(Idg  ,Jdgp1)
                Qweight(9)=Rcontact(cr)%QweightUnmasked(9,m)*           &
     &                     GRID(dg)%rmask_full(Idgp1,Jdgp1)
#   else
                Qweight(1)=Rcontact(cr)%Qweight(1,m)*                   &
     &                     GRID(dg)%rmask_full(Idg-1,Jdg-1)
                Qweight(2)=Rcontact(cr)%Qweight(2,m)*                   &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg-1)
                Qweight(3)=Rcontact(cr)%Qweight(3,m)*                   &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg-1)
                Qweight(4)=Rcontact(cr)%Qweight(4,m)*                   &
     &                     GRID(dg)%rmask_full(Idg-1,Jdg  )
                Qweight(5)=Rcontact(cr)%Qweight(5,m)*                   &
     &                     GRID(dg)%rmask_full(Idg  ,Jdg  )
                Qweight(6)=Rcontact(cr)%Qweight(6,m)*                   &
     &                     GRID(dg)%rmask_full(Idgp1,Jdg  )
                Qweight(7)=Rcontact(cr)%Qweight(7,m)*                   &
     &                     GRID(dg)%rmask_full(Idg-1,Jdgp1)
                Qweight(8)=Rcontact(cr)%Qweight(8,m)*                   &
     &                     GRID(dg)%rmask_full(Idg  ,Jdgp1)
                Qweight(9)=Rcontact(cr)%Qweight(9,m)*                   &
     &                     GRID(dg)%rmask_full(Idgp1,Jdgp1)
#   endif
                QWsum=SUM(Qweight)
                IF (QWsum.gt.0) THEN
                  cff=1.0_r8/QWsum
                  Qweight(1)=cff*Qweight(1)    ! using only water points
                  Qweight(2)=cff*Qweight(2)    ! in the interpolation of
                  Qweight(3)=cff*Qweight(3)    ! of contact points
                  Qweight(4)=cff*Qweight(4)
                  Qweight(5)=cff*Qweight(5)
                  Qweight(6)=cff*Qweight(6)
                  Qweight(7)=cff*Qweight(7)
                  Qweight(8)=cff*Qweight(8)
                  Qweight(9)=cff*Qweight(9)
                ELSE
                  Qweight=0.0_r8               ! all the donor grid
                END IF                         ! corners are on land
                QWsum_check=SUM(Qweight)
#   ifdef DISTRIBUTE
                QW(1,m)=Qweight(1)
                QW(2,m)=Qweight(2)
                QW(3,m)=Qweight(3)
                QW(4,m)=Qweight(4)
                QW(5,m)=Qweight(5)
                QW(6,m)=Qweight(6)
                QW(7,m)=Qweight(7)
                QW(8,m)=Qweight(8)
                QW(9,m)=Qweight(9)
              ELSE
                QW(1,m)=Rcontact(cr)%Qweight(1,m)   ! we need to load
                QW(2,m)=Rcontact(cr)%Qweight(2,m)   ! unscaled values
                QW(3,m)=Rcontact(cr)%Qweight(3,m)   ! to facilitate
                QW(4,m)=Rcontact(cr)%Qweight(4,m)   ! parallel reduction
                QW(5,m)=Rcontact(cr)%Qweight(5,m)
                QW(6,m)=Rcontact(cr)%Qweight(6,m)
                QW(7,m)=Rcontact(cr)%Qweight(7,m)
                QW(8,m)=Rcontact(cr)%Qweight(8,m)
                QW(9,m)=Rcontact(cr)%Qweight(9,m)
#   else
                Rcontact(cr)%Qweight(1,m)=Qweight(1)
                Rcontact(cr)%Qweight(2,m)=Qweight(2)
                Rcontact(cr)%Qweight(3,m)=Qweight(3)
                Rcontact(cr)%Qweight(4,m)=Qweight(4)
                Rcontact(cr)%Qweight(5,m)=Qweight(5)
                Rcontact(cr)%Qweight(6,m)=Qweight(6)
                Rcontact(cr)%Qweight(7,m)=Qweight(7)
                Rcontact(cr)%Qweight(8,m)=Qweight(8)
                Rcontact(cr)%Qweight(9,m)=Qweight(9)
#   endif
              END IF
#  endif
            END IF
          END DO

#  ifdef DISTRIBUTE
!
!  Pack RHO linear weights into global buffer (assembled after V).
!
          ip=0
          DO m=1,NpointsR
            DO q=1,4
              ip=ip+1
              WFpack(ip)=LW(q,m)
            END DO
          END DO

#   ifdef QUADRATIC_WEIGHTS
!
!  Exchange quadratic weights between all parallel nodes.
!
          CALL mp_assemble (dg, model, Qpoints, spv, QW)
          IF (exit_flag.ne.NoError) RETURN
!
!  Load exchanged quadratic weights.
!
          Rcontact(cr)%Qweight(1:9,1:NpointsR)=QW(1:9,1:NpointsR)
          IF (allocated(QW)) THEN
            deallocate (QW)
          END IF
#   endif
!
!  Deallocate local work arrays.
!
          IF (allocated(LW)) THEN
            deallocate (LW)
          END IF
#  endif
!
!-----------------------------------------------------------------------
!  Scale interpolation weigths for U-contact points.
!-----------------------------------------------------------------------
!
          NpointsU=Ucontact(cr)%Npoints

#  ifdef DISTRIBUTE
!
!  If distributed-memory, allocate and initialize working arrays
!  with special value (zero) to facilitate the global reduction
!  when collecting data between all nodes.
!
          Lpoints=4*NpointsU
          IF (.not.allocated(LW)) THEN
            allocate ( LW(4,NpointsU) )
          END IF
          LW=spv

#   ifdef QUADRATIC_WEIGHTS
          Qpoints=9*NpointsU
          IF (.not.allocated(QW)) THEN
            allocate ( QW(9,NpointsU) )
          END IF
          QW=spv
#   endif
#  endif
!
!  Scale interpolation weights.
!
          DO m=1,NpointsU
            Idg  =Ucontact(cr)%Idg(m)
            Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
            Jdg  =Ucontact(cr)%Jdg(m)
            Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
            IF (((Istr.le.Idg).and.(Idg.le.Iend)).and.                  &
     &          ((Jstr.le.Jdg).and.(Jdg.le.Jend))) THEN
!
!  Linear interpolation weights.
!
              MaskLWsum=GRID(dg)%umask_full(Idg  ,Jdg  )+               &
     &                  GRID(dg)%umask_full(Idgp1,Jdg  )+               &
     &                  GRID(dg)%umask_full(Idgp1,Jdgp1)+               &
     &                  GRID(dg)%umask_full(Idg  ,Jdgp1)
              IF (MaskLWsum.lt.4) THEN
#  ifdef WET_DRY
                Lweight(1)=Ucontact(cr)%LweightUnmasked(1,m)*           &
     &                     GRID(dg)%umask_full(Idg  ,Jdg  )
                Lweight(2)=Ucontact(cr)%LweightUnmasked(2,m)*           &
     &                     GRID(dg)%umask_full(Idgp1,Jdg  )
                Lweight(3)=Ucontact(cr)%LweightUnmasked(3,m)*           &
     &                     GRID(dg)%umask_full(Idgp1,Jdgp1)
                Lweight(4)=Ucontact(cr)%LweightUnmasked(4,m)*           &
     &                     GRID(dg)%umask_full(Idg  ,Jdgp1)
#  else
                Lweight(1)=Ucontact(cr)%Lweight(1,m)*                   &
     &                     GRID(dg)%umask_full(Idg  ,Jdg  )
                Lweight(2)=Ucontact(cr)%Lweight(2,m)*                   &
     &                     GRID(dg)%umask_full(Idgp1,Jdg  )
                Lweight(3)=Ucontact(cr)%Lweight(3,m)*                   &
     &                     GRID(dg)%umask_full(Idgp1,Jdgp1)
                Lweight(4)=Ucontact(cr)%Lweight(4,m)*                   &
     &                     GRID(dg)%umask_full(Idg  ,Jdgp1)
#  endif
                LWsum=SUM(Lweight)
                IF (LWsum.gt.0) THEN
                  cff=1.0_r8/LWsum
                  Lweight(1)=cff*Lweight(1)    ! using only water points
                  Lweight(2)=cff*Lweight(2)    ! in the interpolation of
                  Lweight(3)=cff*Lweight(3)    ! of contact points
                  Lweight(4)=cff*Lweight(4)
                ELSE
                  Lweight=0.0_r8               ! All the donor grid
                END IF                         ! corners are on land
                LWsum_check=SUM(Lweight)
#  ifdef DISTRIBUTE
                LW(1,m)=Lweight(1)
                LW(2,m)=Lweight(2)
                LW(3,m)=Lweight(3)
                LW(4,m)=Lweight(4)
              ELSE
                LW(1,m)=Ucontact(cr)%Lweight(1,m)   ! we need to load
                LW(2,m)=Ucontact(cr)%Lweight(2,m)   ! unscaled values
                LW(3,m)=Ucontact(cr)%Lweight(3,m)   ! to facilitate
                LW(4,m)=Ucontact(cr)%Lweight(4,m)   ! parallel reduction
#  else
                Ucontact(cr)%Lweight(1,m)=Lweight(1)
                Ucontact(cr)%Lweight(2,m)=Lweight(2)
                Ucontact(cr)%Lweight(3,m)=Lweight(3)
                Ucontact(cr)%Lweight(4,m)=Lweight(4)
#  endif
              END IF

#  ifdef QUADRATIC_WEIGHTS
!
!  Quadratic interpolation weights.
!
              MaskQWsum=GRID(dg)%umask_full(Idg-1, Jdg-1)+              &
     &                  GRID(dg)%umask_full(Idg  , Jdg-1)+              &
     &                  GRID(dg)%umask_full(Idgp1, Jdg-1)+              &
     &                  GRID(dg)%umask_full(Idg-1, Jdg  )+              &
     &                  GRID(dg)%umask_full(Idg  , Jdg  )+              &
     &                  GRID(dg)%umask_full(Idgp1, Jdg  )+              &
     &                  GRID(dg)%umask_full(Idg-1, Jdgp1)+              &
     &                  GRID(dg)%umask_full(Idg  , Jdgp1)+              &
     &                  GRID(dg)%umask_full(Idgp1, Jdgp1)
              IF (MaskQWsum.lt.9) THEN
#   ifdef WET_DRY
                Qweight(1)=Ucontact(cr)%QweightUnmasked(1,m)*           &
     &                     GRID(dg)%umask_full(Idg-1,Jdg-1)
                Qweight(2)=Ucontact(cr)%QweightUnmasked(2,m)*           &
     &                     GRID(dg)%umask_full(Idg  ,Jdg-1)
                Qweight(3)=Ucontact(cr)%QweightUnmasked(3,m)*           &
     &                     GRID(dg)%umask_full(Idgp1,Jdg-1)
                Qweight(4)=Ucontact(cr)%QweightUnmasked(4,m)*           &
     &                     GRID(dg)%umask_full(Idg-1,Jdg  )
                Qweight(5)=Ucontact(cr)%QweightUnmasked(5,m)*           &
     &                     GRID(dg)%umask_full(Idg  ,Jdg  )
                Qweight(6)=Ucontact(cr)%QweightUnmasked(6,m)*           &
     &                     GRID(dg)%umask_full(Idgp1,Jdg  )
                Qweight(7)=Ucontact(cr)%QweightUnmasked(7,m)*           &
     &                     GRID(dg)%umask_full(Idg-1,Jdgp1)
                Qweight(8)=Ucontact(cr)%QweightUnmasked(8,m)*           &
     &                     GRID(dg)%umask_full(Idg  ,Jdgp1)
                Qweight(9)=Ucontact(cr)%QweightUnmasked(9,m)*           &
     &                     GRID(dg)%umask_full(Idgp1,Jdgp1)
#   else
                Qweight(1)=Ucontact(cr)%Qweight(1,m)*                   &
     &                     GRID(dg)%umask_full(Idg-1,Jdg-1)
                Qweight(2)=Ucontact(cr)%Qweight(2,m)*                   &
     &                     GRID(dg)%umask_full(Idg  ,Jdg-1)
                Qweight(3)=Ucontact(cr)%Qweight(3,m)*                   &
     &                     GRID(dg)%umask_full(Idgp1,Jdg-1)
                Qweight(4)=Ucontact(cr)%Qweight(4,m)*                   &
     &                     GRID(dg)%umask_full(Idg-1,Jdg  )
                Qweight(5)=Ucontact(cr)%Qweight(5,m)*                   &
     &                     GRID(dg)%umask_full(Idg  ,Jdg  )
                Qweight(6)=Ucontact(cr)%Qweight(6,m)*                   &
     &                     GRID(dg)%umask_full(Idgp1,Jdg  )
                Qweight(7)=Ucontact(cr)%Qweight(7,m)*                   &
     &                     GRID(dg)%umask_full(Idg-1,Jdgp1)
                Qweight(8)=Ucontact(cr)%Qweight(8,m)*                   &
     &                     GRID(dg)%umask_full(Idg  ,Jdgp1)
                Qweight(9)=Ucontact(cr)%Qweight(9,m)*                   &
     &                     GRID(dg)%umask_full(Idgp1,Jdgp1)
#   endif
                QWsum=SUM(Qweight)
                IF (QWsum.gt.0) THEN
                  cff=1.0_r8/QWsum
                  Qweight(1)=cff*Qweight(1)    ! using only water points
                  Qweight(2)=cff*Qweight(2)    ! in the interpolation of
                  Qweight(3)=cff*Qweight(3)    ! of contact points
                  Qweight(4)=cff*Qweight(4)
                  Qweight(5)=cff*Qweight(5)
                  Qweight(6)=cff*Qweight(6)
                  Qweight(7)=cff*Qweight(7)
                  Qweight(8)=cff*Qweight(8)
                  Qweight(9)=cff*Qweight(9)
                ELSE
                  Qweight=0.0_r8               ! All the donor grid
                END IF                         ! corners are on land
                QWsum_check=SUM(Qweight)
#   ifdef DISTRIBUTE
                QW(1,m)=Qweight(1)
                QW(2,m)=Qweight(2)
                QW(3,m)=Qweight(3)
                QW(4,m)=Qweight(4)
                QW(5,m)=Qweight(5)
                QW(6,m)=Qweight(6)
                QW(7,m)=Qweight(7)
                QW(8,m)=Qweight(8)
                QW(9,m)=Qweight(9)
              ELSE
                QW(1,m)=Ucontact(cr)%Qweight(1,m)   ! we need to load
                QW(2,m)=Ucontact(cr)%Qweight(2,m)   ! unscaled values
                QW(3,m)=Ucontact(cr)%Qweight(3,m)   ! to facilitate
                QW(4,m)=Ucontact(cr)%Qweight(4,m)   ! parallel reduction
                QW(5,m)=Ucontact(cr)%Qweight(5,m)
                QW(6,m)=Ucontact(cr)%Qweight(6,m)
                QW(7,m)=Ucontact(cr)%Qweight(7,m)
                QW(8,m)=Ucontact(cr)%Qweight(8,m)
                QW(9,m)=Ucontact(cr)%Qweight(9,m)
#   else
                Ucontact(cr)%Qweight(1,m)=Qweight(1)
                Ucontact(cr)%Qweight(2,m)=Qweight(2)
                Ucontact(cr)%Qweight(3,m)=Qweight(3)
                Ucontact(cr)%Qweight(4,m)=Qweight(4)
                Ucontact(cr)%Qweight(5,m)=Qweight(5)
                Ucontact(cr)%Qweight(6,m)=Qweight(6)
                Ucontact(cr)%Qweight(7,m)=Qweight(7)
                Ucontact(cr)%Qweight(8,m)=Qweight(8)
                Ucontact(cr)%Qweight(9,m)=Qweight(9)
#   endif
              END IF
#  endif
            END IF
          END DO

#  ifdef DISTRIBUTE
!
!  Pack U linear weights into global buffer (assembled after V).
!
          ip=LpointsR
          DO m=1,NpointsU
            DO q=1,4
              ip=ip+1
              WFpack(ip)=LW(q,m)
            END DO
          END DO

#   ifdef QUADRATIC_WEIGHTS
!
!  Exchange quadratic weights between all parallel nodes.
!
          CALL mp_assemble (dg, model, Qpoints, spv, QW)
          IF (exit_flag.ne.NoError) RETURN
!
!  Load exchanged quadratic weights.
!
          Ucontact(cr)%Qweight(1:9,1:NpointsU)=QW(1:9,1:NpointsU)
          IF (allocated(QW)) THEN
            deallocate (QW)
          END IF
#   endif
!
!  Deallocate local work arrays.
!
          IF (allocated(LW)) THEN
            deallocate (LW)
          END IF
#  endif
!
!-----------------------------------------------------------------------
!  Scale interpolation weigths for V-contact points.
!-----------------------------------------------------------------------
!
          NpointsV=Vcontact(cr)%Npoints

#  ifdef DISTRIBUTE
!
!  If distributed-memory, allocate and initialize working arrays
!  with special value (zero) to facilitate the global reduction
!  when collecting data between all nodes.
!
          Lpoints=4*NpointsV
          IF (.not.allocated(LW)) THEN
            allocate ( LW(4,NpointsV) )
          END IF
          LW=spv

#   ifdef QUADRATIC_WEIGHTS
          Lpoints=9*NpointsV
          IF (.not.allocated(QW)) THEN
            allocate ( QW(9,NpointsV) )
          END IF
          QW=spv
#   endif
#  endif
!
!  Scale interpolation weights.
!
          DO m=1,NpointsV
            Idg  =Vcontact(cr)%Idg(m)
            Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
            Jdg  =Vcontact(cr)%Jdg(m)
            Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
            IF (((Istr.le.Idg).and.(Idg.le.Iend)).and.                  &
     &          ((Jstr.le.Jdg).and.(Jdg.le.Jend))) THEN
!
!  Linear interpolation weights.
!
              MaskLWsum=GRID(dg)%vmask_full(Idg  ,Jdg  )+               &
     &                  GRID(dg)%vmask_full(Idgp1,Jdg  )+               &
     &                  GRID(dg)%vmask_full(Idgp1,Jdgp1)+               &
     &                  GRID(dg)%vmask_full(Idg  ,Jdgp1)
              IF (MaskLWsum.lt.4) THEN
#  ifdef WET_DRY
                Lweight(1)=Vcontact(cr)%LweightUnmasked(1,m)*           &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg  )
                Lweight(2)=Vcontact(cr)%LweightUnmasked(2,m)*           &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg  )
                Lweight(3)=Vcontact(cr)%LweightUnmasked(3,m)*           &
     &                     GRID(dg)%vmask_full(Idgp1,Jdgp1)
                Lweight(4)=Vcontact(cr)%LweightUnmasked(4,m)*           &
     &                     GRID(dg)%vmask_full(Idg  ,Jdgp1)
#  else
                Lweight(1)=Vcontact(cr)%Lweight(1,m)*                   &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg  )
                Lweight(2)=Vcontact(cr)%Lweight(2,m)*                   &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg  )
                Lweight(3)=Vcontact(cr)%Lweight(3,m)*                   &
     &                     GRID(dg)%vmask_full(Idgp1,Jdgp1)
                Lweight(4)=Vcontact(cr)%Lweight(4,m)*                   &
     &                     GRID(dg)%vmask_full(Idg  ,Jdgp1)
#  endif
                LWsum=SUM(Lweight)
                IF (LWsum.gt.0) THEN
                  cff=1.0_r8/LWsum
                  Lweight(1)=cff*Lweight(1)    ! using only water points
                  Lweight(2)=cff*Lweight(2)    ! in the interpolation of
                  Lweight(3)=cff*Lweight(3)    ! of contact points
                  Lweight(4)=cff*Lweight(4)
                ELSE
                  Lweight=0.0_r8               ! All the donor grid
                END IF                         ! corners are on land
                LWsum_check=SUM(Lweight)
#  ifdef DISTRIBUTE
                LW(1,m)=Lweight(1)
                LW(2,m)=Lweight(2)
                LW(3,m)=Lweight(3)
                LW(4,m)=Lweight(4)
              ELSE
                LW(1,m)=Vcontact(cr)%Lweight(1,m)   ! we need to load
                LW(2,m)=Vcontact(cr)%Lweight(2,m)   ! unscaled values
                LW(3,m)=Vcontact(cr)%Lweight(3,m)   ! to facilitate
                LW(4,m)=Vcontact(cr)%Lweight(4,m)   ! parallel reduction
#  else
                Vcontact(cr)%Lweight(1,m)=Lweight(1)
                Vcontact(cr)%Lweight(2,m)=Lweight(2)
                Vcontact(cr)%Lweight(3,m)=Lweight(3)
                Vcontact(cr)%Lweight(4,m)=Lweight(4)
#  endif
              END IF

#  ifdef QUADRATIC_WEIGHTS
!
!  Quadratic interpolation weights.
!
              MaskQWsum=GRID(dg)%vmask_full(Idg-1, Jdg-1)+              &
     &                  GRID(dg)%vmask_full(Idg  , Jdg-1)+              &
     &                  GRID(dg)%vmask_full(Idgp1, Jdg-1)+              &
     &                  GRID(dg)%vmask_full(Idg-1, Jdg  )+              &
     &                  GRID(dg)%vmask_full(Idg  , Jdg  )+              &
     &                  GRID(dg)%vmask_full(Idgp1, Jdg  )+              &
     &                  GRID(dg)%vmask_full(Idg-1, Jdgp1)+              &
     &                  GRID(dg)%vmask_full(Idg  , Jdgp1)+              &
     &                  GRID(dg)%vmask_full(Idgp1, Jdgp1)
              IF (MaskQWsum.lt.9) THEN
#   ifdef WET_DRY
                Qweight(1)=Vcontact(cr)%QweightUnmasked(1,m)*           &
     &                     GRID(dg)%vmask_full(Idg-1,Jdg-1)
                Qweight(2)=Vcontact(cr)%QweightUnmasked(2,m)*           &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg-1)
                Qweight(3)=Vcontact(cr)%QweightUnmasked(3,m)*           &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg-1)
                Qweight(4)=Vcontact(cr)%QweightUnmasked(4,m)*           &
     &                     GRID(dg)%vmask_full(Idg-1,Jdg  )
                Qweight(5)=Vcontact(cr)%QweightUnmasked(5,m)*           &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg  )
                Qweight(6)=Vcontact(cr)%QweightUnmasked(6,m)*           &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg  )
                Qweight(7)=Vcontact(cr)%QweightUnmasked(7,m)*           &
     &                     GRID(dg)%vmask_full(Idg-1,Jdgp1)
                Qweight(8)=Vcontact(cr)%QweightUnmasked(8,m)*           &
     &                     GRID(dg)%vmask_full(Idg  ,Jdgp1)
                Qweight(9)=Vcontact(cr)%QweightUnmasked(9,m)*           &
     &                     GRID(dg)%vmask_full(Idgp1,Jdgp1)
#   else
                Qweight(1)=Vcontact(cr)%Qweight(1,m)*                   &
     &                     GRID(dg)%vmask_full(Idg-1,Jdg-1)
                Qweight(2)=Vcontact(cr)%Qweight(2,m)*                   &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg-1)
                Qweight(3)=Vcontact(cr)%Qweight(3,m)*                   &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg-1)
                Qweight(4)=Vcontact(cr)%Qweight(4,m)*                   &
     &                     GRID(dg)%vmask_full(Idg-1,Jdg  )
                Qweight(5)=Vcontact(cr)%Qweight(5,m)*                   &
     &                     GRID(dg)%vmask_full(Idg  ,Jdg  )
                Qweight(6)=Vcontact(cr)%Qweight(6,m)*                   &
     &                     GRID(dg)%vmask_full(Idgp1,Jdg  )
                Qweight(7)=Vcontact(cr)%Qweight(7,m)*                   &
     &                     GRID(dg)%vmask_full(Idg-1,Jdgp1)
                Qweight(8)=Vcontact(cr)%Qweight(8,m)*                   &
     &                     GRID(dg)%vmask_full(Idg  ,Jdgp1)
                Qweight(9)=Vcontact(cr)%Qweight(9,m)*                   &
     &                     GRID(dg)%vmask_full(Idgp1,Jdgp1)
#   endif
                QWsum=SUM(Qweight)
                IF (QWsum.gt.0) THEN
                  cff=1.0_r8/QWsum
                  Qweight(1)=cff*Qweight(1)    ! using only water points
                  Qweight(2)=cff*Qweight(2)    ! in the interpolation of
                  Qweight(3)=cff*Qweight(3)    ! of contact points
                  Qweight(4)=cff*Qweight(4)
                  Qweight(5)=cff*Qweight(5)
                  Qweight(6)=cff*Qweight(6)
                  Qweight(7)=cff*Qweight(7)
                  Qweight(8)=cff*Qweight(8)
                  Qweight(9)=cff*Qweight(9)
                ELSE
                  Qweight=0.0_r8               ! All the donor grid
                END IF                         ! corners are on land
                END IF
                QWsum_check=SUM(Qweight)
#   ifdef DISTRIBUTE
                QW(1,m)=Qweight(1)
                QW(2,m)=Qweight(2)
                QW(3,m)=Qweight(3)
                QW(4,m)=Qweight(4)
                QW(5,m)=Qweight(5)
                QW(6,m)=Qweight(6)
                QW(7,m)=Qweight(7)
                QW(8,m)=Qweight(8)
                QW(9,m)=Qweight(9)
              ELSE
                QW(1,m)=Vcontact(cr)%Qweight(1,m)   ! we need to load
                QW(2,m)=Vcontact(cr)%Qweight(2,m)   ! unscaled values
                QW(3,m)=Vcontact(cr)%Qweight(3,m)   ! to facilitate
                QW(4,m)=Vcontact(cr)%Qweight(4,m)   ! parallel reduction
                QW(5,m)=Vcontact(cr)%Qweight(5,m)
                QW(6,m)=Vcontact(cr)%Qweight(6,m)
                QW(7,m)=Vcontact(cr)%Qweight(7,m)
                QW(8,m)=Vcontact(cr)%Qweight(8,m)
                QW(9,m)=Vcontact(cr)%Qweight(9,m)
#   else
                Vcontact(cr)%Qweight(1,m)=Qweight(1)
                Vcontact(cr)%Qweight(2,m)=Qweight(2)
                Vcontact(cr)%Qweight(3,m)=Qweight(3)
                Vcontact(cr)%Qweight(4,m)=Qweight(4)
                Vcontact(cr)%Qweight(5,m)=Qweight(5)
                Vcontact(cr)%Qweight(6,m)=Qweight(6)
                Vcontact(cr)%Qweight(7,m)=Qweight(7)
                Vcontact(cr)%Qweight(8,m)=Qweight(8)
                Vcontact(cr)%Qweight(9,m)=Qweight(9)
#   endif
              END IF
#  endif
            END IF
          END DO

#  ifdef DISTRIBUTE
!
!  Pack V linear weights into global buffer.
!
          ip=LpointsR+LpointsU
          DO m=1,NpointsV
            DO q=1,4
              ip=ip+1
              WFpack(ip)=LW(q,m)
            END DO
          END DO

#   ifdef QUADRATIC_WEIGHTS
!
!  Exchange quadratic weights between all parallel nodes.
!
          CALL mp_assemble (dg, model, Qpoints, spv, QW)
          IF (exit_flag.ne.NoError) RETURN
!
!  Load exchanged quadratic weights.
!
          Vcontact(cr)%Qweight(1:9,1:NpointsV)=QW(1:9,1:NpointsV)
          IF (allocated(QW)) THEN
            deallocate (QW)
          END IF
#   endif
!
!  Exchange batched R/U/V linear weights between all parallel nodes.
!
          CALL mp_assemble (dg, model, NpackW, spv, WFpack(1:NpackW))
          IF (exit_flag.ne.NoError) RETURN
!
!  Load exchanged linear weights.
!
          ip=0
          DO m=1,NpointsR
            DO q=1,4
              ip=ip+1
              Rcontact(cr)%Lweight(q,m)=WFpack(ip)
            END DO
          END DO
          DO m=1,NpointsU
            DO q=1,4
              ip=ip+1
              Ucontact(cr)%Lweight(q,m)=WFpack(ip)
            END DO
          END DO
          DO m=1,NpointsV
            DO q=1,4
              ip=ip+1
              Vcontact(cr)%Lweight(q,m)=WFpack(ip)
            END DO
          END DO
!
!  Deallocate local work arrays.
!
          IF (allocated(LW)) THEN
            deallocate (LW)
          END IF
#  endif

        END IF SCALE_WEIGHTS
      END DO

      RETURN
      END SUBROUTINE mask_hweights
# endif
!
      SUBROUTINE get_composite (ng, model, isection, tile)
!
!=======================================================================
!                                                                      !
!  This routine gets the donor grid data required to process the       !
!  contact points of the current composite grid. It extracts the       !
!  donor cell points containing each contact point. In composite       !
!  grids, it is possible to have more than one contact region.         !
!                                                                      !
!  The interpolation of composite grid contact points from donor       !
!  grid data is carried out in a different parallel region using       !
!  'put_composite'.                                                    !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Composite grid number (integer)                       !
!     model      Calling model identifier (integer)                    !
!     isection   Governing equations time-stepping section in          !
!                  main2d or main3d indicating which state             !
!                  variables to process (integer)                      !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     COMPOSITE  Updated contact points structure.                     !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_coupling
      USE mod_forces
      USE mod_grid
      USE mod_ncparam
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, isection, tile
!
!  Local variable declarations.
!
      integer :: cr, dg, rg, nrec, rec
# ifdef SOLVE3D
      integer :: itrc
# endif
      integer :: LBi, UBi, LBj, UBj
      integer :: Tindex
# ifdef DISTRIBUTE
      integer :: NptsR, NptsU, NptsV, Npack, ip, q, m, k
      integer, save :: FpackLen = 0
      real(r8) :: Fspv
      real(r8), allocatable, save :: Fpack(:)
# endif
!
!-----------------------------------------------------------------------
!  Get donor grid data needed to process composite grid contact points.
!  Only process those variables associated with the governing equation
!  time-stepping section.
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested grid "ng".
!
        IF (rg.eq.ng) THEN
!
!  Set donor grid lower and upper array indices.
!
          LBi=BOUNDS(dg)%LBi(tile)
          UBi=BOUNDS(dg)%UBi(tile)
          LBj=BOUNDS(dg)%LBj(tile)
          UBj=BOUNDS(dg)%UBj(tile)
!
!  Process bottom stress (bustr, bvstr).
!
          IF (isection.eq.nbstr) THEN
            CALL get_contact2d (dg, model, tile,                        &
     &                          u2dvar, Vname(1,idUbms),                &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          FORCES(dg) % bustr,                     &
     &                          COMPOSITE(cr) % bustr,                  &
     &                          Lassemble=.FALSE.)
            CALL get_contact2d (dg, model, tile,                        &
     &                          v2dvar, Vname(1,idVbms),                &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          FORCES(dg) % bvstr,                     &
     &                          COMPOSITE(cr) % bvstr,                  &
     &                          Lassemble=.FALSE.)
# ifdef DISTRIBUTE
            NptsU=4*Ucontact(cr)%Npoints
            NptsV=4*Vcontact(cr)%Npoints
            Npack=NptsU+NptsV
            IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
            Fspv=0.0_r8
            ip=0
            DO m=1,Ucontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                Fpack(ip)=COMPOSITE(cr)%bustr(q,m)
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                Fpack(ip)=COMPOSITE(cr)%bvstr(q,m)
              END DO
            END DO
            CALL mp_assemble (dg, model, Npack, Fspv, Fpack(1:Npack))
            ip=0
            DO m=1,Ucontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                COMPOSITE(cr)%bustr(q,m)=Fpack(ip)
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                COMPOSITE(cr)%bvstr(q,m)=Fpack(ip)
              END DO
            END DO
# endif
          END IF
!
!  Process free-surface (zeta) at the appropriate time index.
!
          IF ((isection.eq.nFSIC).or.                                   &
     &        (isection.eq.nzeta).or.                                   &
     &        (isection.eq.n2dPS).or.                                   &
     &        (isection.eq.n2dCS)) THEN
            IF (isection.eq.nzeta) THEN
              nrec=2                   ! process time records 1 and 2
            ELSE
              nrec=1                   ! process knew record
            END IF
            DO rec=1,nrec
              IF (isection.eq.nzeta) THEN
                Tindex=rec
              ELSE
                Tindex=knew(dg)
              END IF
              IF (nrec.eq.2) THEN
                CALL get_contact2d (dg, model, tile,                    &
     &                              r2dvar, Vname(1,idFsur),            &
     &                              cr, Rcontact(cr)%Npoints, Rcontact, &
     &                              LBi, UBi, LBj, UBj,                 &
     &                              OCEAN(dg) % zeta(:,:,Tindex),       &
     &                              COMPOSITE(cr) % zeta(:,:,rec),      &
     &                              Lassemble=.FALSE.)
              ELSE
                CALL get_contact2d (dg, model, tile,                    &
     &                              r2dvar, Vname(1,idFsur),            &
     &                              cr, Rcontact(cr)%Npoints, Rcontact, &
     &                              LBi, UBi, LBj, UBj,                 &
     &                              OCEAN(dg) % zeta(:,:,Tindex),       &
     &                              COMPOSITE(cr) % zeta(:,:,rec))
              END IF
            END DO
# ifdef DISTRIBUTE
            IF (nrec.eq.2) THEN
              NptsR=4*Rcontact(cr)%Npoints
              Npack=2*NptsR
              IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
              Fspv=0.0_r8
              ip=0
              DO rec=1,2
                DO m=1,Rcontact(cr)%Npoints
                  DO q=1,4
                    ip=ip+1
                    Fpack(ip)=COMPOSITE(cr)%zeta(q,m,rec)
                  END DO
                END DO
              END DO
              CALL mp_assemble (dg, model, Npack, Fspv, Fpack(1:Npack))
              ip=0
              DO rec=1,2
                DO m=1,Rcontact(cr)%Npoints
                  DO q=1,4
                    ip=ip+1
                    COMPOSITE(cr)%zeta(q,m,rec)=Fpack(ip)
                  END DO
                END DO
              END DO
            END IF
# endif
          END IF
!
!  Process free-surface equation rigth-hand-side (rzeta) term.
!
          IF (isection.eq.n2dPS) THEN
            Tindex=1
            CALL get_contact2d (dg, model, tile,                        &
     &                          r2dvar, Vname(1,idRzet),                &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          OCEAN(dg) % rzeta(:,:,Tindex),          &
     &                          COMPOSITE(cr) % rzeta)
          END IF
!
!  Process 2D momentum components (ubar,vbar) at the appropriate time
!  index.
!
          IF ((isection.eq.n2dIC).or.                                   &
     &        (isection.eq.n2dPS).or.                                   &
     &        (isection.eq.n2dCS).or.                                   &
     &        (isection.eq.n3duv)) THEN
            IF (isection.eq.n3duv) THEN
              nrec=2                   ! process time records 1 and 2
            ELSE
              nrec=1                   ! process knew record
            END IF
            DO rec=1,nrec
              IF (isection.eq.n3duv) THEN
                Tindex=rec
              ELSE
                Tindex=knew(dg)
              END IF
              CALL get_contact2d (dg, model, tile,                      &
     &                            u2dvar, Vname(1,idUbar),              &
     &                            cr, Ucontact(cr)%Npoints, Ucontact,   &
     &                            LBi, UBi, LBj, UBj,                   &
     &                            OCEAN(dg) % ubar(:,:,Tindex),         &
     &                            COMPOSITE(cr) % ubar(:,:,rec),        &
     &                            Lassemble=.FALSE.)
              CALL get_contact2d (dg, model, tile,                      &
     &                            v2dvar, Vname(1,idVbar),              &
     &                            cr, Vcontact(cr)%Npoints, Vcontact,   &
     &                            LBi, UBi, LBj, UBj,                   &
     &                            OCEAN(dg) % vbar(:,:,Tindex),         &
     &                            COMPOSITE(cr) % vbar(:,:,rec),        &
     &                            Lassemble=.FALSE.)
            END DO
# ifdef DISTRIBUTE
            NptsU=4*Ucontact(cr)%Npoints
            NptsV=4*Vcontact(cr)%Npoints
            Npack=nrec*(NptsU+NptsV)
            IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
            Fspv=0.0_r8
            ip=0
            DO rec=1,nrec
              DO m=1,Ucontact(cr)%Npoints
                DO q=1,4
                  ip=ip+1
                  Fpack(ip)=COMPOSITE(cr)%ubar(q,m,rec)
                END DO
              END DO
              DO m=1,Vcontact(cr)%Npoints
                DO q=1,4
                  ip=ip+1
                  Fpack(ip)=COMPOSITE(cr)%vbar(q,m,rec)
                END DO
              END DO
            END DO
            CALL mp_assemble (dg, model, Npack, Fspv, Fpack(1:Npack))
            ip=0
            DO rec=1,nrec
              DO m=1,Ucontact(cr)%Npoints
                DO q=1,4
                  ip=ip+1
                  COMPOSITE(cr)%ubar(q,m,rec)=Fpack(ip)
                END DO
              END DO
              DO m=1,Vcontact(cr)%Npoints
                DO q=1,4
                  ip=ip+1
                  COMPOSITE(cr)%vbar(q,m,rec)=Fpack(ip)
                END DO
              END DO
            END DO
# endif
          END IF

# ifdef SOLVE3D
!
!  Process time averaged free-surface (Zt_avg1) and 2D momentum fluxes
!  (DU_avg1, DV_avg1).
!
          IF (isection.eq.n2dfx) THEN
            CALL get_contact2d (dg, model, tile,                        &
     &                          r2dvar, 'Zt_avg1',                      &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          COUPLING(dg) % Zt_avg1,                 &
     &                          COMPOSITE(cr) % Zt_avg1,                &
     &                          Lassemble=.FALSE.)
            CALL get_contact2d (dg, model, tile,                        &
     &                          u2dvar, 'DU_avg1',                      &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          COUPLING(dg) % DU_avg1,                 &
     &                          COMPOSITE(cr) % DU_avg1,                &
     &                          Lassemble=.FALSE.)
            CALL get_contact2d (dg, model, tile,                        &
     &                          v2dvar, 'DV_avg1',                      &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          COUPLING(dg) % DV_avg1,                 &
     &                          COMPOSITE(cr) % DV_avg1,                &
     &                          Lassemble=.FALSE.)
#  ifdef DISTRIBUTE
            NptsR=4*Rcontact(cr)%Npoints
            NptsU=4*Ucontact(cr)%Npoints
            NptsV=4*Vcontact(cr)%Npoints
            Npack=NptsR+NptsU+NptsV
            IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
            Fspv=0.0_r8
            ip=0
            DO m=1,Rcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                Fpack(ip)=COMPOSITE(cr)%Zt_avg1(q,m)
              END DO
            END DO
            DO m=1,Ucontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                Fpack(ip)=COMPOSITE(cr)%DU_avg1(q,m)
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                Fpack(ip)=COMPOSITE(cr)%DV_avg1(q,m)
              END DO
            END DO
            CALL mp_assemble (dg, model, Npack, Fspv, Fpack(1:Npack))
            ip=0
            DO m=1,Rcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                COMPOSITE(cr)%Zt_avg1(q,m)=Fpack(ip)
              END DO
            END DO
            DO m=1,Ucontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                COMPOSITE(cr)%DU_avg1(q,m)=Fpack(ip)
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO q=1,4
                ip=ip+1
                COMPOSITE(cr)%DV_avg1(q,m)=Fpack(ip)
              END DO
            END DO
#  endif
          END IF

#  if !defined TS_FIXED
!
!  Process tracer variables (t) at the appropriate time index.
!
          IF ((isection.eq.nTVIC).or.                                   &
     &        (isection.eq.nrhst).or.                                   &
     &        (isection.eq.n3dTV)) THEN
            DO itrc=1,NT(ng)
              IF (isection.eq.nrhst) THEN
                Tindex=3
              ELSE
                Tindex=nnew(dg)
              END IF
              CALL get_contact3d (dg, model, tile,                      &
     &                            r3dvar, Vname(1,idTvar(itrc)),        &
     &                            cr, Rcontact(cr)%Npoints, Rcontact,   &
     &                            LBi, UBi, LBj, UBj, 1, N(dg),         &
     &                            OCEAN(dg) % t(:,:,:,Tindex,itrc),     &
     &                            COMPOSITE(cr) % t(:,:,:,itrc),        &
     &                            Lassemble=.FALSE.)
            END DO
#   ifdef DISTRIBUTE
            NptsR=4*Rcontact(cr)%Npoints
            Npack=NT(ng)*NptsR*N(dg)
            IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
            Fspv=0.0_r8
            ip=0
            DO itrc=1,NT(ng)
              DO m=1,Rcontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    Fpack(ip)=COMPOSITE(cr)%t(q,k,m,itrc)
                  END DO
                END DO
              END DO
            END DO
            CALL sparse_assemble3d_t (dg, cr, NT(ng), N(dg),            &
     &                            Rcontact(cr)%Npoints, Npack,          &
     &                            Fpack(1:Npack))
            IF (exit_flag.ne.NoError) RETURN
            ip=0
            DO itrc=1,NT(ng)
              DO m=1,Rcontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    COMPOSITE(cr)%t(q,k,m,itrc)=Fpack(ip)
                  END DO
                END DO
              END DO
            END DO
#   endif
          END IF
#  endif
!
!  Process 3D momentum (u, v) at the appropriate time-index.
!  When n3duv, also batch Huon/Hvom into the same assemble.
!
          IF ((isection.eq.n3dIC).or.                                   &
     &        (isection.eq.n3duv)) THEN
            Tindex=nnew(dg)
            CALL get_contact3d (dg, model, tile,                        &
     &                          u3dvar, Vname(1,idUvel),                &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(dg),           &
     &                          OCEAN(dg) % u(:,:,:,Tindex),            &
     &                          COMPOSITE(cr) % u,                      &
     &                          Lassemble=.FALSE.)
            CALL get_contact3d (dg, model, tile,                        &
     &                          v3dvar, Vname(1,idVvel),                &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(dg),           &
     &                          OCEAN(dg) % v(:,:,:,Tindex),            &
     &                          COMPOSITE(cr) % v,                      &
     &                          Lassemble=.FALSE.)
            IF (isection.eq.n3duv) THEN
              CALL get_contact3d (dg, model, tile,                      &
     &                            u3dvar, 'Huon',                       &
     &                            cr, Ucontact(cr)%Npoints, Ucontact,   &
     &                            LBi, UBi, LBj, UBj, 1, N(dg),         &
     &                            GRID(dg) % Huon,                      &
     &                            COMPOSITE(cr) % Huon,                 &
     &                            Lassemble=.FALSE.)
              CALL get_contact3d (dg, model, tile,                      &
     &                            v3dvar, 'Hvom',                       &
     &                            cr, Vcontact(cr)%Npoints, Vcontact,   &
     &                            LBi, UBi, LBj, UBj, 1, N(dg),         &
     &                            GRID(dg) % Hvom,                      &
     &                            COMPOSITE(cr) % Hvom,                 &
     &                            Lassemble=.FALSE.)
            END IF
#  ifdef DISTRIBUTE
            NptsU=4*Ucontact(cr)%Npoints
            NptsV=4*Vcontact(cr)%Npoints
            IF (isection.eq.n3duv) THEN
              Npack=2*(NptsU+NptsV)*N(dg)
            ELSE
              Npack=(NptsU+NptsV)*N(dg)
            END IF
            IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
              IF (allocated(Fpack)) THEN
                DEALLOCATE (Fpack)
              END IF
              ALLOCATE (Fpack(Npack))
              FpackLen=Npack
            END IF
            Fspv=0.0_r8
            ip=0
            DO m=1,Ucontact(cr)%Npoints
              DO k=1,N(dg)
                DO q=1,4
                  ip=ip+1
                  Fpack(ip)=COMPOSITE(cr)%u(q,k,m)
                END DO
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO k=1,N(dg)
                DO q=1,4
                  ip=ip+1
                  Fpack(ip)=COMPOSITE(cr)%v(q,k,m)
                END DO
              END DO
            END DO
            IF (isection.eq.n3duv) THEN
              DO m=1,Ucontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    Fpack(ip)=COMPOSITE(cr)%Huon(q,k,m)
                  END DO
                END DO
              END DO
              DO m=1,Vcontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    Fpack(ip)=COMPOSITE(cr)%Hvom(q,k,m)
                  END DO
                END DO
              END DO
            END IF
            CALL sparse_assemble3d_uv (dg, cr, N(dg),                   &
     &                            Ucontact(cr)%Npoints,                 &
     &                            Vcontact(cr)%Npoints,                 &
     &                            (isection.eq.n3duv), Npack,           &
     &                            Fpack(1:Npack))
            IF (exit_flag.ne.NoError) RETURN
            ip=0
            DO m=1,Ucontact(cr)%Npoints
              DO k=1,N(dg)
                DO q=1,4
                  ip=ip+1
                  COMPOSITE(cr)%u(q,k,m)=Fpack(ip)
                END DO
              END DO
            END DO
            DO m=1,Vcontact(cr)%Npoints
              DO k=1,N(dg)
                DO q=1,4
                  ip=ip+1
                  COMPOSITE(cr)%v(q,k,m)=Fpack(ip)
                END DO
              END DO
            END DO
            IF (isection.eq.n3duv) THEN
              DO m=1,Ucontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    COMPOSITE(cr)%Huon(q,k,m)=Fpack(ip)
                  END DO
                END DO
              END DO
              DO m=1,Vcontact(cr)%Npoints
                DO k=1,N(dg)
                  DO q=1,4
                    ip=ip+1
                    COMPOSITE(cr)%Hvom(q,k,m)=Fpack(ip)
                  END DO
                END DO
              END DO
            END IF
#  endif
          END IF
# endif

        END IF
      END DO

      RETURN
      END SUBROUTINE get_composite
!
      SUBROUTINE get_metrics (ng, model, tile)
!
!=======================================================================
!                                                                      !
!  This routine extracts grid spacing metrics "on_u" and "om_v",       !
!  which are used to impose mass flux at the finer grid physical       !
!  boundaries in refinement applications.                              !
!                                                                      !
!  The extracted metrics is stored in REFINED structure and are        !
!  needed in 'put_refine2d'.                                           !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement grid number (integer)                      !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     REFINED    Updated contact points structure.                     !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_grid
      USE mod_nesting
      USE mod_scalars

#  ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, tile
!
!  Local variable declarations.
!
      integer :: cr, dg, i, j, m
      integer :: Istr, Iend, Jstr, Jend
      integer :: NpointsU, NpointsV
#  ifdef DISTRIBUTE
      integer :: NpackF
      integer, save :: FpackLen = 0
      real(r8), allocatable, save :: Fpack(:)
#  endif

      real(r8), parameter :: spv = 0.0_r8
!
!-----------------------------------------------------------------------
!  Extract grid spacing metrics.
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor grid number.
!
        dg=Rcontact(cr)%donor_grid
!
!  Extract grid spacing at U-points.
!
        Istr=BOUNDS(dg) % IstrP(tile)
        Iend=BOUNDS(dg) % IendT(tile)
        Jstr=BOUNDS(dg) % JstrT(tile)
        Jend=BOUNDS(dg) % JendT(tile)
!
        NpointsU=Ucontact(cr) % Npoints
        REFINED(cr) % on_u(1:NpointsU) = spv
!
        DO m=1,NpointsU
          i=Ucontact(cr) % Idg(m)
          j=Ucontact(cr) % Jdg(m)
          IF (((Istr.le.i).and.(i.le.Iend)).and.                        &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            REFINED(cr) % on_u(m) = GRID(dg) % on_u(i,j)
          END IF
        END DO
!
!  Extract grid spacing at V-points.
!
        Istr=BOUNDS(dg) % IstrT(tile)
        Iend=BOUNDS(dg) % IendT(tile)
        Jstr=BOUNDS(dg) % JstrP(tile)
        Jend=BOUNDS(dg) % JendT(tile)
!
        NpointsV=Vcontact(cr) % Npoints
        REFINED(cr) % om_v(1:NpointsV) = spv
!
        DO m=1,NpointsV
          i=Vcontact(cr) % Idg(m)
          j=Vcontact(cr) % Jdg(m)
          IF (((Istr.le.i).and.(i.le.Iend)).and.                        &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            REFINED(cr) % om_v(m) = GRID(dg) % om_v(i,j)
          END IF
        END DO

# ifdef DISTRIBUTE
!
!  Exchange batched grid spacing metrics between all nodes.
!
        NpackF=NpointsU+NpointsV
        IF ((.not.allocated(Fpack)).or.(FpackLen.lt.NpackF)) THEN
          IF (allocated(Fpack)) DEALLOCATE (Fpack)
          ALLOCATE (Fpack(NpackF))
          FpackLen=NpackF
        END IF
        Fpack(1:NpointsU)=REFINED(cr)%on_u(1:NpointsU)
        Fpack(NpointsU+1:NpackF)=REFINED(cr)%om_v(1:NpointsV)
        CALL mp_assemble (dg, model, NpackF, spv, Fpack(1:NpackF))
        IF (exit_flag.ne.NoError) RETURN
        REFINED(cr)%on_u(1:NpointsU)=Fpack(1:NpointsU)
        REFINED(cr)%om_v(1:NpointsV)=Fpack(NpointsU+1:NpackF)
#  endif

      END DO

      RETURN
      END SUBROUTINE get_metrics
!
      SUBROUTINE get_refine (ng, model, tile)
!
!=======================================================================
!                                                                      !
!  This routine gets the donor grid data required to process the       !
!  contact points of the  current  refinement  grid. It extracts       !
!  the donor cell points containing each contact point.                !
!                                                                      !
!  The extracted data is stored in two-time rolling records which      !
!  are needed for the space and time interpolation in 'put_refine'.    !
!                                                                      !
!  Except for initialization, this routine is called at the bottom     !
!  of the donor grid time step so all the values are updated for the   !
!  time(dg)+dt(dg). That is, in 2D applications it is called after     !
!  "step2d" corrector step and in 3D applications it is called after   !
!  "step3d_t". This is done to have the coarser grid snapshots at      !
!  time(dg) and time(dg)+dt(dg) to bound the interpolation of the      !
!  finer grid contact points.                                          !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement grid number (integer)                      !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     REFINED    Updated contact points structure.                     !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_coupling
      USE mod_ncparam
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, tile
!
!  Local variable declarations.
!
# ifdef NESTING_DEBUG
      logical, save :: first = .TRUE.
# endif
      integer :: Tindex2d, cr, dg, ir, rg, tnew
# ifdef SOLVE3D
      integer :: Tindex3d, itrc
# endif
      integer :: LBi, UBi, LBj, UBj
# ifdef DISTRIBUTE
      integer :: NptsR, NptsU, NptsV, Npack, ip, q, m, k
      integer :: MyError, jj, blkR, blkU, blkV
      integer, save :: FpackLen = 0
      real(r8) :: Fspv
      real(r8), allocatable, save :: Fpack(:)
# endif
!
!-----------------------------------------------------------------------
!  Get donor grid data needed to process refinement grid contact points.
!  The extracted contact point data is stored in two time records to
!  facilitate the space-time interpolation elsewhere.
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested grid "ng".
!
        IF ((dg.eq.CoarserDonor(rg)).and.(dg.eq.ng)) THEN
!
!  Set donor grid lower and upper array indices.
!
          LBi=BOUNDS(dg)%LBi(tile)
          UBi=BOUNDS(dg)%UBi(tile)
          LBj=BOUNDS(dg)%LBj(tile)
          UBj=BOUNDS(dg)%UBj(tile)
!
!  Update rolling time indices. The contact data is stored in two time
!  levels.  We need a special case for ROMS initialization in "main2d"
!  or "main3d" after the processing "ini_fields".  Notice that a dt(dg)
!  is added because this routine is called after the end of the time
!  step.
!
          IF (RollingIndex(cr).eq.0) THEN
            tnew=1                                  ! ROMS
            RollingIndex(cr)=tnew                   ! initialization
            RollingTime(tnew,cr)=time(dg)           ! step
          ELSE
            tnew=3-RollingIndex(cr)
            RollingIndex(cr)=tnew
            RollingTime(tnew,cr)=time(dg)+dt(dg)
          END IF
!
!  Set donor grid time index to process. In 3D applications, the 2D
!  record index to use can be either 1 or 2 since both ubar(:,:,1:2)
!  and vbar(:,:,1:2) are set to its time-averaged values in "step3d_uv".
!  That is, we can use Tindex2d=kstp(dg) or Tindex2d=knew(dg). However,
!  in 2D applications we need to use Tindex2d=knew(dg).
!
          Tindex2d=knew(dg)
# ifdef SOLVE3D
          Tindex3d=nnew(dg)
# endif

# ifdef NESTING_DEBUG
!
!  If debugging, write information into Fortran unit 100 to check the
!  logic of processing donor grid data.
!
          IF (DOMAIN(ng)%SouthWest_Test(tile)) THEN
            IF (Master) THEN
              IF (first) THEN
                first=.FALSE.
                WRITE (100,10)
              END IF
              WRITE (100,20) ng, cr, dg, rg, iic(dg), iic(rg),          &
     &                       3-tnew, tnew, Tindex2d, Tindex3d,          &
     &                       INT(RollingTime(3-tnew,cr)),               &
     &                       INT(RollingTime(tnew,cr)),                 &
     &                       INT(time(ng))
 10           FORMAT (2x,'ng',2x,'cr',2x,'dg',2x,'rg',5x,'iic',4x,'iic',&
     &                3x,'told',3x,'tnew',2x,'Tindex',1x,'Tindex',      &
     &                2x,'time',3x,'time',3x,'time',/,20x,'(dg)',       &
     &                3x,'(rg)',18x,'2D',5x,'3D',4x,'told',3x,'tnew',   &
     &                3x,'(ng)',/)
 20           FORMAT (4i4,9i7)
              CALL my_flush (100)
            END IF
          END IF
# endif
!
!  Extract free-surface.
!
# ifdef SOLVE3D
          CALL get_contact2d (dg, model, tile,                          &
     &                        r2dvar, 'Zt_avg1',                        &
     &                        cr, Rcontact(cr)%Npoints, Rcontact,       &
     &                        LBi, UBi, LBj, UBj,                       &
     &                        COUPLING(dg) % Zt_avg1,                   &
     &                        REFINED(cr) % zeta(:,:,tnew),             &
     &                        Lassemble=.FALSE.)
# else
          CALL get_contact2d (dg, model, tile,                          &
     &                        r2dvar, 'zeta',                           &
     &                        cr, Rcontact(cr)%Npoints, Rcontact,       &
     &                        LBi, UBi, LBj, UBj,                       &
     &                        OCEAN(dg) % zeta(:,:,Tindex2d),           &
     &                        REFINED(cr) % zeta(:,:,tnew),             &
     &                        Lassemble=.FALSE.)
# endif
!
!  Extract 2D momentum components (ubar, vbar).
!
          CALL get_contact2d (dg, model, tile,                          &
     &                        u2dvar, Vname(1,idUbar),                  &
     &                        cr, Ucontact(cr)%Npoints, Ucontact,       &
     &                        LBi, UBi, LBj, UBj,                       &
     &                        OCEAN(dg) % ubar(:,:,Tindex2d),           &
     &                        REFINED(cr) % ubar(:,:,tnew),             &
     &                        Lassemble=.FALSE.)

          CALL get_contact2d (dg, model, tile,                          &
     &                        v2dvar, Vname(1,idVbar),                  &
     &                        cr, Vcontact(cr)%Npoints, Vcontact,       &
     &                        LBi, UBi, LBj, UBj,                       &
     &                        OCEAN(dg) % vbar(:,:,Tindex2d),           &
     &                        REFINED(cr) % vbar(:,:,tnew),             &
     &                        Lassemble=.FALSE.)

# ifdef SOLVE3D
!
!  Extract time-veraged fluxes (DU_avg2, DV_avg2).  We will use latter
!  only the values at the finer grid physical boundary to impose mass
!  flux conservation in routine "put_refine2d".
!
          CALL get_persisted2d (dg, rg, model, tile,                    &
     &                          u2dvar, 'DU_avg2',                      &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          COUPLING(dg) % DU_avg2,                 &
     &                          REFINED(cr) % DU_avg2(:,:,tnew),        &
     &                          Lassemble=.FALSE.)

          CALL get_persisted2d (dg, rg, model, tile,                    &
     &                          v2dvar, 'DV_avg2',                      &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          COUPLING(dg) % DV_avg2,                 &
     &                          REFINED(cr) % DV_avg2(:,:,tnew),        &
     &                          Lassemble=.FALSE.)
!
!  Tracer-type variables.
!
          DO itrc=1,NT(dg)
            CALL get_contact3d (dg, model, tile,                        &
     &                          r3dvar, Vname(1,idTvar(itrc)),          &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(dg),           &
     &                          OCEAN(dg) % t(:,:,:,Tindex3d,itrc),     &
     &                          REFINED(cr) % t(:,:,:,tnew,itrc),       &
     &                          Lassemble=.FALSE.)
          END DO
!
!  Extract 3D momentum components (u, v).
!
          CALL get_contact3d (dg, model, tile,                          &
     &                        u3dvar, Vname(1,idUvel),                  &
     &                        cr, Ucontact(cr)%Npoints, Ucontact,       &
     &                        LBi, UBi, LBj, UBj, 1, N(dg),             &
     &                        OCEAN(dg) % u(:,:,:,Tindex3d),            &
     &                        REFINED(cr) % u(:,:,:,tnew),              &
     &                        Lassemble=.FALSE.)

          CALL get_contact3d (dg, model, tile,                          &
     &                        v3dvar, Vname(1,idVvel),                  &
     &                        cr, Vcontact(cr)%Npoints, Vcontact,       &
     &                        LBi, UBi, LBj, UBj, 1, N(dg),             &
     &                        OCEAN(dg) % v(:,:,:,Tindex3d),            &
     &                        REFINED(cr) % v(:,:,:,tnew),              &
     &                        Lassemble=.FALSE.)
# endif
# ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!  V460_KNIFE: one sparse pack/alltoallv for all extracted contact
!  fields (replaces the dense one-pack Allreduce, cut MPI bytes).
!-----------------------------------------------------------------------
!
          blkR=4
          blkU=8
          blkV=8
#  ifdef SOLVE3D
          blkR=blkR+4*N(dg)*NT(dg)
          blkU=blkU+4*N(dg)
          blkV=blkV+4*N(dg)
#  endif
!
!-----------------------------------------------------------------------
!  V460_KNIFE: sparse Alltoallv delivery (dense 71MB Allreduce removed).
!  Each contact point has exactly one non-zero contributor (its donor
!  grid tile owner), so moving each point once from donor owner rank to
!  every receiver rank whose full tile range contains it is bit-exact.
!-----------------------------------------------------------------------
!
          IF ((V460_cr.ne.cr).or.(V460_dg.ne.dg).or.                  &
     &        (V460_rg.ne.rg).or.(V460_NTg.ne.NT(dg)).or.              &
     &        (V460_Nlev.ne.N(dg)).or.                                 &
     &        (V460_NptsR.ne.Rcontact(cr)%Npoints).or.                 &
     &        (V460_NptsU.ne.Ucontact(cr)%Npoints).or.                 &
     &        (V460_NptsV.ne.Vcontact(cr)%Npoints)) THEN
            V460_cr=cr
            V460_dg=dg
            V460_rg=rg
            V460_NTg=NT(dg)
            V460_Nlev=N(dg)
            V460_NptsR=Rcontact(cr)%Npoints
            V460_NptsU=Ucontact(cr)%Npoints
            V460_NptsV=Vcontact(cr)%Npoints
            CALL build_sparse_plan_refine (dg, rg, cr, r2dvar,        &
     &                              Rcontact(cr)%Idg,                  &
     &                              Rcontact(cr)%Jdg,                  &
     &                              Rcontact(cr)%Irg,                  &
     &                              Rcontact(cr)%Jrg,                  &
     &                              V460_NptsR, blkR,                  &
     &                              V460_nsendR, V460_nrecvR,          &
     &                              V460_sndmR, V460_sndidxR,          &
     &                              V460_rcvmR, V460_rcvidxR,          &
     &                              V460_sndcntR, V460_snddspR,        &
     &                              V460_rcvcntR, V460_rcvdspR)
            CALL build_sparse_plan_refine (dg, rg, cr, u2dvar,        &
     &                              Ucontact(cr)%Idg,                  &
     &                              Ucontact(cr)%Jdg,                  &
     &                              Ucontact(cr)%Irg,                  &
     &                              Ucontact(cr)%Jrg,                  &
     &                              V460_NptsU, blkU,                  &
     &                              V460_nsendU, V460_nrecvU,          &
     &                              V460_sndmU, V460_sndidxU,          &
     &                              V460_rcvmU, V460_rcvidxU,          &
     &                              V460_sndcntU, V460_snddspU,        &
     &                              V460_rcvcntU, V460_rcvdspU)
            CALL build_sparse_plan_refine (dg, rg, cr, v2dvar,        &
     &                              Vcontact(cr)%Idg,                  &
     &                              Vcontact(cr)%Jdg,                  &
     &                              Vcontact(cr)%Irg,                  &
     &                              Vcontact(cr)%Jrg,                  &
     &                              V460_NptsV, blkV,                  &
     &                              V460_nsendV, V460_nrecvV,          &
     &                              V460_sndmV, V460_sndidxV,          &
     &                              V460_rcvmV, V460_rcvidxV,          &
     &                              V460_sndcntV, V460_snddspV,        &
     &                              V460_rcvcntV, V460_rcvdspV)
          END IF
!
!  Grow-only per-type send/receive buffers.
!
          IF (V460_buflenR.lt.                                      &
     &        MAX(V460_nsendR,V460_nrecvR,1)*blkR) THEN
            IF (allocated(V460_sndbufR)) THEN
              deallocate (V460_sndbufR)
              deallocate (V460_rcvbufR)
            END IF
            V460_buflenR=MAX(V460_nsendR,V460_nrecvR,1)*blkR
            allocate ( V460_sndbufR(MAX(V460_buflenR,1)) )
            allocate ( V460_rcvbufR(MAX(V460_buflenR,1)) )
          END IF
          IF (V460_buflenU.lt.                                      &
     &        MAX(V460_nsendU,V460_nrecvU,1)*blkU) THEN
            IF (allocated(V460_sndbufU)) THEN
              deallocate (V460_sndbufU)
              deallocate (V460_rcvbufU)
            END IF
            V460_buflenU=MAX(V460_nsendU,V460_nrecvU,1)*blkU
            allocate ( V460_sndbufU(MAX(V460_buflenU,1)) )
            allocate ( V460_rcvbufU(MAX(V460_buflenU,1)) )
          END IF
          IF (V460_buflenV.lt.                                      &
     &        MAX(V460_nsendV,V460_nrecvV,1)*blkV) THEN
            IF (allocated(V460_sndbufV)) THEN
              deallocate (V460_sndbufV)
              deallocate (V460_rcvbufV)
            END IF
            V460_buflenV=MAX(V460_nsendV,V460_nrecvV,1)*blkV
            allocate ( V460_sndbufV(MAX(V460_buflenV,1)) )
            allocate ( V460_rcvbufV(MAX(V460_buflenV,1)) )
          END IF
!
!  Pack R-points (zeta + tracers) owned by this rank.
!
          DO jj=1,V460_nsendR
            m=V460_sndmR(jj)
            ip=V460_sndidxR(jj)
            DO q=1,4
              V460_sndbufR(ip)=REFINED(cr)%zeta(q,m,tnew)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO itrc=1,NT(dg)
              DO k=1,N(dg)
                DO q=1,4
                  V460_sndbufR(ip)=REFINED(cr)%t(q,k,m,tnew,itrc)
                  ip=ip+1
                END DO
              END DO
            END DO
#  endif
          END DO
!
!  Pack U-points (ubar, DU_avg2, u) owned by this rank.
!
          DO jj=1,V460_nsendU
            m=V460_sndmU(jj)
            ip=V460_sndidxU(jj)
            DO q=1,4
              V460_sndbufU(ip)=REFINED(cr)%ubar(q,m,tnew)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO q=1,4
              V460_sndbufU(ip)=REFINED(cr)%DU_avg2(q,m,tnew)
              ip=ip+1
            END DO
            DO k=1,N(dg)
              DO q=1,4
                V460_sndbufU(ip)=REFINED(cr)%u(q,k,m,tnew)
                ip=ip+1
              END DO
            END DO
#  endif
          END DO
!
!  Pack V-points (vbar, DV_avg2, v) owned by this rank.
!
          DO jj=1,V460_nsendV
            m=V460_sndmV(jj)
            ip=V460_sndidxV(jj)
            DO q=1,4
              V460_sndbufV(ip)=REFINED(cr)%vbar(q,m,tnew)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO q=1,4
              V460_sndbufV(ip)=REFINED(cr)%DV_avg2(q,m,tnew)
              ip=ip+1
            END DO
            DO k=1,N(dg)
              DO q=1,4
                V460_sndbufV(ip)=REFINED(cr)%v(q,k,m,tnew)
                ip=ip+1
              END DO
            END DO
#  endif
          END DO
!
!  Sparse delivery: every element moves exactly once per receiver.
!
          CALL mpi_alltoallv (V460_sndbufR(1), V460_sndcntR(0),       &
     &                        V460_snddspR(0), MP_FLOAT,               &
     &                        V460_rcvbufR(1), V460_rcvcntR(0),        &
     &                        V460_rcvdspR(0), MP_FLOAT,               &
     &                        OCN_COMM_WORLD, MyError)
          IF (MyError.ne.MPI_SUCCESS) THEN
            exit_flag=2
            RETURN
          END IF
          CALL mpi_alltoallv (V460_sndbufU(1), V460_sndcntU(0),       &
     &                        V460_snddspU(0), MP_FLOAT,               &
     &                        V460_rcvbufU(1), V460_rcvcntU(0),        &
     &                        V460_rcvdspU(0), MP_FLOAT,               &
     &                        OCN_COMM_WORLD, MyError)
          IF (MyError.ne.MPI_SUCCESS) THEN
            exit_flag=2
            RETURN
          END IF
          CALL mpi_alltoallv (V460_sndbufV(1), V460_sndcntV(0),       &
     &                        V460_snddspV(0), MP_FLOAT,               &
     &                        V460_rcvbufV(1), V460_rcvcntV(0),        &
     &                        V460_rcvdspV(0), MP_FLOAT,               &
     &                        OCN_COMM_WORLD, MyError)
          IF (MyError.ne.MPI_SUCCESS) THEN
            exit_flag=2
            RETURN
          END IF
!
!  Unpack received contact points into the REFINED structure.
!
          DO jj=1,V460_nrecvR
            m=V460_rcvmR(jj)
            ip=V460_rcvidxR(jj)
            DO q=1,4
              REFINED(cr)%zeta(q,m,tnew)=V460_rcvbufR(ip)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO itrc=1,NT(dg)
              DO k=1,N(dg)
                DO q=1,4
                  REFINED(cr)%t(q,k,m,tnew,itrc)=V460_rcvbufR(ip)
                  ip=ip+1
                END DO
              END DO
            END DO
#  endif
          END DO
          DO jj=1,V460_nrecvU
            m=V460_rcvmU(jj)
            ip=V460_rcvidxU(jj)
            DO q=1,4
              REFINED(cr)%ubar(q,m,tnew)=V460_rcvbufU(ip)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO q=1,4
              REFINED(cr)%DU_avg2(q,m,tnew)=V460_rcvbufU(ip)
              ip=ip+1
            END DO
            DO k=1,N(dg)
              DO q=1,4
                REFINED(cr)%u(q,k,m,tnew)=V460_rcvbufU(ip)
                ip=ip+1
              END DO
            END DO
#  endif
          END DO
          DO jj=1,V460_nrecvV
            m=V460_rcvmV(jj)
            ip=V460_rcvidxV(jj)
            DO q=1,4
              REFINED(cr)%vbar(q,m,tnew)=V460_rcvbufV(ip)
              ip=ip+1
            END DO
#  ifdef SOLVE3D
            DO q=1,4
              REFINED(cr)%DV_avg2(q,m,tnew)=V460_rcvbufV(ip)
              ip=ip+1
            END DO
            DO k=1,N(dg)
              DO q=1,4
                REFINED(cr)%v(q,k,m,tnew)=V460_rcvbufV(ip)
                ip=ip+1
              END DO
            END DO
#  endif
          END DO
# endif
        END IF
      END DO

      RETURN
      END SUBROUTINE get_refine
!
      SUBROUTINE put_composite (ng, model, isection, tile)
!
!=======================================================================
!                                                                      !
!  This routine interpolates composite grid contact points from donor  !
!  grid data extracted in routine 'get_composite'.                     !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Composite grid number (integer)                       !
!     model      Calling model identifier (integer)                    !
!     isection   Governing equations time-stepping section in          !
!                  main2d or main3d indicating which state             !
!                  variables to process (integer)                      !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_coupling
      USE mod_forces
      USE mod_grid
      USE mod_ncparam
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping

# ifdef DISTRIBUTE
!
      USE mp_exchange_mod, ONLY : mp_exchange2d
#  ifdef SOLVE3D
      USE mp_exchange_mod, ONLY : mp_exchange3d, mp_exchange4d
#  endif
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, isection, tile
!
!  Local variable declarations.
!
      integer :: dg, rg, cr, nrec, rec
# ifdef SOLVE3D
      integer :: itrc
# endif
      integer :: LBi, UBi, LBj, UBj
      integer :: Tindex
!
!-----------------------------------------------------------------------
!  Interpolate composite grid contact points from donor grid data.
!  Only process those variables associated with the governing equation
!  time-stepping section.
!-----------------------------------------------------------------------
!
      CR_LOOP : DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested grid "ng".
!
        IF (rg.eq.ng) THEN
!
!  Set receiver grid lower and upper array indices.
!
          LBi=BOUNDS(rg)%LBi(tile)
          UBi=BOUNDS(rg)%UBi(tile)
          LBj=BOUNDS(rg)%LBj(tile)
          UBj=BOUNDS(rg)%UBj(tile)
!
!  Process bottom stress (bustr, bvstr).
!
          IF (isection.eq.nbstr) THEN
            CALL put_contact2d (rg, model, tile,                        &
     &                          u2dvar, Vname(1,idUbms),                &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
# ifdef MASKING
     &                          GRID(rg) % umask,                       &
# endif
     &                          COMPOSITE(cr) % bustr,                  &
     &                          FORCES(rg) % bustr)
            CALL put_contact2d (rg, model, tile,                        &
     &                          v2dvar, Vname(1,idVbms),                &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
# ifdef MASKING
     &                          GRID(rg) % vmask,                       &
# endif
     &                          COMPOSITE(cr) % bvstr,                  &
     &                          FORCES(rg) % bvstr)
# ifdef DISTRIBUTE
            CALL mp_exchange2d (rg, tile, model, 2,                     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          FORCES(rg) % bustr,                     &
     &                          FORCES(rg) % bvstr)
# endif
          END IF
!
!  Process free-surface (zeta) at the appropriate time index.
!
          IF ((isection.eq.nFSIC).or.                                   &
     &        (isection.eq.nzeta).or.                                   &
     &        (isection.eq.n2dPS).or.                                   &
     &        (isection.eq.n2dCS)) THEN
            IF (isection.eq.nzeta) THEN
              nrec=2                   ! process time records 1 and 2
            ELSE
              nrec=1                   ! process knew record
            END IF
            DO rec=1,nrec
              IF (isection.eq.nzeta) THEN
                Tindex=rec
              ELSE
                Tindex=knew(rg)
              END IF
              CALL put_contact2d (rg, model, tile,                      &
     &                            r2dvar, Vname(1,idFsur),              &
     &                            cr, Rcontact(cr)%Npoints, Rcontact,   &
     &                            LBi, UBi, LBj, UBj,                   &
# ifdef MASKING
     &                            GRID(rg) % rmask,                     &
# endif
     &                            COMPOSITE(cr) % zeta(:,:,rec),        &
     &                            OCEAN(rg) % zeta(:,:,Tindex))
# ifdef DISTRIBUTE
              CALL mp_exchange2d (rg, tile, model, 1,                   &
     &                            LBi, UBi, LBj, UBj,                   &
     &                            NghostPoints,                         &
     &                            EWperiodic(rg), NSperiodic(rg),       &
     &                            OCEAN(rg) % zeta(:,:,Tindex))
# endif
            END DO
          END IF
!
!  Process free-surface equation rigth-hand-side (rzeta) term.
!
          IF (isection.eq.n2dPS) THEN
            Tindex=1
            CALL put_contact2d (rg, model, tile,                        &
     &                          r2dvar, Vname(1,idRzet),                &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
# ifdef MASKING
     &                          GRID(rg) % rmask,                       &
# endif
     &                          COMPOSITE(cr) % rzeta,                  &
     &                          OCEAN(rg) % rzeta(:,:,Tindex))
# ifdef DISTRIBUTE
            CALL mp_exchange2d (rg, tile, model, 1,                     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          OCEAN(rg) % rzeta(:,:,Tindex))
# endif
          END IF
!
!  Process 2D momentum components (ubar,vbar) at the appropriate time
!  index.
!
          IF ((isection.eq.n2dIC).or.                                   &
     &        (isection.eq.n2dPS).or.                                   &
     &        (isection.eq.n2dCS).or.                                   &
     &        (isection.eq.n3duv)) THEN
            IF (isection.eq.n3duv) THEN
              nrec=2                   ! process time records 1 and 2
            ELSE
              nrec=1                   ! process knew record
            END IF
            DO rec=1,nrec
              IF (isection.eq.n3duv) THEN
                Tindex=rec
              ELSE
                Tindex=knew(rg)
              END IF
              CALL put_contact2d (rg, model, tile,                      &
     &                            u2dvar, Vname(1,idUbar),              &
     &                            cr, Ucontact(cr)%Npoints, Ucontact,   &
     &                            LBi, UBi, LBj, UBj,                   &
# ifdef MASKING
     &                            GRID(rg) % umask,                     &
# endif
     &                            COMPOSITE(cr) % ubar(:,:,rec),        &
     &                            OCEAN(rg) % ubar(:,:,Tindex))
              CALL put_contact2d (rg, model, tile,                      &
     &                            v2dvar, Vname(1,idVbar),              &
     &                            cr, Vcontact(cr)%Npoints, Vcontact,   &
     &                            LBi, UBi, LBj, UBj,                   &
# ifdef MASKING
     &                            GRID(rg) % vmask,                     &
# endif
     &                            COMPOSITE(cr) % vbar(:,:,rec),        &
     &                            OCEAN(rg) % vbar(:,:,Tindex))
# ifdef DISTRIBUTE
              CALL mp_exchange2d (rg, tile, model, 2,                   &
     &                            LBi, UBi, LBj, UBj,                   &
     &                            NghostPoints,                         &
     &                            EWperiodic(rg), NSperiodic(rg),       &
     &                            OCEAN(rg) % ubar(:,:,Tindex),         &
     &                            OCEAN(rg) % vbar(:,:,Tindex))
# endif
            END DO
          END IF

# ifdef SOLVE3D
!
!  Process time averaged free-surface (Zt_avg1) and 2D momentum fluxes
!  (DU_avg1, DV_avg1).
!
          IF (isection.eq.n2dfx) THEN
            CALL put_contact2d (rg, model, tile,                        &
     &                          r2dvar, 'Zt_avg1',                      &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
#  ifdef MASKING
     &                          GRID(rg) % rmask,                       &
#  endif
     &                          COMPOSITE(cr) % Zt_avg1,                &
     &                          COUPLING(rg) % Zt_avg1)
            CALL put_contact2d (rg, model, tile,                        &
     &                          u2dvar, Vname(1,idUfx1),                &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
#  ifdef MASKING
     &                          GRID(rg) % umask,                       &
#  endif
     &                          COMPOSITE(cr) % DU_avg1,                &
     &                          COUPLING(rg) % DU_avg1)
            CALL put_contact2d (rg, model, tile,                        &
     &                          v2dvar, Vname(1,idVfx1),                &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj,                     &
#  ifdef MASKING
     &                          GRID(rg) % vmask,                       &
#  endif
     &                          COMPOSITE(cr) % DV_avg1,                &
     &                          COUPLING(rg) % DV_avg1)
# ifdef DISTRIBUTE
            CALL mp_exchange2d (rg, tile, model, 3,                     &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          COUPLING(rg) % Zt_avg1,                 &
     &                          COUPLING(rg) % DU_avg1,                 &
     &                          COUPLING(rg) % DV_avg1)
# endif
          END IF

#  if !defined TS_FIXED
!
!  Process tracer variables (t) at the appropriate time index.
!
          IF ((isection.eq.nTVIC).or.                                   &
     &        (isection.eq.nrhst).or.                                   &
     &        (isection.eq.n3dTV)) THEN
            DO itrc=1,NT(ng)
              IF (isection.eq.nrhst) THEN
                Tindex=3
              ELSE
                Tindex=nnew(rg)
              END IF
              CALL put_contact3d (rg, model, tile,                      &
     &                            r3dvar, Vname(1,idTvar(itrc)),        &
     &                            cr, Rcontact(cr)%Npoints, Rcontact,   &
     &                            LBi, UBi, LBj, UBj, 1, N(rg),         &
#   ifdef MASKING
     &                            GRID(rg) % rmask,                     &
#   endif
     &                            COMPOSITE(cr) % t(:,:,:,itrc),        &
     &                            OCEAN(rg) % t(:,:,:,Tindex,itrc))
            END DO
#   ifdef DISTRIBUTE
            CALL mp_exchange4d (rg, tile, model, 1,                     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg), 1, NT(rg),&
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          OCEAN(rg) % t(:,:,:,Tindex,:))
#   endif
          END IF
#  endif
!
!  Process 3D momentum (u, v) at the appropriate time-index.
!
          IF ((isection.eq.n3dIC).or.                                   &
     &        (isection.eq.n3duv)) THEN
            Tindex=nnew(rg)
            CALL put_contact3d (rg, model, tile,                        &
     &                          u3dvar, Vname(1,idUvel),                &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
#  ifdef MASKING
     &                          GRID(rg) % umask,                       &
#  endif
     &                          COMPOSITE(cr) % u,                      &
     &                          OCEAN(rg) % u(:,:,:,Tindex))
            CALL put_contact3d (rg, model, tile,                        &
     &                          v3dvar, Vname(1,idVvel),                &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
#  ifdef MASKING
     &                          GRID(rg) % vmask,                       &
#  endif
     &                          COMPOSITE(cr) % v,                      &
     &                          OCEAN(rg) % v(:,:,:,Tindex))
#  ifdef DISTRIBUTE
            CALL mp_exchange3d (rg, tile, model, 2,                     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          OCEAN(rg) % u(:,:,:,Tindex),            &
     &                          OCEAN(rg) % v(:,:,:,Tindex))
#  endif
          END IF
!
!  Process 3D momentum fluxes (Huon, Hvom).
!
          IF (isection.eq.n3duv) THEN
            CALL put_contact3d (rg, model, tile,                        &
     &                          u3dvar, 'Huon',                         &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
#  ifdef MASKING
     &                          GRID(rg) % umask,                       &
#  endif
     &                          COMPOSITE(cr) % Huon,                   &
     &                          GRID(rg) % Huon)
            CALL put_contact3d (rg, model, tile,                        &
     &                          v3dvar, 'Hvom',                         &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
#  ifdef MASKING
     &                          GRID(rg) % vmask,                       &
#  endif
     &                          COMPOSITE(cr) % Hvom,                   &
     &                          GRID(rg) % Hvom)
#  ifdef DISTRIBUTE
            CALL mp_exchange3d (rg, tile, model, 2,                     &
     &                          LBi, UBi, LBj, UBj, 1, N(rg),           &
     &                          NghostPoints,                           &
     &                          EWperiodic(rg), NSperiodic(rg),         &
     &                          GRID(rg) % Huon,                        &
     &                          GRID(rg) % Hvom)
#  endif
          END IF
# endif

        END IF
      END DO CR_LOOP

      RETURN
      END SUBROUTINE put_composite
!
      SUBROUTINE put_refine (ng, model, tile, LputFsur)
!
!=======================================================================
!                                                                      !
!  This routine interpolates refinement grid contact points from donor !
!  grid data extracted in routine 'get_refine'. Notice that because of !
!  shared-memory parallelism,  the free-surface is processed first and !
!  in a different parallel region.
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement grid number (integer)                      !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     LputFsur   Switch to process or not free-surface (logical)       !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_coupling
      USE mod_forces
      USE mod_grid
      USE mod_ncparam
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
!
!  Imported variable declarations.
!
      logical, intent(in) :: LputFsur
      integer, intent(in) :: ng, model, tile
!
!  Local variable declarations.
!
      integer :: dg, rg, cr, nrec, rec
# ifdef SOLVE3D
      integer :: itrc
# endif
      integer :: LBi, UBi, LBj, UBj
      integer :: Tindex
!
!-----------------------------------------------------------------------
!  Interpolate refinement grid contact points from donor grid data
!  (space-time interpolation)
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested grid "ng", if
!  donor grid is coarser than receiver grid.  That is, we are only
!  processing external contact points areas.
!
        IF ((rg.eq.ng).and.(DXmax(dg).gt.DXmax(rg))) THEN
!
!  Set receiver grid lower and upper array indices.
!
          LBi=BOUNDS(rg)%LBi(tile)
          UBi=BOUNDS(rg)%UBi(tile)
          LBj=BOUNDS(rg)%LBj(tile)
          UBj=BOUNDS(rg)%UBj(tile)
!
!  Fill free-surface separatelly.
!
          IF (LputFsur) THEN
            CALL put_refine2d (ng, dg, cr, model, tile, LputFsur,       &
     &                         LBi, UBi, LBj, UBj)
          ELSE
!
!  Fill other 2D state variables (like momentum) contact points.
!
            CALL put_refine2d (ng, dg, cr, model, tile, LputFsur,       &
     &                         LBi, UBi, LBj, UBj)

# ifdef SOLVE3D
!
!  Fill 3D state variables contact points.
!
            CALL put_refine3d (ng, dg, cr, model, tile,                 &
     &                         LBi, UBi, LBj, UBj)
# endif
          END IF
        END IF
      END DO

      RETURN
      END SUBROUTINE put_refine

# ifdef SOLVE3D
!
      SUBROUTINE correct_tracer (ng, ngf, model, tile)
!
!=======================================================================
!                                                                      !
!  This routine corrects the tracer values in the coarser grid at the  !
!  location of the finer grid physical domain perimeter by comparing   !
!  vertically accumulated horizontal tracer flux (Hz*u*T/n, Hz*v*T/m)  !
!  in two-way nesting refinement:                                      !
!                                                                      !
!  coarse grid,  t(:,jb,:,nstp,:) = t(:,jb,:,nstp,:) - FacJ    (west,  !
!                                                               east)  !
!                t(ib,:,:,nstp,:) = t(ib,:,:,nstp,:) - FacI    (south, !
!                                                               north) !
!  where                                                               !
!                                                                      !
!                FacJ = (TFF(jb,itrc) - TFC(jb,itrc)) *                !
!                       pm(:,jb) * pn(:,jb) / D(:,jb)                  !
!                                                                      !
!                TFF(ib,itrc) = SUM[SUM[Tflux(ib,k,itrc)]]     finer   !
!                                                              grid    !
!                               for  k=1:N, 1:RefineScale      flux    !
!                                                                      !
!                TFC(ib,itrc) = SUM[Tflux(ib,k,itrc)]          coarser !
!                                                              grid    !
!                               for  k=1:N                     flux    !
!                                                                      !
!  Similarly, for the southern and northern tracer fluxes.             !
!                                                                      !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ngc        Coarser grid number (integer)                         !
!     ngf        Finer grid number (integer)                           !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:    (mod_ocean)                                           !
!                                                                      !
!     t          Updated coarse grid tracer values at finer grid       !
!                perimeter                                             !
!                                                                      !
!=======================================================================
!
      USE mod_param
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, ngf, model, tile
!
!  Local variable declarations.
!
#  include "tile.h"
!
      CALL correct_tracer_tile (ng, ngf, model, tile,                   &
                                LBi, UBi, LBj, UBj,                     &
     &                          IminS, ImaxS, JminS, JmaxS)

      RETURN
      END SUBROUTINE correct_tracer
!
!***********************************************************************
      SUBROUTINE correct_tracer_tile (ngc, ngf, model, tile,            &
     &                                LBi, UBi, LBj, UBj,               &
     &                                IminS, ImaxS, JminS, JmaxS)
!***********************************************************************
!
      USE mod_param
      USE mod_parallel
      USE mod_clima
      USE mod_grid
      USE mod_ocean
      USE mod_nesting
      USE mod_scalars
      USE mod_stepping

#  ifdef DISTRIBUTE
!
!     USE mp_exchange_mod, ONLY : mp_exchange4d  ! v117 unused
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ngc, ngf, model, tile
      integer, intent(in) :: LBi, UBi, LBj, UBj
      integer, intent(in) :: IminS, ImaxS, JminS, JmaxS
!
!  Local variable declarations.
!
      integer :: Iedge, Ibc, Ibc_min, Ibc_max, Ibf, Io
      integer :: Jedge, Jbc, Jbc_min, Jbc_max, Jbf, Jo
      integer :: Istr, Iend, Jstr, Jend
      integer :: Istrm2, Iendp2, Jstrm2, Jendp2
      integer :: Tindex, i, ic, isum, itrc, j, jsum, k, half
      integer :: cr, dg, dgcr, rg, rgcr
#  ifdef DISTRIBUTE
      integer :: ILB, IUB, JLB, JUB, NptsWE, NptsSN, Npack, ib
      integer :: ip, p, idx, ibedge, blk, MyError, jj
      integer, save :: FpackLen=0
      real(r8), parameter :: Fspv=0.0_r8
      real(r8), allocatable, save :: Fpack(:)
#  endif

      real(r8) :: TFC, TFF, Tvalue, cff

      real(r8) :: Dinv(IminS:ImaxS,JminS:JmaxS)
!
!-----------------------------------------------------------------------
!  Correct coarser grid tracer values at finer grid perimeter.
!-----------------------------------------------------------------------
!
!  Determine contact regions where coarse grid is the donor and coarse
!  grid is the receiver..
!
      DO cr=1,Ncontact
        dg=donor_grid(cr)
        rg=receiver_grid(cr)
        IF ((ngc.eq.dg).and.(ngf.eq.rg)) THEN
          dgcr=cr                                   ! coarse is donor
        ELSE IF ((ngc.eq.rg).and.(ngf.eq.dg)) THEN
          rgcr=cr                                   ! coarse is receiver
        END IF
      END DO
!
#  ifdef DISTRIBUTE
!
!  v25+v461: assemble fine-grid Tflux once here (n2way) with a sparse
!  Alltoallv plan (one owner per element, RefineScale-window receivers).
!
      ILB=BOUNDS(ngf)%LBi(-1)
      IUB=BOUNDS(ngf)%UBi(-1)
      JLB=BOUNDS(ngf)%LBj(-1)
      JUB=BOUNDS(ngf)%UBj(-1)
      NptsWE=JUB-JLB+1
      NptsSN=IUB-ILB+1
      Npack=(2*NptsWE+2*NptsSN)*N(ngf)*NT(ngf)
      IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
        IF (allocated(Fpack)) THEN
          DEALLOCATE (Fpack)
        END IF
        ALLOCATE (Fpack(MAX(Npack,1)))
        FpackLen=MAX(Npack,1)
      END IF

      blk=N(ngf)*NT(ngf)
      DO cr=1,Ncontact
        dg=donor_grid(cr)
        rg=receiver_grid(cr)
        IF (ngf.eq.rg) THEN
          IF ((V461_cr.ne.cr).or.(V461_dg.ne.dg).or.                 &
     &        (V461_rg.ne.rg).or.(V461_NptsWE.ne.NptsWE).or.           &
     &        (V461_NptsSN.ne.NptsSN).or.(V461_blk.ne.blk)) THEN
            V461_cr=cr
            V461_dg=dg
            V461_rg=rg
            V461_NptsWE=NptsWE
            V461_NptsSN=NptsSN
            V461_blk=blk
            CALL build_sparse_plan_tflux (dg, rg, cr, NptsWE, NptsSN,&
     &                                  blk, V461_nsend, V461_nrecv,   &
     &                                  V461_sndm, V461_sndidx,        &
     &                                  V461_rcvm, V461_rcvidx,        &
     &                                  V461_sndcnt, V461_snddsp,      &
     &                                  V461_rcvcnt, V461_rcvdsp)
          END IF
          IF (V461_buflen.lt.MAX(V461_nsend,V461_nrecv,1)*blk) THEN
            IF (allocated(V461_sndbuf)) THEN
              deallocate (V461_sndbuf)
              deallocate (V461_rcvbuf)
            END IF
            V461_buflen=MAX(V461_nsend,V461_nrecv,1)*blk
            allocate ( V461_sndbuf(MAX(V461_buflen,1)) )
            allocate ( V461_rcvbuf(MAX(V461_buflen,1)) )
          END IF
          DO jj=1,V461_nsend
            p=V461_sndm(jj)
            ip=V461_sndidx(jj)
            IF (p.le.NptsWE) THEN
              ibedge=iwest
              idx=JLB+p-1
            ELSE IF (p.le.2*NptsWE) THEN
              ibedge=ieast
              idx=JLB+p-NptsWE-1
            ELSE IF (p.le.2*NptsWE+NptsSN) THEN
              ibedge=isouth
              idx=ILB+p-2*NptsWE-1
            ELSE
              ibedge=inorth
              idx=ILB+p-2*NptsWE-NptsSN-1
            END IF
            DO itrc=1,NT(ngf)
              DO k=1,N(ngf)
                V461_sndbuf(ip)=BRY_CONTACT(ibedge,cr)%Tflux(idx,k,itrc)
                ip=ip+1
              END DO
            END DO
          END DO
          CALL mpi_alltoallv (V461_sndbuf(1), V461_sndcnt(0),         &
     &                        V461_snddsp(0), MP_FLOAT,                &
     &                        V461_rcvbuf(1), V461_rcvcnt(0),          &
     &                        V461_rcvdsp(0), MP_FLOAT,                &
     &                        OCN_COMM_WORLD, MyError)
          IF (MyError.ne.MPI_SUCCESS) THEN
            exit_flag=2
            RETURN
          END IF
          DO jj=1,V461_nrecv
            p=V461_rcvm(jj)
            ip=V461_rcvidx(jj)
            IF (p.le.NptsWE) THEN
              ibedge=iwest
              idx=JLB+p-1
            ELSE IF (p.le.2*NptsWE) THEN
              ibedge=ieast
              idx=JLB+p-NptsWE-1
            ELSE IF (p.le.2*NptsWE+NptsSN) THEN
              ibedge=isouth
              idx=ILB+p-2*NptsWE-1
            ELSE
              ibedge=inorth
              idx=ILB+p-2*NptsWE-NptsSN-1
            END IF
            DO itrc=1,NT(ngf)
              DO k=1,N(ngf)
                BRY_CONTACT(ibedge,cr)%Tflux(idx,k,itrc)=V461_rcvbuf(ip)
                ip=ip+1
              END DO
            END DO
          END DO
        END IF
      END DO

#  endif
!
!  Set tile starting and ending indices for coarser grid.
!
      Istr  =BOUNDS(ngc)%Istr  (tile)
      Iend  =BOUNDS(ngc)%Iend  (tile)
      Jstr  =BOUNDS(ngc)%Jstr  (tile)
      Jend  =BOUNDS(ngc)%Jend  (tile)
!
      Istrm2=BOUNDS(ngc)%Istrm2(tile)
      Iendp2=BOUNDS(ngc)%Iendp2(tile)
      Jstrm2=BOUNDS(ngc)%Jstrm2(tile)
      Jendp2=BOUNDS(ngc)%Jendp2(tile)
!
!  Compute coarser grid inverse water colunm thickness.
!
      DO j=Jstrm2,Jendp2
        DO i=Istrm2,Iendp2
          cff=GRID(ngc)%Hz(i,j,1)
          DO k=2,N(rg)
            cff=cff+GRID(ngc)%Hz(i,j,k)
          END DO
          Dinv(i,j)=1.0_r8/cff
        END DO
      END DO
!
!  Set finer grid center (half) and offset indices (Io and Jo) for
!  coarser grid (I,J) coordinates.
!
      half=(RefineScale(ngf)-1)/2
      Io=half+1
      Jo=half+1
!
!  Set coarse grid tracer index to correct. Since the exchange of data
!  is done at the bottom of main3d, we need to use the newest time
!  index, I think.
!
      Tindex=nstp(ngc)                ! HGA: Why this index is stable?
!!    Tindex=nnew(ngc)                ! Gets a lot of noise at boundary
!
!=======================================================================
!  Compute vertically integrated horizontal advective tracer flux for
!  coarser at the finer grid physical boundary.  Then, correct coarser
!  grid tracer values at that boundary.
!=======================================================================
!
!  Initialize tracer counter index. The "tclm" array is only allocated
!  to the NTCLM fields that need to be processed. This is done to
!  reduce memory.
!
      ic=0
!
      T_LOOP : DO itrc=1,NT(ngc)
        ic=ic+1
!
!-----------------------------------------------------------------------
!  Finer grid western boundary.
!-----------------------------------------------------------------------
!
        Ibc=I_left(ngf)
        Jbc_min=J_bottom(ngf)
        Jbc_max=J_top(ngf)-1              ! interior points, no top
!                                           left corner
        DO Jbc=LBj,UBj
          IF (((LBi.le.Ibc-1).and.(Ibc-1.le.UBi)).and.                &
     &        ((Jbc_min.le.Jbc).and.(Jbc.le.Jbc_max))) THEN
!
!  Sum vertically coarse grid horizontal advective tracer flux,
!  Hz*u*T/n, from last time-step.
!
            TFC=0.0_r8
            DO k=1,N(ngc)
              TFC=TFC+BRY_CONTACT(iwest,rgcr)%Tflux(Jbc,k,itrc)
            END DO
!
!  Sum vertically and horizontally finer grid advective tracer flux.
!  This is a vertical and horizontal J-integral because "RefineScale"
!  sub-divisions are done in the finer grid in each single coarse grid
!  at the J-edge.
!
            TFF=0.0_r8
            Jedge=Jo+(Jbc-Jbc_min)*RefineScale(ngf)
            DO jsum=-half,half
              Jbf=Jedge+jsum
              DO k=1,N(ngf)
                TFF=TFF+BRY_CONTACT(iwest,dgcr)%Tflux(Jbf,k,itrc)
              END DO
            END DO
!
!  Zeroth order correction to fine grid time integral (RIL, 2016).
!
            TFF=TFF*dt(ngc)/dt(ngf)
!
!  Correct coarse grid tracer at the finer grid western boundary.
!
            cff=GRID(ngc)%pm(Ibc-1,Jbc)*                                &
     &          GRID(ngc)%pn(Ibc-1,Jbc)*                                &
     &          Dinv(Ibc-1,Jbc)
            DO k=1,N(ngc)
              Tvalue=MAX(0.0_r8,                                        &
     &                   OCEAN(ngc)%t(Ibc-1,Jbc,k,Tindex,itrc)-         &
     &                   cff*(TFF-TFC))
              IF (LtracerCLM(itrc,ngc).and.LnudgeTCLM(itrc,ngc)) THEN
                Tvalue=Tvalue+                                          &
     &                 dt(ngc)*CLIMA(ngc)%Tnudgcof(Ibc-1,Jbc,k,itrc)*   &
     &                 (CLIMA(ngc)%tclm(Ibc-1,Jbc,k,ic)-Tvalue)
              END IF
#  ifdef MASKING
              Tvalue=Tvalue*GRID(ngc)%rmask(Ibc-1,Jbc)
#  endif
              OCEAN(ngc)%t(Ibc-1,Jbc,k,Tindex,itrc)=Tvalue
            END DO
          END IF
        END DO
!
!-----------------------------------------------------------------------
!  Finer grid eastern boundary.
!-----------------------------------------------------------------------
!
        Ibc=I_right(ngf)
        Jbc_min=J_bottom(ngf)
        Jbc_max=J_top(ngf)-1              ! interior points, no top
!                                           right corner
        DO Jbc=LBj,UBj
          IF (((LBi.le.Ibc).and.(Ibc.le.UBi)).and.                    &
     &        ((Jbc_min.le.Jbc).and.(Jbc.le.Jbc_max))) THEN
!
!  Sum vertically coarse grid horizontal advective tracer flux,
!  Hz*u*T/n, from last time-step.
!
            TFC=0.0_r8
            DO k=1,N(ngc)
              TFC=TFC+BRY_CONTACT(ieast,rgcr)%Tflux(Jbc,k,itrc)
            END DO
!
!  Sum vertically and horizontally finer grid advective tracer flux.
!  This is a vertical and horizontal J-integral because "RefineScale"
!  sub-divisions are done in the finer grid in each single coarse grid
!  at the J-edge.
!
            TFF=0.0_r8
            Jedge=Jo+(Jbc-Jbc_min)*RefineScale(ngf)
            DO jsum=-half,half
              Jbf=Jedge+jsum
              DO k=1,N(ngf)
                TFF=TFF+BRY_CONTACT(ieast,dgcr)%Tflux(Jbf,k,itrc)
              END DO
            END DO
!
!  Zeroth order correction to fine grid time integral (RIL, 2016).
!
            TFF=TFF*dt(ngc)/dt(ngf)
!
!  Correct coarse grid tracer at the finer grid eastern boundary.
!
            cff=GRID(ngc)%pm(Ibc,Jbc)*                                  &
     &          GRID(ngc)%pn(Ibc,Jbc)*                                  &
     &          Dinv(Ibc,Jbc)
            DO k=1,N(ngc)
              Tvalue=MAX(0.0_r8,                                        &
     &                   OCEAN(ngc)%t(Ibc,Jbc,k,Tindex,itrc)-           &
     &                   cff*(TFF-TFC))
              IF (LtracerCLM(itrc,ngc).and.LnudgeTCLM(itrc,ngc)) THEN
                Tvalue=Tvalue+                                          &
     &                 dt(ngc)*CLIMA(ngc)%Tnudgcof(Ibc,Jbc,k,itrc)*     &
     &                 (CLIMA(ngc)%tclm(Ibc,Jbc,k,ic)-Tvalue)
              END IF
#  ifdef MASKING
              Tvalue=Tvalue*GRID(ngc)%rmask(Ibc,Jbc)
#  endif
              OCEAN(ngc)%t(Ibc,Jbc,k,Tindex,itrc)=Tvalue
            END DO
          END IF
        END DO
!
!-----------------------------------------------------------------------
!  Finer grid southern boundary.
!-----------------------------------------------------------------------
!
        Jbc=J_bottom(ngf)
        Ibc_min=I_left(ngf)
        Ibc_max=I_right(ngf)-1            ! interior points, no bottom
!                                           right corner
        DO Ibc=LBi,UBi
          IF (((Ibc_min.le.Ibc).and.(Ibc.le.Ibc_max)).and.              &
     &        ((LBj.le.Jbc-1).and.(Jbc-1.le.UBj))) THEN
!
!  Sum vertically coarse grid horizontal advective tracer flux,
!  Hz*v*T/m, from last time-step.
!
            TFC=0.0_r8
            DO k=1,N(ngc)
              TFC=TFC+BRY_CONTACT(isouth,rgcr)%Tflux(Ibc,k,itrc)
            END DO
!
!  Sum vertically and horizontally finer grid advective tracer flux.
!  This is a vertical and horizontal I-integral because "RefineScale"
!  sub-divisions are done in the finer grid in each single coarse grid
!  at the I-edge.
!
            TFF=0.0_r8
            Iedge=Io+(Ibc-Ibc_min)*RefineScale(ngf)
            DO isum=-half,half
              Ibf=Iedge+isum
              DO k=1,N(ngf)
                TFF=TFF+BRY_CONTACT(isouth,dgcr)%Tflux(Ibf,k,itrc)
              END DO
            END DO
!
!  Zeroth order correction to fine grid time integral (RIL, 2016).
!
            TFF=TFF*dt(ngc)/dt(ngf)
!
!  Correct coarse grid tracer at the finer grid southern boundary.
!
            cff=GRID(ngc)%pm(Ibc,Jbc-1)*                                &
     &          GRID(ngc)%pn(Ibc,Jbc-1)*                                &
     &          Dinv(Ibc,Jbc-1)
            DO k=1,N(ngc)
              Tvalue=MAX(0.0_r8,                                        &
     &                   OCEAN(ngc)%t(Ibc,Jbc-1,k,Tindex,itrc)-         &
     &                   cff*(TFF-TFC))
              IF (LtracerCLM(itrc,ngc).and.LnudgeTCLM(itrc,ngc)) THEN
                Tvalue=Tvalue+                                          &
     &                 dt(ngc)*CLIMA(ngc)%Tnudgcof(Ibc,Jbc-1,k,itrc)*   &
     &                 (CLIMA(ngc)%tclm(Ibc,Jbc-1,k,ic)-Tvalue)
              END IF
#  ifdef MASKING
              Tvalue=Tvalue*GRID(ngc)%rmask(Ibc,Jbc-1)
#  endif
              OCEAN(ngc)%t(Ibc,Jbc-1,k,Tindex,itrc)=Tvalue
            END DO
          END IF
        END DO
!
!-----------------------------------------------------------------------
!  Finer grid northern boundary.
!-----------------------------------------------------------------------
!
        Jbc=J_top(ngf)
        Ibc_min=I_left(ngf)
        Ibc_max=I_right(ngf)-1            ! interior points, no top
!                                           right corner
        DO Ibc=LBi,UBi
          IF (((Ibc_min.le.Ibc).and.(Ibc.le.Ibc_max)).and.              &
     &        ((LBj.le.Jbc).and.(Jbc.le.UBj))) THEN
!
!  Sum vertically coarse grid horizontal advective tracer flux,
!  Hz*v*T/m, from last time-step.
!
            TFC=0.0_r8
            DO k=1,N(ngc)
              TFC=TFC+BRY_CONTACT(inorth,rgcr)%Tflux(Ibc,k,itrc)
            END DO
!
!  Sum vertically and horizontally finer grid advective tracer flux.
!  This is a vertical and horizontal I-integral because "RefineScale"
!  sub-divisions are done in the finer grid in each single coarse grid
!  at the I-edge.
!
            TFF=0.0_r8
            Iedge=Io+(Ibc-Ibc_min)*RefineScale(ngf)
            DO isum=-half,half
              Ibf=Iedge+isum
              DO k=1,N(ngf)
                TFF=TFF+BRY_CONTACT(inorth,dgcr)%Tflux(Ibf,k,itrc)
              END DO
            END DO
!
!  Zeroth order correction to fine grid time integral.
!
            TFF=TFF*dt(ngc)/dt(ngf)
!
!  Correct coarse grid tracer at the finer grid northern boundary.
!
            cff=GRID(ngc)%pm(Ibc,Jbc)*                                  &
     &          GRID(ngc)%pn(Ibc,Jbc)*                                  &
     &          Dinv(Ibc,Jbc)
            DO k=1,N(ngc)
              Tvalue=MAX(0.0_r8,                                        &
     &                   OCEAN(ngc)%t(Ibc,Jbc,k,Tindex,itrc)-           &
     &                   cff*(TFF-TFC))
              IF (LtracerCLM(itrc,ngc).and.LnudgeTCLM(itrc,ngc)) THEN
                Tvalue=Tvalue+                                          &
     &                 dt(ngc)*CLIMA(ngc)%Tnudgcof(Ibc,Jbc,k,itrc)*     &
     &                 (CLIMA(ngc)%tclm(Ibc,Jbc,k,ic)-Tvalue)
              END IF
#  ifdef MASKING
              Tvalue=Tvalue*GRID(ngc)%rmask(Ibc,Jbc)
#  endif
              OCEAN(ngc)%t(Ibc,Jbc,k,Tindex,itrc)=Tvalue
            END DO
          END IF
        END DO
      END DO T_LOOP

#  ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  v117: skip correct_tracer mp_exchange4d (ghost-local bry fill on v112).
!-----------------------------------------------------------------------
!
#  endif

      RETURN
      END SUBROUTINE correct_tracer_tile
# endif
!
      SUBROUTINE fine2coarse (ng, model, vtype, tile)
!
!=======================================================================
!                                                                      !
!  This routine replaces interior coarse grid data with the refined    !
!  averaged values: two-way nesting.                                   !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement grid number (integer)                      !
!     model      Calling model identifier (integer)                    !
!     vtype      State variables to process (integer):                 !
!                  vtype = r2dvar      2D state variables              !
!                  vtype = r3dvar      3D state variables              !
!     tile       Domain tile partition (integer)                       !
!                                                                      !
!  On Output:    (mod_coupling, mod_ocean)                             !
!                                                                      !
!                Updated state variable with average refined grid      !
!                  solution                                            !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_coupling
      USE mod_forces
      USE mod_grid
      USE mod_iounits
      USE mod_ncparam
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
!
      USE exchange_2d_mod
# ifdef SOLVE3D
      USE exchange_3d_mod
# endif
# ifdef DISTRIBUTE
      USE mp_exchange_mod, ONLY : mp_exchange2d
#  ifdef SOLVE3D
      USE mp_exchange_mod, ONLY : mp_exchange3d, mp_exchange4d
#  endif
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, vtype, tile
!
!  Local variable declarations.
!
      logical :: AreaAvg
      integer :: LBiD, UBiD, LBjD, UBjD
      integer :: LBiR, UBiR, LBjR, UBjR
      integer :: Dindex2d, Rindex2d
# ifdef SOLVE3D
      integer :: Dindex3d, Rindex3d
# endif
      integer :: cr, dg, k, rg, nrec, rec
# ifdef SOLVE3D
      integer :: itrc
# endif
!
!-----------------------------------------------------------------------
!  Average interior fine grid state variable data to the coarse grid
!  location. Then, replace coarse grid values with averaged data.
!-----------------------------------------------------------------------
!
      DO cr=1,Ncontact
!
!  Get data donor and data receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process contact region if the current refinement grid "ng" is the
!  donor grid.  The coarse grid "rg" is the receiver grid and the
!  contact structure has all the information necessary for fine to
!  coarse coupling. The donor grid size is always smaller than the
!  receiver coarser grid.
!
        IF ((ng.eq.dg).and.(DXmax(dg).lt.DXmax(rg))) THEN
!
!  Set donor and receiver grids lower and upper array indices.
!
          LBiD=BOUNDS(dg)%LBi(tile)
          UBiD=BOUNDS(dg)%UBi(tile)
          LBjD=BOUNDS(dg)%LBj(tile)
          UBjD=BOUNDS(dg)%UBj(tile)
!
          LBiR=BOUNDS(rg)%LBi(tile)
          UBiR=BOUNDS(rg)%UBi(tile)
          LBjR=BOUNDS(rg)%LBj(tile)
          UBjR=BOUNDS(rg)%UBj(tile)
!
!  Report (debug only — hot path prints every baroclinic step otherwise).
!
# ifdef NESTING_DEBUG
          IF (DOMAIN(ng)%SouthWest_Test(tile)) THEN
            IF (Master.and.(vtype.eq.r2dvar)) THEN
              WRITE (stdout,10) dg, rg, cr
  10          FORMAT (6x,'FINE2COARSE - exchanging data between grids:',&
     &                ' dg = ',i2.2,' and rg = ',i2.2,'  at cr = ',i2.2)
            END IF
          END IF
# endif
!
!  Set state variable indices to process for donor and receiver grids.
!  Since the exchange of data is done at the bottom of main2d/main3d,
!  we need to use the newest time indices.
!
          Dindex2d=knew(dg)         ! Donor    2D variables index
          Rindex2d=knew(rg)         ! Receiver 3D variables index
# ifdef SOLVE3D
          Dindex3d=nnew(dg)         ! Donor    3D variables index
          Rindex3d=nnew(rg)         ! Receiver 3D variables index
# endif
!
!-----------------------------------------------------------------------
!  Process 2D state variables.
!-----------------------------------------------------------------------
!
          IF (vtype.eq.r2dvar) THEN
!
!  Free-surface.
!
            AreaAvg=.FALSE.
# ifdef SOLVE3D
            CALL fine2coarse2d (rg, dg, model, tile,                    &
     &                          r2dvar, 'Zt_avg1',                      &
     &                          AreaAvg, RefineScale(dg),               &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBiD, UBiD, LBjD, UBjD,                 &
     &                          LBiR, UBiR, LBjR, UBjR,                 &
     &                          GRID(dg)%om_r,                          &
     &                          GRID(dg)%on_r,                          &
     &                          GRID(rg)%pm,                            &
     &                          GRID(rg)%pn,                            &
#  ifdef MASKING
     &                          GRID(dg)%rmask_full,                    &
     &                          GRID(rg)%rmask_full,                    &
#  endif
     &                          COUPLING(dg)%Zt_avg1,                   &
     &                          COUPLING(rg)%Zt_avg1)
# else
            CALL fine2coarse2d (rg, dg, model, tile,                    &
     &                          r2dvar, Vname(1,idFsur),                &
     &                          AreaAvg, RefineScale(dg),               &
     &                          cr, Rcontact(cr)%Npoints, Rcontact,     &
     &                          LBiD, UBiD, LBjD, UBjD,                 &
     &                          LBiR, UBiR, LBjR, UBjR,                 &
     &                          GRID(dg)%om_r,                          &
     &                          GRID(dg)%on_r,                          &
     &                          GRID(rg)%pm,                            &
     &                          GRID(rg)%pn,                            &
#  ifdef MASKING
     &                          GRID(dg)%rmask_full,                    &
     &                          GRID(rg)%rmask_full,                    &
#  endif
     &                          OCEAN(dg)%zeta(:,:,Dindex2d),           &
     &                          OCEAN(rg)%zeta(:,:,Rindex2d))
# endif
            IF (exit_flag.ne.NoError) RETURN
!
!  Process 2D momentum components (ubar,vbar).
!
            AreaAvg=.FALSE.
            CALL fine2coarse2d (rg, dg, model, tile,                    &
     &                          u2dvar, Vname(1,idUbar),                &
     &                          AreaAvg, RefineScale(dg),               &
     &                          cr, Ucontact(cr)%Npoints, Ucontact,     &
     &                          LBiD, UBiD, LBjD, UBjD,                 &
     &                          LBiR, UBiR, LBjR, UBjR,                 &
     &                          GRID(dg)%om_u,                          &
     &                          GRID(dg)%on_u,                          &
     &                          GRID(rg)%pm,                            &
     &                          GRID(rg)%pn,                            &
# ifdef MASKING
     &                          GRID(dg)%umask_full,                    &
     &                          GRID(rg)%umask_full,                    &
# endif
     &                          OCEAN(dg)%ubar(:,:,Dindex2d),           &
# ifdef SOLVE3D
     &                          OCEAN(rg)%ubar(:,:,1),                  &
     &                          OCEAN(rg)%ubar(:,:,2))
# else
     &                          OCEAN(rg)%ubar(:,:,Rindex2d))
# endif
            IF (exit_flag.ne.NoError) RETURN
!
            CALL fine2coarse2d (rg, dg, model, tile,                    &
     &                          v2dvar, Vname(1,idVbar),                &
     &                          AreaAvg, RefineScale(dg),               &
     &                          cr, Vcontact(cr)%Npoints, Vcontact,     &
     &                          LBiD, UBiD, LBjD, UBjD,                 &
     &                          LBiR, UBiR, LBjR, UBjR,                 &
     &                          GRID(dg)%om_v,                          &
     &                          GRID(dg)%on_v,                          &
     &                          GRID(rg)%pm,                            &
     &                          GRID(rg)%pn,                            &
# ifdef MASKING
     &                          GRID(dg)%vmask_full,                    &
     &                          GRID(rg)%vmask_full,                    &
# endif
     &                          OCEAN(dg)%vbar(:,:,Dindex2d),           &
# ifdef SOLVE3D
     &                          OCEAN(rg)%vbar(:,:,1),                  &
     &                          OCEAN(rg)%vbar(:,:,2))
# else
     &                          OCEAN(rg)%vbar(:,:,Rindex2d))
# endif
            IF (exit_flag.ne.NoError) RETURN

# ifdef SOLVE3D
!
!-----------------------------------------------------------------------
!  Process 3D state variables.
!-----------------------------------------------------------------------
!
          ELSE IF (vtype.eq.r3dvar) THEN
!
!  Tracer type-variables (v25: pair-batch center-owner mp_assemble).
!
            AreaAvg=.FALSE.
#   if defined DISTRIBUTE
            CALL fine2coarse3d_batchN (rg, dg, model, tile,             &
     &                            RefineScale(dg), NT(rg),              &
     &                            cr, Rcontact(cr)%Npoints,             &
     &                            LBiD, UBiD, LBjD, UBjD, 1, N(dg),     &
     &                            LBiR, UBiR, LBjR, UBjR, 1, N(rg),     &
#    ifdef MASKING
     &                            GRID(dg)%rmask_full,                  &
     &                            GRID(rg)%rmask_full,                  &
#    endif
     &                            OCEAN(dg)%t(:,:,:,Dindex3d,1:NT(rg)), &
     &                            OCEAN(rg)%t(:,:,:,Rindex3d,1:NT(rg)))
            IF (exit_flag.ne.NoError) RETURN
#   else
            DO itrc=1,NT(rg)
              CALL fine2coarse3d (rg, dg, model, tile,                  &
     &                            r3dvar, Vname(1,idTvar(itrc)),        &
     &                            AreaAvg, RefineScale(dg),             &
     &                            cr, Rcontact(cr)%Npoints, Rcontact,   &
     &                            LBiD, UBiD, LBjD, UBjD, 1, N(dg),     &
     &                            LBiR, UBiR, LBjR, UBjR, 1, N(rg),     &
     &                            GRID(dg)%om_r,                        &
     &                            GRID(dg)%on_r,                        &
     &                            GRID(rg)%pm,                          &
     &                            GRID(rg)%pn,                          &
#    ifdef MASKING
     &                            GRID(dg)%rmask_full,                  &
     &                            GRID(rg)%rmask_full,                  &
#    endif
     &                            OCEAN(dg)%t(:,:,:,Dindex3d,itrc),     &
     &                            OCEAN(rg)%t(:,:,:,Rindex3d,itrc),     &
     &                            LaggMask=(itrc.eq.1))
              IF (exit_flag.ne.NoError) RETURN
            END DO
#   endif
!
!  Process 3D momentum components (u, v).
!
            AreaAvg=.FALSE.
            CALL fine2coarse3d_batch_uv (rg, dg, model, tile,           &
     &                            RefineScale(dg),                      &
     &                            cr, Ucontact(cr)%Npoints,             &
     &                            Vcontact(cr)%Npoints,                 &
     &                            LBiD, UBiD, LBjD, UBjD, 1, N(dg),     &
     &                            LBiR, UBiR, LBjR, UBjR, 1, N(rg),     &
#  ifdef MASKING
     &                            GRID(dg)%umask_full,                  &
     &                            GRID(rg)%umask_full,                  &
     &                            GRID(dg)%vmask_full,                  &
     &                            GRID(rg)%vmask_full,                  &
#  endif
     &                            OCEAN(dg)%u(:,:,:,Dindex3d),          &
     &                            OCEAN(dg)%v(:,:,:,Dindex3d),          &
     &                            OCEAN(rg)%u(:,:,:,Rindex3d),          &
     &                            OCEAN(rg)%v(:,:,:,Rindex3d))
            IF (exit_flag.ne.NoError) RETURN
# endif
          END IF
!
!-----------------------------------------------------------------------
!  Exchange boundary data.
!-----------------------------------------------------------------------
!
          IF (EWperiodic(rg).or.NSperiodic(rg)) THEN
# ifdef SOLVE3D
            CALL exchange_r2d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR,             &
     &                              COUPLING(rg)%Zt_avg1)
            DO k=1,2
              CALL exchange_u2d_tile (rg, tile,                         &
     &                                LBiR, UBiR, LBjR, UBjR,           &
     &                                OCEAN(rg)%ubar(:,:,k))
              CALL exchange_v2d_tile (rg, tile,                         &
     &                                LBiR, UBiR, LBjR, UBjR,           &
     &                                OCEAN(rg)%vbar(:,:,k))
            END DO
# else
            CALL exchange_r2d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR,             &
     &                              OCEAN(rg)%zeta(:,:,Rindex2d))
            CALL exchange_u2d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR,             &
     &                              OCEAN(rg)%ubar(:,:,Rindex2d))
            CALL exchange_v2d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR,             &
     &                              OCEAN(rg)%vbar(:,:,Rindex2d))

# endif
# ifdef SOLVE3D
            CALL exchange_u3d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR, 1, N(rg),   &
     &                              OCEAN(rg)%u(:,:,:,Rindex3d))
            CALL exchange_v3d_tile (rg, tile,                           &
     &                              LBiR, UBiR, LBjR, UBjR, 1, N(rg),   &
     &                              OCEAN(rg)%v(:,:,:,Rindex3d))
            DO itrc=1,NT(rg)
              CALL exchange_r3d_tile (rg, tile,                         &
     &                                LBiR, UBiR, LBjR, UBjR, 1, N(rg), &
     &                                OCEAN(rg)%t(:,:,:,Rindex3d,itrc))
            END DO
# endif
          END IF

# ifdef DISTRIBUTE
!
#  ifdef SOLVE3D
          CALL mp_exchange2d (rg, tile, model, 1,                       &
     &                        LBiR, UBiR, LBjR, UBjR,                   &
     &                        NghostPoints,                             &
     &                        EWperiodic(rg), NSperiodic(rg),           &
     &                        COUPLING(rg)%Zt_avg1)
          CALL mp_exchange2d (rg, tile, model, 4,                       &
     &                        LBiR, UBiR, LBjR, UBjR,                   &
     &                        NghostPoints,                             &
     &                        EWperiodic(rg), NSperiodic(rg),           &
     &                        OCEAN(rg)%ubar(:,:,1),                    &
     &                        OCEAN(rg)%vbar(:,:,1),                    &
     &                        OCEAN(rg)%ubar(:,:,2),                    &
     &                        OCEAN(rg)%vbar(:,:,2))
#  else
          CALL mp_exchange2d (rg, tile, model, 3,                       &
     &                        LBiR, UBiR, LBjR, UBjR,                   &
     &                        NghostPoints,                             &
     &                        EWperiodic(rg), NSperiodic(rg),           &
     &                        OCEAN(rg)%zeta(:,:,Rindex2d),             &
     &                        OCEAN(rg)%ubar(:,:,Rindex2d),             &
     &                        OCEAN(rg)%vbar(:,:,Rindex2d))
#  endif
#  ifdef SOLVE3D
          CALL mp_exchange3d (rg, tile, model, 2,                       &
     &                        LBiR, UBiR, LBjR, UBjR, 1, N(rg),         &
     &                        NghostPoints,                             &
     &                        EWperiodic(rg), NSperiodic(rg),           &
     &                        OCEAN(rg)%u(:,:,:,Rindex3d),              &
     &                        OCEAN(rg)%v(:,:,:,Rindex3d))
          CALL mp_exchange4d (rg, tile, model, 1,                       &
     &                        LBiR, UBiR, LBjR, UBjR, 1, N(rg),         &
     &                        1, NT(rg),                                &
     &                        NghostPoints,                             &
     &                        EWperiodic(rg), NSperiodic(rg),           &
     &                        OCEAN(rg)%t(:,:,:,Rindex3d,:))
#  endif
# endif
        END IF
      END DO

      RETURN
      END SUBROUTINE fine2coarse
!
      SUBROUTINE fine2coarse2d (ng, dg, model, tile,                    &
     &                          gtype, svname,                          &
     &                          AreaAvg, Rscale,                        &
     &                          cr, Npoints, contact,                   &
     &                          LBiF, UBiF, LBjF, UBjF,                 &
     &                          LBiC, UBiC, LBjC, UBjC,                 &
# ifdef DISTRIBUTE
     &                          Adx, Ady,                               &
# else
     &                          dxF, dyF,                               &
# endif
     &                          pmC, pnC,                               &
# ifdef MASKING
#  ifdef DISTRIBUTE
     &                          Amsk,                                   &
#  else
     &                          Fmsk,                                   &
#  endif
     &                          Cmsk,                                   &
# endif
# ifdef DISTRIBUTE
     &                          A,                                      &
# else
     &                          F,                                      &
# endif
     &                          C1, C2)
!
!=======================================================================
!                                                                      !
!  This routine replaces the coarse grid data inside the refinement    !
!  grid interior for a 2D state variable with its refined averaged     !
!  values: two-way nesting.                                            !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Coarser grid number (integer)                         !
!     dg         Finer grid number (integer)                           !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     AreaAvg    Switch for area averaging (logical)                   !
!     Rscale     Refinement grid scale (integer)                       !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact zone (integer)        !
!     contact    Contact zone information variables (T_NGC structure)  !
!     LBiF       Finer grid, I-dimension Lower bound (integer)         !
!     UBiF       Finer grid, I-dimension Upper bound (integer)         !
!     LBjF       Finer grid, J-dimension Lower bound (integer)         !
!     UBjF       Finer grid, J-dimension Upper bound (integer)         !
!     LBiC       Coarser grid, I-dimension Lower bound (integer)       !
!     UBiC       Coarser grid, I-dimension Upper bound (integer)       !
!     LBjC       Coarser grid, J-dimension Lower bound (integer)       !
!     UBjC       Coarser grid, J-dimension Upper bound (integer)       !
# ifdef DISTRIBUTE
!     Adx        Finer grid, X-grid spacing (1/pm: om_r, om_u, om_v)   !
!     Ady        Finer grid, Y-grid spacing (1/pn: on_r, on_u, on_v)   !
# else
!     dxF        Finer grid, X-grid spacing (1/pm: om_r, om_u, om_v)   !
!     dyF        Finer grid, Y-grid spacing (1/pn: on_r, on_u, on_v)   !
# endif
!     pmC        Coarser grid, inverse X-grid spacing (1/dx) at RHO    !
!     pnC        Coarser grid, inverse Y-grid spacing (1/dy) at RHO    !
# ifdef MASKING
#  ifdef DISTRIBUTE
!     Amsk       Finer grid land/sea masking (2D array)                !
#  else
!     Fmsk       Finer grid land/sea masking (2D array)                !
#  endif
!     Cmsk       Coarser grid land/sea masking (2D array)              !
# endif
# ifdef DISTRIBUTE
!     A          Finer grid 2D data                                    !
# else
!     F          Finer grid 2D data                                    !
# endif
!     C1         Coarser grid 2D data, record 1                        !
!     C2         Coarser grid 2D data, record 2 (OPTIONAL)             !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     C1         Updated Coarser grid 2D data, record 1                !
!     C2         Uodated Coarser grid 2D data, record 2 (OPTIONAL)     !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
      USE mod_scalars

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_aggregate2d
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      logical, intent(in) :: AreaAvg
      integer, intent(in) :: ng, dg, model, tile
      integer, intent(in) :: gtype, cr, Npoints, Rscale
      integer, intent(in) :: LBiF, UBiF, LBjF, UBjF
      integer, intent(in) :: LBiC, UBiC, LBjC, UBjC
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: pmC(LBiC:,LBjC:)
      real(r8), intent(in) :: pnC(LBiC:,LBjC:)
#  ifdef MASKING
      real(r8), intent(in) :: Cmsk(LBiC:,LBjC:)
#   ifdef DISTRIBUTE
      real(r8), intent(in) :: Amsk(LBiF:,LBjF:)
#   else
      real(r8), intent(in) :: Fmsk(LBiF:,LBjF:)
#   endif
#  endif
#  ifdef DISTRIBUTE
      real(r8), intent(in) :: A(LBiF:,LBjF:)
      real(r8), intent(in) :: Adx(LBiF:,LBjF:)
      real(r8), intent(in) :: Ady(LBiF:,LBjF:)
#  else
      real(r8), intent(in) :: F(LBiF:,LBjF:)
      real(r8), intent(in) :: dxF(LBiF:,LBjF:)
      real(r8), intent(in) :: dyF(LBiF:,LBjF:)
#  endif
      real(r8), intent(inout) :: C1(LBiC:,LBjC:)
      real(r8), intent(inout), optional :: C2(LBiC:,LBjC:)
# else
      real(r8), intent(in) :: pmC(LBiC:UBiC,LBjC:UBjC)
      real(r8), intent(in) :: pnC(LBiC:UBiC,LBjC:UBjC)
#  ifdef MASKING
      real(r8), intent(in) :: Cmsk(LBiC:UBiC,LBjC:UBjC)
#   ifdef DISTRIBUTE
      real(r8), intent(in) :: Amsk(LBiF:UBiF,LBjF:UBjF)
#   else
      real(r8), intent(in) :: Fmsk(LBiF:UBiF,LBjF:UBjF)
#   endif
#  endif
#  ifdef DISTRIBUTE
      real(r8), intent(in) :: A(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: Adx(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: Ady(LBiF:UBiF,LBjF:UBjF)
#  else
      real(r8), intent(in) :: F(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: dxF(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: dyF(LBiF:UBiF,LBjF:UBjF)
#  endif
      real(r8), intent(inout) :: C1(LBiC:UBiC,LBjC:UBjC)
      real(r8), intent(inout), optional :: C2(LBiC:UBiC,LBjC:UBjC)
# endif
!
!  Local variable declarations.
!
      integer :: Iadd, Ic, Jadd, Jc, half, i, j, m
# ifdef DISTRIBUTE
      integer :: Imin, Imax, Jmin, Jmax, LBi, UBi, LBj, UBj, Npack
      real(r8), allocatable, save :: Fpack(:)
      integer, save :: FpackLen=0
# endif

      real(r8) :: areaC_inv, my_area, my_areasum, ratio
      real(r8) :: my_avg, my_count, my_sum

# ifdef DISTRIBUTE
      real(r8), allocatable, save :: F(:,:)
      real(r8), allocatable, save :: dxF(:,:)
      real(r8), allocatable, save :: dyF(:,:)
#  ifdef MASKING
      real(r8), allocatable, save :: Fmsk(:,:)
#  endif
      integer, save :: F_LBi=-999, F_UBi, F_LBj, F_UBj
# endif

# include "set_bounds.h"
!
!-----------------------------------------------------------------------
!  Average interior fine grid state variable data to the coarse grid
!  location. Then, replace coarse grid values with averaged data.
!-----------------------------------------------------------------------
!
      half=(Rscale-1)/2

# ifdef DISTRIBUTE
!
!  Center-owner simple average (v20): exclusive fine-center owner computes
!  the full stencil from local+halo (Nghost>=half), then mp_assemble only
!  averages. Avoids Allgather and keeps sequential FP order per stencil.
!
      IF (.not.AreaAvg) THEN
        SELECT CASE (gtype)
          CASE (u2dvar)
            Imin=BOUNDS(dg)%IstrU(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%Jstr(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
          CASE (v2dvar)
            Imin=BOUNDS(dg)%Istr(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%JstrV(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
          CASE DEFAULT
            Imin=BOUNDS(dg)%Istr(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%Jstr(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
        END SELECT
!
        Npack=Npoints
        IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
          IF (allocated(Fpack)) THEN
            deallocate (Fpack)
          END IF
          allocate ( Fpack(MAX(Npack,1)) )
          FpackLen=MAX(Npack,1)
        END IF
        Fpack(1:Npack)=0.0_r8
!
        DO m=1,Npoints
          i=contact(cr)%Idg(m)
          j=contact(cr)%Jdg(m)
          IF (((Imin.le.i).and.(i.le.Imax)).and.                        &
     &        ((Jmin.le.j).and.(j.le.Jmax))) THEN
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#  ifdef MASKING
                my_sum=my_sum+                                          &
     &                 A(i+Iadd,j+Jadd)*Amsk(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,Amsk(i+Iadd,j+Jadd))
#  else
                my_sum=my_sum+A(i+Iadd,j+Jadd)
                my_count=my_count+1.0_r8
#  endif
              END DO
            END DO
            IF (my_count.gt.0.0_r8) Fpack(m)=my_sum/my_count
          END IF
        END DO
!
        CALL mp_assemble (dg, model, Npack, 0.0_r8, Fpack(1:Npack))
        IF (exit_flag.ne.NoError) RETURN
!
        DO m=1,Npoints
          Ic=contact(cr)%Irg(m)
          Jc=contact(cr)%Jrg(m)
          IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                      &
     &        ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
            my_avg=Fpack(m)
#  ifdef MASKING
            my_avg=my_avg*Cmsk(Ic,Jc)
#  endif
            C1(Ic,Jc)=my_avg
            IF (PRESENT(C2)) THEN
              C2(Ic,Jc)=my_avg
            END IF
          END IF
        END DO
        RETURN
      END IF
!
!  AreaAvg: original global aggregate path.
!
      LBi=BOUNDS(dg)%LBi(-1)
      UBi=BOUNDS(dg)%UBi(-1)
      LBj=BOUNDS(dg)%LBj(-1)
      UBj=BOUNDS(dg)%UBj(-1)
      IF ((.not.allocated(F)).or.                                       &
     &    (F_LBi.ne.LBi).or.(F_UBi.ne.UBi).or.                          &
     &    (F_LBj.ne.LBj).or.(F_UBj.ne.UBj)) THEN
        IF (allocated(F)) THEN
          deallocate (F)
        END IF
        allocate ( F(LBi:UBi,LBj:UBj) )
        IF (allocated(dxF)) THEN
          deallocate (dxF)
        END IF
        IF (allocated(dyF)) THEN
          deallocate (dyF)
        END IF
#  ifdef MASKING
        IF (allocated(Fmsk)) THEN
          deallocate (Fmsk)
        END IF
#  endif
        F_LBi=LBi
        F_UBi=UBi
        F_LBj=LBj
        F_UBj=UBj
      END IF
      IF (.not.allocated(dxF)) THEN
        allocate ( dxF(LBi:UBi,LBj:UBj) )
      END IF
      IF (.not.allocated(dyF)) THEN
        allocate ( dyF(LBi:UBi,LBj:UBj) )
      END IF
!
      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     A, F)
      IF (exit_flag.ne.NoError) RETURN
!
      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     Adx, dxF)
      IF (exit_flag.ne.NoError) RETURN

      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     Ady, dyF)
      IF (exit_flag.ne.NoError) RETURN
#  ifdef MASKING
!
      IF (.not.allocated(Fmsk)) THEN
        allocate ( Fmsk(LBi:UBi,LBj:UBj) )
      END IF
      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     Amsk, Fmsk)
      IF (exit_flag.ne.NoError) RETURN
#  endif
# endif
!
!  Average finer grid data to coarse grid according to the refinement
!  ratio. (serial, or DISTRIBUTE AreaAvg path)
!
      IF (AreaAvg) THEN               ! area averaging
        DO m=1,Npoints
          i=contact(cr)%Idg(m)
          j=contact(cr)%Jdg(m)
          Ic=contact(cr)%Irg(m)
          Jc=contact(cr)%Jrg(m)
          IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                      &
     &        ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
            my_count=0.0_r8
            my_sum=0.0_r8
            my_areasum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
                my_area=dxF(i+Iadd,j+Jadd)*dyF(i+Iadd,j+Jadd)
                my_areasum=my_areasum+my_area
# ifdef MASKING
                my_sum=my_sum+                                          &
     &                 F(i+Iadd,j+Jadd)*my_area*                        &
     &                 MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
                my_count=my_count+MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
# else
                my_sum=my_sum+                                          &
     &                 F(i+Iadd,j+Jadd)*my_area
# endif
              END DO
            END DO
            SELECT CASE (gtype)              ! coarse grid inverse area
              CASE (r2dvar)
                areaC_inv=pmC(Ic,Jc)*pnC(Ic,Jc)
              CASE (u2dvar)
                areaC_inv=0.25_r8*(pmC(Ic-1,Jc)+pmC(Ic,Jc))*            &
     &                            (pnC(Ic-1,Jc)+pnC(Ic,Jc))
              CASE (v2dvar)
                areaC_inv=0.25_r8*(pmC(Ic,Jc-1)+pmC(Ic,Jc))*            &
     &                            (pnC(Ic,Jc-1)+pnC(Ic,Jc))
              CASE DEFAULT
                areaC_inv=pmC(Ic,Jc)*pnC(Ic,Jc)
            END SELECT
            ratio=my_areasum*areaC_inv       ! for debugging purposes
            my_avg=my_sum*areaC_inv
# ifdef MASKING
            IF (my_count.gt.0.0_r8) THEN
              my_avg=my_avg*Rscale*Rscale/my_count
            END IF
            my_avg=my_avg*Cmsk(Ic,Jc)
# endif
            C1(Ic,Jc)=my_avg
            IF (PRESENT(C2)) THEN
              C2(Ic,Jc)=my_avg
            END IF
          END IF
        END DO
      ELSE                            ! simple averaging (serial only)
        DO m=1,Npoints
          i=contact(cr)%Idg(m)
          j=contact(cr)%Jdg(m)
          Ic=contact(cr)%Irg(m)
          Jc=contact(cr)%Jrg(m)
          IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                      &
     &        ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
            my_count=0.0_r8
            my_avg=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
# ifdef MASKING
                my_sum=my_sum+                                          &
     &                 F(i+Iadd,j+Jadd)*Fmsk(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
# else
                my_sum=my_sum+                                          &
     &                 F(i+Iadd,j+Jadd)
                my_count=my_count+1.0_r8
# endif
              END DO
            END DO
            IF (my_count.gt.0.0_r8) my_avg=my_sum/my_count
# ifdef MASKING
            my_avg=my_avg*Cmsk(Ic,Jc)
# endif
            C1(Ic,Jc)=my_avg
            IF (PRESENT(C2)) THEN
              C2(Ic,Jc)=my_avg
            END IF
          END IF
        END DO
      END IF

      RETURN
      END SUBROUTINE fine2coarse2d
!
# ifdef SOLVE3D
      SUBROUTINE fine2coarse3d (ng, dg, model, tile,                    &
     &                          gtype, svname,                          &
     &                          AreaAvg, Rscale,                        &
     &                          cr, Npoints, contact,                   &
     &                          LBiF, UBiF, LBjF, UBjF, LBkF, UBkF,     &
     &                          LBiC, UBiC, LBjC, UBjC, LBkC, UBkC,     &
#  ifdef DISTRIBUTE
     &                          Adx, Ady,                               &
#  else
     &                          dxF, dyF,                               &
#  endif
     &                          pmC, pnC,                               &
#  ifdef MASKING
#   ifdef DISTRIBUTE
     &                          Amsk,                                   &
#   else
     &                          Fmsk,                                   &
#   endif
     &                          Cmsk,                                   &
#  endif
#  ifdef DISTRIBUTE
     &                          A,                                      &
#  else
     &                          F,                                      &
#  endif
     &                          C,                                      &
     &                          LaggMask)
!
!=======================================================================
!                                                                      !
!  This routine replaces the coarse grid data inside the refinement    !
!  grid interior for a 3D state variable with its refined averaged     !
!  values: two-way nesting.                                            !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Coarser grid number (integer)                         !
!     dg         Finer grid number (integer)                           !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     AreaAvg    Switch for area averaging (logical)                   !
!     Rscale     Refinement grid scale (integer)                       !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact zone (integer)        !
!     contact    Contact zone information variables (T_NGC structure)  !
!     LBiF       Finer grid, I-dimension Lower bound (integer)         !
!     UBiF       Finer grid, I-dimension Upper bound (integer)         !
!     LBjF       Finer grid, J-dimension Lower bound (integer)         !
!     UBjF       Finer grid, J-dimension Upper bound (integer)         !
!     LBkF       Finer grid, K-dimension Lower bound (integer)         !
!     UBkF       Finer grid, K-dimension Upper bound (integer)         !
!     LBiC       Coarser grid, I-dimension Lower bound (integer)       !
!     UBiC       Coarser grid, I-dimension Upper bound (integer)       !
!     LBjC       Coarser grid, J-dimension Lower bound (integer)       !
!     UBjC       Coarser grid, J-dimension Upper bound (integer)       !
!     LBkC       Coarser grid, K-dimension Lower bound (integer)       !
!     UBkC       Coarser grid, K-dimension Upper bound (integer)       !
#  ifdef DISTRIBUTE
!     Adx        Finer grid, X-grid spacing (1/pm: om_r, om_u, om_v)   !
!     Ady        Finer grid, Y-grid spacing (1/pn: on_r, on_u, on_v)   !
#  else
!     dxF        Finer grid, X-grid spacing (1/pm: om_r, om_u, om_v)   !
!     dyF        Finer grid, Y-grid spacing (1/pn: on_r, on_u, on_v)   !
#  endif
!     pmC        Coarser grid, inverse X-grid spacing (1/dx) at RHO    !
!     pnC        Coarser grid, inverse Y-grid spacing (1/dy) at RHO    !
#  ifdef MASKING
#   ifdef DISTRIBUTE
!     Amsk       Finer grid land/sea masking (2D array)                !
#   else
!     Fmsk       Finer grid land/sea masking (2D array)                !
#   endif
!     Cmsk       Coarser grid land/sea masking (2D array)              !
#  endif
#  ifdef DISTRIBUTE
!     A          Finer grid 2D data                                    !
#  else
!     F          Finer grid 2D data                                    !
#  endif
!     C          Coarser grid 3D data                                  !
!     LaggMask   Optional: aggregate fine mask (default .TRUE.)        !
!                                                                      !
!  On Output:    (mod_nesting)                                         !
!                                                                      !
!     C          Updated Coarser grid 3D data                          !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
      USE mod_scalars

#  ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_aggregate2d
      USE distribute_mod, ONLY : mp_aggregate3d
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      logical, intent(in) :: AreaAvg
      logical, intent(in), optional :: LaggMask
      integer, intent(in) :: ng, dg, model, tile
      integer, intent(in) :: gtype, cr, Npoints, Rscale
      integer, intent(in) :: LBiF, UBiF, LBjF, UBjF, LBkF, UBkF
      integer, intent(in) :: LBiC, UBiC, LBjC, UBjC, LBkC, UBkC
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
#  ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: pmC(LBiC:,LBjC:)
      real(r8), intent(in) :: pnC(LBiC:,LBjC:)
#   ifdef MASKING
      real(r8), intent(in) :: Cmsk(LBiC:,LBjC:)
#    ifdef DISTRIBUTE
      real(r8), intent(in) :: Amsk(LBiF:,LBjF:)
#    else
      real(r8), intent(in) :: Fmsk(LBiF:,LBjF:)
#    endif
#   endif
#   ifdef DISTRIBUTE
      real(r8), intent(in) :: A(LBiF:,LBjF:,LBkF:)
      real(r8), intent(in) :: Adx(LBiF:,LBjF:)
      real(r8), intent(in) :: Ady(LBiF:,LBjF:)
#   else
      real(r8), intent(in) :: F(LBiF:,LBjF:,LBkF:)
      real(r8), intent(in) :: dxF(LBiF:,LBjF:)
      real(r8), intent(in) :: dyF(LBiF:,LBjF:)
#   endif
      real(r8), intent(inout) :: C(LBiC:,LBjC:,LBkC:)
#  else
      real(r8), intent(in) :: pmC(LBiC:UBiC,LBjC:UBjC)
      real(r8), intent(in) :: pnC(LBiC:UBiC,LBjC:UBjC)
#   ifdef MASKING
      real(r8), intent(in) :: Cmsk(LBiC:UBiC,LBjC:UBjC)
#    ifdef DISTRIBUTE
      real(r8), intent(in) :: Amsk(LBiF:UBiF,LBjF:UBjF)
#    else
      real(r8), intent(in) :: Fmsk(LBiF:UBiF,LBjF:UBjF)
#    endif
#   endif
#   ifdef DISTRIBUTE
      real(r8), intent(in) :: A(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(in) :: Adx(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: Ady(LBiF:UBiF,LBjF:UBjF)
#   else
      real(r8), intent(in) :: F(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(in) :: dxF(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: dyF(LBiF:UBiF,LBjF:UBjF)
#   endif
      real(r8), intent(inout) :: C(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC)
#  endif
!
!  Local variable declarations.
!
      integer :: Iadd, Ic, Jadd, Jc, half, i, j, k, m
#  ifdef DISTRIBUTE
      integer :: Imin, Imax, Jmin, Jmax, LBi, UBi, LBj, UBj
      integer :: Npack, Nlev, ip
#   if defined MASKING
      logical :: DoMask
#   endif
      real(r8), allocatable, save :: Fpack(:)
      integer, save :: FpackLen=0
#  endif

      real(r8) :: areaC_inv, my_area, my_areasum, ratio
      real(r8) :: my_avg, my_count, my_sum

#  ifdef DISTRIBUTE
      real(r8), allocatable, save :: F(:,:,:)
      real(r8), allocatable, save :: dxF(:,:)
      real(r8), allocatable, save :: dyF(:,:)
#   ifdef MASKING
      real(r8), allocatable, save :: Fmsk(:,:)
#   endif
      integer, save :: F_LBi=-999, F_UBi, F_LBj, F_UBj, F_LBk, F_UBk
#  endif

#  include "set_bounds.h"
!
!-----------------------------------------------------------------------
!  Average interior fine grid state variable data to the coarse grid
!  location. Then, replace coarse grid values with averaged data.
!-----------------------------------------------------------------------
!
      half=(Rscale-1)/2

#  if defined DISTRIBUTE && defined MASKING
      DoMask=.TRUE.
      IF (PRESENT(LaggMask)) THEN
        DoMask=LaggMask
      END IF
#  endif

#  ifdef DISTRIBUTE
!
!  Center-owner simple average (v20): exclusive fine-center owner averages
!  full local+halo stencil; mp_assemble averages only (bit-exact FP).
!
      IF (.not.AreaAvg) THEN
        SELECT CASE (gtype)
          CASE (u3dvar)
            Imin=BOUNDS(dg)%IstrU(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%Jstr(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
          CASE (v3dvar)
            Imin=BOUNDS(dg)%Istr(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%JstrV(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
          CASE DEFAULT
            Imin=BOUNDS(dg)%Istr(tile)
            Imax=BOUNDS(dg)%Iend(tile)
            Jmin=BOUNDS(dg)%Jstr(tile)
            Jmax=BOUNDS(dg)%Jend(tile)
        END SELECT
!
        Nlev=UBkC-LBkC+1
        Npack=Npoints*Nlev
        IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
          IF (allocated(Fpack)) THEN
            deallocate (Fpack)
          END IF
          allocate ( Fpack(MAX(Npack,1)) )
          FpackLen=MAX(Npack,1)
        END IF
        Fpack(1:Npack)=0.0_r8
!
        DO k=LBkC,UBkC
          DO m=1,Npoints
            i=contact(cr)%Idg(m)
            j=contact(cr)%Jdg(m)
            IF (((Imin.le.i).and.(i.le.Imax)).and.                      &
     &          ((Jmin.le.j).and.(j.le.Jmax))) THEN
              my_count=0.0_r8
              my_sum=0.0_r8
              DO Jadd=-half,half
                DO Iadd=-half,half
#   ifdef MASKING
                  my_sum=my_sum+                                        &
     &                   A(i+Iadd,j+Jadd,k)*Amsk(i+Iadd,j+Jadd)
                  my_count=my_count+MIN(1.0_r8,Amsk(i+Iadd,j+Jadd))
#   else
                  my_sum=my_sum+A(i+Iadd,j+Jadd,k)
                  my_count=my_count+1.0_r8
#   endif
                END DO
              END DO
              ip=(k-LBkC)*Npoints+m
              IF (my_count.gt.0.0_r8) Fpack(ip)=my_sum/my_count
            END IF
          END DO
        END DO
!
        CALL mp_assemble (dg, model, Npack, 0.0_r8, Fpack(1:Npack))
        IF (exit_flag.ne.NoError) RETURN
!
        DO k=LBkC,UBkC
          DO m=1,Npoints
            Ic=contact(cr)%Irg(m)
            Jc=contact(cr)%Jrg(m)
            IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                    &
     &          ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
              ip=(k-LBkC)*Npoints+m
              my_avg=Fpack(ip)
#   ifdef MASKING
              my_avg=my_avg*Cmsk(Ic,Jc)
#   endif
              C(Ic,Jc,k)=my_avg
            END IF
          END DO
        END DO
        RETURN
      END IF
!
!  AreaAvg: original global aggregate path.
!
      LBi=BOUNDS(dg)%LBi(-1)
      UBi=BOUNDS(dg)%UBi(-1)
      LBj=BOUNDS(dg)%LBj(-1)
      UBj=BOUNDS(dg)%UBj(-1)
      IF ((.not.allocated(F)).or.                                       &
     &    (F_LBi.ne.LBi).or.(F_UBi.ne.UBi).or.                          &
     &    (F_LBj.ne.LBj).or.(F_UBj.ne.UBj).or.                          &
     &    (F_LBk.ne.LBkF).or.(F_UBk.ne.UBkF)) THEN
        IF (allocated(F)) THEN
          deallocate (F)
        END IF
        allocate ( F(LBi:UBi,LBj:UBj,LBkF:UBkF) )
        IF (allocated(dxF)) THEN
          deallocate (dxF)
        END IF
        IF (allocated(dyF)) THEN
          deallocate (dyF)
        END IF
#   ifdef MASKING
        IF (allocated(Fmsk)) THEN
          deallocate (Fmsk)
        END IF
#   endif
        F_LBi=LBi
        F_UBi=UBi
        F_LBj=LBj
        F_UBj=UBj
        F_LBk=LBkF
        F_UBk=UBkF
      END IF
      IF (.not.allocated(dxF)) THEN
        allocate ( dxF(LBi:UBi,LBj:UBj) )
      END IF
      IF (.not.allocated(dyF)) THEN
        allocate ( dyF(LBi:UBi,LBj:UBj) )
      END IF
!
      CALL mp_aggregate3d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     LBkF, UBkF,                                  &
     &                     A, F)
      IF (exit_flag.ne.NoError) RETURN
!
      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     Adx, dxF)
      IF (exit_flag.ne.NoError) RETURN

      CALL mp_aggregate2d (dg, model, gtype,                            &
     &                     LBiF, UBiF, LBjF, UBjF,                      &
     &                     LBi,  UBi,  LBj,  UBj,                       &
     &                     Ady, dyF)
      IF (exit_flag.ne.NoError) RETURN
#   ifdef MASKING
!
      IF (.not.allocated(Fmsk)) THEN
        allocate ( Fmsk(LBi:UBi,LBj:UBj) )
      END IF
      IF (DoMask) THEN
        CALL mp_aggregate2d (dg, model, gtype,                          &
     &                       LBiF, UBiF, LBjF, UBjF,                    &
     &                       LBi,  UBi,  LBj,  UBj,                     &
     &                       Amsk, Fmsk)
        IF (exit_flag.ne.NoError) RETURN
      END IF
#   endif
#  endif
!
!  Average finer grid data to coarse grid according to the refinement
!  ratio. (serial, or DISTRIBUTE AreaAvg path)
!
      IF (AreaAvg) THEN               ! area averaging
        DO k=LBkC,UBkC
          DO m=1,Npoints
            i=contact(cr)%Idg(m)
            j=contact(cr)%Jdg(m)
            Ic=contact(cr)%Irg(m)
            Jc=contact(cr)%Jrg(m)
            IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                    &
     &          ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
              my_count=0.0_r8
              my_sum=0.0_r8
              my_areasum=0.0_r8
              DO Jadd=-half,half
                DO Iadd=-half,half
                  my_area=dxF(i+Iadd,j+Jadd)*dyF(i+Iadd,j+Jadd)
                  my_areasum=my_areasum+my_area
#  ifdef MASKING
                  my_sum=my_sum+                                        &
     &                   F(i+Iadd,j+Jadd,k)*my_area*                    &
     &                   MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
                  my_count=my_count+MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
#  else
                  my_sum=my_sum+                                        &
     &                   F(i+Iadd,j+Jadd,k)*my_area
#  endif
                END DO
              END DO
              SELECT CASE (gtype)            ! coarse grid inverse area
                CASE (r3dvar)
                  areaC_inv=pmC(Ic,Jc)*pnC(Ic,Jc)
                CASE (u3dvar)
                  areaC_inv=0.25_r8*(pmC(Ic-1,Jc)+pmC(Ic,Jc))*          &
     &                              (pnC(Ic-1,Jc)+pnC(Ic,Jc))
                CASE (v3dvar)
                  areaC_inv=0.25_r8*(pmC(Ic,Jc-1)+pmC(Ic,Jc))*          &
     &                              (pnC(Ic,Jc-1)+pnC(Ic,Jc))
                CASE DEFAULT
                  areaC_inv=pmC(Ic,Jc)*pnC(Ic,Jc)
              END SELECT
              ratio=my_areasum*areaC_inv     ! for debugging purposes
              my_avg=my_sum*areaC_inv
#  ifdef MASKING
              IF (my_count.gt.0.0_r8) THEN
                my_avg=my_avg*Rscale*Rscale/my_count
              END IF
              my_avg=my_avg*Cmsk(Ic,Jc)
#  endif
              C(Ic,Jc,k)=my_avg
            END IF
          END DO
        END DO
      ELSE                            ! simple averaging (serial only)
        DO k=LBkC,UBkC
          DO m=1,Npoints
            i=contact(cr)%Idg(m)
            j=contact(cr)%Jdg(m)
            Ic=contact(cr)%Irg(m)
            Jc=contact(cr)%Jrg(m)
            IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                    &
     &          ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
              my_count=0.0_r8
              my_avg=0.0_r8
              my_sum=0.0_r8
              DO Jadd=-half,half
                DO Iadd=-half,half
#  ifdef MASKING
                  my_sum=my_sum+                                        &
     &                   F(i+Iadd,j+Jadd,k)*Fmsk(i+Iadd,j+Jadd)
                  my_count=my_count+MIN(1.0_r8,Fmsk(i+Iadd,j+Jadd))
#  else
                  my_sum=my_sum+                                        &
     &                   F(i+Iadd,j+Jadd,k)
                  my_count=my_count+1.0_r8
#  endif
                END DO
              END DO
              IF (my_count.gt.0.0_r8) my_avg=my_sum/my_count
#  ifdef MASKING
              my_avg=my_avg*Cmsk(Ic,Jc)
#  endif
              C(Ic,Jc,k)=my_avg
            END IF
          END DO
        END DO
      END IF

      RETURN
      END SUBROUTINE fine2coarse3d
!
#  ifdef DISTRIBUTE
      SUBROUTINE fine2coarse3d_batch2 (ng, dg, model, tile,             &
     &                          Rscale, cr, Npoints,                    &
     &                          LBiF, UBiF, LBjF, UBjF, LBkF, UBkF,     &
     &                          LBiC, UBiC, LBjC, UBjC, LBkC, UBkC,     &
#   ifdef MASKING
     &                          Amsk, Cmsk,                             &
#   endif
     &                          A1, A2, C1, C2)
!
!=======================================================================
!  v25: center-owner simple average for TWO r3d tracers with a single  !
!  mp_assemble (Npack = 2*Npoints*Nlev). Same per-point FP as two      !
!  separate fine2coarse3d calls; only communication is batched.        !
!=======================================================================
!
      USE mod_param
      USE mod_nesting
      USE mod_scalars
      USE distribute_mod, ONLY : mp_assemble
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, dg, model, tile
      integer, intent(in) :: cr, Rscale, Npoints
      integer, intent(in) :: LBiF, UBiF, LBjF, UBjF, LBkF, UBkF
      integer, intent(in) :: LBiC, UBiC, LBjC, UBjC, LBkC, UBkC
!
#   ifdef ASSUMED_SHAPE
#    ifdef MASKING
      real(r8), intent(in) :: Amsk(LBiF:,LBjF:)
      real(r8), intent(in) :: Cmsk(LBiC:,LBjC:)
#    endif
      real(r8), intent(in) :: A1(LBiF:,LBjF:,LBkF:)
      real(r8), intent(in) :: A2(LBiF:,LBjF:,LBkF:)
      real(r8), intent(inout) :: C1(LBiC:,LBjC:,LBkC:)
      real(r8), intent(inout) :: C2(LBiC:,LBjC:,LBkC:)
#   else
#    ifdef MASKING
      real(r8), intent(in) :: Amsk(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: Cmsk(LBiC:UBiC,LBjC:UBjC)
#    endif
      real(r8), intent(in) :: A1(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(in) :: A2(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(inout) :: C1(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC)
      real(r8), intent(inout) :: C2(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC)
#   endif
!
!  Local variable declarations.
!
      integer :: Iadd, Ic, Jadd, Jc, half, i, j, k, m
      integer :: Imin, Imax, Jmin, Jmax
      integer :: Npack, Nlev, ip, off2
      real(r8), allocatable, save :: Fpack(:)
      integer, save :: FpackLen=0
      real(r8) :: my_avg, my_count, my_sum

#   include "set_bounds.h"
!
      half=(Rscale-1)/2
!
      Imin=BOUNDS(dg)%Istr(tile)
      Imax=BOUNDS(dg)%Iend(tile)
      Jmin=BOUNDS(dg)%Jstr(tile)
      Jmax=BOUNDS(dg)%Jend(tile)
!
      Nlev=UBkC-LBkC+1
      off2=Npoints*Nlev
      Npack=2*off2
      IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
        IF (allocated(Fpack)) THEN
          deallocate (Fpack)
        END IF
        allocate ( Fpack(MAX(Npack,1)) )
        FpackLen=MAX(Npack,1)
      END IF
      Fpack(1:Npack)=0.0_r8
!
!  Tracer 1.
!
      DO k=LBkC,UBkC
        DO m=1,Npoints
          i=Rcontact(cr)%Idg(m)
          j=Rcontact(cr)%Jdg(m)
          IF (((Imin.le.i).and.(i.le.Imax)).and.                        &
     &        ((Jmin.le.j).and.(j.le.Jmax))) THEN
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#   ifdef MASKING
                my_sum=my_sum+                                          &
     &                 A1(i+Iadd,j+Jadd,k)*Amsk(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,Amsk(i+Iadd,j+Jadd))
#   else
                my_sum=my_sum+A1(i+Iadd,j+Jadd,k)
                my_count=my_count+1.0_r8
#   endif
              END DO
            END DO
            ip=(k-LBkC)*Npoints+m
            IF (my_count.gt.0.0_r8) Fpack(ip)=my_sum/my_count
          END IF
        END DO
      END DO
!
!  Tracer 2.
!
      DO k=LBkC,UBkC
        DO m=1,Npoints
          i=Rcontact(cr)%Idg(m)
          j=Rcontact(cr)%Jdg(m)
          IF (((Imin.le.i).and.(i.le.Imax)).and.                        &
     &        ((Jmin.le.j).and.(j.le.Jmax))) THEN
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#   ifdef MASKING
                my_sum=my_sum+                                          &
     &                 A2(i+Iadd,j+Jadd,k)*Amsk(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,Amsk(i+Iadd,j+Jadd))
#   else
                my_sum=my_sum+A2(i+Iadd,j+Jadd,k)
                my_count=my_count+1.0_r8
#   endif
              END DO
            END DO
            ip=off2+(k-LBkC)*Npoints+m
            IF (my_count.gt.0.0_r8) Fpack(ip)=my_sum/my_count
          END IF
        END DO
      END DO
!
      CALL mp_assemble (dg, model, Npack, 0.0_r8, Fpack(1:Npack))
      IF (exit_flag.ne.NoError) RETURN
!
!  Write back tracer 1.
!
      DO k=LBkC,UBkC
        DO m=1,Npoints
          Ic=Rcontact(cr)%Irg(m)
          Jc=Rcontact(cr)%Jrg(m)
          IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                      &
     &        ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
            ip=(k-LBkC)*Npoints+m
            my_avg=Fpack(ip)
#   ifdef MASKING
            my_avg=my_avg*Cmsk(Ic,Jc)
#   endif
            C1(Ic,Jc,k)=my_avg
          END IF
        END DO
      END DO
!
!  Write back tracer 2.
!
      DO k=LBkC,UBkC
        DO m=1,Npoints
          Ic=Rcontact(cr)%Irg(m)
          Jc=Rcontact(cr)%Jrg(m)
          IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.                      &
     &        ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
            ip=off2+(k-LBkC)*Npoints+m
            my_avg=Fpack(ip)
#   ifdef MASKING
            my_avg=my_avg*Cmsk(Ic,Jc)
#   endif
            C2(Ic,Jc,k)=my_avg
          END IF
        END DO
      END DO

      RETURN
      END SUBROUTINE fine2coarse3d_batch2
#  endif
!
# endif
!
      SUBROUTINE get_contact2d (dg, model, tile,                        &
     &                          gtype, svname,                          &
     &                          cr, Npoints, contact,                   &
     &                          LBi, UBi, LBj, UBj,                     &
     &                          Ad, Ac, Lassemble)
!
!=======================================================================
!                                                                      !
!  This routine gets the donor grid data (Ac) necessary  to process    !
!  the contact points for a 2D state variable (Ad). It extracts the    !
!  donor cell points containing each contact point, Ac(1:4,:).         !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     dg         Donor grid number (integer)                           !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     LBi        Donor grid, I-dimension Lower bound (integer)         !
!     UBi        Donor grid, I-dimension Upper bound (integer)         !
!     LBj        Donor grid, J-dimension Lower bound (integer)         !
!     UBj        Donor grid, J-dimension Upper bound (integer)         !
!     Ad         Donor grid data (2D array)                            !
!     Lassemble  Optional: if .FALSE., skip mp_assemble (caller packs) !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     Ac         2D state variable contact point data                  !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: dg, model, tile
      integer, intent(in) :: gtype, cr, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ad(LBi:,LBj:)
      real(r8), intent(inout) :: Ac(:,:)
# else
      real(r8), intent(in) :: Ad(LBi:UBi,LBj:UBj)
      real(r8), intent(inout) :: Ac(Npoints,4)
# endif
      logical, intent(in), optional :: Lassemble
!
!  Local variable declarations.
!
      integer :: i, ip1, j, jp1, m
      integer :: Imin, Imax, Jmin, Jmax
      integer :: Istr, Iend, Jstr, Jend
# ifdef DISTRIBUTE
      integer :: Npts
      logical :: DoAssemble
# endif

      real(r8), parameter :: Aspv = 0.0_r8
!
!-----------------------------------------------------------------------
!  Initialize.
!-----------------------------------------------------------------------

# ifdef DISTRIBUTE
!
!  Initialize contact points array to special value to facilite
!  distribute-memory data collection from all nodes.
!
      DoAssemble=.TRUE.
      IF (PRESENT(Lassemble)) THEN
        DoAssemble=Lassemble
      END IF
      Npts=4*Npoints
      DO m=1,Npoints
        Ac(1,m)=Aspv
        Ac(2,m)=Aspv
        Ac(3,m)=Aspv
        Ac(4,m)=Aspv
      END DO
# endif
!
!  Set starting and ending tile indices for the donor grids.
!
      SELECT CASE (gtype)
        CASE (r2dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full RHO-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
        CASE (u2dvar)
          Imin=BOUNDS(dg) % IstrP(-1)    ! full U-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrP(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
        CASE (v2dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full V-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrP(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrP(tile)
          Jend=BOUNDS(dg) % JendT(tile)
      END SELECT
!
!-----------------------------------------------------------------------
!  Extract donor grid data at contact points.
!-----------------------------------------------------------------------
!
!  Notice that the indices i+1 and j+1 are bounded the maximum values
!  of the grid. This implies that contact point lies on the grid
!  boundary.
!
      DO m=1,Npoints
        i=contact(cr)%Idg(m)
        j=contact(cr)%Jdg(m)
        ip1=MIN(i+1,Imax)
        jp1=MIN(j+1,Jmax)
        IF (((Istr.le.i).and.(i.le.Iend)).and.                          &
     &      ((Jstr.le.j).and.(j.le.Jend))) THEN
          Ac(1,m)=Ad(i  ,j  )
          Ac(2,m)=Ad(ip1,j  )
          Ac(3,m)=Ad(ip1,jp1)
          Ac(4,m)=Ad(i  ,jp1)
        END IF
      END DO

# ifdef DISTRIBUTE
!
!  Gather and broadcast data from all nodes (unless caller batches).
!
      IF (DoAssemble) THEN
        CALL mp_assemble (dg, model, Npts, Aspv, Ac)
      END IF
# endif

      RETURN
      END SUBROUTINE get_contact2d

# ifdef SOLVE3D
!
      SUBROUTINE get_contact3d (dg, model, tile,                        &
     &                          gtype, svname,                          &
     &                          cr, Npoints, contact,                   &
     &                          LBi, UBi, LBj, UBj, LBk, UBk,           &
     &                          Ad, Ac, Lassemble)
!
!=======================================================================
!                                                                      !
!  This routine gets the donor grid data (Ac) necessary  to process    !
!  the contact points for a 3D state variable (Ad). It extracts the    !
!  donor cell points containing each contact point, Ac(1:4,k,:).       !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     dg         Donor grid number (integer)                           !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     LBi        Donor grid, I-dimension Lower bound (integer)         !
!     UBi        Donor grid, I-dimension Upper bound (integer)         !
!     LBj        Donor grid, J-dimension Lower bound (integer)         !
!     UBj        Donor grid, J-dimension Upper bound (integer)         !
!     Ad         Donor grid data (3D array)                            !
!     Lassemble  Optional: if .FALSE., skip mp_assemble (caller packs) !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     Ac         3D state variable contact point data                  !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting

#  ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: dg, model, tile
      integer, intent(in) :: gtype, cr, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj, LBk, UBk
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
#  ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ad(LBi:,LBj:,LBk:)
      real(r8), intent(inout) :: Ac(:,LBk:,:)
#  else
      real(r8), intent(in) :: Ad(LBi:UBi,LBj:UBj,LBk:UBk)
      real(r8), intent(inout) :: Ac(4,LBk:UBk,Npoints)
#  endif
      logical, intent(in), optional :: Lassemble
!
!  Local variable declarations.
!
      integer :: i, ip1, j, jp1, k, m
      integer :: Imin, Imax, Jmin, Jmax
      integer :: Istr, Iend, Jstr, Jend
#  ifdef DISTRIBUTE
      integer :: Npts
      logical :: DoAssemble
#  endif

      real(r8), parameter :: Aspv = 0.0_r8
!
!-----------------------------------------------------------------------
!  Initialize.
!-----------------------------------------------------------------------

#  ifdef DISTRIBUTE
!
!  Initialize contact points array to special value to facilite
!  distribute-memory data collection from all nodes.
!
      DoAssemble=.TRUE.
      IF (PRESENT(Lassemble)) THEN
        DoAssemble=Lassemble
      END IF
      Npts=4*(UBk-LBk+1)*Npoints
      DO k=LBk,UBk
        DO m=1,Npoints
          Ac(1,k,m)=Aspv
          Ac(2,k,m)=Aspv
          Ac(3,k,m)=Aspv
          Ac(4,k,m)=Aspv
        END DO
      END DO
#  endif
!
!  Set starting and ending tile indices for the donor grid.
!
      SELECT CASE (gtype)
        CASE (r3dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full RHO-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
        CASE (u3dvar)
          Imin=BOUNDS(dg) % IstrP(-1)    ! full U-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrP(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
        CASE (v3dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full V-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrP(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrP(tile)
          Jend=BOUNDS(dg) % JendT(tile)
      END SELECT
!
!-----------------------------------------------------------------------
!  Extract donor grid data at contact points.
!-----------------------------------------------------------------------
!
!  Notice that the indices i+1 and j+1 are bounded the maximum values
!  of the grid. This implies that contact point lies on the grid
!  boundary.
!
      DO k=LBk,UBk
        DO m=1,Npoints
          i=contact(cr)%Idg(m)
          j=contact(cr)%Jdg(m)
          ip1=MIN(i+1,Imax)
          jp1=MIN(j+1,Jmax)
          IF (((Istr.le.i).and.(i.le.Iend)).and.                        &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            Ac(1,k,m)=Ad(i  ,j  ,k)
            Ac(2,k,m)=Ad(ip1,j  ,k)
            Ac(3,k,m)=Ad(ip1,jp1,k)
            Ac(4,k,m)=Ad(i  ,jp1,k)
          END IF
        END DO
      END DO

#  ifdef DISTRIBUTE
!
!  Gather and broadcast data from all nodes (unless caller batches).
!
      IF (DoAssemble) THEN
        CALL mp_assemble (dg, model, Npts, Aspv, Ac(:,LBk:,:))
      END IF
#  endif

      RETURN
      END SUBROUTINE get_contact3d
# endif
!
      SUBROUTINE get_persisted2d (dg, rg, model, tile,                  &
     &                            gtype, svname,                        &
     &                            cr, Npoints, contact,                 &
     &                            LBi, UBi, LBj, UBj,                   &
     &                            Ad, Ac, Lassemble)
!
!=======================================================================
!                                                                      !
!  This routine gets the donor grid data (Ac) necessary  to process    !
!  the contact points for a 2D flux variable (Ad). It extracts the     !
!  donor cell points containing each contact point, Ac(1:4,:).         !
!                                                                      !
!  This routine is different that 'get_contact2d'.  It is used in      !
!  refinement to impose the appropriate coarser grid flux to insure    !
!  volume and mass conservation.  The value of the coarse grid cell    !
!  is presisted over the refined grid points along its physical        !
!  boundary.  This will facilitate that the sum of all the refined     !
!  grid point is the same as that of the coarse grid containing such   !
!  points.  The spatial interpolation as set in 'get_contact2d' will   !
!  not conserve volume and mass.                                       !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     dg         Donor grid number (integer)                           !
!     rg         Receiver grid number (integer)                        !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     LBi        Donor grid, I-dimension Lower bound (integer)         !
!     UBi        Donor grid, I-dimension Upper bound (integer)         !
!     LBj        Donor grid, J-dimension Lower bound (integer)         !
!     UBj        Donor grid, J-dimension Upper bound (integer)         !
!     Ad         Donor grid data (2D array)                            !
!     Lassemble  Optional: if .FALSE., skip mp_assemble (caller packs) !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     Ac         2D flux variable contact point data                   !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
      USE mod_scalars

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
# endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: dg, rg, model, tile
      integer, intent(in) :: gtype, cr, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ad(LBi:,LBj:)
      real(r8), intent(inout) :: Ac(:,:)
# else
      real(r8), intent(in) :: Ad(LBi:UBi,LBj:UBj)
      real(r8), intent(inout) :: Ac(Npoints,4)
# endif
      logical, intent(in), optional :: Lassemble
!
!  Local variable declarations.
!
      integer :: Idg, Ip1, Irg, Jdg, Jp1, Jrg
      integer :: Imin, Imax, Jmin, Jmax
      integer :: Istr, Iend, Jstr, Jend
      integer :: i, i_add, j, j_add, m, m_add
# ifdef DISTRIBUTE
      integer :: Npts
      logical :: DoAssemble
# endif

      real(r8), parameter :: Aspv = 0.0_r8
      real(r8):: Rscale
!
!-----------------------------------------------------------------------
!  Initialize.
!-----------------------------------------------------------------------

# ifdef DISTRIBUTE
!
!  Initialize contact points array to special value to facilite
!  distribute-memory data collection from all nodes.
!
      DoAssemble=.TRUE.
      IF (PRESENT(Lassemble)) THEN
        DoAssemble=Lassemble
      END IF
      Npts=4*Npoints
      DO m=1,Npoints
        Ac(1,m)=Aspv
        Ac(2,m)=Aspv
        Ac(3,m)=Aspv
        Ac(4,m)=Aspv
      END DO
# endif
!
!  Set starting and ending tile indices for the donor grids.
!
      SELECT CASE (gtype)
        CASE (r2dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full RHO-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
!
          m_add=NstrR(cr)-1
        CASE (u2dvar)
          Imin=BOUNDS(dg) % IstrP(-1)    ! full U-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrT(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrP(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrT(tile)
          Jend=BOUNDS(dg) % JendT(tile)
!
          m_add=NstrU(cr)-1
        CASE (v2dvar)
          Imin=BOUNDS(dg) % IstrT(-1)    ! full V-grid range
          Imax=BOUNDS(dg) % IendT(-1)
          Jmin=BOUNDS(dg) % JstrP(-1)
          Jmax=BOUNDS(dg) % JendT(-1)
!
          Istr=BOUNDS(dg) % IstrT(tile)  ! domain partition range
          Iend=BOUNDS(dg) % IendT(tile)
          Jstr=BOUNDS(dg) % JstrP(tile)
          Jend=BOUNDS(dg) % JendT(tile)
!
          m_add=NstrV(cr)-1
      END SELECT
!
!-----------------------------------------------------------------------
!  Extract donor grid data at contact points.
!-----------------------------------------------------------------------
!
!  Notice that the indices i+1 and j+1 are bounded the maximum values
!  of the grid. This implies that contact point lies on the grid
!  boundary.
!
      Rscale=1.0_r8/REAL(RefineScale(rg))
      DO m=1,Npoints
        Idg=contact(cr)%Idg(m)
        Jdg=contact(cr)%Jdg(m)
        Irg=contact(cr)%Irg(m)
        Jrg=contact(cr)%Jrg(m)
        Ip1=MIN(Idg+1,Imax)
        Jp1=MIN(Jdg+1,Jmax)
        IF (((Istr.le.Idg).and.(Idg.le.Iend)).and.                      &
     &      ((Jstr.le.Jdg).and.(Jdg.le.Jend))) THEN
          IF (on_boundary(m+m_add).gt.0) THEN
            IF ((on_boundary(m+m_add).eq.1).or.                         &
     &          (on_boundary(m+m_add).eq.3)) THEN       ! western and
              j_add=INT(REAL(Jrg-1,r8)*Rscale)          ! eastern edges
              j=J_bottom(rg)+j_add
              Ac(1,m)=Ad(Idg,j)
              Ac(2,m)=Ad(Idg,j)
              Ac(3,m)=Ad(Idg,j)
              Ac(4,m)=Ad(Idg,j)
            ELSE IF ((on_boundary(m+m_add).eq.2).or.                    &
     &               (on_boundary(m+m_add).eq.4)) THEN  ! southern and
              i_add=INT(REAL(Irg-1,r8)*Rscale)          ! northern edges
              i=I_left(rg)+i_add
              Ac(1,m)=Ad(i,Jdg)
              Ac(2,m)=Ad(i,Jdg)
              Ac(3,m)=Ad(i,Jdg)
              Ac(4,m)=Ad(i,Jdg)
            END IF
          ELSE
            Ac(1,m)=Ad(Idg,Jdg)               ! contact point is not at
            Ac(2,m)=Ad(Ip1,Jdg)               ! physical boundary, just
            Ac(3,m)=Ad(Ip1,Jp1)               ! set values for spatial
            Ac(4,m)=Ad(Idg,Jp1)               ! interpolation (not used)
          END IF
        END IF
      END DO

# ifdef DISTRIBUTE
!
!  Gather and broadcast data from all nodes (unless caller batches).
!
      IF (DoAssemble) THEN
        CALL mp_assemble (dg, model, Npts, Aspv, Ac)
        IF (exit_flag.ne.NoError) RETURN
      END IF
# endif

      RETURN
      END SUBROUTINE get_persisted2d
!
      SUBROUTINE put_contact2d (rg, model, tile,                        &
     &                          gtype, svname,                          &
     &                          cr, Npoints, contact,                   &
     &                          LBi, UBi, LBj, UBj,                     &
# ifdef MASKING
     &                          Amask,                                  &
# endif
     &                          Ac, Ar)
!
!=======================================================================
!                                                                      !
!  This routine uses extracted donor grid data (Ac) to spatially       !
!  interpolate a 2D state variable  at the receiver grid contact       !
!  points.  If the donor and receiver grids are coincident,  the       !
!  Lweight(1,:) is unity and Lweight(2:4,:) are zero.                  !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     rg         Receiver grid number (integer)                        !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     LBi        Receiver grid, I-dimension Lower bound (integer)      !
!     UBi        Receiver grid, I-dimension Upper bound (integer)      !
!     LBj        Receiver grid, J-dimension Lower bound (integer)      !
!     UBj        Receiver grid, J-dimension Upper bound (integer)      !
# ifdef MASKING
!     Amask      Receiver grid land/sea masking                        !
# endif
!     Ac         Contact point data extracted from donor grid          !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     Ar         Updated receiver grid 2D state array                  !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
!
!  Imported variable declarations.
!
      integer, intent(in) :: rg, model, tile
      integer, intent(in) :: gtype, cr, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
# ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ac(:,:)
#  ifdef MASKING
      real(r8), intent(in) :: Amask(LBi:,LBj:)
#  endif
      real(r8), intent(inout) :: Ar(LBi:,LBj:)
# else
      real(r8), intent(in) :: Ac(4,Npoints)
#  ifdef MASKING
      real(r8), intent(in) :: Amask(LBi:UBi,LBj:UBj)
#  endif
      real(r8), intent(inout) :: Ar(LBi:UBi,LBj:UBj)
# endif
!
!  Local variable declarations.
!
      integer :: i, j, m
      integer :: Istr, Iend, Jstr, Jend
!
!-----------------------------------------------------------------------
!  Interpolate 2D data from donor grid to receiver grid contact points.
!-----------------------------------------------------------------------
!
!  Set starting and ending tile indices for the receiver grid.
!
      SELECT CASE (gtype)
        CASE (r2dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
        CASE (u2dvar)
          Istr=BOUNDS(rg) % IstrP(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
        CASE (v2dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrP(tile)
          Jend=BOUNDS(rg) % JendT(tile)
      END SELECT
!
!  Interpolate.
!
      DO m=1,Npoints
        i=contact(cr)%Irg(m)
        j=contact(cr)%Jrg(m)
        IF (((Istr.le.i).and.(i.le.Iend)).and.                          &
     &      ((Jstr.le.j).and.(j.le.Jend))) THEN
          Ar(i,j)=contact(cr)%Lweight(1,m)*Ac(1,m)+                     &
     &            contact(cr)%Lweight(2,m)*Ac(2,m)+                     &
     &            contact(cr)%Lweight(3,m)*Ac(3,m)+                     &
     &            contact(cr)%Lweight(4,m)*Ac(4,m)
# ifdef MASKING
          Ar(i,j)=Ar(i,j)*Amask(i,j)
# endif
        END IF
      END DO

      RETURN
      END SUBROUTINE put_contact2d

# ifdef SOLVE3D
!
      SUBROUTINE put_contact3d (rg, model, tile,                        &
     &                          gtype, svname,                          &
     &                          cr, Npoints, contact,                   &
     &                          LBi, UBi, LBj, UBj, LBk, UBk,           &
#  ifdef MASKING
     &                          Amask,                                  &
#  endif
     &                          Ac, Ar)
!
!=======================================================================
!                                                                      !
!  This routine uses extracted donor grid data (Ac) to spatially       !
!  interpolate a 3D state variable  at the receiver grid contact       !
!  points.  If the donor and receiver grids  are concident,  the       !
!  Lweight(1,:) is unity and Lweight(2:4,:) are zero.                  !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     rg         Receiver grid number (integer)                        !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     gtype      C-grid variable type (integer)                        !
!     svname     State variable name (string)                          !
!     cr         Contact region number to process (integer)            !
!     Npoints    Number of points in the contact region (integer)      !
!     contact    Contact region information variables (T_NGC structure)!
!     LBi        Receiver grid, I-dimension Lower bound (integer)      !
!     UBi        Receiver grid, I-dimension Upper bound (integer)      !
!     LBj        Receiver grid, J-dimension Lower bound (integer)      !
!     UBj        Receiver grid, J-dimension Upper bound (integer)      !
!     LBk        Receiver grid, K-dimension Lower bound (integer)      !
!     UBk        Receiver grid, K-dimension Upper bound (integer)      !
#  ifdef MASKING
!     Amask      Receiver grid land/sea masking                        !
#  endif
!     Ac         Contact point data extracted from donor grid          !
!                                                                      !
!  On Output:                                                          !
!                                                                      !
!     Ar         Updated receiver grid 3D state array                  !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
!
!  Imported variable declarations.
!
      integer, intent(in) :: rg, model, tile
      integer, intent(in) :: gtype, cr, Npoints
      integer, intent(in) :: LBi, UBi, LBj, UBj, LBk, UBk
!
      character(len=*), intent(in) :: svname
!
      TYPE (T_NGC), intent(in) :: contact(:)
!
#  ifdef ASSUMED_SHAPE
      real(r8), intent(in) :: Ac(:,:,:)
#   ifdef MASKING
      real(r8), intent(in) :: Amask(LBi:,LBj:)
#   endif
      real(r8), intent(inout) :: Ar(LBi:,LBj:,LBk:)
#  else
      real(r8), intent(in) :: Ac(Npoints,LBk:UBk,4)
#   ifdef MASKING
      real(r8), intent(in) :: Amask(LBi:UBi,LBj:UBj)
#   endif
      real(r8), intent(inout) :: Ar(LBi:UBi,LBj:UBj,LBk:UBk)
#  endif
!
!  Local variable declarations.
!
      integer :: i, j, k, kdg, kdgm1, m
      integer :: Istr, Iend, Jstr, Jend, Kmin

      real(r8), dimension(8) :: cff
!
!-----------------------------------------------------------------------
!  Interpolate 3D data from donor grid to receiver grid contact points.
!-----------------------------------------------------------------------
!
!  Set starting and ending tile indices for the receiver grid.
!
      SELECT CASE (gtype)
        CASE (r3dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
          Kmin=1
        CASE (u3dvar)
          Istr=BOUNDS(rg) % IstrP(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
          Kmin=1
        CASE (v3dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrP(tile)
          Jend=BOUNDS(rg) % JendT(tile)
          Kmin=1
        CASE (w3dvar)
          Istr=BOUNDS(rg) % IstrT(tile)
          Iend=BOUNDS(rg) % IendT(tile)
          Jstr=BOUNDS(rg) % JstrT(tile)
          Jend=BOUNDS(rg) % JendT(tile)
          Kmin=0
      END SELECT
!
!  Interpolate.
!
      DO k=LBk,UBk
        DO m=1,Npoints
          i=contact(cr)%Irg(m)
          j=contact(cr)%Jrg(m)
          kdg=contact(cr)%Kdg(k,m)
          kdgm1=MAX(kdg-1,Kmin)
          IF (((Istr.le.i).and.(i.le.Iend)).and.                        &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            cff(1)=contact(cr)%Lweight(1,m)*contact(cr)%Vweight(1,k,m)
            cff(2)=contact(cr)%Lweight(2,m)*contact(cr)%Vweight(1,k,m)
            cff(3)=contact(cr)%Lweight(3,m)*contact(cr)%Vweight(1,k,m)
            cff(4)=contact(cr)%Lweight(4,m)*contact(cr)%Vweight(1,k,m)
            cff(5)=contact(cr)%Lweight(1,m)*contact(cr)%Vweight(2,k,m)
            cff(6)=contact(cr)%Lweight(2,m)*contact(cr)%Vweight(2,k,m)
            cff(7)=contact(cr)%Lweight(3,m)*contact(cr)%Vweight(2,k,m)
            cff(8)=contact(cr)%Lweight(4,m)*contact(cr)%Vweight(2,k,m)
            Ar(i,j,k)=cff(1)*Ac(1,kdgm1,m)+                             &
     &                cff(2)*Ac(2,kdgm1,m)+                             &
     &                cff(3)*Ac(3,kdgm1,m)+                             &
     &                cff(4)*Ac(4,kdgm1,m)+                             &
     &                cff(5)*Ac(1,kdg  ,m)+                             &
     &                cff(6)*Ac(2,kdg  ,m)+                             &
     &                cff(7)*Ac(3,kdg  ,m)+                             &
     &                cff(8)*Ac(4,kdg  ,m)
#  ifdef MASKING
            Ar(i,j,k)=Ar(i,j,k)*Amask(i,j)
#  endif
          END IF
        END DO
      END DO

      RETURN
      END SUBROUTINE put_contact3d
# endif
!
      SUBROUTINE put_refine2d (ng, dg, cr, model, tile, LputFsur,       &
     &                         LBi, UBi, LBj, UBj)
!
!=======================================================================
!                                                                      !
!  This routine interpolates (space, time) refinement grid 2D state    !
!  variables contact points using data from the donor grid.  Notice    !
!  that because of shared-memory parallelism,  the  free-surface is    !
!  processed first and in a different parallel region.                 !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement (receiver) grid number (integer)           !
!     dg         Donor grid number (integer)                           !
!     cr         Contact region number to process (integer)            !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     LputFsur   Switch to process or not free-surface (logical)       !
!     LBi        Receiver grid, I-dimension Lower bound (integer)      !
!     UBi        Receiver grid, I-dimension Upper bound (integer)      !
!     LBj        Receiver grid, J-dimension Lower bound (integer)      !
!     UBj        Receiver grid, J-dimension Upper bound (integer)      !
!                                                                      !
!  On Output:    OCEAN(ng) structure                                   !
!                                                                      !
!     zeta       Updated free-surface                                  !
!     ubar       Updated 2D momentum in the XI-direction               !
!     vbar       Updated 2D momentum in the ETA-direction              !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_coupling
      USE mod_grid
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
      USE mod_iounits

# ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
      USE mp_exchange_mod, ONLY : mp_exchange2d
# endif
!
!  Imported variable declarations.
!
      logical, intent(in) :: LputFsur
      integer, intent(in) :: ng, dg, cr, model, tile
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
!  Local variable declarations.
!
      logical :: Uboundary, Vboundary

# ifdef DISTRIBUTE
      integer :: ILB, IUB, JLB, JUB, NptsSN, NptsWE, Npack, my_tile
# endif
      integer :: NSUB, i, irec, j, m, tnew, told
      integer :: Idg, Jdg

# ifdef DISTRIBUTE
      real(r8), parameter :: spv = 0.0_r8
      real(r8), allocatable :: Fpack(:)
# endif
      real(r8) :: Wnew, Wold
      real(r8) :: cff, cff1, fac
      real(r8) :: my_value

# include "set_bounds.h"
!
!-----------------------------------------------------------------------
!  Interpolate (space, time) refinement grid contact points for 2D state
!  variables from donor grid.
!-----------------------------------------------------------------------

# ifdef DISTRIBUTE
!
!  Set global size of boundary edges.
!
      IF (.not.LputFsur) THEN
        my_tile=-1
        ILB=BOUNDS(ng)%LBi(my_tile)
        IUB=BOUNDS(ng)%UBi(my_tile)
        JLB=BOUNDS(ng)%LBj(my_tile)
        JUB=BOUNDS(ng)%UBj(my_tile)
        NptsWE=JUB-JLB+1
        NptsSN=IUB-ILB+1
!
!  If distributed-memory, initialize arrays used to check mass flux
!  conservation with special value (zero) to facilitate the global
!  reduction when collecting data between all nodes.
!
        BRY_CONTACT(iwest ,cr)%Mflux=spv
        BRY_CONTACT(ieast ,cr)%Mflux=spv
        BRY_CONTACT(isouth,cr)%Mflux=spv
        BRY_CONTACT(inorth,cr)%Mflux=spv
      END IF
# endif
!
!  Set time snapshot indices for the donor grid data.
!
      told=3-RollingIndex(cr)
      tnew=RollingIndex(cr)
!
!  Set time interpolation weights.
!
      Wold=RollingTime(tnew,cr)-time(ng)
      Wnew=time(ng)-RollingTime(told,cr)
      fac=1.0_r8/(Wold+Wnew)
      Wold=fac*Wold
      Wnew=fac*Wnew
!
      IF (((Wold*Wnew).lt.0.0_r8).or.((Wold+Wnew).le.0.0_r8)) THEN
        IF (DOMAIN(ng)%SouthWest_Test(tile)) THEN
          IF (Master) THEN
            WRITE (stdout,10) cr, dg, ng,                               &
     &                        iic(dg), told, tnew,                      &
     &                        iic(ng), Wold, Wnew,                      &
     &                        INT(time(ng)),                            &
     &                        INT(RollingTime(told,cr)),                &
     &                        INT(RollingTime(tnew,cr))
          END IF
          exit_flag=8
        END IF
      END IF
!
!-----------------------------------------------------------------------
!  Process free-surface.
!-----------------------------------------------------------------------
!
      FREE_SURFACE : IF (LputFsur) THEN
        DO m=1,Rcontact(cr)%Npoints
          i=Rcontact(cr)%Irg(m)
          j=Rcontact(cr)%Jrg(m)
          IF (((IstrT.le.i).and.(i.le.IendT)).and.                      &
     &        ((JstrT.le.j).and.(j.le.JendT))) THEN
            my_value=Wold*(Rcontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%zeta(1,m,told)+     &
     &                     Rcontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%zeta(2,m,told)+     &
     &                     Rcontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%zeta(3,m,told)+     &
     &                     Rcontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%zeta(4,m,told))+    &
     &               Wnew*(Rcontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%zeta(1,m,tnew)+     &
     &                     Rcontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%zeta(2,m,tnew)+     &
     &                     Rcontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%zeta(3,m,tnew)+     &
     &                     Rcontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%zeta(4,m,tnew))
# ifdef MASKING
            my_value=my_value*GRID(ng)%rmask(i,j)
# endif
# ifdef WET_DRY
            IF (my_value.le.(Dcrit(ng)-GRID(ng)%h(i,j))) THEN
              my_value=Dcrit(ng)-GRID(ng)%h(i,j)
            END IF
# endif
            OCEAN(ng)%zeta(i,j,1)=my_value
            OCEAN(ng)%zeta(i,j,2)=my_value
            OCEAN(ng)%zeta(i,j,3)=my_value
# ifdef SOLVE3D
            COUPLING(ng)%Zt_avg1(i,j)=my_value
# endif
          END IF
        END DO

      ELSE
!
!-----------------------------------------------------------------------
!  Process 2D momentum.
!-----------------------------------------------------------------------
!
!  2D momentum in the XI-direction.
# ifdef SOLVE3D
!
!  Notice that contact points at the domain western and eastern
!  boundaries are avoided for indx1(ng) time record. They are be
!  assigned in the mass flux computations below. This exception is
!  done for adjoint correctness.
# endif
!
        DO m=1,Ucontact(cr)%Npoints
          i=Ucontact(cr)%Irg(m)
          j=Ucontact(cr)%Jrg(m)
          IF (((IstrP.le.i).and.(i.le.IendT)).and.                      &
     &        ((JstrT.le.j).and.(j.le.JendT))) THEN
            my_value=Wold*(Ucontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%ubar(1,m,told)+     &
     &                     Ucontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%ubar(2,m,told)+     &
     &                     Ucontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%ubar(3,m,told)+     &
     &                     Ucontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%ubar(4,m,told))+    &
     &               Wnew*(Ucontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%ubar(1,m,tnew)+     &
     &                     Ucontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%ubar(2,m,tnew)+     &
     &                     Ucontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%ubar(3,m,tnew)+     &
     &                     Ucontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%ubar(4,m,tnew))
# ifdef MASKING
            my_value=my_value*GRID(ng)%umask(i,j)
# endif
# ifdef WET_DRY
            my_value=my_value*GRID(ng)%umask_wet(i,j)
# endif
            DO irec=1,3
# ifdef SOLVE3D
              Uboundary=(m.eq.BRY_CONTACT(iwest,cr)%C2Bindex(j)).or.    &
     &                  (m.eq.BRY_CONTACT(ieast,cr)%C2Bindex(j))
              IF(.not.(Uboundary.and.(irec.eq.indx1(ng)))) THEN
                OCEAN(ng)%ubar(i,j,irec)=my_value
!!            ELSE                                   ! for debugging
!!              OCEAN(ng)%ubar(i,j,irec)=0.0_r8      ! purposes
              END IF
# else
              OCEAN(ng)%ubar(i,j,irec)=my_value
# endif
            END DO
          END IF
        END DO
!
!  2D momentum in the ETA-direction.
# ifdef SOLVE3D
!
!  Notice that contact points at the domain southern and northern
!  boundaries are avoided for indx1(ng) time record. They are be
!  assigned in the mass flux computations below. This exception is
!  done for adjoint correctness.
# endif
!
        DO m=1,Vcontact(cr)%Npoints
          i=Vcontact(cr)%Irg(m)
          j=Vcontact(cr)%Jrg(m)
          IF (((IstrT.le.i).and.(i.le.IendT)).and.                      &
     &        ((JstrP.le.j).and.(j.le.JendT))) THEN
            my_value=Wold*(Vcontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%vbar(1,m,told)+     &
     &                     Vcontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%vbar(2,m,told)+     &
     &                     Vcontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%vbar(3,m,told)+     &
     &                     Vcontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%vbar(4,m,told))+    &
     &               Wnew*(Vcontact(cr)%Lweight(1,m)*                   &
     &                                  REFINED(cr)%vbar(1,m,tnew)+     &
     &                     Vcontact(cr)%Lweight(2,m)*                   &
     &                                  REFINED(cr)%vbar(2,m,tnew)+     &
     &                     Vcontact(cr)%Lweight(3,m)*                   &
     &                                  REFINED(cr)%vbar(3,m,tnew)+     &
     &                     Vcontact(cr)%Lweight(4,m)*                   &
     &                                  REFINED(cr)%vbar(4,m,tnew))
# ifdef MASKING
            my_value=my_value*GRID(ng)%vmask(i,j)
# endif
# ifdef WET_DRY
            my_value=my_value*GRID(ng)%vmask_wet(i,j)
# endif
            DO irec=1,3
# ifdef SOLVE3D
              Vboundary=(m.eq.BRY_CONTACT(isouth,cr)%C2Bindex(i)).or.   &
     &                  (m.eq.BRY_CONTACT(inorth,cr)%C2Bindex(i))
              IF(.not.(Vboundary.and.(irec.eq.indx1(ng)))) THEN
                OCEAN(ng)%vbar(i,j,irec)=my_value
!!            ELSE                                   ! for debugging
!!              OCEAN(ng)%vbar(i,j,irec)=0.0_r8      ! purposes
              END IF
# else
              OCEAN(ng)%vbar(i,j,irec)=my_value
# endif
            END DO
          END IF
        END DO

# ifdef SOLVE3D
!
!-----------------------------------------------------------------------
!  Impose mass flux at the finer grid physical boundaries. This is only
!  done for indx1(ng) time record.
!
!  Western/Eastern boundary:
!
!    ubar(Ibry,:,indx1) = DU_avg2(Ibry,:) * pn(Ibry,:) / D(Ibry,:)
!
!  Southern/Northern boundary:
!
!    vbar(:,Jbry,indx1) = DV_avg2(:,Jbry) * pm(:,Jbry) / D(:,Jbry)
!
!  We use the latest coarse grid mass flux REFINED(cr)%DU_avg(1,:,tnew)
!  with a linear variation (cff1) to ensure that the sum of the refined
!  grid fluxes equals the coarse grid flux.
!-----------------------------------------------------------------------
!
!  Western edge.
!
        IF (DOMAIN(ng)%Western_Edge(tile)) THEN
          DO j=Jstr,Jend
            m=BRY_CONTACT(iwest,cr)%C2Bindex(j)
            Idg=Ucontact(cr)%Idg(m)                 ! for debugging
            Jdg=Ucontact(cr)%Jdg(m)                 ! purposes
            cff=0.5_r8*GRID(ng)%on_u(Istr,j)*                           &
                (GRID(ng)%h(Istr-1,j)+                                  &
     &           OCEAN(ng)%zeta(Istr-1,j,indx1(ng))+                    &
     &           GRID(ng)%h(Istr  ,j)+                                  &
     &           OCEAN(ng)%zeta(Istr  ,j,indx1(ng)))
            cff1=GRID(ng)%on_u(Istr,j)/REFINED(cr)%on_u(m)
#  ifdef TIME_INTERP_FLUX
            my_value=cff1*(Wold*REFINED(cr)%DU_avg2(1,m,told)+          &
     &                     Wnew*REFINED(cr)%DU_avg2(1,m,tnew))/cff
#  else
            my_value=cff1*REFINED(cr)%DU_avg2(1,m,tnew)/cff
#  endif
#  ifdef MASKING
            my_value=my_value*GRID(ng)%umask(Istr,j)
#  endif
#  ifdef WET_DRY
            my_value=my_value*GRID(ng)%umask_wet(Istr,j)
#  endif
            BRY_CONTACT(iwest,cr)%Mflux(j)=cff*my_value
            OCEAN(ng)%ubar(Istr,j,indx1(ng))=my_value
          END DO
        END IF
!
!  Eastern edge.
!
        IF (DOMAIN(ng)%Eastern_Edge(tile)) THEN
          DO j=Jstr,Jend
            m=BRY_CONTACT(ieast,cr)%C2Bindex(j)
            Idg=Ucontact(cr)%Idg(m)                 ! for debugging
            Jdg=Ucontact(cr)%Jdg(m)                 ! purposes
            cff=0.5_r8*GRID(ng)%on_u(Iend+1,j)*                         &
     &          (GRID(ng)%h(Iend+1,j)+                                  &
     &           OCEAN(ng)%zeta(Iend+1,j,indx1(ng))+                    &
     &           GRID(ng)%h(Iend  ,j)+                                  &
     &           OCEAN(ng)%zeta(Iend  ,j,indx1(ng)))
            cff1=GRID(ng)%on_u(Iend+1,j)/REFINED(cr)%on_u(m)
#  ifdef TIME_INTERP_FLUX
            my_value=cff1*(Wold*REFINED(cr)%DU_avg2(1,m,told)+          &
     &                     Wnew*REFINED(cr)%DU_avg2(1,m,tnew))/cff
#  else
            my_value=cff1*REFINED(cr)%DU_avg2(1,m,tnew)/cff
#  endif
#  ifdef MASKING
            my_value=my_value*GRID(ng)%umask(Iend+1,j)
#  endif
#  ifdef WET_DRY
            my_value=my_value*GRID(ng)%umask_wet(Iend+1,j)
#  endif
            BRY_CONTACT(ieast,cr)%Mflux(j)=cff*my_value
            OCEAN(ng)%ubar(Iend+1,j,indx1(ng))=my_value
          END DO
        END IF
!
!  Southern edge.
!
        IF (DOMAIN(ng)%Southern_Edge(tile)) THEN
          DO i=Istr,Iend
            m=BRY_CONTACT(isouth,cr)%C2Bindex(i)
            Idg=Vcontact(cr)%Idg(m)                 ! for debugging
            Jdg=Vcontact(cr)%Jdg(m)                 ! purposes
            cff=0.5_r8*GRID(ng)%om_v(i,Jstr)*                           &
     &          (GRID(ng)%h(i,Jstr-1)+                                  &
     &           OCEAN(ng)%zeta(i,Jstr-1,indx1(ng))+                    &
     &           GRID(ng)%h(i,Jstr  )+                                  &
     &           OCEAN(ng)%zeta(i,Jstr  ,indx1(ng)))
            cff1=GRID(ng)%om_v(i,Jstr)/REFINED(cr)%om_v(m)
#  ifdef TIME_INTERP_FLUX
            my_value=cff1*(Wold*REFINED(cr)%DV_avg2(1,m,told)+          &
     &                     Wnew*REFINED(cr)%DV_avg2(1,m,tnew))/cff
#  else
            my_value=cff1*REFINED(cr)%DV_avg2(1,m,tnew)/cff
#  endif
#  ifdef MASKING
            my_value=my_value*GRID(ng)%vmask(i,Jstr)
#  endif
#  ifdef WET_DRY
            my_value=my_value*GRID(ng)%vmask_wet(i,Jstr)
#  endif
            BRY_CONTACT(isouth,cr)%Mflux(i)=cff*my_value
            OCEAN(ng)%vbar(i,Jstr,indx1(ng))=my_value
          END DO
        END IF
!
!  Northern edge.
!
        IF (DOMAIN(ng)%Northern_Edge(tile)) THEN
          DO i=Istr,Iend
            m=BRY_CONTACT(inorth,cr)%C2Bindex(i)
            Idg=Vcontact(cr)%Idg(m)                 ! for debugging
            Jdg=Vcontact(cr)%Jdg(m)                 ! purposes
            cff=0.5_r8*GRID(ng)%om_v(i,Jend+1)*                         &
     &          (GRID(ng)%h(i,Jend+1)+                                  &
     &           OCEAN(ng)%zeta(i,Jend+1,indx1(ng))+                    &
     &           GRID(ng)%h(i,Jend  )+                                  &
     &           OCEAN(ng)%zeta(i,Jend  ,indx1(ng)))
            cff1=GRID(ng)%om_v(i,Jend+1)/REFINED(cr)%om_v(m)
#  ifdef TIME_INTERP_FLUX
            my_value=cff1*(Wold*REFINED(cr)%DV_avg2(1,m,told)+          &
     &                     Wnew*REFINED(cr)%DV_avg2(1,m,tnew))/cff
#  else
            my_value=cff1*REFINED(cr)%DV_avg2(1,m,tnew)/cff
#  endif
#  ifdef MASKING
            my_value=my_value*GRID(ng)%vmask(i,Jend+1)
#  endif
#  ifdef WET_DRY
            my_value=my_value*GRID(ng)%vmask_wet(i,Jend+1)
#  endif
            BRY_CONTACT(inorth,cr)%Mflux(i)=cff*my_value
            OCEAN(ng)%vbar(i,Jend+1,indx1(ng))=my_value
          END DO
        END IF
# endif
      END IF FREE_SURFACE

# ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  Exchange tile information.
!-----------------------------------------------------------------------
!
!  Free-surface.
!
      IF (LputFsur) THEN
        CALL mp_exchange2d (ng, tile, model,                            &
#  ifdef SOLVE3D
     &                      4,                                          &
#  else
     &                      3,                                          &
#  endif
     &                      LBi, UBi, LBj, UBj,                         &
     &                      NghostPoints,                               &
     &                      EWperiodic(ng), NSperiodic(ng),             &
#  ifdef SOLVE3D
     &                      COUPLING(ng)%Zt_avg1,                       &
#  endif
     &                      OCEAN(ng)%zeta(:,:,1),                      &
     &                      OCEAN(ng)%zeta(:,:,2),                      &
     &                      OCEAN(ng)%zeta(:,:,3))
!
!  2D momentum.
!
      ELSE
        CALL mp_exchange2d (ng, tile, model, 3,                         &
     &                      LBi, UBi, LBj, UBj,                         &
     &                      NghostPoints,                               &
     &                      EWperiodic(ng), NSperiodic(ng),             &
     &                      OCEAN(ng)%ubar(:,:,1),                      &
     &                      OCEAN(ng)%ubar(:,:,2),                      &
     &                      OCEAN(ng)%ubar(:,:,3))

        CALL mp_exchange2d (ng, tile, model, 3,                         &
     &                      LBi, UBi, LBj, UBj,                         &
     &                      NghostPoints,                               &
     &                      EWperiodic(ng), NSperiodic(ng),             &
     &                      OCEAN(ng)%vbar(:,:,1),                      &
     &                      OCEAN(ng)%vbar(:,:,2),                      &
     &                      OCEAN(ng)%vbar(:,:,3))
!
#  ifdef NESTING_DEBUG
!  opt: Mflux assemble only needed for check_massflux diagnostics
!
        Npack=2*NptsWE+2*NptsSN
        allocate (Fpack(Npack))
        DO i=1,NptsWE
          Fpack(i)=BRY_CONTACT(iwest,cr)%Mflux(JLB+i-1)
          Fpack(NptsWE+i)=BRY_CONTACT(ieast,cr)%Mflux(JLB+i-1)
        END DO
        DO i=1,NptsSN
          Fpack(2*NptsWE+i)=BRY_CONTACT(isouth,cr)%Mflux(ILB+i-1)
          Fpack(2*NptsWE+NptsSN+i)=BRY_CONTACT(inorth,cr)%Mflux(ILB+i-1)
        END DO
        CALL mp_assemble (ng, model, Npack, spv, Fpack(1:Npack))
        DO i=1,NptsWE
          BRY_CONTACT(iwest,cr)%Mflux(JLB+i-1)=Fpack(i)
          BRY_CONTACT(ieast,cr)%Mflux(JLB+i-1)=Fpack(NptsWE+i)
        END DO
        DO i=1,NptsSN
          BRY_CONTACT(isouth,cr)%Mflux(ILB+i-1)=Fpack(2*NptsWE+i)
          BRY_CONTACT(inorth,cr)%Mflux(ILB+i-1)=Fpack(2*NptsWE+NptsSN+i)
        END DO
        deallocate (Fpack)
#  endif
      END IF
# endif
!
  10  FORMAT (/,' PUT_REFINE2D - unbounded contact points temporal: ',  &
     &          ' interpolation:',                                      &
     &        /,2x,  'cr       = ',i2.2,                                &
     &          8x,'dg         = ',i2.2,                                &
     &          8x,'ng         = ',i2.2,                                &
     &        /,2x,  'iic(dg)  = ',i7.7,                                &
     &          3x,'told       = ',i1,                                  &
     &          9x,'tnew       = ',i1,                                  &
     &        /,2x,  'iic(ng)  = ',i7.7,                                &
     &          3x,'Wold       = ',f8.5,                                &
     &          2x,'Wnew       = ',f8.5,                                &
     &        /,2x,  'time(ng) = ',i7.7,                                &
     &          3x,'time(told) = ',i7.7,                                &
     &          3x,'time(tnew) = ',i7.7)

      RETURN
      END SUBROUTINE put_refine2d

# ifdef SOLVE3D
!
      SUBROUTINE put_refine3d (ng, dg, cr, model, tile,                 &
     &                         LBi, UBi, LBj, UBj)
!
!=======================================================================
!                                                                      !
!  This routine interpolates (space, time) refinement grid 3D state    !
!  variables contact points using data from the donor grid.            !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     ng         Refinement (receiver) grid number (integer)           !
!     dg         Donor grid number (integer)                           !
!     cr         Contact region number to process (integer)            !
!     model      Calling model identifier (integer)                    !
!     tile       Domain tile partition (integer)                       !
!     LBi        Receiver grid, I-dimension Lower bound (integer)      !
!     UBi        Receiver grid, I-dimension Upper bound (integer)      !
!     LBj        Receiver grid, J-dimension Lower bound (integer)      !
!     UBj        Receiver grid, J-dimension Upper bound (integer)      !
!                                                                      !
!  On Output:    OCEAN(ng) structure                                   !
!                                                                      !
!     t          Updated tracer-type variables                         !
!     u          Updated 3D momentum in the XI-direction               !
!     v          Updated 3D momentum in the ETA-direction              !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_grid
      USE mod_nesting
      USE mod_ocean
      USE mod_scalars
      USE mod_stepping
      USE mod_iounits

!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, dg, cr, model, tile
      integer, intent(in) :: LBi, UBi, LBj, UBj
!
!  Local variable declarations.
!
# ifdef NESTING_DEBUG
      logical, save :: first = .TRUE.
# endif
      integer :: i, itrc, j, k, m, tnew, told

      real(r8) :: Wnew, Wold, fac
      real(r8) :: my_value

#  include "set_bounds.h"
!
!-----------------------------------------------------------------------
!  Interpolate (space, time) refinement grid contact points for 2D state
!  variables from donor grid.
!-----------------------------------------------------------------------
!
!  Set time snapshot indices for the donor grid data.
!
      told=3-RollingIndex(cr)
      tnew=RollingIndex(cr)
!
!  Set time interpolation weights.
!
      Wold=RollingTime(tnew,cr)-time(ng)
      Wnew=time(ng)-RollingTime(told,cr)
      fac=1.0_r8/(Wold+Wnew)
      Wold=fac*Wold
      Wnew=fac*Wnew
!
      IF (((Wold*Wnew).lt.0.0_r8).or.((Wold+Wnew).le.0.0_r8)) THEN
        IF (DOMAIN(ng)%SouthWest_Test(tile)) THEN
          IF (Master) THEN
            WRITE (stdout,10) cr, dg, ng,                               &
     &                        iic(dg), told, tnew,                      &
     &                        iic(ng), Wold, Wnew,                      &
     &                        INT(time(ng)),                            &
     &                        INT(RollingTime(told,cr)),                &
     &                        INT(RollingTime(tnew,cr))
          END IF
          exit_flag=8
        END IF
      END IF

# ifdef NESTING_DEBUG
!
!  If debugging, write information into Fortran unit 200 to check the
!  logic of interpolating from donor grid data.
!
      IF (DOMAIN(ng)%SouthWest_Test(tile)) THEN
        IF (Master) THEN
          IF (first) THEN
            first=.FALSE.
            WRITE (200,20)
          END IF
          WRITE (200,30) cr, dg, ng, iic(dg), iic(ng), told,  tnew,     &
     &                   INT(time(ng)),                                 &
     &                   INT(RollingTime(told,cr)),                     &
     &                   INT(RollingTime(tnew,cr)),                     &
     &                   Wold, Wnew
 20       FORMAT (3x,'cr',3x,'dg',3x,'ng',3x,'iic',2x,'iic',1x,'told',  &
     &            1x,'tnew',3x,'time',3x,'time',3x,'time',5x,'Wold',    &
     &            7x,'Wnew',/,17x,'(dg)',1x,'(ng)',13x,'(ng)',3x,       &
     &            'told',3x,'tnew',/)
 30       FORMAT (7i5,3i7,2f11.4)
          CALL my_flush (200)
        END IF
      END IF
# endif
!
!  Tracer-type variables.
!
      DO m=1,Rcontact(cr)%Npoints
        i=Rcontact(cr)%Irg(m)
        j=Rcontact(cr)%Jrg(m)
! v112: fill contacts in full tile incl. ghosts from REFINED (global
! after get_refine); removes put_refine3d halo exchange.
        IF (((LBi.le.i).and.(i.le.UBi)).and.                            &
     &      ((LBj.le.j).and.(j.le.UBj))) THEN
          DO itrc=1,NT(ng)
            DO k=1,N(ng)
              my_value=Wold*                                            &
     &                 (Rcontact(cr)%Lweight(1,m)*                      &
     &                               REFINED(cr)%t(1,k,m,told,itrc)+    &
     &                  Rcontact(cr)%Lweight(2,m)*                      &
     &                               REFINED(cr)%t(2,k,m,told,itrc)+    &
     &                  Rcontact(cr)%Lweight(3,m)*                      &
     &                               REFINED(cr)%t(3,k,m,told,itrc)+    &
     &                  Rcontact(cr)%Lweight(4,m)*                      &
     &                               REFINED(cr)%t(4,k,m,told,itrc))+   &
     &                 Wnew*                                            &
     &                 (Rcontact(cr)%Lweight(1,m)*                      &
     &                               REFINED(cr)%t(1,k,m,tnew,itrc)+    &
     &                  Rcontact(cr)%Lweight(2,m)*                      &
     &                               REFINED(cr)%t(2,k,m,tnew,itrc)+    &
     &                  Rcontact(cr)%Lweight(3,m)*                      &
     &                               REFINED(cr)%t(3,k,m,tnew,itrc)+    &
     &                  Rcontact(cr)%Lweight(4,m)*                      &
     &                               REFINED(cr)%t(4,k,m,tnew,itrc))
#  ifdef MASKING
              my_value=my_value*GRID(ng)%rmask(i,j)
#  endif
              OCEAN(ng)%t(i,j,k,1,itrc)=my_value
              OCEAN(ng)%t(i,j,k,2,itrc)=my_value
              OCEAN(ng)%t(i,j,k,3,itrc)=my_value
            END DO
          END DO
        END IF
      END DO
!
!  3D momentum in the XI-direction.
!
      DO m=1,Ucontact(cr)%Npoints
        i=Ucontact(cr)%Irg(m)
        j=Ucontact(cr)%Jrg(m)
        IF (((LBi.le.i).and.(i.le.UBi)).and.                            &
     &      ((LBj.le.j).and.(j.le.UBj))) THEN
          DO k=1,N(ng)
            my_value=Wold*                                              &
     &               (Ucontact(cr)%Lweight(1,m)*                        &
     &                             REFINED(cr)%u(1,k,m,told)+           &
     &                Ucontact(cr)%Lweight(2,m)*                        &
     &                             REFINED(cr)%u(2,k,m,told)+           &
     &                Ucontact(cr)%Lweight(3,m)*                        &
     &                             REFINED(cr)%u(3,k,m,told)+           &
     &                Ucontact(cr)%Lweight(4,m)*                        &
     &                             REFINED(cr)%u(4,k,m,told))+          &
     &               Wnew*                                              &
     &               (Ucontact(cr)%Lweight(1,m)*                        &
     &                             REFINED(cr)%u(1,k,m,tnew)+           &
     &                Ucontact(cr)%Lweight(2,m)*                        &
     &                             REFINED(cr)%u(2,k,m,tnew)+           &
     &                Ucontact(cr)%Lweight(3,m)*                        &
     &                             REFINED(cr)%u(3,k,m,tnew)+           &
     &                Ucontact(cr)%Lweight(4,m)*                        &
     &                             REFINED(cr)%u(4,k,m,tnew))
#  ifdef MASKING
            my_value=my_value*GRID(ng)%umask(i,j)
#  endif
            OCEAN(ng)%u(i,j,k,1)=my_value
            OCEAN(ng)%u(i,j,k,2)=my_value
          END DO
        END IF
      END DO
!
!  3D momentum in the ETA-direction.
!
      DO m=1,Vcontact(cr)%Npoints
        i=Vcontact(cr)%Irg(m)
        j=Vcontact(cr)%Jrg(m)
        IF (((LBi.le.i).and.(i.le.UBi)).and.                            &
     &      ((LBj.le.j).and.(j.le.UBj))) THEN
          DO k=1,N(ng)
            my_value=Wold*                                              &
     &               (Vcontact(cr)%Lweight(1,m)*                        &
     &                             REFINED(cr)%v(1,k,m,told)+           &
     &                Vcontact(cr)%Lweight(2,m)*                        &
     &                             REFINED(cr)%v(2,k,m,told)+           &
     &                Vcontact(cr)%Lweight(3,m)*                        &
     &                             REFINED(cr)%v(3,k,m,told)+           &
     &                Vcontact(cr)%Lweight(4,m)*                        &
     &                             REFINED(cr)%v(4,k,m,told))+          &
     &               Wnew*                                              &
     &               (Vcontact(cr)%Lweight(1,m)*                        &
     &                             REFINED(cr)%v(1,k,m,tnew)+           &
     &                Vcontact(cr)%Lweight(2,m)*                        &
     &                             REFINED(cr)%v(2,k,m,tnew)+           &
     &                Vcontact(cr)%Lweight(3,m)*                        &
     &                             REFINED(cr)%v(3,k,m,tnew)+           &
     &                Vcontact(cr)%Lweight(4,m)*                        &
     &                             REFINED(cr)%v(4,k,m,tnew))
#  ifdef MASKING
            my_value=my_value*GRID(ng)%vmask(i,j)
#  endif
            OCEAN(ng)%v(i,j,k,1)=my_value
            OCEAN(ng)%v(i,j,k,2)=my_value
          END DO
        END IF
      END DO

#  ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  v112: no put_refine3d halo exchange (bit-exact intent on v90).
!  v90: put_refine3d single-index halo + contact-only replicate
!  Contacts are filled for LBi:UBi above using REFINED (global after
!  get_refine assemble); ghosts no longer need mp_exchange4d/3d.
!-----------------------------------------------------------------------
!
#  endif
!
  10  FORMAT (/,' PUT_REFINE3D - unbounded contact points temporal: ',  &
     &          ' interpolation:',                                      &
     &        /,2x,  'cr       = ',i2.2,                                &
     &          8x,'dg         = ',i2.2,                                &
     &          8x,'ng         = ',i2.2,                                &
     &        /,2x,  'iic(dg)  = ',i7.7,                                &
     &          3x,'told       = ',i1,                                  &
     &          9x,'tnew       = ',i1,                                  &
     &        /,2x,  'iic(ng)  = ',i7.7,                                &
     &          3x,'Wold       = ',f8.5,                                &
     &          2x,'Wnew       = ',f8.5,                                &
     &        /,2x,  'time(ng) = ',i7.7,                                &
     &          3x,'time(told) = ',i7.7,                                &
     &          3x,'time(tnew) = ',i7.7)

      RETURN
      END SUBROUTINE put_refine3d
# endif

# ifdef SOLVE3D
!
      SUBROUTINE z_weights (ng, model, tile)
!
!=======================================================================
!                                                                      !
!  This routine determines the vertical indices and interpolation      !
!  weights associated with depth,  which are needed to process 3D      !
!  fields in the contact region.                                       !
!                                                                      !
!  On Input:                                                           !
!                                                                      !
!     model      Calling model identifier (integer)                    !
!     tile       Domain partition for composite grid ng (integer)      !
!                                                                      !
!  On Output:    Updated T_NGC type structures in mod_param:           !
!                                                                      !
!     Rcontact   Updated values for Kdg(:,:) and Vweigths (:,:,:)      !
!     Ucontact   Updated values for Kdg(:,:) and Vweigths (:,:,:)      !
!     Vcontact   Updated values for Kdg(:,:) and Vweigths (:,:,:)      !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_grid
      USE mod_nesting
      USE mod_scalars

#  ifdef DISTRIBUTE
!
      USE distribute_mod, ONLY : mp_assemble
#  endif
!
!  Imported variable declarations.
!
      integer, intent(in) :: ng, model, tile
!
!  Local variable declarations.
!
      integer :: cr, dg, rg, i, j, k, m
      integer :: Idg, Jdg, Kdg, IminD, ImaxD, JminD, JmaxD
      integer :: Irg, Jrg, Krg, IminR, ImaxR, JminR, JmaxR
      integer :: Idgm1, Idgp1, Jdgm1, Jdgp1
      integer :: NpointsR, NpointsU, NpointsV
      logical :: NeedZdR, NeedZdU, NeedZdV
#  ifdef DISTRIBUTE
      integer :: Nkpack, Nwpack, Nzpack
      integer :: NzptsR, NzptsU, NzptsV
      integer :: offZdR, offZdU, offZdV
      integer :: offKdgR, offKdgU, offKdgV
      integer :: offVwR, offVwU, offVwV
      integer :: ip

      integer, parameter :: ispv = 0

      integer, save :: ZdRdgn = 0
      integer, save :: ZdUdgn = 0
      integer, save :: ZdVdgn = 0
      integer, save :: ZdRpts = 0
      integer, save :: ZdUpts = 0
      integer, save :: ZdVpts = 0
      integer, save :: ZFpackLen = 0
      integer, save :: KFpackLen = 0
      integer, save :: VFpackLen = 0

      integer, allocatable, save :: KFpack(:)
      real(r8), allocatable, save :: ZFpack(:)
      real(r8), allocatable, save :: VFpack(:)
#  endif
      real(r8), parameter :: spv = 0.0_r8

      real(r8), allocatable, save :: ZdR(:,:,:)
      real(r8), allocatable, save :: ZdU(:,:,:)
      real(r8), allocatable, save :: ZdV(:,:,:)

      real(r8) :: Zbot, Zr, Ztop, dz, r1, r2
!
!=======================================================================
!  Compute vertical indices and weights for each contact region.
!=======================================================================
!
      DO cr=1,Ncontact
!
!  Get donor and receiver grid numbers.
!
        dg=Rcontact(cr)%donor_grid
        rg=Rcontact(cr)%receiver_grid
!
!  Process only contact region data for requested nested grid "ng".
!
        IF (rg.eq.ng) THEN
!
!  V463_KNIFE: refined-receiver (RefineScale(rg)>0) vertical weights
!  (Kdg/Vweight) are never read in the nonlinear model: put_refine3d
!  interpolates at the same k; only put_contact3d (composite region,
!  RefineScale=0) reads them. Skip this per-step dead compute and the
!  three dense mp_assembles (~18MB per fine step). Bit-exact no-op on
!  the state; verified by the 20-step output comparison.
!
          IF (RefineScale(rg).gt.0) CYCLE
!
!  Get number of contact points to process for each variable type.
!
          NpointsR=Rcontact(cr)%Npoints
          NpointsU=Ucontact(cr)%Npoints
          NpointsV=Vcontact(cr)%Npoints
!
!  Determine if donor depths (Zd) are needed for each contact type.
!
          NeedZdR=.not.(.not.Rcontact(cr)%interpolate.and.             &
     &                 Rcontact(cr)%coincident)
          NeedZdU=.not.(.not.Ucontact(cr)%interpolate.and.             &
     &                 Ucontact(cr)%coincident)
          NeedZdV=.not.(.not.Vcontact(cr)%interpolate.and.             &
     &                 Vcontact(cr)%coincident)

#  ifdef DISTRIBUTE
!
!  If distributed-memory, initialize with special value (zero) to
!  facilitate the global reduction when collecting data between all
!  nodes.
!
          Rcontact(cr)%Kdg(1:N(rg),1:NpointsR)=ispv
          Rcontact(cr)%Vweight(1:2,1:N(rg),1:NpointsR)=spv
          Ucontact(cr)%Kdg(1:N(rg),1:NpointsU)=ispv
          Ucontact(cr)%Vweight(1:2,1:N(rg),1:NpointsU)=spv
          Vcontact(cr)%Kdg(1:N(rg),1:NpointsV)=ispv
          Vcontact(cr)%Vweight(1:2,1:N(rg),1:NpointsV)=spv
#  endif
!
!-----------------------------------------------------------------------
!  Phase A:  Extract donor grid depths (Zd) locally for each contact
!            type that requires vertical interpolation.
!-----------------------------------------------------------------------
!
!  RHO-points.
!
          IminD=BOUNDS(dg) % IstrT(tile)
          ImaxD=BOUNDS(dg) % IendT(tile)
          JminD=BOUNDS(dg) % JstrT(tile)
          JmaxD=BOUNDS(dg) % JendT(tile)

          IF (NeedZdR) THEN

#  ifdef DISTRIBUTE
            IF ((.not.allocated(ZdR)).or.(ZdRdgn.ne.N(dg)).or.          &
     &          (ZdRpts.lt.NpointsR)) THEN
              IF (allocated(ZdR)) DEALLOCATE (ZdR)
              ALLOCATE (ZdR(4,N(dg),NpointsR))
              ZdRdgn=N(dg)
              ZdRpts=NpointsR
            END IF
#  else
            IF (.not.allocated(ZdR)) THEN
              ALLOCATE (ZdR(4,N(dg),NpointsR))
            END IF
#  endif
            ZdR=spv
!
!  Extract donor grid depths for each cell containing the receiver grid
!  contact point.  Notice that indices i+1 and j+1 are bounded to the
!  maximum possible values in contact points at the edge of the contact
!  region.  In such cases, Lweight(1,m)=1 and Lweight(2:3,m)=0.  This is
!  done to avoid out of range errors. We need to take care of this in
!  the adjoint code.
!
            DO Kdg=1,N(dg)
              DO m=1,NpointsR
                Idg  =Rcontact(cr)%Idg(m)
                Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
                Jdg  =Rcontact(cr)%Jdg(m)
                Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
                IF (((IminD.le.Idg).and.(Idg.le.ImaxD)).and.            &
     &              ((JminD.le.Jdg).and.(Jdg.le.JmaxD))) THEN
                  ZdR(1,Kdg,m)=GRID(dg)%z_r(Idg  ,Jdg  ,Kdg)
                  ZdR(2,Kdg,m)=GRID(dg)%z_r(Idgp1,Jdg  ,Kdg)
                  ZdR(3,Kdg,m)=GRID(dg)%z_r(Idgp1,Jdgp1,Kdg)
                  ZdR(4,Kdg,m)=GRID(dg)%z_r(Idg  ,Jdgp1,Kdg)
                END IF
              END DO
            END DO
          END IF
!
!  U-points.
!
          IminD=BOUNDS(dg) % IstrP(tile)
          ImaxD=BOUNDS(dg) % IendT(tile)
          JminD=BOUNDS(dg) % JstrT(tile)
          JmaxD=BOUNDS(dg) % JendT(tile)

          IF (NeedZdU) THEN

#  ifdef DISTRIBUTE
            IF ((.not.allocated(ZdU)).or.(ZdUdgn.ne.N(dg)).or.          &
     &          (ZdUpts.lt.NpointsU)) THEN
              IF (allocated(ZdU)) DEALLOCATE (ZdU)
              ALLOCATE (ZdU(4,N(dg),NpointsU))
              ZdUdgn=N(dg)
              ZdUpts=NpointsU
            END IF
#  else
            IF (.not.allocated(ZdU)) THEN
              ALLOCATE (ZdU(4,N(dg),NpointsU))
            END IF
#  endif
            ZdU=spv
!
!  Extract donor grid depths for each cell containing the receiver grid
!  contact point.  Notice that indices i-1, i+1 and j-1, j+1 are bounded
!  the minimum/maximum possible values in contact points at the edge of
!  the contact region.  In such cases, the interpolation weights
!  Lweight(1,m)=1 and Lweight(2:3,m)=0.  This is done to avoid out of
!  range errors. We need to take care of this in the adjoint code.
!
            DO Kdg=1,N(dg)
              DO m=1,NpointsU
                Idg  =Ucontact(cr)%Idg(m)
                Idgm1=MAX(Idg-1, BOUNDS(dg)%LBi(-1))
                Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
                Jdg  =Ucontact(cr)%Jdg(m)
                Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
                IF (((IminD.le.Idg).and.(Idg.le.ImaxD)).and.            &
     &              ((JminD.le.Jdg).and.(Jdg.le.JmaxD))) THEN
                  ZdU(1,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idgm1,Jdg  ,Kdg)+  &
     &                                GRID(dg)%z_r(Idg  ,Jdg  ,Kdg))
                  ZdU(2,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idg  ,Jdg  ,Kdg)+  &
     &                                GRID(dg)%z_r(Idgp1,Jdg  ,Kdg))
                  ZdU(3,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idg  ,Jdgp1,Kdg)+  &
     &                                GRID(dg)%z_r(Idgp1,Jdgp1,Kdg))
                  ZdU(4,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idgm1,Jdgp1,Kdg)+  &
     &                                GRID(dg)%z_r(Idg  ,Jdgp1,Kdg))
                END IF
              END DO
            END DO
          END IF
!
!  V-points.
!
          IminD=BOUNDS(dg) % IstrT(tile)
          ImaxD=BOUNDS(dg) % IendT(tile)
          JminD=BOUNDS(dg) % JstrP(tile)
          JmaxD=BOUNDS(dg) % JendT(tile)

          IF (NeedZdV) THEN

#  ifdef DISTRIBUTE
            IF ((.not.allocated(ZdV)).or.(ZdVdgn.ne.N(dg)).or.          &
     &          (ZdVpts.lt.NpointsV)) THEN
              IF (allocated(ZdV)) DEALLOCATE (ZdV)
              ALLOCATE (ZdV(4,N(dg),NpointsV))
              ZdVdgn=N(dg)
              ZdVpts=NpointsV
            END IF
#  else
            IF (.not.allocated(ZdV)) THEN
              ALLOCATE (ZdV(4,N(dg),NpointsV))
            END IF
#  endif
            ZdV=spv
!
!  Extract donor grid depths for each cell containing the receiver grid
!  contact point.
!
            DO Kdg=1,N(dg)
              DO m=1,NpointsV
                Idg=Vcontact(cr)%Idg(m)
                Idgp1=MIN(Idg+1, BOUNDS(dg)%UBi(-1))
                Jdg=Vcontact(cr)%Jdg(m)
                Jdgm1=MAX(Jdg-1, BOUNDS(dg)%LBj(-1))
                Jdgp1=MIN(Jdg+1, BOUNDS(dg)%UBj(-1))
                IF (((IminD.le.Idg).and.(Idg.le.ImaxD)).and.            &
     &              ((JminD.le.Jdg).and.(Jdg.le.JmaxD))) THEN
                  ZdV(1,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idg  ,Jdgm1,Kdg)+  &
     &                                GRID(dg)%z_r(Idg  ,Jdg  ,Kdg))
                  ZdV(2,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idgp1,Jdgm1,Kdg)+  &
     &                                GRID(dg)%z_r(Idgp1,Jdg  ,Kdg))
                  ZdV(3,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idgp1,Jdg  ,Kdg)+  &
     &                                GRID(dg)%z_r(Idgp1,Jdgp1,Kdg))
                  ZdV(4,Kdg,m)=0.5_r8*(GRID(dg)%z_r(Idg  ,Jdg  ,Kdg)+  &
     &                                GRID(dg)%z_r(Idg  ,Jdgp1,Kdg))
                END IF
              END DO
            END DO
          END IF

#  ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  Phase B:  Pack and exchange donor depths (Zd) between all parallel
!            nodes in a single assemble call.
!-----------------------------------------------------------------------
!
          Nzpack=0
          IF (NeedZdR) THEN
            NzptsR=4*N(dg)*NpointsR
            offZdR=1
            Nzpack=Nzpack+NzptsR
          END IF
          IF (NeedZdU) THEN
            NzptsU=4*N(dg)*NpointsU
            IF (NeedZdR) THEN
              offZdU=offZdR+NzptsR
            ELSE
              offZdU=1
            END IF
            Nzpack=Nzpack+NzptsU
          END IF
          IF (NeedZdV) THEN
            NzptsV=4*N(dg)*NpointsV
            IF (NeedZdR) THEN
              IF (NeedZdU) THEN
                offZdV=offZdU+NzptsU
              ELSE
                offZdV=offZdR+NzptsR
              END IF
            ELSE IF (NeedZdU) THEN
              offZdV=offZdU+NzptsU
            ELSE
              offZdV=1
            END IF
            Nzpack=Nzpack+NzptsV
          END IF

          IF (Nzpack.gt.0) THEN
            IF ((.not.allocated(ZFpack)).or.(ZFpackLen.lt.Nzpack)) THEN
              IF (allocated(ZFpack)) DEALLOCATE (ZFpack)
              ALLOCATE (ZFpack(Nzpack))
              ZFpackLen=Nzpack
            END IF
            ZFpack(1:Nzpack)=spv
            IF (NeedZdR) THEN
              ip=0
              DO m=1,NpointsR
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZFpack(offZdR+ip-1)=ZdR(i,k,m)
                  END DO
                END DO
              END DO
            END IF
            IF (NeedZdU) THEN
              ip=0
              DO m=1,NpointsU
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZFpack(offZdU+ip-1)=ZdU(i,k,m)
                  END DO
                END DO
              END DO
            END IF
            IF (NeedZdV) THEN
              ip=0
              DO m=1,NpointsV
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZFpack(offZdV+ip-1)=ZdV(i,k,m)
                  END DO
                END DO
              END DO
            END IF
            CALL mp_assemble (dg, model, Nzpack, spv, ZFpack(1:Nzpack))
            IF (exit_flag.ne.NoError) RETURN
            IF (NeedZdR) THEN
              ip=0
              DO m=1,NpointsR
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZdR(i,k,m)=ZFpack(offZdR+ip-1)
                  END DO
                END DO
              END DO
            END IF
            IF (NeedZdU) THEN
              ip=0
              DO m=1,NpointsU
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZdU(i,k,m)=ZFpack(offZdU+ip-1)
                  END DO
                END DO
              END DO
            END IF
            IF (NeedZdV) THEN
              ip=0
              DO m=1,NpointsV
                DO k=1,N(dg)
                  DO i=1,4
                    ip=ip+1
                    ZdV(i,k,m)=ZFpack(offZdV+ip-1)
                  END DO
                END DO
              END DO
            END IF
          END IF
#  endif
!
!-----------------------------------------------------------------------
!  Phase C:  Determine donor grid vertical indices (Kdg) and weights
!            (Vweight) for RHO-, U-, and V-contact points.
!-----------------------------------------------------------------------
!
!  RHO-points.
!
          IminR=BOUNDS(rg) % IstrT(tile)
          ImaxR=BOUNDS(rg) % IendT(tile)
          JminR=BOUNDS(rg) % JstrT(tile)
          JmaxR=BOUNDS(rg) % JendT(tile)
!
!  If coincident grids and requested, avoid vertical interpolation.
!
          R_CONTACT : IF (.not.Rcontact(cr)%interpolate.and.            &
     &                    Rcontact(cr)%coincident) THEN
            DO Krg=1,N(rg)
              DO m=1,NpointsR
                Irg=Rcontact(cr)%Irg(m)
                Jrg=Rcontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Rcontact(cr)%Kdg(Krg,m)=Krg
                  Rcontact(cr)%Vweight(1,Krg,m)=1.0_r8
                  Rcontact(cr)%Vweight(2,Krg,m)=0.0_r8
                END IF
              END DO
            END DO
          ELSE
            DO Krg=1,N(rg)
              DO m=1,NpointsR
                Irg=Rcontact(cr)%Irg(m)
                Jrg=Rcontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Ztop=Rcontact(cr)%Lweight(1,m)*ZdR(1,N(dg),m)+         &
     &                 Rcontact(cr)%Lweight(2,m)*ZdR(2,N(dg),m)+         &
     &                 Rcontact(cr)%Lweight(3,m)*ZdR(3,N(dg),m)+         &
     &                 Rcontact(cr)%Lweight(4,m)*ZdR(4,N(dg),m)
                  Zbot=Rcontact(cr)%Lweight(1,m)*ZdR(1,1    ,m)+         &
     &                 Rcontact(cr)%Lweight(2,m)*ZdR(2,1    ,m)+         &
     &                 Rcontact(cr)%Lweight(3,m)*ZdR(3,1    ,m)+         &
     &                 Rcontact(cr)%Lweight(4,m)*ZdR(4,1    ,m)
                  Zr=GRID(rg)%z_r(Irg,Jrg,Krg)
                  IF (Zr.ge.Ztop) THEN           ! If shallower, use top
                    Rcontact(cr)%Kdg(Krg,m)=N(dg)! donor grid cell value
                    Rcontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Rcontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE IF (Zbot.ge.Zr) THEN      ! If deeper, use bottom
                    Rcontact(cr)%Kdg(Krg,m)=1    ! donor grid cell value
                    Rcontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Rcontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE                           ! bounded, interpolate
                    DO Kdg=N(dg),2,-1
                      Ztop=Rcontact(cr)%Lweight(1,m)*ZdR(1,Kdg  ,m)+     &
     &                     Rcontact(cr)%Lweight(2,m)*ZdR(2,Kdg  ,m)+     &
     &                     Rcontact(cr)%Lweight(3,m)*ZdR(3,Kdg  ,m)+     &
     &                     Rcontact(cr)%Lweight(4,m)*ZdR(4,Kdg  ,m)
                      Zbot=Rcontact(cr)%Lweight(1,m)*ZdR(1,Kdg-1,m)+     &
     &                     Rcontact(cr)%Lweight(2,m)*ZdR(2,Kdg-1,m)+     &
     &                     Rcontact(cr)%Lweight(3,m)*ZdR(3,Kdg-1,m)+     &
     &                     Rcontact(cr)%Lweight(4,m)*ZdR(4,Kdg-1,m)
                      IF ((Ztop.gt.Zr).and.(Zr.ge.Zbot)) THEN
                        dz=Ztop-Zbot
                        r2=(Zr-Zbot)/dz
                        r1=1.0_r8-r2
                        Rcontact(cr)%Kdg(Krg,m)=Kdg
                        Rcontact(cr)%Vweight(1,Krg,m)=r1
                        Rcontact(cr)%Vweight(2,Krg,m)=r2
                      END IF
                    END DO
                  END IF
                END IF
              END DO
            END DO
          END IF R_CONTACT
!
!  U-points.
!
          IminR=BOUNDS(rg) % IstrP(tile)
          ImaxR=BOUNDS(rg) % IendT(tile)
          JminR=BOUNDS(rg) % JstrT(tile)
          JmaxR=BOUNDS(rg) % JendT(tile)
!
          U_CONTACT : IF (.not.Ucontact(cr)%interpolate.and.            &
     &                    Ucontact(cr)%coincident) THEN
            DO Krg=1,N(rg)
              DO m=1,NpointsU
                Irg=Ucontact(cr)%Irg(m)
                Jrg=Ucontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Ucontact(cr)%Kdg(Krg,m)=Krg
                  Ucontact(cr)%Vweight(1,Krg,m)=1.0_r8
                  Ucontact(cr)%Vweight(2,Krg,m)=0.0_r8
                END IF
              END DO
            END DO
          ELSE
            DO Krg=1,N(rg)
              DO m=1,NpointsU
                Irg=Ucontact(cr)%Irg(m)
                Jrg=Ucontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Ztop=Ucontact(cr)%Lweight(1,m)*ZdU(1,N(dg),m)+         &
     &                 Ucontact(cr)%Lweight(2,m)*ZdU(2,N(dg),m)+         &
     &                 Ucontact(cr)%Lweight(3,m)*ZdU(3,N(dg),m)+         &
     &                 Ucontact(cr)%Lweight(4,m)*ZdU(4,N(dg),m)
                  Zbot=Ucontact(cr)%Lweight(1,m)*ZdU(1,1    ,m)+         &
     &                 Ucontact(cr)%Lweight(2,m)*ZdU(2,1    ,m)+         &
     &                 Ucontact(cr)%Lweight(3,m)*ZdU(3,1    ,m)+         &
     &                 Ucontact(cr)%Lweight(4,m)*ZdU(4,1    ,m)
                  Zr=0.5_r8*(GRID(rg)%z_r(Irg  ,Jrg,Krg)+               &
     &                       GRID(rg)%z_r(Irg-1,Jrg,Krg))
                  IF (Zr.ge.Ztop) THEN           ! If shallower, use top
                    Ucontact(cr)%Kdg(Krg,m)=N(dg)! donor grid cell value
                    Ucontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Ucontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE IF (Zbot.ge.Zr) THEN      ! If deeper, use bottom
                    Ucontact(cr)%Kdg(Krg,m)=1    ! donor grid cell value
                    Ucontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Ucontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE                           ! bounded, interpolate
                    DO Kdg=N(dg),2,-1
                      Ztop=Ucontact(cr)%Lweight(1,m)*ZdU(1,Kdg  ,m)+     &
     &                     Ucontact(cr)%Lweight(2,m)*ZdU(2,Kdg  ,m)+     &
     &                     Ucontact(cr)%Lweight(3,m)*ZdU(3,Kdg  ,m)+     &
     &                     Ucontact(cr)%Lweight(4,m)*ZdU(4,Kdg  ,m)
                      Zbot=Ucontact(cr)%Lweight(1,m)*ZdU(1,Kdg-1,m)+     &
     &                     Ucontact(cr)%Lweight(2,m)*ZdU(2,Kdg-1,m)+     &
     &                     Ucontact(cr)%Lweight(3,m)*ZdU(3,Kdg-1,m)+     &
     &                     Ucontact(cr)%Lweight(4,m)*ZdU(4,Kdg-1,m)
                      IF ((Ztop.gt.Zr).and.(Zr.ge.Zbot)) THEN
                        dz=Ztop-Zbot
                        r2=(Zr-Zbot)/dz
                        r1=1.0_r8-r2
                        Ucontact(cr)%Kdg(Krg,m)=Kdg
                        Ucontact(cr)%Vweight(1,Krg,m)=r1
                        Ucontact(cr)%Vweight(2,Krg,m)=r2
                      END IF
                    END DO
                  END IF
                END IF
              END DO
            END DO
          END IF U_CONTACT
!
!  V-points.
!
          IminR=BOUNDS(rg) % IstrT(tile)
          ImaxR=BOUNDS(rg) % IendT(tile)
          JminR=BOUNDS(rg) % JstrP(tile)
          JmaxR=BOUNDS(rg) % JendT(tile)
!
          V_CONTACT : IF (.not.Vcontact(cr)%interpolate.and.            &
     &                    Vcontact(cr)%coincident) THEN
            DO Krg=1,N(rg)
              DO m=1,NpointsV
                Irg=Vcontact(cr)%Irg(m)
                Jrg=Vcontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Vcontact(cr)%Kdg(Krg,m)=Krg
                  Vcontact(cr)%Vweight(1,Krg,m)=1.0_r8
                  Vcontact(cr)%Vweight(2,Krg,m)=0.0_r8
                END IF
              END DO
            END DO
          ELSE
            DO Krg=1,N(rg)
              DO m=1,NpointsV
                Irg=Vcontact(cr)%Irg(m)
                Jrg=Vcontact(cr)%Jrg(m)
                IF (((IminR.le.Irg).and.(Irg.le.ImaxR)).and.            &
     &              ((JminR.le.Jrg).and.(Jrg.le.JmaxR))) THEN
                  Ztop=Vcontact(cr)%Lweight(1,m)*ZdV(1,N(dg),m)+         &
     &                 Vcontact(cr)%Lweight(2,m)*ZdV(2,N(dg),m)+         &
     &                 Vcontact(cr)%Lweight(3,m)*ZdV(3,N(dg),m)+         &
     &                 Vcontact(cr)%Lweight(4,m)*ZdV(4,N(dg),m)
                  Zbot=Vcontact(cr)%Lweight(1,m)*ZdV(1,1    ,m)+         &
     &                 Vcontact(cr)%Lweight(2,m)*ZdV(2,1    ,m)+         &
     &                 Vcontact(cr)%Lweight(3,m)*ZdV(3,1    ,m)+         &
     &                 Vcontact(cr)%Lweight(4,m)*ZdV(4,1    ,m)
                  Zr=0.5_r8*(GRID(rg)%z_r(Irg,Jrg  ,Krg)+               &
     &                       GRID(rg)%z_r(Irg,Jrg-1,Krg))
                  IF (Zr.ge.Ztop) THEN           ! If shallower, use top
                    Vcontact(cr)%Kdg(Krg,m)=N(dg)! donor grid cell value
                    Vcontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Vcontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE IF (Zbot.ge.Zr) THEN      ! If deeper, use bottom
                    Vcontact(cr)%Kdg(Krg,m)=1    ! donor grid cell value
                    Vcontact(cr)%Vweight(1,Krg,m)=0.0_r8
                    Vcontact(cr)%Vweight(2,Krg,m)=1.0_r8
                  ELSE                           ! bounded, interpolate
                    DO Kdg=N(dg),2,-1
                      Ztop=Vcontact(cr)%Lweight(1,m)*ZdV(1,Kdg  ,m)+     &
     &                     Vcontact(cr)%Lweight(2,m)*ZdV(2,Kdg  ,m)+     &
     &                     Vcontact(cr)%Lweight(3,m)*ZdV(3,Kdg  ,m)+     &
     &                     Vcontact(cr)%Lweight(4,m)*ZdV(4,Kdg  ,m)
                      Zbot=Vcontact(cr)%Lweight(1,m)*ZdV(1,Kdg-1,m)+     &
     &                     Vcontact(cr)%Lweight(2,m)*ZdV(2,Kdg-1,m)+     &
     &                     Vcontact(cr)%Lweight(3,m)*ZdV(3,Kdg-1,m)+     &
     &                     Vcontact(cr)%Lweight(4,m)*ZdV(4,Kdg-1,m)
                      IF ((Ztop.gt.Zr).and.(Zr.ge.Zbot)) THEN
                        dz=Ztop-Zbot
                        r2=(Zr-Zbot)/dz
                        r1=1.0_r8-r2
                        Vcontact(cr)%Kdg(Krg,m)=Kdg
                        Vcontact(cr)%Vweight(1,Krg,m)=r1
                        Vcontact(cr)%Vweight(2,Krg,m)=r2
                      END IF
                    END DO
                  END IF
                END IF
              END DO
            END DO
          END IF V_CONTACT

#  ifdef DISTRIBUTE
!
!-----------------------------------------------------------------------
!  Phase D:  Pack and exchange Kdg and Vweight between all parallel
!            nodes in one assemble call each.
!-----------------------------------------------------------------------
!
          Nkpack=N(rg)*(NpointsR+NpointsU+NpointsV)
          Nwpack=2*Nkpack
          offKdgR=1
          offKdgU=offKdgR+N(rg)*NpointsR
          offKdgV=offKdgU+N(rg)*NpointsU
          offVwR=1
          offVwU=offVwR+2*N(rg)*NpointsR
          offVwV=offVwU+2*N(rg)*NpointsU

          IF ((.not.allocated(KFpack)).or.(KFpackLen.lt.Nkpack)) THEN
            IF (allocated(KFpack)) DEALLOCATE (KFpack)
            ALLOCATE (KFpack(Nkpack))
            KFpackLen=Nkpack
          END IF
          ip=0
          DO m=1,NpointsR
            DO k=1,N(rg)
              ip=ip+1
              KFpack(offKdgR+ip-1)=Rcontact(cr)%Kdg(k,m)
            END DO
          END DO
          ip=0
          DO m=1,NpointsU
            DO k=1,N(rg)
              ip=ip+1
              KFpack(offKdgU+ip-1)=Ucontact(cr)%Kdg(k,m)
            END DO
          END DO
          ip=0
          DO m=1,NpointsV
            DO k=1,N(rg)
              ip=ip+1
              KFpack(offKdgV+ip-1)=Vcontact(cr)%Kdg(k,m)
            END DO
          END DO
          CALL mp_assemble (rg, model, Nkpack, ispv, KFpack(1:Nkpack))
          IF (exit_flag.ne.NoError) RETURN
          ip=0
          DO m=1,NpointsR
            DO k=1,N(rg)
              ip=ip+1
              Rcontact(cr)%Kdg(k,m)=KFpack(offKdgR+ip-1)
            END DO
          END DO
          ip=0
          DO m=1,NpointsU
            DO k=1,N(rg)
              ip=ip+1
              Ucontact(cr)%Kdg(k,m)=KFpack(offKdgU+ip-1)
            END DO
          END DO
          ip=0
          DO m=1,NpointsV
            DO k=1,N(rg)
              ip=ip+1
              Vcontact(cr)%Kdg(k,m)=KFpack(offKdgV+ip-1)
            END DO
          END DO

          IF ((.not.allocated(VFpack)).or.(VFpackLen.lt.Nwpack)) THEN
            IF (allocated(VFpack)) DEALLOCATE (VFpack)
            ALLOCATE (VFpack(Nwpack))
            VFpackLen=Nwpack
          END IF
          ip=0
          DO m=1,NpointsR
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                VFpack(offVwR+ip-1)=Rcontact(cr)%Vweight(i,k,m)
              END DO
            END DO
          END DO
          ip=0
          DO m=1,NpointsU
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                VFpack(offVwU+ip-1)=Ucontact(cr)%Vweight(i,k,m)
              END DO
            END DO
          END DO
          ip=0
          DO m=1,NpointsV
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                VFpack(offVwV+ip-1)=Vcontact(cr)%Vweight(i,k,m)
              END DO
            END DO
          END DO
          CALL mp_assemble (rg, model, Nwpack, spv, VFpack(1:Nwpack))
          IF (exit_flag.ne.NoError) RETURN
          ip=0
          DO m=1,NpointsR
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                Rcontact(cr)%Vweight(i,k,m)=VFpack(offVwR+ip-1)
              END DO
            END DO
          END DO
          ip=0
          DO m=1,NpointsU
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                Ucontact(cr)%Vweight(i,k,m)=VFpack(offVwU+ip-1)
              END DO
            END DO
          END DO
          ip=0
          DO m=1,NpointsV
            DO k=1,N(rg)
              DO i=1,2
                ip=ip+1
                Vcontact(cr)%Vweight(i,k,m)=VFpack(offVwV+ip-1)
              END DO
            END DO
          END DO
#  endif
        END IF
      END DO

      RETURN

      END SUBROUTINE z_weights
# endif
#endif
      SUBROUTINE build_sparse_plan (dg, rg, cr, Npoints)
!=======================================================================
!  V436_KNIFE: build the static sparse Alltoallv plan for the
!  fine->coarse tracer assembly.  For each contact point m, the fine
!  grid owner rank computes the average; the coarse grid owner rank
!  needs it.  The plan lists, per rank, the m indices to SEND (grouped
!  by destination) and to RECEIVE (grouped by source), with flat
!  buffer offsets for the per-(itrc,k) value blocks.
!=======================================================================
!
      USE mod_param
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: dg, rg, cr, Npoints
!
      integer :: i, j, m, t, d, s
      integer :: fown, cown, jj, blk
      integer, allocatable :: cntd(:), cnts(:)
!
      IF (.not.allocated(V436_sndcnt)) THEN
        allocate ( V436_sndcnt(0:numthreads-1) )
        allocate ( V436_snddsp(0:numthreads-1) )
        allocate ( V436_rcvcnt(0:numthreads-1) )
        allocate ( V436_rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
      blk=V436_NTg*V436_Nlev
!
!  Pass 1: count sends (fine owner = me) and receives (coarse owner
!  = me).
!
      cntd=0
      cnts=0
      DO m=1,Npoints
        i=Rcontact(cr)%Idg(m)
        j=Rcontact(cr)%Jdg(m)
        fown=-1
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(dg)%Istr(t)).and.                      &
     &        (i.le.BOUNDS(dg)%Iend(t)).and.                      &
     &        (j.ge.BOUNDS(dg)%Jstr(t)).and.                      &
     &        (j.le.BOUNDS(dg)%Jend(t))) THEN
            fown=t
          END IF
        END DO
        i=Rcontact(cr)%Irg(m)
        j=Rcontact(cr)%Jrg(m)
        cown=-1
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(rg)%Istr(t)).and.                      &
     &        (i.le.BOUNDS(rg)%Iend(t)).and.                      &
     &        (j.ge.BOUNDS(rg)%Jstr(t)).and.                      &
     &        (j.le.BOUNDS(rg)%Jend(t))) THEN
            cown=t
          END IF
        END DO
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
!
      V436_nsend=SUM(cntd)
      V436_nrecv=SUM(cnts)
      IF (allocated(V436_sndm)) THEN
        deallocate (V436_sndm)
        deallocate (V436_sndidx)
        deallocate (V436_rcvm)
        deallocate (V436_rcvidx)
      END IF
      allocate ( V436_sndm(MAX(V436_nsend,1)) )
      allocate ( V436_sndidx(MAX(V436_nsend,1)) )
      allocate ( V436_rcvm(MAX(V436_nrecv,1)) )
      allocate ( V436_rcvidx(MAX(V436_nrecv,1)) )
!
!  Pass 2: fill send list grouped by destination (ascending rank),
!  with flat buffer offsets per item.
!
      DO d=0,numthreads-1
        V436_sndcnt(d)=cntd(d)*blk
      END DO
      V436_snddsp(0)=0
      DO d=1,numthreads-1
        V436_snddsp(d)=V436_snddsp(d-1)+V436_sndcnt(d-1)
      END DO
      cntd=0
      DO m=1,Npoints
        i=Rcontact(cr)%Idg(m)
        j=Rcontact(cr)%Jdg(m)
        fown=-1
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(dg)%Istr(t)).and.                      &
     &        (i.le.BOUNDS(dg)%Iend(t)).and.                      &
     &        (j.ge.BOUNDS(dg)%Jstr(t)).and.                      &
     &        (j.le.BOUNDS(dg)%Jend(t))) THEN
            fown=t
          END IF
        END DO
        IF (fown.eq.MyRank) THEN
          i=Rcontact(cr)%Irg(m)
          j=Rcontact(cr)%Jrg(m)
          cown=-1
          DO t=0,numthreads-1
            IF ((i.ge.BOUNDS(rg)%Istr(t)).and.                    &
     &          (i.le.BOUNDS(rg)%Iend(t)).and.                    &
     &          (j.ge.BOUNDS(rg)%Jstr(t)).and.                    &
     &          (j.le.BOUNDS(rg)%Jend(t))) THEN
              cown=t
            END IF
          END DO
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            jj=V436_snddsp(cown)+(cntd(cown)-1)*blk+1
            V436_sndm(V436_snddsp(cown)/blk+cntd(cown))=m
            V436_sndidx(V436_snddsp(cown)/blk+cntd(cown))=jj
          END IF
        END IF
      END DO
!
!  Pass 3: fill receive list grouped by source (ascending rank).
!
      DO s=0,numthreads-1
        V436_rcvcnt(s)=cnts(s)*blk
      END DO
      V436_rcvdsp(0)=0
      DO s=1,numthreads-1
        V436_rcvdsp(s)=V436_rcvdsp(s-1)+V436_rcvcnt(s-1)
      END DO
      cnts=0
      DO m=1,Npoints
        i=Rcontact(cr)%Irg(m)
        j=Rcontact(cr)%Jrg(m)
        cown=-1
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(rg)%Istr(t)).and.                      &
     &        (i.le.BOUNDS(rg)%Iend(t)).and.                      &
     &        (j.ge.BOUNDS(rg)%Jstr(t)).and.                      &
     &        (j.le.BOUNDS(rg)%Jend(t))) THEN
            cown=t
          END IF
        END DO
        IF (cown.eq.MyRank) THEN
          i=Rcontact(cr)%Idg(m)
          j=Rcontact(cr)%Jdg(m)
          fown=-1
          DO t=0,numthreads-1
            IF ((i.ge.BOUNDS(dg)%Istr(t)).and.                    &
     &          (i.le.BOUNDS(dg)%Iend(t)).and.                    &
     &          (j.ge.BOUNDS(dg)%Jstr(t)).and.                    &
     &          (j.le.BOUNDS(dg)%Jend(t))) THEN
              fown=t
            END IF
          END DO
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            jj=V436_rcvdsp(fown)+(cnts(fown)-1)*blk+1
            V436_rcvm(V436_rcvdsp(fown)/blk+cnts(fown))=m
            V436_rcvidx(V436_rcvdsp(fown)/blk+cnts(fown))=jj
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
      END SUBROUTINE build_sparse_plan


      SUBROUTINE build_sparse_plan_refine (dg, rg, cr, gtype,          &
     &                                     Idg, Jdg, Irg, Jrg,         &
     &                                     Npoints, blk,               &
     &                                     nsend, nrecv,               &
     &                                     sndm, sndidx, rcvm, rcvidx, &
     &                                     sndcnt, snddsp,             &
     &                                     rcvcnt, rcvdsp)
!=======================================================================
!  V460_KNIFE: build the static sparse Alltoallv plan for get_refine.
!  For each contact point m the DONOR grid (dg) tile owner rank packs
!  the extracted value; every RECEIVER grid (rg) rank whose FULL tile
!  range (including ghost points, as used by put_refine3d) contains the
!  point receives one copy. gtype selects RHO/U/V ownership.
!=======================================================================
!
      USE mod_param
      USE mod_ncparam
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: dg, rg, cr, gtype, Npoints, blk
      integer, intent(in) :: Idg(Npoints), Jdg(Npoints)
      integer, intent(in) :: Irg(Npoints), Jrg(Npoints)
      integer, intent(inout) :: nsend, nrecv
      integer, allocatable, intent(inout) :: sndm(:), sndidx(:)
      integer, allocatable, intent(inout) :: rcvm(:), rcvidx(:)
      integer, allocatable, intent(inout) :: sndcnt(:), snddsp(:)
      integer, allocatable, intent(inout) :: rcvcnt(:), rcvdsp(:)
!
!  Local variable declarations.
!
      integer :: i, j, m, t, d, s, jj
      integer :: fown
      integer, allocatable :: cntd(:), cnts(:)
!
      IF (.not.allocated(sndcnt)) THEN
        allocate ( sndcnt(0:numthreads-1) )
        allocate ( snddsp(0:numthreads-1) )
        allocate ( rcvcnt(0:numthreads-1) )
        allocate ( rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
!
!  Pass 1: count sends (donor owner = me) and receives (any tile whose
!  full range contains the point = me).
!
      cntd=0
      cnts=0
      DO m=1,Npoints
        i=Idg(m)
        j=Jdg(m)
        fown=-1
        DO t=0,numthreads-1
          SELECT CASE (gtype)
            CASE (r2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrT(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
            CASE (u2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrP(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrT(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
            CASE (v2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrP(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
          END SELECT
        END DO
        i=Irg(m)
        j=Jrg(m)
        IF (fown.eq.MyRank) THEN
          DO t=0,numthreads-1
            IF ((i.ge.BOUNDS(rg)%LBi(t)).and.                          &
     &          (i.le.BOUNDS(rg)%UBi(t)).and.                          &
     &          (j.ge.BOUNDS(rg)%LBj(t)).and.                          &
     &          (j.le.BOUNDS(rg)%UBj(t))) THEN
              cntd(t)=cntd(t)+1
            END IF
          END DO
        END IF
        IF ((i.ge.BOUNDS(rg)%LBi(MyRank)).and.                         &
     &      (i.le.BOUNDS(rg)%UBi(MyRank)).and.                         &
     &      (j.ge.BOUNDS(rg)%LBj(MyRank)).and.                         &
     &      (j.le.BOUNDS(rg)%UBj(MyRank))) THEN
          IF (fown.ge.0) cnts(fown)=cnts(fown)+1
        END IF
      END DO
!
      nsend=SUM(cntd)
      nrecv=SUM(cnts)
      IF (allocated(sndm)) THEN
        deallocate (sndm)
        deallocate (sndidx)
        deallocate (rcvm)
        deallocate (rcvidx)
      END IF
      allocate ( sndm(MAX(nsend,1)) )
      allocate ( sndidx(MAX(nsend,1)) )
      allocate ( rcvm(MAX(nrecv,1)) )
      allocate ( rcvidx(MAX(nrecv,1)) )
!
!  Pass 2: fill send list grouped by destination (ascending rank), with
!  flat buffer offsets (1-based) per item.
!
      DO d=0,numthreads-1
        sndcnt(d)=cntd(d)*blk
      END DO
      snddsp(0)=0
      DO d=1,numthreads-1
        snddsp(d)=snddsp(d-1)+sndcnt(d-1)
      END DO
      cntd=0
      DO m=1,Npoints
        i=Idg(m)
        j=Jdg(m)
        fown=-1
        DO t=0,numthreads-1
          SELECT CASE (gtype)
            CASE (r2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrT(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
            CASE (u2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrP(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrT(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
            CASE (v2dvar)
              IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                      &
     &            (i.le.BOUNDS(dg)%IendT(t)).and.                      &
     &            (j.ge.BOUNDS(dg)%JstrP(t)).and.                      &
     &            (j.le.BOUNDS(dg)%JendT(t))) fown=t
          END SELECT
        END DO
        IF (fown.eq.MyRank) THEN
          i=Irg(m)
          j=Jrg(m)
          DO t=0,numthreads-1
            IF ((i.ge.BOUNDS(rg)%LBi(t)).and.                          &
     &          (i.le.BOUNDS(rg)%UBi(t)).and.                          &
     &          (j.ge.BOUNDS(rg)%LBj(t)).and.                          &
     &          (j.le.BOUNDS(rg)%UBj(t))) THEN
              cntd(t)=cntd(t)+1
              jj=snddsp(t)+(cntd(t)-1)*blk+1
              sndm(snddsp(t)/blk+cntd(t))=m
              sndidx(snddsp(t)/blk+cntd(t))=jj
            END IF
          END DO
        END IF
      END DO
!
!  Pass 3: fill receive list grouped by source (ascending rank).
!
      DO s=0,numthreads-1
        rcvcnt(s)=cnts(s)*blk
      END DO
      rcvdsp(0)=0
      DO s=1,numthreads-1
        rcvdsp(s)=rcvdsp(s-1)+rcvcnt(s-1)
      END DO
      cnts=0
      DO m=1,Npoints
        i=Irg(m)
        j=Jrg(m)
        IF ((i.ge.BOUNDS(rg)%LBi(MyRank)).and.                         &
     &      (i.le.BOUNDS(rg)%UBi(MyRank)).and.                         &
     &      (j.ge.BOUNDS(rg)%LBj(MyRank)).and.                         &
     &      (j.le.BOUNDS(rg)%UBj(MyRank))) THEN
          i=Idg(m)
          j=Jdg(m)
          fown=-1
          DO t=0,numthreads-1
            SELECT CASE (gtype)
              CASE (r2dvar)
                IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                    &
     &              (i.le.BOUNDS(dg)%IendT(t)).and.                    &
     &              (j.ge.BOUNDS(dg)%JstrT(t)).and.                    &
     &              (j.le.BOUNDS(dg)%JendT(t))) fown=t
              CASE (u2dvar)
                IF ((i.ge.BOUNDS(dg)%IstrP(t)).and.                    &
     &              (i.le.BOUNDS(dg)%IendT(t)).and.                    &
     &              (j.ge.BOUNDS(dg)%JstrT(t)).and.                    &
     &              (j.le.BOUNDS(dg)%JendT(t))) fown=t
              CASE (v2dvar)
                IF ((i.ge.BOUNDS(dg)%IstrT(t)).and.                    &
     &              (i.le.BOUNDS(dg)%IendT(t)).and.                    &
     &              (j.ge.BOUNDS(dg)%JstrP(t)).and.                    &
     &              (j.le.BOUNDS(dg)%JendT(t))) fown=t
            END SELECT
          END DO
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            jj=rcvdsp(fown)+(cnts(fown)-1)*blk+1
            rcvm(rcvdsp(fown)/blk+cnts(fown))=m
            rcvidx(rcvdsp(fown)/blk+cnts(fown))=jj
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
      END SUBROUTINE build_sparse_plan_refine


      SUBROUTINE build_sparse_plan_tflux (dg, rg, cr, NptsWE, NptsSN,  &
     &                                    blk, nsend, nrecv,           &
     &                                    sndm, sndidx, rcvm, rcvidx,  &
     &                                    sndcnt, snddsp,              &
     &                                    rcvcnt, rcvdsp)
!=======================================================================
!  V461_KNIFE: static sparse Alltoallv plan for correct_tracer Tflux.
!  Each fine-boundary flux element has exactly one owner (the fine tile
!  that wrote it in bry_fluxes); deliver it to every coarse tile whose
!  RefineScale averaging window reads it. Bit-exact single contributor.
!=======================================================================
!
      USE mod_param
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: dg, rg, cr, NptsWE, NptsSN, blk
      integer, intent(inout) :: nsend, nrecv
      integer, allocatable, intent(inout) :: sndm(:), sndidx(:)
      integer, allocatable, intent(inout) :: rcvm(:), rcvidx(:)
      integer, allocatable, intent(inout) :: sndcnt(:), snddsp(:)
      integer, allocatable, intent(inout) :: rcvcnt(:), rcvdsp(:)
!
      integer :: i, j, m, t, d, s, jj, e, f, pp, Ptot, JLB, ILB
      integer :: half, Io, Jo, IbcW, IbcE, JbcS, JbcN
      integer :: Ibc_min, Ibc_max, Jbc_min, Jbc_max
      integer :: fown
      integer, allocatable :: cntd(:), cnts(:)
!
      JLB=BOUNDS(rg)%LBj(-1)
      ILB=BOUNDS(rg)%LBi(-1)
      Ptot=2*NptsWE+2*NptsSN
      half=(RefineScale(rg)-1)/2
      Io=half+1
      Jo=half+1
      IbcW=I_left(rg)
      IbcE=I_right(rg)
      JbcS=J_bottom(rg)
      JbcN=J_top(rg)
      Ibc_min=I_left(rg)
      Ibc_max=I_right(rg)-1
      Jbc_min=J_bottom(rg)
      Jbc_max=J_top(rg)-1
!
      IF (.not.allocated(sndcnt)) THEN
        allocate ( sndcnt(0:numthreads-1) )
        allocate ( snddsp(0:numthreads-1) )
        allocate ( rcvcnt(0:numthreads-1) )
        allocate ( rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
!
!  Pass 1: count sends (fine owner = me) and receives (any coarse tile
!  whose window reads the element = me).
!
      cntd=0
      cnts=0
      DO pp=1,Ptot
        CALL tflux_point (pp, NptsWE, NptsSN, JLB, ILB, e, f)
        fown=-1
        DO t=0,numthreads-1
          SELECT CASE (e)
            CASE (1)
              IF (DOMAIN(dg)%Western_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Jend(t))) fown=t
              END IF
            CASE (2)
              IF (DOMAIN(dg)%Eastern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Jend(t))) fown=t
              END IF
            CASE (3)
              IF (DOMAIN(dg)%Southern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Iend(t))) fown=t
              END IF
            CASE (4)
              IF (DOMAIN(dg)%Northern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Iend(t))) fown=t
              END IF
          END SELECT
        END DO
        IF (fown.eq.MyRank) THEN
          DO t=0,numthreads-1
            IF (tflux_read (e, f, t)) cntd(t)=cntd(t)+1
          END DO
        END IF
        IF (tflux_read (e, f, MyRank)) THEN
          IF (fown.ge.0) cnts(fown)=cnts(fown)+1
        END IF
      END DO
!
      nsend=SUM(cntd)
      nrecv=SUM(cnts)
      IF (allocated(sndm)) THEN
        deallocate (sndm)
        deallocate (sndidx)
        deallocate (rcvm)
        deallocate (rcvidx)
      END IF
      allocate ( sndm(MAX(nsend,1)) )
      allocate ( sndidx(MAX(nsend,1)) )
      allocate ( rcvm(MAX(nrecv,1)) )
      allocate ( rcvidx(MAX(nrecv,1)) )
!
!  Pass 2: send list grouped by destination.
!
      DO d=0,numthreads-1
        sndcnt(d)=cntd(d)*blk
      END DO
      snddsp(0)=0
      DO d=1,numthreads-1
        snddsp(d)=snddsp(d-1)+sndcnt(d-1)
      END DO
      cntd=0
      DO pp=1,Ptot
        CALL tflux_point (pp, NptsWE, NptsSN, JLB, ILB, e, f)
        fown=-1
        DO t=0,numthreads-1
          SELECT CASE (e)
            CASE (1)
              IF (DOMAIN(dg)%Western_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Jend(t))) fown=t
              END IF
            CASE (2)
              IF (DOMAIN(dg)%Eastern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Jend(t))) fown=t
              END IF
            CASE (3)
              IF (DOMAIN(dg)%Southern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Iend(t))) fown=t
              END IF
            CASE (4)
              IF (DOMAIN(dg)%Northern_Edge(t)) THEN
                IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                     &
     &              (f.le.BOUNDS(rg)%Iend(t))) fown=t
              END IF
          END SELECT
        END DO
        IF (fown.eq.MyRank) THEN
          DO t=0,numthreads-1
            IF (tflux_read (e, f, t)) THEN
              cntd(t)=cntd(t)+1
              jj=snddsp(t)+(cntd(t)-1)*blk+1
              sndm(snddsp(t)/blk+cntd(t))=pp
              sndidx(snddsp(t)/blk+cntd(t))=jj
            END IF
          END DO
        END IF
      END DO
!
!  Pass 3: receive list grouped by source.
!
      DO s=0,numthreads-1
        rcvcnt(s)=cnts(s)*blk
      END DO
      rcvdsp(0)=0
      DO s=1,numthreads-1
        rcvdsp(s)=rcvdsp(s-1)+rcvcnt(s-1)
      END DO
      cnts=0
      DO pp=1,Ptot
        CALL tflux_point (pp, NptsWE, NptsSN, JLB, ILB, e, f)
        IF (tflux_read (e, f, MyRank)) THEN
          fown=-1
          DO t=0,numthreads-1
            SELECT CASE (e)
              CASE (1)
                IF (DOMAIN(dg)%Western_Edge(t)) THEN
                  IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                   &
     &                (f.le.BOUNDS(rg)%Jend(t))) fown=t
                END IF
              CASE (2)
                IF (DOMAIN(dg)%Eastern_Edge(t)) THEN
                  IF ((f.ge.BOUNDS(rg)%Jstr(t)).and.                   &
     &                (f.le.BOUNDS(rg)%Jend(t))) fown=t
                END IF
              CASE (3)
                IF (DOMAIN(dg)%Southern_Edge(t)) THEN
                  IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                   &
     &                (f.le.BOUNDS(rg)%Iend(t))) fown=t
                END IF
              CASE (4)
                IF (DOMAIN(dg)%Northern_Edge(t)) THEN
                  IF ((f.ge.BOUNDS(rg)%Istr(t)).and.                   &
     &                (f.le.BOUNDS(rg)%Iend(t))) fown=t
                END IF
            END SELECT
          END DO
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            jj=rcvdsp(fown)+(cnts(fown)-1)*blk+1
            rcvm(rcvdsp(fown)/blk+cnts(fown))=pp
            rcvidx(rcvdsp(fown)/blk+cnts(fown))=jj
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
!
      CONTAINS
!
        SUBROUTINE tflux_point (pp, NptsWE, NptsSN, JLB, ILB, e, f)
!
        implicit none
!
        integer, intent(in) :: pp, NptsWE, NptsSN, JLB, ILB
        integer, intent(out) :: e, f
!
        IF (pp.le.NptsWE) THEN
          e=1
          f=JLB+pp-1
        ELSE IF (pp.le.2*NptsWE) THEN
          e=2
          f=JLB+pp-NptsWE-1
        ELSE IF (pp.le.2*NptsWE+NptsSN) THEN
          e=3
          f=ILB+pp-2*NptsWE-1
        ELSE
          e=4
          f=ILB+pp-2*NptsWE-NptsSN-1
        END IF
        RETURN
        END SUBROUTINE tflux_point
!
        LOGICAL FUNCTION tflux_read (e, f, t)
!
        implicit none
!
        integer, intent(in) :: e, f, t
!
        integer :: I1, I2, J1, J2, Ilow, Ihigh, Jlow, Jhigh
!
        tflux_read=.FALSE.
        SELECT CASE (e)
          CASE (1)
            IF ((BOUNDS(dg)%LBi(t).le.IbcW-1).and.                     &
     &          (IbcW-1.le.BOUNDS(dg)%UBi(t))) THEN
              J1=MAX(BOUNDS(dg)%LBj(t),Jbc_min)
              J2=MIN(BOUNDS(dg)%UBj(t),Jbc_max)
              IF (J1.le.J2) THEN
                Jlow=Jo+(J1-Jbc_min)*RefineScale(rg)-half
                Jhigh=Jo+(J2-Jbc_min)*RefineScale(rg)+half
                IF ((f.ge.Jlow).and.(f.le.Jhigh)) tflux_read=.TRUE.
              END IF
            END IF
          CASE (2)
            IF ((BOUNDS(dg)%LBi(t).le.IbcE).and.                       &
     &          (IbcE.le.BOUNDS(dg)%UBi(t))) THEN
              J1=MAX(BOUNDS(dg)%LBj(t),Jbc_min)
              J2=MIN(BOUNDS(dg)%UBj(t),Jbc_max)
              IF (J1.le.J2) THEN
                Jlow=Jo+(J1-Jbc_min)*RefineScale(rg)-half
                Jhigh=Jo+(J2-Jbc_min)*RefineScale(rg)+half
                IF ((f.ge.Jlow).and.(f.le.Jhigh)) tflux_read=.TRUE.
              END IF
            END IF
          CASE (3)
            IF ((BOUNDS(dg)%LBj(t).le.JbcS-1).and.                     &
     &          (JbcS-1.le.BOUNDS(dg)%UBj(t))) THEN
              I1=MAX(BOUNDS(dg)%LBi(t),Ibc_min)
              I2=MIN(BOUNDS(dg)%UBi(t),Ibc_max)
              IF (I1.le.I2) THEN
                Ilow=Io+(I1-Ibc_min)*RefineScale(rg)-half
                Ihigh=Io+(I2-Ibc_min)*RefineScale(rg)+half
                IF ((f.ge.Ilow).and.(f.le.Ihigh)) tflux_read=.TRUE.
              END IF
            END IF
          CASE (4)
            IF ((BOUNDS(dg)%LBj(t).le.JbcN).and.                       &
     &          (JbcN.le.BOUNDS(dg)%UBj(t))) THEN
              I1=MAX(BOUNDS(dg)%LBi(t),Ibc_min)
              I2=MIN(BOUNDS(dg)%UBi(t),Ibc_max)
              IF (I1.le.I2) THEN
                Ilow=Io+(I1-Ibc_min)*RefineScale(rg)-half
                Ihigh=Io+(I2-Ibc_min)*RefineScale(rg)+half
                IF ((f.ge.Ilow).and.(f.le.Ihigh)) tflux_read=.TRUE.
              END IF
            END IF
        END SELECT
        RETURN
        END FUNCTION tflux_read
!
      END SUBROUTINE build_sparse_plan_tflux


!
      SUBROUTINE fine2coarse3d_batchN (ng, dg, model, tile,        &
     &                          Rscale, NTg, cr, Npoints,          &
     &                          LBiF, UBiF, LBjF, UBjF, LBkF, UBkF,&
     &                          LBiC, UBiC, LBjC, UBjC, LBkC, UBkC,&
#   ifdef MASKING
     &                          Amsk, Cmsk,                        &
#   endif
     &                          A, C)
!=======================================================================
!  V436_KNIFE: center-owner simple average for ALL NTg r3d tracers
!  with a SINGLE SPARSE Alltoallv assembly.  Each fine-owned point's
!  average is sent ONCE to the coarse tile that owns the
!  corresponding coarse point (Allreduce moves each element
!  O(2*log2(Np)) times; Alltoallv moves it exactly once).  Bit-exact:
!  single non-zero contributor per element, pure data movement.
!=======================================================================
!
      USE mod_param
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: ng, dg, model, tile
      integer, intent(in) :: Rscale, NTg, cr, Npoints
      integer, intent(in) :: LBiF, UBiF, LBjF, UBjF, LBkF, UBkF
      integer, intent(in) :: LBiC, UBiC, LBjC, UBjC, LBkC, UBkC
!
#   ifdef ASSUMED_SHAPE
#    ifdef MASKING
      real(r8), intent(in) :: Amsk(LBiF:,LBjF:)
      real(r8), intent(in) :: Cmsk(LBiC:,LBjC:)
#    endif
      real(r8), intent(in) :: A(LBiF:,LBjF:,LBkF:,:)
      real(r8), intent(inout) :: C(LBiC:,LBjC:,LBkC:,:)
#   else
#    ifdef MASKING
      real(r8), intent(in) :: Amsk(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: Cmsk(LBiC:UBiC,LBjC:UBjC)
#    endif
      real(r8), intent(in) :: A(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF,1:NTg)
      real(r8), intent(inout) :: C(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC,1:NTg)
#   endif
!
      integer :: Iadd, Ic, Jadd, Jc, half, i, itrc, j, k, m, jj
      integer :: Npack, Nlev, ip, MyError, s
      real(r8), allocatable, save :: Fpack(:)
      integer, save :: FpackLen=0
      real(r8) :: my_avg, my_count, my_sum
!
#   include "set_bounds.h"
!
      half=(Rscale-1)/2
!
      Nlev=UBkC-LBkC+1
      Npack=NTg*Npoints*Nlev
      IF ((V436_cr.ne.cr).or.(V436_dg.ne.dg).or.                  &
     &    (V436_rg.ne.ng).or.(V436_NTg.ne.NTg).or.                &
     &    (V436_Nlev.ne.Nlev).or.(V436_Npoints.ne.Npoints)) THEN
        V436_cr=cr
        V436_dg=dg
        V436_rg=ng
        V436_NTg=NTg
        V436_Nlev=Nlev
        V436_Npoints=Npoints
        CALL build_sparse_plan (dg, ng, cr, Npoints)
      END IF
!
      IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
        IF (allocated(Fpack)) THEN
          deallocate (Fpack)
        END IF
        allocate ( Fpack(MAX(Npack,1)) )
        FpackLen=MAX(Npack,1)
      END IF
      IF (V436_buflen.lt.MAX(V436_nsend,V436_nrecv,1)*NTg*Nlev) THEN
        IF (allocated(V436_sndbuf)) THEN
          deallocate (V436_sndbuf)
          deallocate (V436_rcvbuf)
        END IF
        V436_buflen=MAX(V436_nsend,V436_nrecv,1)*NTg*Nlev
        allocate ( V436_sndbuf(V436_buflen) )
        allocate ( V436_rcvbuf(V436_buflen) )
      END IF
      V436_sndbuf(1:MAX(V436_nsend,1)*NTg*Nlev)=0.0_r8
!
!  Pack ONLY the fine-owned points into the per-destination buffer.
!
      DO itrc=1,NTg
        DO k=LBkC,UBkC
          DO jj=1,V436_nsend
            m=V436_sndm(jj)
            i=Rcontact(cr)%Idg(m)
            j=Rcontact(cr)%Jdg(m)
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#   ifdef MASKING
                my_sum=my_sum+                                  &
     &                 A(i+Iadd,j+Jadd,k,itrc)*Amsk(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,Amsk(i+Iadd,j+Jadd))
#   else
                my_sum=my_sum+A(i+Iadd,j+Jadd,k,itrc)
                my_count=my_count+1.0_r8
#   endif
              END DO
            END DO
            IF (my_count.gt.0.0_r8) THEN
              ip=V436_sndidx(jj)+(itrc-1)*Nlev+(k-LBkC)
              V436_sndbuf(ip)=my_sum/my_count
            END IF
          END DO
        END DO
      END DO
!
!  Sparse assembly: every element is moved exactly once.
!
      CALL mpi_alltoallv (V436_sndbuf(1), V436_sndcnt(0),        &
     &                    V436_snddsp(0), MP_FLOAT,              &
     &                    V436_rcvbuf(1), V436_rcvcnt(0),        &
     &                    V436_rcvdsp(0), MP_FLOAT, OCN_COMM_WORLD,&
     &                    MyError)
      IF (MyError.ne.MPI_SUCCESS) THEN
        exit_flag=2
        RETURN
      END IF
!
!  Scatter received values into the full Fpack layout.
!
      Fpack(1:Npack)=0.0_r8
      DO s=0,numthreads-1
        DO jj=1,V436_rcvcnt(s)/MAX(NTg*Nlev,1)
          m=V436_rcvm(V436_rcvdsp(s)/MAX(NTg*Nlev,1)+jj)
          DO itrc=1,NTg
            DO k=LBkC,UBkC
              ip=V436_rcvidx(V436_rcvdsp(s)/MAX(NTg*Nlev,1)+jj)+ &
     &           (itrc-1)*Nlev+(k-LBkC)
              Fpack(((itrc-1)*Nlev+(k-LBkC))*Npoints+m)=          &
     &              V436_rcvbuf(ip)
            END DO
          END DO
        END DO
      END DO
!
!  Write back tracer values to the coarse grid (owned coarse pts).
!
      DO itrc=1,NTg
        DO k=LBkC,UBkC
          DO m=1,Npoints
            Ic=Rcontact(cr)%Irg(m)
            Jc=Rcontact(cr)%Jrg(m)
            IF (((Istr.le.Ic).and.(Ic.le.Iend)).and.              &
     &          ((Jstr.le.Jc).and.(Jc.le.Jend))) THEN
              ip=((itrc-1)*Nlev+(k-LBkC))*Npoints+m
              my_avg=Fpack(ip)
#   ifdef MASKING
              my_avg=my_avg*Cmsk(Ic,Jc)
#   endif
              C(Ic,Jc,k,itrc)=my_avg
            END IF
          END DO
        END DO
      END DO
!
      RETURN
      END SUBROUTINE fine2coarse3d_batchN
!

!

      INTEGER FUNCTION V447_owner (g, i, j)
!=======================================================================
!  V450_KNIFE: tile owning rho point (i,j) on grid g.
!=======================================================================
!
      USE mod_parallel
!
      implicit none
!
      integer, intent(in) :: g, i, j
!
      integer :: t
!
      V447_owner=-1
      DO t=0,numthreads-1
        IF ((i.ge.BOUNDS(g)%IstrT(t)).and.          &
     &      (i.le.BOUNDS(g)%IendT(t)).and.          &
     &      (j.ge.BOUNDS(g)%JstrT(t)).and.          &
     &      (j.le.BOUNDS(g)%JendT(t))) THEN
          V447_owner=t
        END IF
      END DO
!
      RETURN
      END FUNCTION V447_owner
!
      SUBROUTINE build_sparse_plan3t (cr)
!=======================================================================
!  V450_KNIFE: build the sparse Alltoallv plan for the get_contact3d
!  tracer pack.  Flat Fpack: ip=(((itrc-1)*Npts+(m-1))*Nlev+(k-1))*4+q.
!  The (m) owner (donor base point) sends all 4 q corners; the
!  receiver tile owns (Irg,Jrg).  Block per (m) item =
!  NTg*Nlev*4 values (itrc, k, q order).
!=======================================================================
!
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: cr
!
      integer :: m, d, s, fown, cown, blkv
      integer, allocatable :: cntd(:), cnts(:)
!
      IF (.not.allocated(V447_sndcnt)) THEN
        allocate ( V447_sndcnt(0:numthreads-1) )
        allocate ( V447_snddsp(0:numthreads-1) )
        allocate ( V447_rcvcnt(0:numthreads-1) )
        allocate ( V447_rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
      blkv=V447_NTg*V447_Nlev*4
!
      cntd=0
      cnts=0
      DO m=1,V447_Npts
        fown=V447_owner(V447_dg,Rcontact(cr)%Idg(m),Rcontact(cr)%Jdg(m))
        cown=V447_owner(V447_rg,Rcontact(cr)%Irg(m),Rcontact(cr)%Jrg(m))
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
      V447_nsend=SUM(cntd)
      V447_nrecv=SUM(cnts)
      IF (allocated(V447_sndm)) THEN
        deallocate (V447_sndm)
        deallocate (V447_sndidx)
        deallocate (V447_rcvm)
        deallocate (V447_rcvidx)
      END IF
      allocate ( V447_sndm(MAX(V447_nsend,1)) )
      allocate ( V447_sndidx(MAX(V447_nsend,1)) )
      allocate ( V447_rcvm(MAX(V447_nrecv,1)) )
      allocate ( V447_rcvidx(MAX(V447_nrecv,1)) )
!
      DO d=0,numthreads-1
        V447_sndcnt(d)=cntd(d)*blkv
      END DO
      V447_snddsp(0)=0
      DO d=1,numthreads-1
        V447_snddsp(d)=V447_snddsp(d-1)+V447_sndcnt(d-1)
      END DO
      cntd=0
      DO m=1,V447_Npts
        fown=V447_owner(V447_dg,Rcontact(cr)%Idg(m),Rcontact(cr)%Jdg(m))
        IF ((fown.eq.MyRank).and.(fown.ge.0)) THEN
          cown=V447_owner(V447_rg,Rcontact(cr)%Irg(m),          &
     &                   Rcontact(cr)%Jrg(m))
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            V447_sndm(V447_snddsp(cown)/blkv+cntd(cown))=m
            V447_sndidx(V447_snddsp(cown)/blkv+cntd(cown))=  &
     &        V447_snddsp(cown)+(cntd(cown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      DO s=0,numthreads-1
        V447_rcvcnt(s)=cnts(s)*blkv
      END DO
      V447_rcvdsp(0)=0
      DO s=1,numthreads-1
        V447_rcvdsp(s)=V447_rcvdsp(s-1)+V447_rcvcnt(s-1)
      END DO
      cnts=0
      DO m=1,V447_Npts
        cown=V447_owner(V447_rg,Rcontact(cr)%Irg(m),Rcontact(cr)%Jrg(m))
        IF ((cown.eq.MyRank).and.(cown.ge.0)) THEN
          fown=V447_owner(V447_dg,Rcontact(cr)%Idg(m),          &
     &                   Rcontact(cr)%Jdg(m))
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            V447_rcvm(V447_rcvdsp(fown)/blkv+cnts(fown))=m
            V447_rcvidx(V447_rcvdsp(fown)/blkv+cnts(fown))=  &
     &        V447_rcvdsp(fown)+(cnts(fown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
      END SUBROUTINE build_sparse_plan3t
!
      SUBROUTINE sparse_assemble3d_t (dg, cr, NTg, Nlev, Npts, Npack,  &
     &                                Fpack)
!=======================================================================
!  V450_KNIFE: sparse assembly of the get_contact3d tracer pack.
!  Each (m) value block (NTg*Nlev*4) moves once from the donor owner
!  to the receiver tile.  Bit-exact: single contributor, pure movement.
!=======================================================================
!
      USE mod_iounits
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: dg, cr, NTg, Nlev, Npts, Npack
      real(r8), intent(inout) :: Fpack(Npack)
!
      integer :: MyError, jj, s, itrc, k, q, m, ip, blkv
      integer :: nmis
!
      IF ((V447_cr.ne.cr).or.(V447_dg.ne.dg)) THEN
        V447_cr=cr
        V447_dg=Rcontact(cr)%donor_grid
        V447_rg=Rcontact(cr)%receiver_grid
        V447_NTg=NTg
        V447_Nlev=Nlev
        V447_Npts=Npts
        CALL build_sparse_plan3t (cr)
      END IF
      blkv=NTg*Nlev*4
      IF (V447_buflen.lt.MAX(V447_nsend,V447_nrecv,1)*blkv) THEN
        IF (allocated(V447_sndbuf)) THEN
          deallocate (V447_sndbuf)
          deallocate (V447_rcvbuf)
        END IF
        V447_buflen=MAX(V447_nsend,V447_nrecv,1)*blkv
        allocate ( V447_sndbuf(MAX(V447_buflen,1)) )
        allocate ( V447_rcvbuf(MAX(V447_buflen,1)) )
      END IF
!
!  Pack owned items (sender = donor owner of base point).
!
      DO jj=1,V447_nsend
        m=V447_sndm(jj)
        DO itrc=1,NTg
          DO k=1,Nlev
            DO q=1,4
              ip=(((itrc-1)*Npts+(m-1))*Nlev+(k-1))*4+q
              V447_sndbuf(V447_sndidx(jj)+              &
     &          (itrc-1)*Nlev*4+(k-1)*4+(q-1))=Fpack(ip)
            END DO
          END DO
        END DO
      END DO
!
      CALL mpi_alltoallv (V447_sndbuf(1), V447_sndcnt(0),       &
     &                    V447_snddsp(0), MP_FLOAT,             &
     &                    V447_rcvbuf(1), V447_rcvcnt(0),       &
     &                    V447_rcvdsp(0), MP_FLOAT,             &
     &                    OCN_COMM_WORLD, MyError)
      IF (MyError.ne.MPI_SUCCESS) THEN
        exit_flag=2
        RETURN
      END IF
!
!  Scatter received values into the full Fpack layout.
!
      DO s=0,numthreads-1
        DO jj=1,V447_rcvcnt(s)/MAX(blkv,1)
          m=V447_rcvm(V447_rcvdsp(s)/MAX(blkv,1)+jj)
          DO itrc=1,NTg
            DO k=1,Nlev
              DO q=1,4
                ip=(((itrc-1)*Npts+(m-1))*Nlev+(k-1))*4+q
                Fpack(ip)=V447_rcvbuf(V447_rcvidx(  &
     &            V447_rcvdsp(s)/MAX(blkv,1)+jj)+    &
     &            (itrc-1)*Nlev*4+(k-1)*4+(q-1))
              END DO
            END DO
          END DO
        END DO
      END DO

!
      RETURN
      END SUBROUTINE sparse_assemble3d_t
!

      INTEGER FUNCTION V449_owner (g, flavor, i, j)
!=======================================================================
!  V449_KNIFE: tile owning point (i,j) on grid g.
!  flavor 1 = rho (Istr/Iend/Jstr/Jend)  [receiver write-back]
!  flavor 2 = u-donor (IstrU/Iend/Jstr/Jend)
!  flavor 3 = v-donor (Istr/Iend/JstrV/Jend)
!=======================================================================
!
      USE mod_parallel
!
      implicit none
!
      integer, intent(in) :: g, flavor, i, j
!
      integer :: t
!
      V449_owner=-1
      IF (flavor.eq.2) THEN
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(g)%IstrU(t)).and.          &
     &        (i.le.BOUNDS(g)%Iend(t)).and.           &
     &        (j.ge.BOUNDS(g)%Jstr(t)).and.           &
     &        (j.le.BOUNDS(g)%Jend(t))) THEN
            V449_owner=t
          END IF
        END DO
      ELSE IF (flavor.eq.3) THEN
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(g)%Istr(t)).and.           &
     &        (i.le.BOUNDS(g)%Iend(t)).and.           &
     &        (j.ge.BOUNDS(g)%JstrV(t)).and.          &
     &        (j.le.BOUNDS(g)%Jend(t))) THEN
            V449_owner=t
          END IF
        END DO
      ELSE
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(g)%Istr(t)).and.           &
     &        (i.le.BOUNDS(g)%Iend(t)).and.           &
     &        (j.ge.BOUNDS(g)%Jstr(t)).and.           &
     &        (j.le.BOUNDS(g)%Jend(t))) THEN
            V449_owner=t
          END IF
        END DO
      END IF
!
      RETURN
      END FUNCTION V449_owner
!
      SUBROUTINE build_sparse_plan_uv (cr)
!=======================================================================
!  V449_KNIFE: sparse Alltoallv plan for the fine2coarse u/v pack.
!  Items: u points (m=1..Nu) then v points (m=1..Nv); each item block
!  has Nlev values (k order).  Sender = donor tile owning the base
!  point (u/v staggered bounds); receiver = rho tile owning (Irg,Jrg).
!=======================================================================
!
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: cr
!
      integer :: m, d, s, fown, cown, blkv
      integer :: nu, nv
      integer, allocatable :: cntd(:), cnts(:)
!
      IF (.not.allocated(V449_sndcnt)) THEN
        allocate ( V449_sndcnt(0:numthreads-1) )
        allocate ( V449_snddsp(0:numthreads-1) )
        allocate ( V449_rcvcnt(0:numthreads-1) )
        allocate ( V449_rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
      blkv=V449_Nlev
      nu=V449_Nu
      nv=V449_Nv
!
      cntd=0
      cnts=0
      DO m=1,nu
        fown=V449_owner(V449_dg,2,Ucontact(cr)%Idg(m),        &
     &                   Ucontact(cr)%Jdg(m))
        cown=V449_owner(V449_rg,1,Ucontact(cr)%Irg(m),        &
     &                   Ucontact(cr)%Jrg(m))
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
      DO m=1,nv
        fown=V449_owner(V449_dg,3,Vcontact(cr)%Idg(m),        &
     &                   Vcontact(cr)%Jdg(m))
        cown=V449_owner(V449_rg,1,Vcontact(cr)%Irg(m),        &
     &                   Vcontact(cr)%Jrg(m))
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
      V449_nsend=SUM(cntd)
      V449_nrecv=SUM(cnts)
      IF (allocated(V449_sndm)) THEN
        deallocate (V449_sndm)
        deallocate (V449_sndp)
        deallocate (V449_sndidx)
        deallocate (V449_rcvm)
        deallocate (V449_rcvp)
        deallocate (V449_rcvidx)
      END IF
      allocate ( V449_sndm(MAX(V449_nsend,1)) )
      allocate ( V449_sndp(MAX(V449_nsend,1)) )
      allocate ( V449_sndidx(MAX(V449_nsend,1)) )
      allocate ( V449_rcvm(MAX(V449_nrecv,1)) )
      allocate ( V449_rcvp(MAX(V449_nrecv,1)) )
      allocate ( V449_rcvidx(MAX(V449_nrecv,1)) )
!
      DO d=0,numthreads-1
        V449_sndcnt(d)=cntd(d)*blkv
      END DO
      V449_snddsp(0)=0
      DO d=1,numthreads-1
        V449_snddsp(d)=V449_snddsp(d-1)+V449_sndcnt(d-1)
      END DO
      cntd=0
      DO m=1,nu
        fown=V449_owner(V449_dg,2,Ucontact(cr)%Idg(m),        &
     &                   Ucontact(cr)%Jdg(m))
        IF ((fown.eq.MyRank).and.(fown.ge.0)) THEN
          cown=V449_owner(V449_rg,1,Ucontact(cr)%Irg(m),               &
     &                    Ucontact(cr)%Jrg(m))
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            V449_sndm(V449_snddsp(cown)/blkv+cntd(cown))=m
            V449_sndp(V449_snddsp(cown)/blkv+cntd(cown))=1
            V449_sndidx(V449_snddsp(cown)/blkv+cntd(cown))=  &
     &        V449_snddsp(cown)+(cntd(cown)-1)*blkv+1
          END IF
        END IF
      END DO
      DO m=1,nv
        fown=V449_owner(V449_dg,3,Vcontact(cr)%Idg(m),        &
     &                   Vcontact(cr)%Jdg(m))
        IF ((fown.eq.MyRank).and.(fown.ge.0)) THEN
          cown=V449_owner(V449_rg,1,Vcontact(cr)%Irg(m),               &
     &                    Vcontact(cr)%Jrg(m))
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            V449_sndm(V449_snddsp(cown)/blkv+cntd(cown))=m
            V449_sndp(V449_snddsp(cown)/blkv+cntd(cown))=2
            V449_sndidx(V449_snddsp(cown)/blkv+cntd(cown))=  &
     &        V449_snddsp(cown)+(cntd(cown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      DO s=0,numthreads-1
        V449_rcvcnt(s)=cnts(s)*blkv
      END DO
      V449_rcvdsp(0)=0
      DO s=1,numthreads-1
        V449_rcvdsp(s)=V449_rcvdsp(s-1)+V449_rcvcnt(s-1)
      END DO
      cnts=0
      DO m=1,nu
        cown=V449_owner(V449_rg,1,Ucontact(cr)%Irg(m),        &
     &                   Ucontact(cr)%Jrg(m))
        IF ((cown.eq.MyRank).and.(cown.ge.0)) THEN
          fown=V449_owner(V449_dg,2,Ucontact(cr)%Idg(m),               &
     &                    Ucontact(cr)%Jdg(m))
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            V449_rcvm(V449_rcvdsp(fown)/blkv+cnts(fown))=m
            V449_rcvp(V449_rcvdsp(fown)/blkv+cnts(fown))=1
            V449_rcvidx(V449_rcvdsp(fown)/blkv+cnts(fown))=  &
     &        V449_rcvdsp(fown)+(cnts(fown)-1)*blkv+1
          END IF
        END IF
      END DO
      DO m=1,nv
        cown=V449_owner(V449_rg,1,Vcontact(cr)%Irg(m),        &
     &                   Vcontact(cr)%Jrg(m))
        IF ((cown.eq.MyRank).and.(cown.ge.0)) THEN
          fown=V449_owner(V449_dg,3,Vcontact(cr)%Idg(m),               &
     &                    Vcontact(cr)%Jdg(m))
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            V449_rcvm(V449_rcvdsp(fown)/blkv+cnts(fown))=m
            V449_rcvp(V449_rcvdsp(fown)/blkv+cnts(fown))=2
            V449_rcvidx(V449_rcvdsp(fown)/blkv+cnts(fown))=  &
     &        V449_rcvdsp(fown)+(cnts(fown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
      END SUBROUTINE build_sparse_plan_uv
!
      SUBROUTINE fine2coarse3d_batch_uv (ng, dg, model, tile, Rscale,  &
     &                          cr, Nu, Nv,                            &
     &                          LBiF, UBiF, LBjF, UBjF, LBkF, UBkF,    &
     &                          LBiC, UBiC, LBjC, UBjC, LBkC, UBkC,    &
#   ifdef MASKING
     &                          UmskF, UmskC, VmskF, VmskC,            &
#   endif
     &                          Au, Av, Cu, Cv)
!=======================================================================
!  V449_KNIFE: center-owner averages for u and v with ONE sparse
!  Alltoallv assembly.  Same per-point FP as the original
!  fine2coarse3d; only communication batched 2->1 and made sparse.
!=======================================================================
!
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: ng, dg, model, tile, Rscale
      integer, intent(in) :: cr, Nu, Nv
      integer, intent(in) :: LBiF, UBiF, LBjF, UBjF, LBkF, UBkF
      integer, intent(in) :: LBiC, UBiC, LBjC, UBjC, LBkC, UBkC
!
#   ifdef ASSUMED_SHAPE
#    ifdef MASKING
      real(r8), intent(in) :: UmskF(LBiF:,LBjF:)
      real(r8), intent(in) :: UmskC(LBiC:,LBjC:)
      real(r8), intent(in) :: VmskF(LBiF:,LBjF:)
      real(r8), intent(in) :: VmskC(LBiC:,LBjC:)
#    endif
      real(r8), intent(in) :: Au(LBiF:,LBjF:,LBkF:)
      real(r8), intent(in) :: Av(LBiF:,LBjF:,LBkF:)
      real(r8), intent(inout) :: Cu(LBiC:,LBjC:,LBkC:)
      real(r8), intent(inout) :: Cv(LBiC:,LBjC:,LBkC:)
#   else
#    ifdef MASKING
      real(r8), intent(in) :: UmskF(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: UmskC(LBiC:UBiC,LBjC:UBjC)
      real(r8), intent(in) :: VmskF(LBiF:UBiF,LBjF:UBjF)
      real(r8), intent(in) :: VmskC(LBiC:UBiC,LBjC:UBjC)
#    endif
      real(r8), intent(in) :: Au(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(in) :: Av(LBiF:UBiF,LBjF:UBjF,LBkF:UBkF)
      real(r8), intent(inout) :: Cu(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC)
      real(r8), intent(inout) :: Cv(LBiC:UBiC,LBjC:UBjC,LBkC:UBkC)
#   endif
!
      integer :: Iadd, Jadd, half, i, j, k, m, jj, itrc
      integer :: Nlev, Npack, off2, ip, s, MyError
      real(r8), allocatable, save :: Fpack(:)
      integer, save :: FpackLen=0
      real(r8) :: my_avg, my_count, my_sum
!
#   include "set_bounds.h"
!
      half=(Rscale-1)/2
      Nlev=UBkC-LBkC+1
      off2=Nu*Nlev
      Npack=(Nu+Nv)*Nlev
      IF ((V449_cr.ne.cr).or.(V449_dg.ne.dg).or.                  &
     &    (V449_rg.ne.ng).or.(V449_Nlev.ne.Nlev).or.              &
     &    (V449_Nu.ne.Nu).or.(V449_Nv.ne.Nv)) THEN
        V449_cr=cr
        V449_dg=dg
        V449_rg=ng
        V449_Nlev=Nlev
        V449_Nu=Nu
        V449_Nv=Nv
        CALL build_sparse_plan_uv (cr)
      END IF
      IF ((.not.allocated(Fpack)).or.(FpackLen.lt.Npack)) THEN
        IF (allocated(Fpack)) THEN
          deallocate (Fpack)
        END IF
        allocate ( Fpack(MAX(Npack,1)) )
        FpackLen=MAX(Npack,1)
      END IF
      IF (V449_buflen.lt.MAX(V449_nsend,V449_nrecv,1)*Nlev) THEN
        IF (allocated(V449_sndbuf)) THEN
          deallocate (V449_sndbuf)
          deallocate (V449_rcvbuf)
        END IF
        V449_buflen=MAX(V449_nsend,V449_nrecv,1)*Nlev
        allocate ( V449_sndbuf(MAX(V449_buflen,1)) )
        allocate ( V449_rcvbuf(MAX(V449_buflen,1)) )
      END IF
      V449_sndbuf(1:MAX(V449_nsend,1)*Nlev)=0.0_r8
!
!  Pack owned u/v averages into the sparse send buffer.
!
      DO jj=1,V449_nsend
        m=V449_sndm(jj)
        IF (V449_sndp(jj).eq.1) THEN
          i=Ucontact(cr)%Idg(m)
          j=Ucontact(cr)%Jdg(m)
          DO k=LBkC,UBkC
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#   ifdef MASKING
                my_sum=my_sum+Au(i+Iadd,j+Jadd,k)*UmskF(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,UmskF(i+Iadd,j+Jadd))
#   else
                my_sum=my_sum+Au(i+Iadd,j+Jadd,k)
                my_count=my_count+1.0_r8
#   endif
              END DO
            END DO
            IF (my_count.gt.0.0_r8) THEN
              V449_sndbuf(V449_sndidx(jj)+(k-LBkC))=my_sum/my_count
            END IF
          END DO
        ELSE
          i=Vcontact(cr)%Idg(m)
          j=Vcontact(cr)%Jdg(m)
          DO k=LBkC,UBkC
            my_count=0.0_r8
            my_sum=0.0_r8
            DO Jadd=-half,half
              DO Iadd=-half,half
#   ifdef MASKING
                my_sum=my_sum+Av(i+Iadd,j+Jadd,k)*VmskF(i+Iadd,j+Jadd)
                my_count=my_count+MIN(1.0_r8,VmskF(i+Iadd,j+Jadd))
#   else
                my_sum=my_sum+Av(i+Iadd,j+Jadd,k)
                my_count=my_count+1.0_r8
#   endif
              END DO
            END DO
            IF (my_count.gt.0.0_r8) THEN
              V449_sndbuf(V449_sndidx(jj)+(k-LBkC))=my_sum/my_count
            END IF
          END DO
        END IF
      END DO
!
      CALL mpi_alltoallv (V449_sndbuf(1), V449_sndcnt(0),       &
     &                    V449_snddsp(0), MP_FLOAT,             &
     &                    V449_rcvbuf(1), V449_rcvcnt(0),       &
     &                    V449_rcvdsp(0), MP_FLOAT,             &
     &                    OCN_COMM_WORLD, MyError)
      IF (MyError.ne.MPI_SUCCESS) THEN
        exit_flag=2
        RETURN
      END IF
!
!  Scatter received values into the full Fpack layout.
!
      Fpack(1:Npack)=0.0_r8
      DO s=0,numthreads-1
        DO jj=1,V449_rcvcnt(s)/MAX(Nlev,1)
          m=V449_rcvm(V449_rcvdsp(s)/MAX(Nlev,1)+jj)
          IF (V449_rcvp(V449_rcvdsp(s)/MAX(Nlev,1)+jj).eq.1) THEN
            DO k=LBkC,UBkC
              ip=V449_rcvidx(V449_rcvdsp(s)/MAX(Nlev,1)+jj)+(k-LBkC)
              Fpack((k-LBkC)*Nu+m)=V449_rcvbuf(ip)
            END DO
          ELSE
            DO k=LBkC,UBkC
              ip=V449_rcvidx(V449_rcvdsp(s)/MAX(Nlev,1)+jj)+(k-LBkC)
              Fpack(off2+(k-LBkC)*Nv+m)=V449_rcvbuf(ip)
            END DO
          END IF
        END DO
      END DO
!
!  Write back u/v to the coarse grid (rho owner).
!
      DO k=LBkC,UBkC
        DO m=1,Nu
          i=Ucontact(cr)%Irg(m)
          j=Ucontact(cr)%Jrg(m)
          IF (((Istr.le.i).and.(i.le.Iend)).and.              &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            my_avg=Fpack((k-LBkC)*Nu+m)
#   ifdef MASKING
            my_avg=my_avg*UmskC(i,j)
#   endif
            Cu(i,j,k)=my_avg
          END IF
        END DO
      END DO
      DO k=LBkC,UBkC
        DO m=1,Nv
          i=Vcontact(cr)%Irg(m)
          j=Vcontact(cr)%Jrg(m)
          IF (((Istr.le.i).and.(i.le.Iend)).and.              &
     &        ((Jstr.le.j).and.(j.le.Jend))) THEN
            my_avg=Fpack(off2+(k-LBkC)*Nv+m)
#   ifdef MASKING
            my_avg=my_avg*VmskC(i,j)
#   endif
            Cv(i,j,k)=my_avg
          END IF
        END DO
      END DO
!
      RETURN
      END SUBROUTINE fine2coarse3d_batch_uv
!

      INTEGER FUNCTION V451_owner (g, flavor, i, j)
!=======================================================================
!  V451_KNIFE: tile owning point (i,j) on grid g for the get_contact3d
!  u/v staggered bounds (matches get_contact3d fill / put_contact3d):
!  flavor 1 = u (IstrP/IendT/JstrT/JendT)
!  flavor 2 = v (IstrT/IendT/JstrP/JendT)
!=======================================================================
!
      USE mod_parallel
!
      implicit none
!
      integer, intent(in) :: g, flavor, i, j
!
      integer :: t
!
      V451_owner=-1
      IF (flavor.eq.1) THEN
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(g)%IstrP(t)).and.          &
     &        (i.le.BOUNDS(g)%IendT(t)).and.          &
     &        (j.ge.BOUNDS(g)%JstrT(t)).and.          &
     &        (j.le.BOUNDS(g)%JendT(t))) THEN
            V451_owner=t
          END IF
        END DO
      ELSE
        DO t=0,numthreads-1
          IF ((i.ge.BOUNDS(g)%IstrT(t)).and.          &
     &        (i.le.BOUNDS(g)%IendT(t)).and.          &
     &        (j.ge.BOUNDS(g)%JstrP(t)).and.          &
     &        (j.le.BOUNDS(g)%JendT(t))) THEN
            V451_owner=t
          END IF
        END DO
      END IF
!
      RETURN
      END FUNCTION V451_owner
!
      SUBROUTINE build_sparse_plan_uv3t (cr)
!=======================================================================
!  V451_KNIFE: sparse Alltoallv plan for the get_contact3d u/v pack.
!  Flat Fpack segments: [u][v] for n3dIC; [u][v][Huon][Hvom] for n3duv.
!  Item (m) block = Nlev*4*nseg values.  u/Huon use Ucontact + flavor 1;
!  v/Hvom use Vcontact + flavor 2.  Sender and receiver use the same
!  staggered bounds (fill and write-back agree).
!=======================================================================
!
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: cr
!
      integer :: m, d, s, fown, cown, blkv
      integer :: nu, nv
      integer, allocatable :: cntd(:), cnts(:)
!
      IF (.not.allocated(V451_sndcnt)) THEN
        allocate ( V451_sndcnt(0:numthreads-1) )
        allocate ( V451_snddsp(0:numthreads-1) )
        allocate ( V451_rcvcnt(0:numthreads-1) )
        allocate ( V451_rcvdsp(0:numthreads-1) )
      END IF
      allocate ( cntd(0:numthreads-1) )
      allocate ( cnts(0:numthreads-1) )
      blkv=V451_Nlev*4*V451_nseg
      nu=V451_Nu
      nv=V451_Nv
!
      cntd=0
      cnts=0
      DO m=1,nu
        fown=V451_owner(V451_dg,1,Ucontact(cr)%Idg(m),Ucontact(cr)%Jdg(m))
        cown=V451_owner(V451_rg,1,Ucontact(cr)%Irg(m),Ucontact(cr)%Jrg(m))
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
      DO m=1,nv
        fown=V451_owner(V451_dg,2,Vcontact(cr)%Idg(m),Vcontact(cr)%Jdg(m))
        cown=V451_owner(V451_rg,2,Vcontact(cr)%Irg(m),Vcontact(cr)%Jrg(m))
        IF ((fown.ge.0).and.(cown.ge.0)) THEN
          IF (fown.eq.MyRank) cntd(cown)=cntd(cown)+1
          IF (cown.eq.MyRank) cnts(fown)=cnts(fown)+1
        END IF
      END DO
      V451_nsend=SUM(cntd)
      V451_nrecv=SUM(cnts)
      IF (allocated(V451_sndm)) THEN
        deallocate (V451_sndm)
        deallocate (V451_sndp)
        deallocate (V451_sndidx)
        deallocate (V451_rcvm)
        deallocate (V451_rcvp)
        deallocate (V451_rcvidx)
      END IF
      allocate ( V451_sndm(MAX(V451_nsend,1)) )
      allocate ( V451_sndp(MAX(V451_nsend,1)) )
      allocate ( V451_sndidx(MAX(V451_nsend,1)) )
      allocate ( V451_rcvm(MAX(V451_nrecv,1)) )
      allocate ( V451_rcvp(MAX(V451_nrecv,1)) )
      allocate ( V451_rcvidx(MAX(V451_nrecv,1)) )
!
      DO d=0,numthreads-1
        V451_sndcnt(d)=cntd(d)*blkv
      END DO
      V451_snddsp(0)=0
      DO d=1,numthreads-1
        V451_snddsp(d)=V451_snddsp(d-1)+V451_sndcnt(d-1)
      END DO
      cntd=0
      DO m=1,nu
        fown=V451_owner(V451_dg,1,Ucontact(cr)%Idg(m),Ucontact(cr)%Jdg(m))
        IF ((fown.eq.MyRank).and.(fown.ge.0)) THEN
          cown=V451_owner(V451_rg,1,Ucontact(cr)%Irg(m),               &
     &                    Ucontact(cr)%Jrg(m))
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            V451_sndm(V451_snddsp(cown)/blkv+cntd(cown))=m
            V451_sndp(V451_snddsp(cown)/blkv+cntd(cown))=1
            V451_sndidx(V451_snddsp(cown)/blkv+cntd(cown))=  &
     &        V451_snddsp(cown)+(cntd(cown)-1)*blkv+1
          END IF
        END IF
      END DO
      DO m=1,nv
        fown=V451_owner(V451_dg,2,Vcontact(cr)%Idg(m),Vcontact(cr)%Jdg(m))
        IF ((fown.eq.MyRank).and.(fown.ge.0)) THEN
          cown=V451_owner(V451_rg,2,Vcontact(cr)%Irg(m),               &
     &                    Vcontact(cr)%Jrg(m))
          IF (cown.ge.0) THEN
            cntd(cown)=cntd(cown)+1
            V451_sndm(V451_snddsp(cown)/blkv+cntd(cown))=m
            V451_sndp(V451_snddsp(cown)/blkv+cntd(cown))=2
            V451_sndidx(V451_snddsp(cown)/blkv+cntd(cown))=  &
     &        V451_snddsp(cown)+(cntd(cown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      DO s=0,numthreads-1
        V451_rcvcnt(s)=cnts(s)*blkv
      END DO
      V451_rcvdsp(0)=0
      DO s=1,numthreads-1
        V451_rcvdsp(s)=V451_rcvdsp(s-1)+V451_rcvcnt(s-1)
      END DO
      cnts=0
      DO m=1,nu
        cown=V451_owner(V451_rg,1,Ucontact(cr)%Irg(m),Ucontact(cr)%Jrg(m))
        IF ((cown.eq.MyRank).and.(cown.ge.0)) THEN
          fown=V451_owner(V451_dg,1,Ucontact(cr)%Idg(m),               &
     &                    Ucontact(cr)%Jdg(m))
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            V451_rcvm(V451_rcvdsp(fown)/blkv+cnts(fown))=m
            V451_rcvp(V451_rcvdsp(fown)/blkv+cnts(fown))=1
            V451_rcvidx(V451_rcvdsp(fown)/blkv+cnts(fown))=  &
     &        V451_rcvdsp(fown)+(cnts(fown)-1)*blkv+1
          END IF
        END IF
      END DO
      DO m=1,nv
        cown=V451_owner(V451_rg,2,Vcontact(cr)%Irg(m),Vcontact(cr)%Jrg(m))
        IF ((cown.eq.MyRank).and.(cown.ge.0)) THEN
          fown=V451_owner(V451_dg,2,Vcontact(cr)%Idg(m),               &
     &                    Vcontact(cr)%Jdg(m))
          IF (fown.ge.0) THEN
            cnts(fown)=cnts(fown)+1
            V451_rcvm(V451_rcvdsp(fown)/blkv+cnts(fown))=m
            V451_rcvp(V451_rcvdsp(fown)/blkv+cnts(fown))=2
            V451_rcvidx(V451_rcvdsp(fown)/blkv+cnts(fown))=  &
     &        V451_rcvdsp(fown)+(cnts(fown)-1)*blkv+1
          END IF
        END IF
      END DO
!
      deallocate (cntd)
      deallocate (cnts)
!
      RETURN
      END SUBROUTINE build_sparse_plan_uv3t
!
      SUBROUTINE sparse_assemble3d_uv (dg, cr, Nlev, Nu, Nv, Lduv,     &
     &                                 Npack, Fpack)
!=======================================================================
!  V451_KNIFE: sparse assembly of the get_contact3d u/v pack.
!  Segment bases: u=0, v=Nu*Nlev*4, Huon=(Nu+Nv)*Nlev*4,
!  Hvom=(Nu+Nv)*Nlev*4+Nu*Nlev*4 (Huon/Hvom only when Lduv).
!=======================================================================
!
      USE mod_nesting
      USE mod_parallel
      USE mod_scalars
!
      implicit none
!
      integer, intent(in) :: dg, cr, Nlev, Nu, Nv, Npack
      logical, intent(in) :: Lduv
      real(r8), intent(inout) :: Fpack(Npack)
!
      integer :: MyError, jj, s, k, q, m, ip, blkv, nseg
      integer :: base3
!
      IF (Lduv) THEN
        nseg=2
      ELSE
        nseg=1
      END IF
      IF ((V451_cr.ne.cr).or.(V451_dg.ne.dg).or.                  &
     &    (V451_rg.ne.Rcontact(cr)%receiver_grid).or.             &
     &    (V451_Nlev.ne.Nlev).or.(V451_Nu.ne.Nu).or.              &
     &    (V451_Nv.ne.Nv).or.(V451_nseg.ne.nseg)) THEN
        V451_cr=cr
        V451_dg=dg
        V451_rg=Rcontact(cr)%receiver_grid
        V451_Nlev=Nlev
        V451_Nu=Nu
        V451_Nv=Nv
        V451_nseg=nseg
        CALL build_sparse_plan_uv3t (cr)
      END IF
      blkv=Nlev*4*nseg
      IF (V451_buflen.lt.MAX(V451_nsend,V451_nrecv,1)*blkv) THEN
        IF (allocated(V451_sndbuf)) THEN
          deallocate (V451_sndbuf)
          deallocate (V451_rcvbuf)
        END IF
        V451_buflen=MAX(V451_nsend,V451_nrecv,1)*blkv
        allocate ( V451_sndbuf(MAX(V451_buflen,1)) )
        allocate ( V451_rcvbuf(MAX(V451_buflen,1)) )
      END IF
      V451_sndbuf(1:MAX(V451_nsend,1)*blkv)=0.0_r8
      base3=(Nu+Nv)*Nlev*4
!
!  Pack owned u/v (+Huon/Hvom) values.
!
      DO jj=1,V451_nsend
        m=V451_sndm(jj)
        IF (V451_sndp(jj).eq.1) THEN
          DO k=1,Nlev
            DO q=1,4
              ip=((m-1)*Nlev+(k-1))*4+q
              V451_sndbuf(V451_sndidx(jj)+(k-1)*4+(q-1))=Fpack(ip)
              IF (nseg.eq.2) THEN
                V451_sndbuf(V451_sndidx(jj)+Nlev*4+          &
     &            (k-1)*4+(q-1))=Fpack(base3+ip)
              END IF
            END DO
          END DO
        ELSE
          DO k=1,Nlev
            DO q=1,4
              ip=Nu*Nlev*4+((m-1)*Nlev+(k-1))*4+q
              V451_sndbuf(V451_sndidx(jj)+(k-1)*4+(q-1))=Fpack(ip)
              IF (nseg.eq.2) THEN
                V451_sndbuf(V451_sndidx(jj)+Nlev*4+          &
     &            (k-1)*4+(q-1))=Fpack(base3+Nu*Nlev*4+      &
     &            ((m-1)*Nlev+(k-1))*4+q)
              END IF
            END DO
          END DO
        END IF
      END DO
!
      CALL mpi_alltoallv (V451_sndbuf(1), V451_sndcnt(0),       &
     &                    V451_snddsp(0), MP_FLOAT,             &
     &                    V451_rcvbuf(1), V451_rcvcnt(0),       &
     &                    V451_rcvdsp(0), MP_FLOAT,             &
     &                    OCN_COMM_WORLD, MyError)
      IF (MyError.ne.MPI_SUCCESS) THEN
        exit_flag=2
        RETURN
      END IF
!
!  Scatter received values into the full Fpack layout.
!
      DO s=0,numthreads-1
        DO jj=1,V451_rcvcnt(s)/MAX(blkv,1)
          m=V451_rcvm(V451_rcvdsp(s)/MAX(blkv,1)+jj)
          IF (V451_rcvp(V451_rcvdsp(s)/MAX(blkv,1)+jj).eq.1) THEN
            DO k=1,Nlev
              DO q=1,4
                ip=((m-1)*Nlev+(k-1))*4+q
                Fpack(ip)=V451_rcvbuf(V451_rcvidx(  &
     &            V451_rcvdsp(s)/MAX(blkv,1)+jj)+(k-1)*4+(q-1))
                IF (nseg.eq.2) THEN
                  Fpack(base3+ip)=V451_rcvbuf(V451_rcvidx(  &
     &              V451_rcvdsp(s)/MAX(blkv,1)+jj)+         &
     &              Nlev*4+(k-1)*4+(q-1))
                END IF
              END DO
            END DO
          ELSE
            DO k=1,Nlev
              DO q=1,4
                ip=Nu*Nlev*4+((m-1)*Nlev+(k-1))*4+q
                Fpack(ip)=V451_rcvbuf(V451_rcvidx(  &
     &            V451_rcvdsp(s)/MAX(blkv,1)+jj)+(k-1)*4+(q-1))
                IF (nseg.eq.2) THEN
                  Fpack(base3+Nu*Nlev*4+((m-1)*Nlev+(k-1))*4+q)=  &
     &              V451_rcvbuf(V451_rcvidx(  &
     &              V451_rcvdsp(s)/MAX(blkv,1)+jj)+              &
     &              Nlev*4+(k-1)*4+(q-1))
                END IF
              END DO
            END DO
          END IF
        END DO
      END DO
!
      RETURN
      END SUBROUTINE sparse_assemble3d_uv
!
      END MODULE nesting_mod
