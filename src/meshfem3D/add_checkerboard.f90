!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                        Princeton University, USA
!                and CNRS / University of Marseille, France
!                 (there are currently many more authors!)
! (c) Princeton University and CNRS / University of Marseille, April 2014
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
!=====================================================================

  subroutine create_checkerboard_mask(ilayer,ichunk,ispec_count,ipass, &
                                   ifirst_region,ilast_region,iregion_code, &
                                   nspec,NCHUNKS,NUMBER_OF_MESH_LAYERS, &
                                   NPROC_XI,NPROC_ETA,NEX_PER_PROC_XI,NEX_PER_PROC_ETA, &
                                   ner_without_doubling, &
                                   INCLUDE_CENTRAL_CUBE, &
                                   rmin,rmax,r_moho,r_400,r_670, &
                                   iMPIcut_xi,iMPIcut_eta, &
                                   ANGULAR_WIDTH_XI_RAD,ANGULAR_WIDTH_ETA_RAD,iproc_xi,iproc_eta, &
                                   rotation_matrix,idoubling,USE_ONE_LAYER_SB, &
                                   stretch_tab, &
                                   NSPEC2D_MOHO,NSPEC2D_400,NSPEC2D_670,nex_eta_moho, &
                                   ibelm_moho_top,ibelm_moho_bot,ibelm_400_top,ibelm_400_bot,ibelm_670_top,ibelm_670_bot, &
                                   normal_moho,normal_400,normal_670,jacobian2D_moho,jacobian2D_400,jacobian2D_670, &
                                   ispec2D_moho_top,ispec2D_moho_bot,ispec2D_400_top, &
                                   ispec2D_400_bot,ispec2D_670_top,ispec2D_670_bot, &
                                   ispec_is_tiso)
                    
  use constants, only: myrank,NDIM,CUSTOM_REAL,NGLLX,NGLLY,NGLLZ,NGNOD,NGNOD_EIGHT_CORNERS,SUPPRESS_CRUSTAL_MESH, &
    SAVE_BOUNDARY_MESH,IREGION_CRUST_MANTLE,IMAIN

  use shared_parameters, only: ner_mesh_layers,ratio_sampling_array,doubling_index,r_bottom,r_top,NPROCTOT
  
  use shared_parameters, only: CHECKERBOARD_XI, CHECKERBOARD_ETA, CHECKERBOARD_Z, &
    CHECKERBOARD_PERTURBATION_PERCENT

  use meshfem_models_par, only: HONOR_1D_SPHERICAL_MOHO,CASE_3D

  use meshfem_par, only: &
    xstore,ystore,zstore


  use regions_mesh_par2, only: &
    checkerboard_store, kappavstore,kappahstore,muvstore,muhstore

  implicit none

  integer,intent(in) :: ilayer,ichunk,ipass,ifirst_region,ilast_region

  integer,intent(inout) :: ispec_count

  ! code for the four regions of the mesh
  integer,intent(in) :: iregion_code
  ! correct number of spectral elements in each block depending on chunk type
  integer,intent(in) :: nspec,NCHUNKS,NUMBER_OF_MESH_LAYERS
  integer,intent(in) :: NPROC_XI,NPROC_ETA,NEX_PER_PROC_XI,NEX_PER_PROC_ETA
  integer,intent(in) :: ner_without_doubling
  logical,intent(in) :: INCLUDE_CENTRAL_CUBE

  ! parameters needed to store the radii of the grid points in the spherically symmetric Earth
  double precision,intent(in) :: rmin,rmax
  double precision,intent(in) :: r_moho,r_400,r_670

  ! MPI cut-planes parameters along xi and along eta
  logical, dimension(2,nspec),intent(inout) :: iMPIcut_xi,iMPIcut_eta

  double precision,intent(in) :: ANGULAR_WIDTH_XI_RAD,ANGULAR_WIDTH_ETA_RAD
  integer,intent(in) :: iproc_xi,iproc_eta

  ! rotation matrix from Euler angles
  double precision, dimension(NDIM,NDIM),intent(in) :: rotation_matrix

  integer,intent(inout) :: idoubling(nspec)
  logical,intent(in) :: USE_ONE_LAYER_SB

  double precision, dimension(2,ner_mesh_layers(1)),intent(in) :: stretch_tab

  ! Boundary Mesh
  integer,intent(in) :: NSPEC2D_MOHO,NSPEC2D_400,NSPEC2D_670,nex_eta_moho
  integer,intent(inout) :: ibelm_moho_top(NSPEC2D_MOHO),ibelm_moho_bot(NSPEC2D_MOHO)
  integer,intent(inout) :: ibelm_400_top(NSPEC2D_400),ibelm_400_bot(NSPEC2D_400)
  integer,intent(inout) :: ibelm_670_top(NSPEC2D_670),ibelm_670_bot(NSPEC2D_670)
  real(kind=CUSTOM_REAL),intent(inout) :: normal_moho(NDIM,NGLLX,NGLLY,NSPEC2D_MOHO)
  real(kind=CUSTOM_REAL),intent(inout) :: normal_400(NDIM,NGLLX,NGLLY,NSPEC2D_400)
  real(kind=CUSTOM_REAL),intent(inout) :: normal_670(NDIM,NGLLX,NGLLY,NSPEC2D_670)
  real(kind=CUSTOM_REAL),intent(inout) :: jacobian2D_moho(NGLLX,NGLLY,NSPEC2D_MOHO)
  real(kind=CUSTOM_REAL),intent(inout) :: jacobian2D_400(NGLLX,NGLLY,NSPEC2D_400)
  real(kind=CUSTOM_REAL),intent(inout) :: jacobian2D_670(NGLLX,NGLLY,NSPEC2D_670)

  integer,intent(inout) :: ispec2D_moho_top,ispec2D_moho_bot,ispec2D_400_top, &
    ispec2D_400_bot,ispec2D_670_top,ispec2D_670_bot

  logical, dimension(nspec),intent(inout) :: ispec_is_tiso

  ! local parameters
  ! double precision, dimension(NGNOD) :: offset_x,offset_y,offset_z
  ! double precision, dimension(NGNOD) :: xelm,yelm,zelm
  ! double precision :: r1,r2,r3,r4,r5,r6,r7,r8
  integer :: ix_elem,iy_elem,iz_elem,ignod,ispec_superbrick
  ! logical :: is_superbrick
  ! integer, dimension(:), allocatable :: map_ispec
  integer :: ispec
  integer :: nelements,ispec0,ielem,ier,ispec_loc
  integer :: ix,iy,iz
  integer :: prev_ix,prev_iy,prev_iz
  
  logical :: ix_change = .false., iy_change = .false., iz_change = .false.
  
  integer :: NEX_PER_PROC_PER_CHECK_XI, NEX_PER_PROC_PER_CHECK_ETA

  double precision :: check_mask_elem = 1.d0
  
  integer :: i,j,k


  ! stores original value
  ispec0 = ispec_count

  ! counts number of elements for this layer
  nelements = NEX_PER_PROC_XI/ratio_sampling_array(ilayer) &
            * NEX_PER_PROC_ETA/ratio_sampling_array(ilayer) &
            * ner_without_doubling

  ! NEX_PER_PROC_PER_CHECK_XI = NEX_PER_PROC_XI / ratio_sampling_array(ilayer) / CHECKERBOARD_XI
  ! NEX_PER_PROC_PER_CHECK_ETA = NEX_PER_PROC_ETA / ratio_sampling_array(ilayer) / CHECKERBOARD_ETA
  NEX_PER_PROC_PER_CHECK_XI = NEX_PER_PROC_XI / CHECKERBOARD_XI
  NEX_PER_PROC_PER_CHECK_ETA = NEX_PER_PROC_ETA / CHECKERBOARD_ETA
  ! user output
  if (myrank == 0) then
    write(IMAIN,*) '    Creating checkerboard mask '
    write(IMAIN,*) '    Elements per proc per check (xi): ',NEX_PER_PROC_PER_CHECK_XI
    write(IMAIN,*) '    Elements per proc per check (eta): ',NEX_PER_PROC_PER_CHECK_ETA
    call flush_IMAIN()
  endif
  
  checkerboard_store = CHECKERBOARD_PERTURBATION_PERCENT

  ! checks if anything to do
  if (nelements <= 0) return

  prev_ix = 1
  prev_iy = 1
  prev_iz = 1
  do ix_elem = 1,NEX_PER_PROC_XI,ratio_sampling_array(ilayer)
    do iy_elem = 1,NEX_PER_PROC_ETA,ratio_sampling_array(ilayer)
      do iz_elem = 1,ner_without_doubling
        ! counts in increasing order 1,2,3,..
        ielem = iz_elem + ( (iy_elem-1)/ratio_sampling_array(ilayer) &
                            +   (ix_elem-1)/ratio_sampling_array(ilayer) * NEX_PER_PROC_ETA/ratio_sampling_array(ilayer)) &
                               * ner_without_doubling

        ! gets indices back from ielem
        ix = (ielem-1) / (NEX_PER_PROC_ETA/ratio_sampling_array(ilayer) * ner_without_doubling)
        iy = ((ielem-1) - ix * (NEX_PER_PROC_ETA/ratio_sampling_array(ilayer) * ner_without_doubling)) / ner_without_doubling
        iz = (ielem-1) - ix * (NEX_PER_PROC_ETA/ratio_sampling_array(ilayer) * ner_without_doubling) &
              - iy * (ner_without_doubling)
        ix = ix * ratio_sampling_array(ilayer) + 1
        iy = iy * ratio_sampling_array(ilayer) + 1
        iz = iz + 1

        ! checks indices
        if (ix /= ix_elem .or. iy /= iy_elem .or. iz /= iz_elem) then
          print *,'Error ielem:',nelements,NEX_PER_PROC_XI,NEX_PER_PROC_ETA,ratio_sampling_array(ilayer),ner_without_doubling, &
                  'elem',ielem,'index',ix_elem,iy_elem,iz_elem,'---',ix,iy,iz
          stop 'Error ix,iy,iz indexing'
        endif
        
        if (prev_ix - ix /= 0) ix_change = .true.
        if (prev_iy - iy /= 0) iy_change = .true.
        if (prev_iz - iz /= 0) iz_change = .true.

        ispec = ispec_count - nelements + ielem
        if (ix_change) then
          if (mod(ix,NEX_PER_PROC_PER_CHECK_XI) == 1 ) then
            check_mask_elem = check_mask_elem * -1.d0
            checkerboard_store(ispec) = checkerboard_store(ispec) * check_mask_elem
          endif
          ix_change = .false.
        endif
        if (iy_change) then
          if (mod(iy,NEX_PER_PROC_PER_CHECK_ETA) == 1 ) then
            check_mask_elem = check_mask_elem * -1.d0
            checkerboard_store(ispec) = checkerboard_store(ispec) * check_mask_elem
          endif
          iy_change = .false.
        endif
        ! debug
        if (myrank == 0) then
        !   write(IMAIN,*) ix,iy,iz, ielem, ' : ', checkerboard_store(ielem)
          print *, ix,iy,iz, ielem, ispec, nspec ,checkerboard_store(ispec)
        endif
        
        prev_ix = ix
        prev_iy = iy
        prev_iz = iz
        
        
      enddo
    enddo
  enddo

  ! debug
  if (myrank == 0) then
      write(IMAIN,*) "nspec" , nspec,nelements, ispec0
      call flush_IMAIN()
  endif
  
  ! do ielem = 1,nelements
  !   do k = 1,NGLLZ
  !     do j = 1,NGLLY
  !       do i = 1,NGLLX
  !       kappahstore(i,j,k,ielem) = kappahstore(i,j,k,ielem) * checkerboard_store(ielem)
  !       kappavstore(i,j,k,ielem) = kappavstore(i,j,k,ielem) * checkerboard_store(ielem)

  !       enddo
  !     enddo
  !   enddo
  ! enddo
  

  
  end subroutine