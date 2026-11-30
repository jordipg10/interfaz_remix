!> This subroutine finds all waters whose CURRENT state belongs to the i-th reactive zone: the
!> grouping of the waters by reactive zone that the by-zones mixers (cross_zone_mix_core) mix within
!> each zone.
!>  - A TARGET water belongs to the zone of the cell it sits in, solid_chemistry%reactive_zone,
!>    matched to this%reactive_zones(i) by reactive-zone id (set beforehand). In the Eulerian solvers
!>    this is the fixed cell grouping; after a Lagrangian displacement a parcel is grouped with the
!>    zone of the cell it has moved INTO (its previous-step state may have been equilibrated in
!>    another zone: the within-zone mixing in the CURRENT zone, mix_within_zone_new_rz, brings it to
!>    equilibrium with the new zone).
!>  - An EXTERNAL water (ext_waters_indices: boundary and recharge) belongs to the domain zone whose
!>    reactive zone has the SAME NON-FLOWING SPECIES as its own (compare_react_zones on
!>    ind_non_flow_species), i.e. the same equilibrium reactions. Its own reactive zone is a water-type
!>    zone that is not in this%reactive_zones (different id, id 0 for a boundary water without target
!>    solid), so the ids never match: the comparison is by the species set. It then enters the mixing
!>    as a member of that zone's within-zone sub-mixture, like a target water of that zone (mixed
!>    conservatively with the zone's other members, re-speciated with the target's zone when the
!>    zone differs from the target's). An external water whose non-flowing species match no domain
!>    zone stays out of every column: the mixer mixes it directly in its cross-zone stage (it finds
!>    the direct externals as the external waters absent from every column), and its partition check
!>    requires every stencil water to be in exactly one of {zone column, direct externals}.
!> Grouping by the previous-step zone (solid_chemistry_old, the companion of mix_within_zone_old_rz)
!> is the variant this replaced. It is the reactive-zone analogue of link_waters_mineral_zone.
subroutine set_wat_indices_zones(this)
    use chemistry_m, only: chemistry_c
    use reactive_zone_m, only: compare_react_zones
    implicit none
    
    class(chemistry_c) :: this !> chemistry object
    !integer(kind=4), intent(in) :: i !> reactive zone index
    !integer(kind=4), intent(out), allocatable :: tar_wat_indices_rz(:) !> global indices of target waters whose previous-step state belongs to the i-th reactive zone
    !integer(kind=4), intent(in), optional :: exit_wat_indices(:) !> global indices of the boundary waters holding parcels that left the domain (Neumann outflow): classified like the target waters
    
    integer(kind=4) :: i,j,n,n_exit
    integer(kind=4), allocatable :: buffer(:)
    logical, allocatable :: ext_mask(:) !> ext_mask(j)=.true. if water j is listed in ext_waters_indices (grouped by its non-flowing species, not by zone id)
    logical, allocatable :: grouped(:) !> grouped(j)=.true. once water j has been placed in a column (an external water goes to the first zone it matches only)
    logical :: same_nf !> .true. if an external water's reactive zone has the same non-flowing species as the i-th reactive zone
    
    n_exit=0
    !if (present(exit_wat_indices)) n_exit=size(exit_wat_indices)
    !> Single pass into a buffer sized to the number of candidate waters, then trim
    !> once. Avoids the O(n^2) repeated reallocation of appending one index at a time.
    allocate(buffer(this%num_waters))
    allocate(ext_mask(this%num_waters),grouped(this%num_waters))
    ext_mask=.false.
    grouped=.false.
    if (allocated(this%ext_waters_indices)) then
        do j=1,size(this%ext_waters_indices)
            if (this%ext_waters_indices(j)>=1 .and. this%ext_waters_indices(j)<=this%num_waters) &
                ext_mask(this%ext_waters_indices(j))=.true.
        end do
    end if
    call this%wat_indices_zones%allocate_array(this%num_reactive_zones)
    do i=1,this%num_reactive_zones
        buffer=0 !> reset buffer for the current reactive zone
        n=0 !> counter for the number of waters in the current reactive zone
        do j=1,this%num_waters
            if (grouped(j)) cycle
            if (.not. associated(this%waters(j)%solid_chemistry)) cycle
            if (.not. associated(this%waters(j)%solid_chemistry%reactive_zone)) cycle
            if (ext_mask(j)) then
                !> external water: same non-flowing species (same equilibrium reactions) as this zone
                call compare_react_zones(this%waters(j)%solid_chemistry%reactive_zone,this%reactive_zones(i),same_nf)
                if (.not. same_nf) cycle
            else
                !> target water: its CURRENT reactive zone is this one (match by reactive-zone id, set beforehand)
                if (this%waters(j)%solid_chemistry%reactive_zone%id/=this%reactive_zones(i)%id) cycle
            end if
            n=n+1
            buffer(n)=j
            grouped(j)=.true.
        end do
        call this%wat_indices_zones%cols(i)%allocate_vector(n)
        this%wat_indices_zones%cols(i)%col_1=buffer(1:n)
    ! !> exited parcels (outflow boundary waters) whose old reactive zone is this one
    ! do j=1,n_exit
    !     if (this%waters(exit_wat_indices(j))%solid_chemistry_old%reactive_zone%id==this%reactive_zones(i)%id) then
    !         n=n+1
    !         buffer(n)=exit_wat_indices(j)
    !     end if
    ! end do
    !tar_wat_indices_rz=buffer(1:n)
    !this%wat_indices_rz=buffer(1:n)
    end do
end subroutine set_wat_indices_zones
