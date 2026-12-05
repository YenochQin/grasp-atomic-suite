! Preserve both orbital orders in a common table, then place the left CSF columns before the right ones.
module csf_basis_merging
    ! Module dependencies
    use iso_fortran_env, only: int8, int64
    use grasp_parameters, only: max_orbitals
    use atomic_calculation_state, only: electron_count, left_electron_count
    use orbital_csf_basis, only: csf_count, left_csf_count, left_orbital_count, left_principal_n, left_kappa, &
        left_orbital_labels, left_occupations, orbital_count, orbital_principal_n, orbital_kappa, orbital_l, orbital_two_j, &
        orbital_symmetry_labels, csf_subshell_occupations
    use csf_coupling_data, only: left_subshell_quantum_codes, left_angular_codes, csf_subshell_quantum_codes, &
        csf_angular_codes, csf_angular_code_count, csf_total_j_slot
    implicit none (type, external)

    ! Module interface
    private
    public :: merge_csf_bases, csf_basis_merge_plan, prepare_csf_basis_merge, remap_csf_descriptors, install_merged_basis

    type :: csf_basis_merge_plan
        integer :: csf_count, orbital_count
        integer :: left_orbital_map(max_orbitals), right_orbital_map(max_orbitals)
        integer :: principal_n(max_orbitals), kappa(max_orbitals)
        character(len=2) :: labels(max_orbitals)
    end type csf_basis_merge_plan
contains
    subroutine merge_csf_bases(left_core_subshell_count,right_core_subshell_count,status,message)
        ! Arguments
        integer, intent(in) :: left_core_subshell_count,right_core_subshell_count
        integer, intent(out) :: status
        character(len=*), intent(out) :: message

        type(csf_basis_merge_plan) :: plan
        integer(int8), allocatable :: occupations(:,:), subshell_codes(:,:,:), angular_codes(:,:)
        integer :: allocation_status

        call prepare_csf_basis_merge(left_core_subshell_count, right_core_subshell_count, plan, status, message)
        if (status /= 0) return
        status = 1
        message="input basis arrays are not loaded"
        if (.not.allocated(left_occupations) .or. .not.allocated(left_subshell_quantum_codes) .or. &
            & .not.allocated(left_angular_codes)) return
        if (.not.allocated(csf_subshell_occupations) .or. .not.allocated(csf_subshell_quantum_codes) .or. &
            .not.allocated(csf_angular_codes)) return

        message = "cannot allocate merged CSF arrays"
        allocate(occupations(max_orbitals,plan%csf_count), subshell_codes(max_orbitals,3,plan%csf_count), &
            angular_codes(csf_angular_code_count,plan%csf_count), stat=allocation_status)
        if (allocation_status /= 0) return
        call remap_csf_descriptors(plan%left_orbital_map(:plan%orbital_count), left_occupations, &
            left_subshell_quantum_codes, left_angular_codes, occupations(:,:left_csf_count), &
            subshell_codes(:,:,:left_csf_count), angular_codes(:,:left_csf_count))
        call remap_csf_descriptors(plan%right_orbital_map(:plan%orbital_count), csf_subshell_occupations, &
            csf_subshell_quantum_codes, csf_angular_codes, occupations(:,left_csf_count+1:), &
            subshell_codes(:,:,left_csf_count+1:), angular_codes(:,left_csf_count+1:))
        call move_alloc(occupations, csf_subshell_occupations)
        call move_alloc(subshell_codes, csf_subshell_quantum_codes)
        call move_alloc(angular_codes, csf_angular_codes)
        call install_merged_basis(plan)
        status = 0
        message = ""
    end subroutine merge_csf_bases

    subroutine prepare_csf_basis_merge(left_core_subshell_count, right_core_subshell_count, plan, status, message)
        integer, intent(in) :: left_core_subshell_count, right_core_subshell_count
        type(csf_basis_merge_plan), intent(out) :: plan
        integer, intent(out) :: status
        character(len=*), intent(out) :: message

        integer :: left_orbital_index, right_orbital_index, merge_choice, merged_orbital_count
        integer(int64) :: wide_merged_csf_count
        logical :: left_orbital_in_right_tail, right_orbital_in_left_tail

        status=1
        message="left and right electron counts or cores differ"
        if (electron_count /= left_electron_count .or. left_core_subshell_count /= right_core_subshell_count) return
        if (left_core_subshell_count < 0 .or. left_core_subshell_count > min(left_orbital_count,orbital_count)) return
        if (any(left_principal_n(:left_core_subshell_count) /= orbital_principal_n(:right_core_subshell_count)) .or. &
            any(left_kappa(:left_core_subshell_count) /= orbital_kappa(:right_core_subshell_count))) return
        left_orbital_index=1
        right_orbital_index=1
        merged_orbital_count=0
        ! Merge the ordered orbital lists. Prefer the left orbital if neither order constrains the choice.
        do while (left_orbital_index <= left_orbital_count .or. right_orbital_index <= orbital_count)
            if (left_orbital_index > left_orbital_count) then
                merge_choice=2
            else if (right_orbital_index > orbital_count) then
                merge_choice=1
            else if (left_principal_n(left_orbital_index) == orbital_principal_n(right_orbital_index) .and. &
                & left_kappa(left_orbital_index) == orbital_kappa(right_orbital_index)) then
                merge_choice=3
            else
                left_orbital_in_right_tail=any(left_principal_n(left_orbital_index) == &
                    & orbital_principal_n(right_orbital_index:orbital_count) .and. &
                    left_kappa(left_orbital_index) == orbital_kappa(right_orbital_index:orbital_count))
                right_orbital_in_left_tail=any(orbital_principal_n(right_orbital_index) == &
                    & left_principal_n(left_orbital_index:left_orbital_count) .and. &
                    orbital_kappa(right_orbital_index) == left_kappa(left_orbital_index:left_orbital_count))
                if (.not.left_orbital_in_right_tail) then
                    merge_choice=1
                else if (.not.right_orbital_in_left_tail) then
                    merge_choice=2
                else
                    message="inconsistent orbital order between the two bases"
                    return
                end if
            end if
            message="merged orbital count exceeds configured capacity"
            if (merged_orbital_count == max_orbitals) return
            merged_orbital_count=merged_orbital_count+1
            if (merge_choice == 2) then
                plan%principal_n(merged_orbital_count)=orbital_principal_n(right_orbital_index)
                plan%kappa(merged_orbital_count)=orbital_kappa(right_orbital_index)
                plan%labels(merged_orbital_count)=orbital_symmetry_labels(right_orbital_index)
            else
                plan%principal_n(merged_orbital_count)=left_principal_n(left_orbital_index)
                plan%kappa(merged_orbital_count)=left_kappa(left_orbital_index)
                plan%labels(merged_orbital_count)=left_orbital_labels(left_orbital_index)
            end if
            plan%left_orbital_map(merged_orbital_count)=0
            plan%right_orbital_map(merged_orbital_count)=0
            if (merge_choice /= 2) then
                plan%left_orbital_map(merged_orbital_count)=left_orbital_index
                left_orbital_index=left_orbital_index+1
            end if
            if (merge_choice /= 1) then
                plan%right_orbital_map(merged_orbital_count)=right_orbital_index
                right_orbital_index=right_orbital_index+1
            end if
        end do
        wide_merged_csf_count=int(left_csf_count,int64)+int(csf_count,int64)
        message="merged CSF count exceeds suite integer capacity"
        if (wide_merged_csf_count > int(huge(plan%csf_count),int64) .or. wide_merged_csf_count < 1) return
        plan%csf_count=int(wide_merged_csf_count)
        plan%orbital_count = merged_orbital_count
        status = 0
        message = ""
    end subroutine prepare_csf_basis_merge

    ! Apply one side's orbital map to its columns of the merged basis.
    subroutine remap_csf_descriptors(orbital_map, source_occupations, source_subshell_codes, source_angular_codes, &
        occupations, subshell_codes, angular_codes)
        integer, intent(in) :: orbital_map(:)
        integer(int8), intent(in) :: source_occupations(:,:), source_subshell_codes(:,:,:), source_angular_codes(:,:)
        integer(int8), intent(out) :: occupations(:,:), subshell_codes(:,:,:), angular_codes(:,:)

        integer :: merged_orbital_index, input_orbital_index

        occupations = 0_int8
        subshell_codes = 0_int8
        subshell_codes(:size(orbital_map),3,:) = 1_int8
        angular_codes = 0_int8
        angular_codes(csf_total_j_slot:,:) = source_angular_codes(csf_total_j_slot:,:)
        ! An absent orbital is empty and carries the preceding 2K+1, starting from 1.
        do merged_orbital_index = 1, size(orbital_map)
            input_orbital_index = orbital_map(merged_orbital_index)
            if (input_orbital_index /= 0) then
                occupations(merged_orbital_index,:) = source_occupations(input_orbital_index,:)
                subshell_codes(merged_orbital_index,:,:) = source_subshell_codes(input_orbital_index,:,:)
                angular_codes(merged_orbital_index,:) = source_angular_codes(input_orbital_index,:)
            else if (merged_orbital_index == 1) then
                angular_codes(merged_orbital_index,:) = 1_int8
            else
                angular_codes(merged_orbital_index,:) = angular_codes(merged_orbital_index-1,:)
            end if
        end do
    end subroutine remap_csf_descriptors

    subroutine install_merged_basis(plan)
        type(csf_basis_merge_plan), intent(in) :: plan
        integer :: merged_orbital_count

        merged_orbital_count = plan%orbital_count
        orbital_count=merged_orbital_count
        csf_count=plan%csf_count
        orbital_principal_n(:merged_orbital_count)=plan%principal_n(:merged_orbital_count)
        orbital_kappa(:merged_orbital_count)=plan%kappa(:merged_orbital_count)
        orbital_symmetry_labels(:merged_orbital_count)=plan%labels(:merged_orbital_count)
        orbital_two_j(:merged_orbital_count)=2*abs(plan%kappa(:merged_orbital_count))-1
        where (plan%kappa(:merged_orbital_count) > 0)
            orbital_l(:merged_orbital_count)=plan%kappa(:merged_orbital_count)
        elsewhere
            orbital_l(:merged_orbital_count)=-plan%kappa(:merged_orbital_count)-1
        end where
    end subroutine install_merged_basis
end module csf_basis_merging
