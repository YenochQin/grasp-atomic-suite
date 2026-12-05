! Read and write the MC2 layout and basis-identity records on every serial MCP channel.
module serial_mcp_header
    use atomic_calculation_state, only: electron_count
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use input_error_handling, only: fail_input_io
    use orbital_csf_basis, only: csf_count, orbital_count
    implicit none (type, external)
    private
    public :: write_serial_mcp_header, read_serial_mcp_header

    character(3), parameter :: signature = "MC2"
    character(64), protected, public :: serial_mcp_basis_id
contains
    subroutine write_serial_mcp_header(unit, channel, blocks, rank, ranks)
        integer, intent(in) :: unit, channel, blocks, rank, ranks

        write(unit) signature, blocks, rank, ranks
        write(unit) electron_count, csf_count, orbital_count, channel, loaded_csf_basis_id
    end subroutine write_serial_mcp_header

    subroutine read_serial_mcp_header(unit, channel, blocks, rank, ranks)
        integer, intent(in) :: unit, channel, blocks, rank, ranks
        integer :: header_read_status, stored_block_count, stored_rank, stored_process_count, stored_channel, &
            stored_basis_dimensions(3)
        character(3) :: file_signature
        character(len(serial_mcp_basis_id)) :: stored_basis_id
        character(*), parameter :: input_context = "spin-angular input "

        read(unit, iostat=header_read_status) file_signature, stored_block_count, stored_rank, stored_process_count
        if (header_read_status /= 0) call fail_input_io(header_read_status, unit, input_context//"channel header")
        if (file_signature /= signature) call fail_input_io(0, unit, &
            input_context//"unsupported channel header; regenerate with spin-angular")
        if (stored_rank /= rank .or. stored_process_count /= ranks) call fail_input_io(0, unit, &
            input_context//"incompatible rank layout")
        if (stored_block_count /= blocks) call fail_input_io(0, unit, input_context//"channel block count differs from .30")

        read(unit, iostat=header_read_status) stored_basis_dimensions, stored_channel, stored_basis_id
        if (header_read_status /= 0) call fail_input_io(header_read_status, unit, input_context//"basis dimensions and identifier")
        if (stored_channel /= channel) call fail_input_io(0, unit, input_context//"incorrect channel number")
        if (verify(stored_basis_id, "0123456789abcdef") /= 0) call fail_input_io(0, unit, input_context//"invalid basis identifier")
        if (channel == 30) then
            serial_mcp_basis_id = stored_basis_id
            electron_count = stored_basis_dimensions(1)
            csf_count = stored_basis_dimensions(2)
            orbital_count = stored_basis_dimensions(3)
        else
            if (stored_basis_id /= serial_mcp_basis_id) call fail_input_io(0, unit, &
                input_context//"basis identifier differs from .30")
            if (any(stored_basis_dimensions /= [electron_count, csf_count, orbital_count])) &
                call fail_input_io(0, unit, input_context//"basis dimensions differ from .30")
        end if
    end subroutine read_serial_mcp_header
end module serial_mcp_header
