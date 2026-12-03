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
        integer :: status, file_blocks, file_rank, file_ranks, file_channel, dimensions(3)
        character(3) :: tag
        character(len(serial_mcp_basis_id)) :: basis_id
        character(*), parameter :: context = "spin-angular input "

        read(unit, iostat=status) tag, file_blocks, file_rank, file_ranks
        if (status /= 0) call fail_input_io(status, unit, context//"channel header")
        if (tag /= signature) call fail_input_io(0, unit, context//"unsupported channel header; regenerate with rangular")
        if (file_rank /= rank .or. file_ranks /= ranks) call fail_input_io(0, unit, context//"incompatible rank layout")
        if (file_blocks /= blocks) call fail_input_io(0, unit, context//"channel block count differs from .30")

        read(unit, iostat=status) dimensions, file_channel, basis_id
        if (status /= 0) call fail_input_io(status, unit, context//"basis dimensions and identifier")
        if (file_channel /= channel) call fail_input_io(0, unit, context//"incorrect channel number")
        if (verify(basis_id, "0123456789abcdef") /= 0) call fail_input_io(0, unit, context//"invalid basis identifier")
        if (channel == 30) then
            serial_mcp_basis_id = basis_id
            electron_count = dimensions(1)
            csf_count = dimensions(2)
            orbital_count = dimensions(3)
        else
            if (basis_id /= serial_mcp_basis_id) call fail_input_io(0, unit, context//"basis identifier differs from .30")
            if (any(dimensions /= [electron_count, csf_count, orbital_count])) &
                call fail_input_io(0, unit, context//"basis dimensions differ from .30")
        end if
    end subroutine read_serial_mcp_header
end module serial_mcp_header
