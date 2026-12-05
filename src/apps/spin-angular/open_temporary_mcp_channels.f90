module open_temporary_mcp_channels_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_temporary_mcp_channels
contains

    subroutine open_temporary_mcp_channels(symmetry_block_index, mcp_channel_index, temporary_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_temporary_units
        use integer_format, only: format_integer
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mcp_channel_index
        character, intent(in) :: temporary_file_prefix*(*)

        ! Local declarations
        integer   :: text_length, open_status, prefix_length
        character(256) :: open_message
        character :: channel_number_text*2
        ! Scratch files use sequential unformatted records, starting with the block identifier.
        prefix_length = len_trim(temporary_file_prefix)
        call format_integer (mcp_channel_index, channel_number_text, text_length)
        open (newunit=mcp_temporary_units(mcp_channel_index), &
            file=temporary_file_prefix(1:prefix_length)//"."//channel_number_text(1:2), form="unformatted", &
            status="unknown", position="rewind", iostat=open_status, iomsg=open_message)
        if (open_status /= 0) then
            write (error_unit, "(2a)") "Error opening temporary MCP file: ", trim(open_message)
            stop
        end if
        write (mcp_temporary_units(mcp_channel_index)) "MCP", symmetry_block_index
        return
    end subroutine open_temporary_mcp_channels
end module open_temporary_mcp_channels_interface
