# Emit the local objects and toolchain for the app's checked-in Make rules.
{
    printf 'APP_NAME = %s\n' "$EXE"
    printf 'EXE = $(GRASP)/bin/$(APP_NAME)\n'
    printf 'APP_LIBRARIES = %s\n' "$LIBRARIES"
    if [ "${ISMPI:-false}" = true ]; then
        printf '%s\n' 'APP_FC = $(FC_MPI)' 'APP_FFLAGS = $(FC_MPIFLAGS)' 'APP_LDFLAGS = $(FC_MPILD)'
    else
        printf '%s\n' 'APP_FC = $(FC)' 'APP_FFLAGS = $(FC_FLAGS)' 'APP_LDFLAGS = $(FC_LD)'
    fi
    printf '\nOBJS ='
    for source in $(printf '%s\n' "$FILES" | sed 's/#.*$//'); do
        printf ' \\\n\t%s.o' "${source%.f90}"
    done
    printf '\n\ninclude %s\n' "$LEGACY_MAKE_RULES"
} > "$MAKEFILE"
