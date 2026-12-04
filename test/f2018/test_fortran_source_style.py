"""Regression cases for interface scope tracking in the Fortran source checker."""

import unittest
from textwrap import dedent

from check_fortran_source_style import violations


class InterfaceScopeTests(unittest.TestCase):
    def test_each_interface_body_requires_its_own_implicit_none(self) -> None:
        source = dedent("""\
            module interfaces
                implicit none (type, external)
                interface
                    integer function bound_function(value) &
                        bind(c, name="bound_function")
                        implicit none (type, external)
                        integer, value :: value
                    end function
                    integer function other_function(value)
                        ! implicit none (type, external)
                        integer, intent(in) :: value
                    end
                end interface
                abstract interface
                    subroutine callback()
                        implicit none (external)
                    end subroutine
                end interface
            end module
            """)
        self.assertEqual(
            list(violations(source)),
            [
                (
                    9,
                    "Interface body other_function requires implicit none (type, external)",
                ),
                (15, "Interface body callback requires implicit none (type, external)"),
            ],
        )

    def test_continuation_preserves_separate_and_split_tokens(self) -> None:
        source = """abstract&
    interface
    subrou&
    &tine callback()
    end subroutine
end interface
"""
        self.assertEqual(list(violations(source)), [
            (3, "Interface body callback requires implicit none (type, external)"),
        ])

    def test_openmp_only_declaration_does_not_protect_serial_body(self) -> None:
        source = """abstract interface
    subroutine callback()
!$      implicit none (type, external)
    end subroutine
end interface
"""
        self.assertEqual(list(violations(source)), [
            (2, "Interface body callback requires implicit none (type, external)"),
        ])
        only_parallel = "\n".join("!$ " + line.removeprefix("!$") for line in source.splitlines())
        self.assertEqual(list(violations(only_parallel)), [])

    def test_nested_interface_does_not_satisfy_its_host_body(self) -> None:
        source = dedent("""\
            module interfaces
                implicit none (type, external)
                interface
                    subroutine outer(callback)
                        interface
                            subroutine callback()
                                implicit none (type, external)
                            end subroutine
                        end interface
                    end subroutine
                end interface
            end module
            """)
        self.assertEqual(
            list(violations(source)),
            [
                (4, "Interface body outer requires implicit none (type, external)"),
            ],
        )

    def test_generic_lists_and_host_inheritance(self) -> None:
        source = dedent("""\
            module implementations
                implicit none (type, external)
                interface generic
                    module procedure implementation
                end interface generic
                interface
                    subroutine external_callback()
                        ImPliCiT NoNe (&
                            & external, type)
                    end subroutine external_callback
                end interface
            contains
                subroutine implementation()
                contains
                    subroutine internal()
                    end subroutine internal
                end subroutine implementation
            end module
            """)
        self.assertEqual(list(violations(source)), [])


if __name__ == "__main__":
    unittest.main()
