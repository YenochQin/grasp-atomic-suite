! Stores term counts, offsets, and quantum-number triples by jj subshell and occupation.
module subshell_term_table
    implicit none (type, external)

    ! Module state
    ! itab gives the term count per row. jtab points to the element before the first triple.
    ! Each ntab triple stores seniority v, the extra term label w, and 2J + 1.
    integer :: term_counts_by_row(39)
    integer :: term_offsets_by_row(40)
    integer :: term_quantum_triples(357)
    integer :: term_table_row_count
    integer, private :: table_entry_index

    ! Initial values
    data term_table_row_count/ 39/
    ! Shared row for empty and closed subshells.
    data (term_counts_by_row(table_entry_index),table_entry_index=1,1)/ 1/
    data (term_offsets_by_row(table_entry_index),table_entry_index=1,1)/ 0/
    data (term_quantum_triples(table_entry_index),table_entry_index=1,3)/ 0, 0, 1/
    ! j = 1/2.
    data (term_counts_by_row(table_entry_index),table_entry_index=2,2)/ 1/
    data (term_offsets_by_row(table_entry_index),table_entry_index=2,2)/ 3/
    data (term_quantum_triples(table_entry_index),table_entry_index=4,6)/ 1, 0, 2/
    ! j = 3/2.
    data (term_counts_by_row(table_entry_index),table_entry_index=3,4)/ 1, 2/
    data (term_offsets_by_row(table_entry_index),table_entry_index=3,4)/ 6, 9/
    data (term_quantum_triples(table_entry_index),table_entry_index=7,15)/ 1, 0, 4, 0, 0, 1, 2, 0, 5/
    ! j = 5/2.
    data (term_counts_by_row(table_entry_index),table_entry_index=5,7)/ 1, 3, 3/
    data (term_offsets_by_row(table_entry_index),table_entry_index=5,7)/ 15, 18, 27/
    data (term_quantum_triples(table_entry_index),table_entry_index=16,36)/ 1, 0, 6, 0, 0, 1, 2, 0, 5, 2, 0, 9, 1, 0, 6, 3, 0&
        , 4, 3, 0, 10/
    ! j = 7/2.
    data (term_counts_by_row(table_entry_index),table_entry_index=8,11)/ 1, 4, 6, 8/
    data (term_offsets_by_row(table_entry_index),table_entry_index=8,11)/ 36, 39, 51, 69/
    data (term_quantum_triples(table_entry_index),table_entry_index=37,93)/ 1, 0, 8, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, 1, &
        0, 8, 3, 0, 4, 3, 0, 6, 3, 0, 10, 3, 0, 12, 3, 0, 16, 0, 0, 1, 2, 0, 5&
        , 2, 0, 9, 2, 0, 13, 4, 0, 5, 4, 0, 9, 4, 0, 11, 4, 0, 17/
    ! j = 9/2.
    data (term_counts_by_row(table_entry_index),table_entry_index=12,16)/ 1, 5, 10, 18, 20/
    data (term_offsets_by_row(table_entry_index),table_entry_index=12,16)/ 93, 96, 111, 141, 195/
    data (term_quantum_triples(table_entry_index),table_entry_index=94,255)/ 1, 0, 10, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, 2&
        , 0, 17, 1, 0, 10, 3, 0, 4, 3, 0, 6, 3, 0, 8, 3, 0, 10, 3, 0, 12, 3, 0&
        , 14, 3, 0, 16, 3, 0, 18, 3, 0, 22, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, &
        13, 2, 0, 17, 4, 0, 1, 4, 0, 5, 4, 0, 7, 4, 0, 9, 4, 1, 9, 4, 0, 11, 4&
        , 0, 13, 4, 1, 13, 4, 0, 15, 4, 0, 17, 4, 0, 19, 4, 0, 21, 4, 0, 25, 1&
        , 0, 10, 3, 0, 4, 3, 0, 6, 3, 0, 8, 3, 0, 10, 3, 0, 12, 3, 0, 14, 3, 0&
        , 16, 3, 0, 18, 3, 0, 22, 5, 0, 2, 5, 0, 6, 5, 0, 8, 5, 0, 10, 5, 0, &
        12, 5, 0, 14, 5, 0, 16, 5, 0, 18, 5, 0, 20, 5, 0, 26/
    ! j = 11/2, particle or hole count 1 or 2.
    data (term_counts_by_row(table_entry_index),table_entry_index=17,18)/ 1, 6/
    data (term_offsets_by_row(table_entry_index),table_entry_index=17,19)/ 255, 258, 277/
    data (term_quantum_triples(table_entry_index),table_entry_index=256,276)/ 1, 0, 12, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, &
        2, 0, 17, 2, 0, 21/
    ! j = 13/2, particle or hole count 1 or 2.
    data (term_counts_by_row(table_entry_index),table_entry_index=23,24)/ 1, 7/
    data (term_offsets_by_row(table_entry_index),table_entry_index=23,25)/ 276, 279, 301/
    data (term_quantum_triples(table_entry_index),table_entry_index=277,300)/ 1, 0, 14, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, &
        2, 0, 17, 2, 0, 21, 2, 0, 25/
    ! j = 15/2, particle or hole count 1 or 2.
    data (term_counts_by_row(table_entry_index),table_entry_index=30,31)/ 1, 8/
    data (term_offsets_by_row(table_entry_index),table_entry_index=30,32)/ 300, 303, 328/
    data (term_quantum_triples(table_entry_index),table_entry_index=301,327)/ 1, 0, 16, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, &
        2, 0, 17, 2, 0, 21, 2, 0, 25, 2, 0, 29/
    ! j = 17/2, particle or hole count 1 or 2.
    data (term_counts_by_row(table_entry_index),table_entry_index=38,39)/ 1, 9/
    data (term_offsets_by_row(table_entry_index),table_entry_index=38,40)/ 327, 330, 358/
    data (term_quantum_triples(table_entry_index),table_entry_index=328,357)/ 1, 0, 18, 0, 0, 1, 2, 0, 5, 2, 0, 9, 2, 0, 13, &
        2, 0, 17, 2, 0, 21, 2, 0, 25, 2, 0, 29, 2, 0, 33/
end module subshell_term_table
