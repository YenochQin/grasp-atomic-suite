if(TARGET wfn-estimator AND Python3_Interpreter_FOUND)
    foreach(element Ni Zn)
        add_test(NAME wfn-estimator_${element}_high_l
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/high_l.py
                --bindir $<TARGET_FILE_DIR:wfn-estimator> --element ${element})
        set_tests_properties(wfn-estimator_${element}_high_l PROPERTIES TIMEOUT 90)
    endforeach()
    add_test(NAME wfn-estimator_default_grid
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/default_grid.py
            --binary $<TARGET_FILE:wfn-estimator>)
    set_tests_properties(wfn-estimator_default_grid PROPERTIES TIMEOUT 120 LABELS f2018_io)
    add_test(NAME wfn-estimator_header_input
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/header_input.py
            --binary $<TARGET_FILE:wfn-estimator>)
    set_tests_properties(wfn-estimator_header_input PROPERTIES TIMEOUT 120 LABELS f2018_io)
endif()
