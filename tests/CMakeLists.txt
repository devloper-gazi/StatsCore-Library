# Tests for StatsCore

# Add test executable
add_executable(test_statscore
    test_incomplete_beta.c
    test_incomplete_gamma.c
    test_normal.c
    test_bessel.c
    test_main.c
)

target_link_libraries(test_statscore PRIVATE
    $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
    m
)

target_include_directories(test_statscore PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# Add tests to CTest
add_test(NAME test_incomplete_beta COMMAND test_statscore beta)
add_test(NAME test_incomplete_gamma COMMAND test_statscore gamma)
add_test(NAME test_normal COMMAND test_statscore normal)
add_test(NAME test_bessel COMMAND test_statscore bessel)
add_test(NAME test_all COMMAND test_statscore all)

# Thread safety test (requires pthread)
find_package(Threads)
if(Threads_FOUND)
    add_executable(test_thread_safety test_thread_safety.c)
    target_link_libraries(test_thread_safety PRIVATE
        $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
        Threads::Threads
        m
    )
    add_test(NAME test_thread_safety COMMAND test_thread_safety)
endif()
