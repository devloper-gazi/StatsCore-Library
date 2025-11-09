# Examples for StatsCore

# T-test example
add_executable(example_ttest ttest_example.c)
target_link_libraries(example_ttest PRIVATE
    $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
    m
)

# Chi-squared test example
add_executable(example_chisq chisquared_example.c)
target_link_libraries(example_chisq PRIVATE
    $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
    m
)

# Confidence interval example
add_executable(example_ci confidence_interval_example.c)
target_link_libraries(example_ci PRIVATE
    $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
    m
)

# C++ example
add_executable(example_cpp cpp_example.cpp)
target_link_libraries(example_cpp PRIVATE
    $<IF:$<TARGET_EXISTS:statscore_static>,statscore_static,statscore_shared>
    m
)

set_target_properties(example_cpp PROPERTIES
    CXX_STANDARD 11
    CXX_STANDARD_REQUIRED ON
)
