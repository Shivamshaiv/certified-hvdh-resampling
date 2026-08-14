cmake_minimum_required(VERSION 3.22)
project(certified_hvdh_resampling VERSION 0.3.0 LANGUAGES CXX)

option(PNM_BUILD_TESTS "Build the test suite" ON)
option(PNM_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

add_library(pnm
    src/big_uint.cpp
    src/complex_convolution.cpp
    src/coprime_transform.cpp
    src/complex_dft.cpp
    src/complex_tensor.cpp
    src/cost_model.cpp
    src/error_bound.cpp
    src/fast_arithmetic.cpp
    src/fixed_complex.cpp
    src/gaussian_resampling.cpp
    src/gaussian_tensor.cpp
    src/integer_reduction.cpp
    src/multiplier.cpp
    src/normalized_inverse.cpp
    src/recursive_section5_backend.cpp
    src/paper_constants.cpp
    src/real_exp.cpp
    src/roots_of_unity.cpp
    src/section5_parameters.cpp
    src/signed_bigint.cpp
    src/synthetic_ring.cpp
    src/synthetic_fft.cpp
    src/synthetic_tensor.cpp
    src/synthetic_convolution.cpp
)
add_library(pnm::pnm ALIAS pnm)

target_include_directories(pnm PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_compile_features(pnm PUBLIC cxx_std_20)

if(MSVC)
    target_compile_options(pnm PRIVATE /W4 /permissive-)
else()
    target_compile_options(pnm PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
endif()

if(PNM_ENABLE_SANITIZERS AND NOT MSVC)
    target_compile_options(pnm PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(pnm PUBLIC -fsanitize=address,undefined)
endif()

add_executable(pnm_mul apps/pnm_mul.cpp)
target_link_libraries(pnm_mul PRIVATE pnm::pnm)

add_executable(pnm_verify apps/pnm_verify.cpp)
target_link_libraries(pnm_verify PRIVATE pnm::pnm)

# Emits deterministic exact records consumed by the independent Arb replay.
add_executable(pnm_certificate_replay apps/pnm_certificate_replay.cpp)
target_link_libraries(pnm_certificate_replay PRIVATE pnm::pnm)
if(MSVC)
    target_compile_options(pnm_certificate_replay PRIVATE /W4 /permissive-)
else()
    target_compile_options(
        pnm_certificate_replay PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
    )
endif()

# Emits complete residual-certified one-dimensional Gaussian B compositions
# for an independent full-operator Arb replay.
add_executable(
    pnm_gaussian_composition_replay
    apps/pnm_gaussian_composition_replay.cpp
)
target_link_libraries(pnm_gaussian_composition_replay PRIVATE pnm::pnm)
if(MSVC)
    target_compile_options(
        pnm_gaussian_composition_replay PRIVATE /W4 /permissive-
    )
else()
    target_compile_options(
        pnm_gaussian_composition_replay
        PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
    )
endif()

# Emits exact forward-Gaussian A records consumed by an independent
# full-periodic Arb reconstruction and sharp-error-ledger replay.
add_executable(pnm_forward_a_replay apps/pnm_forward_a_replay.cpp)
target_link_libraries(pnm_forward_a_replay PRIVATE pnm::pnm)
if(MSVC)
    target_compile_options(pnm_forward_a_replay PRIVATE /W4 /permissive-)
else()
    target_compile_options(
        pnm_forward_a_replay
        PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
    )
endif()

if(PNM_BUILD_TESTS)
    include(CTest)
    enable_testing()
    add_executable(pnm_tests tests/test_main.cpp)
    target_link_libraries(pnm_tests PRIVATE pnm::pnm)
    add_executable(
        pnm_certified_normalized_inverse_tests
        tests/test_certified_normalized_inverse.cpp
    )
    target_link_libraries(pnm_certified_normalized_inverse_tests PRIVATE pnm::pnm)
    add_executable(
        pnm_residual_gaussian_composition_tests
        tests/test_residual_gaussian_composition.cpp
    )
    target_link_libraries(pnm_residual_gaussian_composition_tests PRIVATE pnm::pnm)
    add_executable(
        pnm_recursive_section5_backend_tests
        tests/test_recursive_section5_backend.cpp
    )
    target_link_libraries(pnm_recursive_section5_backend_tests PRIVATE pnm::pnm)
    if(NOT MSVC)
        target_compile_options(pnm_tests PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow)
        target_compile_options(
            pnm_certified_normalized_inverse_tests
            PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
        )
        target_compile_options(
            pnm_residual_gaussian_composition_tests
            PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
        )
        target_compile_options(
            pnm_recursive_section5_backend_tests
            PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow
        )
    endif()
    add_test(NAME pnm_tests COMMAND pnm_tests)
    add_test(
        NAME pnm_certified_normalized_inverse_tests
        COMMAND pnm_certified_normalized_inverse_tests
    )
    add_test(
        NAME pnm_residual_gaussian_composition_tests
        COMMAND pnm_residual_gaussian_composition_tests
    )
    add_test(
        NAME pnm_recursive_section5_backend_tests
        COMMAND pnm_recursive_section5_backend_tests
    )

    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(
            NAME pnm_python_oracle
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/oracle_test.py
                    --binary $<TARGET_FILE:pnm_mul> --cases 100 --max-bits 2048
        )
        add_test(
            NAME pnm_section5_toy_python_oracle
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/oracle_test.py
                    --binary $<TARGET_FILE:pnm_mul>
                    --program-arg=--section5-toy --cases 50 --max-bits 144
        )
        add_test(
            NAME pnm_section5_residual_python_oracle
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/oracle_test.py
                    --binary $<TARGET_FILE:pnm_mul>
                    --program-arg=--section5-residual --cases 12 --max-bits 144
        )
        add_test(
            NAME pnm_proof_ledger
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/proof_status.py
        )
        add_test(
            NAME pnm_source_policy
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_source_policy.py
        )
        add_test(
            NAME pnm_external_explicit_a_arithmetic
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_external_explicit_a.py
        )
        add_test(
            NAME pnm_recursive_section5_python_oracle
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_recursive_witness.py
                    --binary $<TARGET_FILE:pnm_mul>
        )
        set_tests_properties(
            pnm_recursive_section5_python_oracle PROPERTIES TIMEOUT 1200
        )
    endif()
endif()
