include_directories(${CMAKE_CURRENT_SOURCE_DIR})

add_executable(cuvcf_test_harness selftest/harness_selftest.cpp)
add_test(NAME conversion_harness COMMAND cuvcf_test_harness)
set_tests_properties(conversion_harness PROPERTIES LABELS "harness" TIMEOUT 10)

add_executable(cuvcf_test_cpu runners/conversion.cpp
  ${PROJECT_SOURCE_DIR}/src/CPUVersion/Reconstructor/VCFReconstructor.cpp)
target_include_directories(cuvcf_test_cpu PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(cuvcf_test_cpu PRIVATE ${COMMON_DEPS})
if(CUVCF_SANITIZE)
  target_compile_options(cuvcf_test_cpu PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(cuvcf_test_cpu PRIVATE -fsanitize=address,undefined)
endif()
add_test(NAME conversion_cpu COMMAND cuvcf_test_cpu)
set_tests_properties(conversion_cpu PROPERTIES LABELS "cpu" TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;OMP_THREAD_LIMIT=2" RUN_SERIAL TRUE)

if(CUVCF_WITH_CUDA)
  # GPU_SOURCES holds paths relative to the repository root, CMake would resolve them from tests/
  list(TRANSFORM GPU_SOURCES PREPEND ${PROJECT_SOURCE_DIR}/ OUTPUT_VARIABLE TEST_GPU_SOURCES)
  add_executable(cuvcf_test_gpu runners/conversion_gpu.cu ${TEST_GPU_SOURCES})
  target_compile_definitions(cuvcf_test_gpu PRIVATE CUVCF_TEST_GPU)
  target_include_directories(cuvcf_test_gpu PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_compile_options(cuvcf_test_gpu PRIVATE ${GPU_FLAGS})
  target_link_libraries(cuvcf_test_gpu PRIVATE ${COMMON_DEPS})
  add_test(NAME conversion_gpu COMMAND cuvcf_test_gpu)
  set_tests_properties(conversion_gpu PROPERTIES LABELS "gpu" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1;OMP_THREAD_LIMIT=2" RUN_SERIAL TRUE)
endif()

add_executable(cuvcf_test_oracle selftest/oracle_selftest.cpp)
add_test(NAME conversion_oracle COMMAND cuvcf_test_oracle)
set_tests_properties(conversion_oracle PROPERTIES LABELS "harness" TIMEOUT 10)
