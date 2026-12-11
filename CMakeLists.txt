cmake_minimum_required(VERSION 3.16)
project(Fixture006 LANGUAGES CXX)

# 离线夹持复核主程序：单线程、带状存储，满足两核/512MiB/30s 资源约束。
add_executable(fixture_review src/fixture_review.cpp)
target_compile_features(fixture_review PRIVATE cxx_std_17)
target_include_directories(fixture_review PRIVATE src)
if(MSVC)
    target_compile_options(fixture_review PRIVATE /W4 /O2)
else()
    target_compile_options(fixture_review PRIVATE -Wall -Wextra -O2)
endif()

# 原有资料探针保持可用。
add_executable(fixture_probe fixture_probe.cpp)
target_compile_features(fixture_probe PRIVATE cxx_std_17)

# AddressSanitizer 构建选项：整片失去支承的退出路径与内存安全由此核查。
option(ENABLE_ASAN "Build fixture_review with AddressSanitizer" OFF)
if(ENABLE_ASAN AND NOT MSVC)
    target_compile_options(fixture_review PRIVATE -fsanitize=address -fno-omit-frame-pointer -g)
    target_link_options(fixture_review PRIVATE -fsanitize=address)
endif()

enable_testing()
add_test(NAME first_sample COMMAND fixture_probe "${CMAKE_CURRENT_SOURCE_DIR}/cases/first/reference.csv")
add_test(NAME second_sample COMMAND fixture_probe "${CMAKE_CURRENT_SOURCE_DIR}/cases/second/reference.csv")
add_test(NAME review_first COMMAND fixture_review "${CMAKE_CURRENT_SOURCE_DIR}" first)
# 全量复核包含确定失支承的第二工单，预期以退出码 3 返回并打印失支承横幅。
# 包装脚本同时校验非零退出与横幅，真实崩溃（无横幅）或意外成功均判失败。
add_test(NAME review_all
    COMMAND ${CMAKE_COMMAND}
        -DPROG=$<TARGET_FILE:fixture_review>
        -DROOT=${CMAKE_CURRENT_SOURCE_DIR}
        -DEXPECT_BANNER=存在整片/内圈失去支承的工单
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_guard.cmake)
