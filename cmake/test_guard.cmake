# CTest 包装：运行复核程序，要求其以非零退出（整片/内圈失支承）且输出包含指定横幅。
# 真实崩溃（无横幅）或意外成功（退出码 0）均判失败。
# 参数：-DPROG=<可执行文件> -DROOT=<资料根目录> -DEXPECT_BANNER=<横幅文本>
execute_process(
    COMMAND "${PROG}" "${ROOT}"
    RESULT_VARIABLE rc
    OUTPUT_VARIABLE out
    ERROR_VARIABLE err
    OUTPUT_VARIABLE out)
string(FIND "${out}${err}" "${EXPECT_BANNER}" banner_pos)
if(rc EQUAL 0)
    message(FATAL_ERROR "复核程序意外以 0 退出，预期失支承非零退出码")
endif()
if(banner_pos EQUAL -1)
    message(FATAL_ERROR "复核程序非零退出但缺少预期横幅：${EXPECT_BANNER}\n输出：${out}${err}")
endif()
message(STATUS "失支承退出路径校验通过：退出码=${rc}，横幅已确认")
