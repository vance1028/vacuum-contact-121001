# 圆形薄片夹具试片

归一化圆片半径为 1，弯曲刚度为 1，轴心对称，外缘位移和斜率固定。法向位移向上为正。pressure.csv 给出外部等效载荷，各环槽真空压力及加工区半径见 rings.csv。reference.csv 是匹配加载的独立参考，包含径向间隙、向上的法向支承反力和参考曲率两个分量；间隙与反力各自应非负。sample.csv 给出同一工况下不同支承位置的间隙读数。

使用 Linux、支持 C++17 的编译器和 CMake 3.16 或更新版本。CMake 配置后构建 fixture_probe。CTest 注册两组资料检查。也可直接调用 fixture_probe 并传入 cases 下任意一份 reference.csv。圆片参考剖面的读数检查列出有间隙的最内位置、内圈最大间隙和是否同时出现非零支承反力。资料均为合成记录。

seal_observations.csv 保存各槽当前实测压力区间及可见的最大间隙，next_load.csv 保存拟定后续工单。其 applied_force_scale 是相对于 pressure.csv 中独立对照载荷的尺度，间隙和曲率阈值采用相同归一化量纲。参考场仅对应独立指定的净载荷，改变环槽压力后的结果要按新的完整来件复核。

seal_transition 是通气和重新隔离后的环槽独立记录。independent_pressure_trace.csv 的压力为真空表绝对幅值，largest_gap 为同圈测得的间隙。join_map.csv 给出相邻真空通路和封闭资格，还记录泄压或恢复后要观察的最短时间；参考工况的测量时钟到秒。machining_commitments.csv 是已拟定或已接单的刀具操作，allowed_actions.csv 给出当班实际可实施的操作，恢复压力不自动代表已恢复装夹。
