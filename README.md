# 圆形薄片夹具试片

归一化圆片半径为 1，弯曲刚度为 1，轴心对称，外缘位移和斜率固定。法向位移向上为正。pressure.csv 给出外部等效载荷，各环槽真空压力及加工区半径见 rings.csv。reference.csv 是匹配加载的独立参考，包含径向间隙、向上的法向支承反力和参考曲率两个分量；间隙与反力各自应非负。sample.csv 给出同一工况下不同支承位置的间隙读数。

使用 Linux、支持 C++17 的编译器和 CMake 3.16 或更新版本。CMake 配置后构建 fixture_probe。CTest 注册两组资料检查。也可直接调用 fixture_probe 并传入 cases 下任意一份 reference.csv。圆片参考剖面的读数检查列出有间隙的最内位置、内圈最大间隙和是否同时出现非零支承反力。资料均为合成记录。

seal_observations.csv 保存各槽当前实测压力区间及可见的最大间隙，next_load.csv 保存拟定后续工单。其 applied_force_scale 是相对于 pressure.csv 中独立对照载荷的尺度，间隙和曲率阈值采用相同归一化量纲。参考场仅对应独立指定的净载荷，改变环槽压力后的结果要按新的完整来件复核。

seal_transition 是通气和重新隔离后的环槽独立记录。independent_pressure_trace.csv 的压力为真空表绝对幅值，largest_gap 为同圈测得的间隙。join_map.csv 给出相邻真空通路和封闭资格，还记录泄压或恢复后要观察的最短时间；参考工况的测量时钟到秒。machining_commitments.csv 是已拟定或已接单的刀具操作，allowed_actions.csv 给出当班实际可实施的操作，恢复压力不自动代表已恢复装夹。

circumferential 提供同一环槽夹具在不同周向发生失密的试片实测形式。周向坐标从刀具零角度起，单位为弧度，横向环区可跨零角。angular_reference.csv 记录独立的压力幅值、接触间隙和周向曲率，不可把相同半径的每个点视为同一密封结论。sector_thresholds.csv 给出各周向区段开启间隙、保护压力及独立曲率口径。synchronized_events.csv 是独立两路仪器的对齐锚点与有效观测范围。纵向与周向两主曲率分别报告，限制读较大的绝对值。应按已测工单的通路范围解释相邻环槽及周向相邻区段。

gap_film 是圆盘局部重新贴合时细隙内空气排出过程的独立对照。试台使用非负间隙并记录气膜中的真空幅值、区域径向流量及支承反力。gas_properties.csv 给出各圈的现场材料/气体参数和认定可恢复支承前的观察时限。压力的绝对幅值从真空表读取。对于未贴合间隙，须同时考虑气膜压力随通路变化而传播、其压力再反过来改变接触状态。inspection_windows.csv 给出两项已排办理的观察窗口。
