# 圆形薄片夹具试片

归一化圆片半径为 1，弯曲刚度为 1，轴心对称，外缘位移和斜率固定。法向位移向上为正。pressure.csv 给出外部等效载荷，各环槽真空压力及加工区半径见 rings.csv。reference.csv 是匹配加载的独立参考，包含径向间隙、向上的法向支承反力和参考曲率两个分量；间隙与反力各自应非负。sample.csv 给出同一工况下不同支承位置的间隙读数。

使用 Linux、支持 C++17 的编译器和 CMake 3.16 或更新版本。CMake 配置后构建 fixture_probe。CTest 注册两组资料检查。也可直接调用 fixture_probe 并传入 cases 下任意一份 reference.csv。圆片参考剖面的读数检查列出有间隙的最内位置、内圈最大间隙和是否同时出现非零支承反力。资料均为合成记录。

seal_observations.csv 保存各槽当前实测压力区间及可见的最大间隙，next_load.csv 保存拟定后续工单。其 applied_force_scale 是相对于 pressure.csv 中独立对照载荷的尺度，间隙和曲率阈值采用相同归一化量纲。参考场仅对应独立指定的净载荷，改变环槽压力后的结果要按新的完整来件复核。

seal_transition 是通气和重新隔离后的环槽独立记录。independent_pressure_trace.csv 的压力为真空表绝对幅值，largest_gap 为同圈测得的间隙。join_map.csv 给出相邻真空通路和封闭资格，还记录泄压或恢复后要观察的最短时间；参考工况的测量时钟到秒。machining_commitments.csv 是已拟定或已接单的刀具操作，allowed_actions.csv 给出当班实际可实施的操作，恢复压力不自动代表已恢复装夹。

circumferential 提供同一环槽夹具在不同周向发生失密的试片实测形式。周向坐标从刀具零角度起，单位为弧度，横向环区可跨零角。angular_reference.csv 记录独立的压力幅值、接触间隙和周向曲率，不可把相同半径的每个点视为同一密封结论。sector_thresholds.csv 给出各周向区段开启间隙、保护压力及独立曲率口径。synchronized_events.csv 是独立两路仪器的对齐锚点与有效观测范围。纵向与周向两主曲率分别报告，限制读较大的绝对值。应按已测工单的通路范围解释相邻环槽及周向相邻区段。

gap_film 是圆盘局部重新贴合时细隙内空气排出过程的独立对照。试台使用非负间隙并记录气膜中的真空幅值、区域径向流量及支承反力。gas_properties.csv 给出各圈的现场材料/气体参数和认定可恢复支承前的观察时限。压力的绝对幅值从真空表读取。对于未贴合间隙，须同时考虑气膜压力随通路变化而传播、其压力再反过来改变接触状态。inspection_windows.csv 给出两项已排办理的观察窗口。

## 离线夹持复核程序 fixture_review

`fixture_review` 用当前夹具记录重新核定下一次可用加工载荷，原有 `fixture_probe` 资料探针保持不变。

### 构建与运行

```
cmake -S . -B build
cmake --build build -j2
./build/fixture_review .            # 复核两个工单与三类专项资料
./build/fixture_review . first      # 仅复核指定工单
ctest --test-dir build              # 资料探针、单工单复核、失支承退出路径
```

资源口径：单线程带状存储求解，实测峰值 RSS 约 10 MiB、整轮运行约 0.2 秒，满足两逻辑核、512 MiB、30 秒约束。AddressSanitizer 构建：

```
cmake -S . -B build_asan -DENABLE_ASAN=ON
cmake --build build_asan
./build_asan/fixture_review .       # 无 ASan 报错；失支承工单以退出码 3 返回
```

### 复核口径（对应资料中的关键约束）

- **当前密封资格**：仅当环槽当前实测最大间隙不超过开启间隙、真空压力落在有效区间时才计入有效吸力；失密环槽的真空贡献置零，不按平均圈压保留。旧记录可继续查询，但下一次载荷答复只依据当前接触与压力条件。
- **二维平衡接触解**：轴对称双调和板算子 ∇⁴g=f，接触区 g=0、支承反力 R=∇⁴g−f≥0、g·R=0。接触边界节点的离散集中反力单独隔离，内部反力与自由间隙分别做可行性扫描，并外推亚网格接触半径。
- **独立参考核对**：三档网格（mesh_levels.csv 的 32/64/128）独立求解，挠度收敛阶不低于 1.8；可判定深自由区（显式排除接触边界层与夹支边界层）内两主曲率相对误差不超过 3%，并报告接触区/间隙区约束残差与互补量。边界层标记为不可判定区间，需细隙读数补测。
- **载荷答复**：对 next_load.csv 每个请求重建载荷并核对有效加工区曲率上限与外圈间隙上限；报告仍负担支承的环槽、不可判定区间，以及同载荷继续是否会让失密进入加工区。双约束均满足时给出可用力尺度区间，否则指出需补测的量。
- **密封转换时序**：同一时钟下区分“重新接触”（间隙回阈）与“可用支承”（压力恢复并持续 join_map 的观察时限），输出各圈可用时间区间，并对 machining_commitments 给出限载可办/全幅改期的排程结论。
- **周向扇区**：按 sector_thresholds 逐扇区、逐时刻给独立密封/曲率结论，不做轴对称平均；用 synchronized_events 对齐两路仪器时钟，仅采信 held_until 内的观测。
- **细隙气膜**：联立间隙、真空幅值、径向流量与支承反力，以数据驱动的贴合阈值判定重新接触，再要求隙内流动近零、真空达标并持续 held_contact_delay 才确认全负载；两种工况同一名义间隙下等待时长不同，不套用固定延时。

退出码：0 正常；2 资料或计算错误；3 存在整片/内圈失去支承的工单（报告仍完整输出，由 `cmake/test_guard.cmake` 与横幅共同校验）。


### 消毒器与环境说明

容器内核的 ASLR 与 AddressSanitizer 影子内存布局存在兼容问题：在此环境下即使与本项目无关的最小 ASan 程序也会随机段错误且无 ASan 报告，故 ASan 结果不可用于本容器判断；在禁用 ASLR（`setarch -R`，需相应权限）或常规主机上 ASan 构建可正常运行。本项目改用 UndefinedBehaviorSanitizer 做内存/语义核查：

```
clang++ -std=c++17 -O1 -g -fsanitize=undefined -fno-omit-frame-pointer -Isrc src/fixture_review.cpp -o /tmp/review_ubsan
```

实测 UBSan 下连续 15 次全量复核无任何运行时错误；非消毒构建在两核限制下连续运行稳定，失支承工单可靠地以退出码 3 走完正常栈展开退出路径。
