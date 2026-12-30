# JointBudget · E0 / E1 服务器复核包

Linux / macOS，Python 3.9+ 标准库、Bash、可编译 C++17 的 g++ 或 clang++。不使用 GPU，不需 pip，不安装或修改系统环境。建议在服务器单独目录操作。解压时若已有同名目录，请换一个空目录。

## 一条命令正式启动

~~~bash
unzip JointBudget_Run.zip
cd JointBudget_Run
bash run_server.sh run --workers 4
~~~

直接执行 bash run_server.sh 或在后面加 check 只会编译和跑玩具测试，不启动 E0/E1。run 会先自检，若本地缺数据，会从 [TUDataset 的 MUTAG 下载项](https://chrsmrrs.github.io/datasets/docs/datasets/) 请求公开压缩包。远程站点在工作区没有实际下载测试。下载只在显式 run 或 --fetch-mutag 时发生，无外发项目数据。若网络不可用，程序会继续做其余组并以退出码 2 标成不完整。把 [MUTAG.zip](https://www.chrsmrrs.com/graphkerneldatasets/MUTAG.zip) 原样放到 data/MUTAG.zip 后执行同一命令即可续跑。也支持含 MUTAG_A.txt 和 MUTAG_graph_indicator.txt 的目录。

~~~bash
bash run_server.sh offline --workers 4 --mutag /absolute/path/to/MUTAG.zip
~~~

服务器断线风险较高时，在已有 tmux 里运行，或使用以下命令。不要同时在同一个 out 目录起两个任务。

~~~bash
nohup bash run_server.sh run --workers 4 > server.log 2>&1 &
tail -f server.log
~~~

完成后只需回传 **out/RETURN.zip**。未完成时可同时发 server.log。看 out/status.json 的 complete、errors、unknown_decisions。complete 只代表选定任务正常结束，出现 unknown 不代表数学上不可行。断点按整张图或单个 h 保存，重新启动会校验输入、代码和结果摘要，跳过已完成的单元。没有改变协议时可换 workers。改变协议、搜索上限或代码必须换 --out，保留先前记录。发生强制终止时，运行目录内已有的 cases 文件就是断点。

## 可分开运行

~~~bash
bash run_server.sh offline --groups e0 --out out_E0 --workers 3
bash run_server.sh offline --groups sparse,community --out out_synthetic --workers 4
bash run_server.sh offline --groups mutag --mutag /path/to/MUTAG.zip --out out_MUTAG --workers 4
~~~

拆分运行时分别返回三个目录中的 RETURN.zip。默认主协议合跑时无需拆分。完整原参数重算并逐个结果比对可执行 bash run_server.sh replay --workers 4。若自定义过组、网格、输出路径或数据源，replay 也要给同一组参数。手动查看帮助用 python3 run.py --help。

## 实验口径

- [E0 证书](E0.md) 对 h=1,2,4 重建物理图、原始视图、显式码表和边界。另在 H1 上用不读取底图与证书表的通用搜索做八项正负对照，汇总在 E0_direct.csv。通用搜索的角色上限为五。E0 的指定构造重放、解析归约核对和通用搜索是三种不同证据。
- E1 用单步对称归一化、已知本行、六轴 [1,1.04]、五角色。遍历每图常色匿名细化至分区稳定。默认 theta 取 10/40 至 35/40 的闭网格，另加 50/99、2950/3941、150/197，共 29 点。固定原容差 1.475% 是其中一个点。每点 r=1+theta/25，rho=theta/(50+theta)。只声明给定网格。不把没有命中的网格解释为连续区间不可能。--theta '1/2,2950/3941' 可定义独立调试协议。
- 主事件 gap 是某一深度上连续三维可行且自由四位可行，但经三维发送四位不可行。等价于两个单项的首达都有限，而且联合首达严格大于二者的较大值。recovered 还要求稳定时已联合可行，persistent 表示稳定后仍不可行。conflict_L2 只看第二轮。原 16 级前端 uniform16 仅是三维十二位可达性探针，no 不排除其他十二位方案。它在冲突已证的第二轮和固定容差上检查，不影响主事件。
- E1 不输入真实属性。MUTAG 使用 188 张独立编号的 TU 图记录，不按同构去重。去除自环、无向并集、保留孤点及全部分量。另有 20 个稀疏对照（路径、环、二叉树、梯图），9 个小团链与 60 个三块 SBM，各配相同度序列的边交换对照。团链每团 4/5/6 点，共 5/7/8 团，含 28 点的 K4 链。SBM 规模 24/36/48，块内外概率 (0.55,0.08) 和 (0.85,0.04)，每格 10 个固定种子。交换尝试数为边数的十倍，记录接受次数，不强制连通，不保证彻底消除社群。默认共 346 个 E1 图记录和 3 个 E0 单元。请分组解释，不能把构造对照混入外部频率。
- 同视图质量是各接收点二轮同色邻居在完整行的非对角质量。intra_unknown_mean 的分母只有未知项。两者都不读取潜在社区标签，均不等同真实特征同质性。机制分析比较同度重连前后的变化，只作关联分析。描述性指标用浮点，判定不用浮点。
- 编码器名称可互换。每个视图赋一个最大档数向量，相同向量可共用一个角色，同一图内不同向量不超过五。连续域取三条保留轴的全部掩码。有限域按每轴等级乘积、活跃数约束生成所有不受逐项支配的表行。允许混合精度及少于三条活跃轴。丢掉被支配行是安全的，因为统一提高一行的档数不会增加不确定度或使用的角色数。四位最多激活四轴，故 free4 等于宽四四位。
- 物理行乘以根点含环度 d，残差为 Σ(F_n−theta)√(d/e)−theta，求和只过非自身源，e 是邻点含环度。按来源视图及 e 聚合完全相同的项。Python 将有理数乘平方根以整数平方根向外包围，尺度 10^12。C++ 先搜索下包围。全部排除即为 no。正例用无平方因子根式合并、最多 768 位二进制区间严格判号，并在物理行逐一复查。边界不确定时试上包围或保留 unknown。下界搜索允许对未知角色给每轴最高精度，另按整行总负载、逐视图最低所需档数剪枝。仅对历史列完全相同的轴消除排列对称。
- 每次搜索的 DFS 节点上限默认 E1 20,000，H1 通用交叉检查 200,000。可分别用 --limit 和 --e0-limit 设置。按节点数停止使重放不依赖机器速度。未决保留。利用深度、容差的单调性向较容易方向传递可行，向较难方向传递不可行。未知不传播。每份直接判定记录模式、分支数、输入摘要及可行表。排除证据采用确定性搜索重放，不是第三方证明助理或 SAT 证明文件。
- 同一个图较宽或较深的测试可重新选择头。固定容差另比全共享、度、二轮、稳定、度与邻点含环逆度均值、逐点可分配五角色。仅是信息权限对照。没有训练或复现任何外部量化系统。

## 回传包

- protocol.json、inventory.json、platform.json、status.json 记录代码和图摘要、参数与状态。程序不会自动上传。若 complete 为 false，不能使用局部汇总宣称全组频率。
- E0.csv、E0_direct.csv 分开列解析构造与通用直接搜索。
- graphs.csv、points.csv、paired_controls.csv、baselines.csv 分别记录图级、每个网格点、同度对照、信息基线。L_* 是精确首达、区间或 inf。*_by_depth 从 0 到稳定轮。
- summary.csv 按组与阈值统计。any_grid_point 为逐图取存在，再按组汇总。lower 和 upper 为 [已证数/总数, (已证数+未决)/总数]。这是求解未决界，不是抽样置信区间。
- cases/*.json.gz 可直接用 Python gzip 和 json 读取。连续表中 2 表示精确保留。uniform12 档表中 2 表示 16 级，uniform11 中 2 表示 12 级。其他有限码的数值就是实际档数。图和匿名颜色可由相同公开输入及存档参数重新构建。RETURN.zip 内 SHA256SUMS 校验归档成员。

可在不解压、不重跑的情况下用 python3 verify_return.py out/RETURN.zip 检查文件摘要、输入清单、结果个数和网格。它只验证归档一致性。数学重放使用 replay 命令，耗时与重做决策相近。

certified_intervals.csv 给出同图同深度的保守闭区间。在下端已证两项单独可行，在上端已证联合不可行，由容差单调性闭区间内均有冲突。positive_width 为 false 时只证明了一个点。stable_recovery_throughout 为 true 表示在下端已证稳定时恢复，故整段均可恢复。这些区间不保证最大，空表也不能排除网格点之间的冲突。

MUTAG 读取器要求原始 TU 版本的 188 个编号、3371 个节点和 7442 条双向列出的邻接记录，同时检查无重复与对称性。使用已转换的单向去重版本会被拒绝。[统计量交叉来源，表格所在页](https://justin-carpenter.com/content/files/2026/01/IEEE_graph_partitioning__Copy2_-2.pdf#page=7)。输入版本以实际解析后的拓扑摘要为准。

