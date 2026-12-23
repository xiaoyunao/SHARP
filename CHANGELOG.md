# CHANGELOG

## 2026-12-23

- 反向位移检验前移至形态、PSF 之后。正式绘图、数量检查与打包统一使用通过和待审名单。强疑似写入 L4 拒绝原因，弱疑似及不可用状态不追加拒绝。兼容旧报告。

- 未知审核包增加逐轨迹反向位移诊断和单独 CSV。额外曝光独立验证，保留候选和投票。

## 2026-12-10

- SHARP v2 正式读取 `/data/processed` 的 L2 和 L1 `.fits.fz`，已知动图、未知形态筛选和动图按曝光名找图，压缩大图按需读取像素切片。
- 新夜 L4 落在 `/data/processed`，网站沿用 `/processed1/<night>/L4` 入口。排程历史兼读旧归档并保留异常夜排除。

## 2026-11-25

- 自 11/25 观测夜起，非 MP 每帧独立寻找首张间隔超过 10 分钟且不超过 60 分钟的后续帧，生成两点 tracklet 后交给 link；替代每组只走一条选帧序列。
- known 在位置匹配前检查检测及图像像素质量标记，ADES 导出同步检查；全异常星表保留预测、不生成匹配。
- 未知搜索的 Gaia 前置筛选要求 `Flag`、`Flag_ISO`、`Flag_ISO_Num` 均为零，排除坏像素插值区域的检测。关联器、形态检查及 PSF 参考星复用同一条件。

## 2026-11-24

- 未知关联速度调整为 5–750″/小时。自 11/24 观测夜起，非 MP 每组按超过 10 分钟且不超过 60 分钟的间隔配对，超过上限重新起段。候选的两帧及以上若落在同一 Gaia 源 3″ 内，则在形态拟合前排除。
- 每晚固定观测之间使用共享网格黄纬 ±20° 的 r 波段循环补拍。按月距、视场高度、太阳高度和跟踪时角筛选，转场与切片计入下一段交接。

## 2026-11-19

- 星历维护由月更改为周更：服务器周一10:20，项目独立任务周一11:10核验/本地兜底，每次新建对话；按ISO周去重并迁移已有成功凭证。
- 首晚v2全科学403帧完成：6516次known匹配、69待复核候选及全部图包；首次ASTORB/IERS经本地中转完成服务器原生验证与激活，保留更新前结果的版本语义。
- 同步目录收敛为7日普通列表/人工时间说明TXT加current；异常夜标记贯通处理、TJN底账与known累计统计，11/17错误L4移除并留校验审计归档。
- 增加ASTORB/IERS月度验证更新及服务器失败时的本地下载中转；固定内核与冻结轨迹版本独立记录。
- 修复首晚v2真实r波段被旧digest2的G门槛拒绝；收尾可在原科学输入不变时恢复，保留真实滤镜与MPC暂停。
- 小行星处理与12点scheduler分离：每分钟独立检查观测结束、raw/L2对应完整及两分钟稳定，尽早提交单夜known/unknown；保留重复作业防护、迟到重处理、失败重试与MPC暂停。scheduler保持12点自动运行。

## 2026-11-18

- 服务器v1完整归档并停用旧自动入口；v2每日12点生成共享4397场MP/TJN及独立YSO计划，保持公开列表/图/结果路径。网站单candidate后随JSON最高优先级，17点或更早实际启动后顺延下一夜，开拍后不重排。
- TJN依据真实检出、采样间隔、基线和先验相位补测；晨昏支持整小时优先、短序列退化和跳过，加入时角前置筛选与天文晨光接续边界。诊断分开保留核心有效访问与额外补时的严格邻接间隔。
- 科学处理扩至全部合格单夜L2，统一实际曝光中点/物理滤镜；服务器自主后随、跨夜关联和unknown自动提交退出。MPC暂停保持，known与unknown未来提交职责分开。
- Windows同步目录从11/18起滚动保留10个自然夜与current，服务器计划存档保留。
- 完成新v2的33条365夜因果回放、log曝光动图及周期注入；基准中位520颗检出、73采样就绪、0.3mag盲搜回收50.5周期，其中弱先验/待复核4。条件与数据见年度方法说明；运行产物取回校验后清除服务器临时根。

## 2026-11-05

- 交付365夜名义排程轻量数据、全年/月度PDF与逐日图索引；修复年度时段重复对象评分，完成预测与文献权重解耦。
- 加入偏置场中心/真实路线评分和预算内特殊科学状态；A/B/C/D同天气年度中位42/47/44/39，质量与物理完成分列。晨间十访后对齐提高条件短弧效率但降低独立覆盖；保持本地测试和GitHub同步，未部署服务器。

## 2026-11-04

- 完成全年本地方案：全量TJN筛选/1063站心轨迹、365夜主组合、24组共同天气评估、因果完成队列、两种晨昏面积与移动恢复、三形状周期注入和两份科学报告。两小时模式未证明百颗产额，额外预算与精度实验独立列明；未部署服务器。

- 本地新模式改为一年期目标；修复迟到逐目标状态与旧场黄纬检查，加入AABB、四场十访及人工科学角色证据。新增年度数据/计划/天气框架（年度产出评估进行中）。

## 2026-11-03

- 接入TESS2025完整证据及Hipparcos亮端污染提示；统一计划访问留场，比较三组Trojan候选；晨昏联合选组恢复锚点，单场退化按实际预算取点。仅本地模式。

- 归档四份原始规格并记录符合性差异；本地模式支持Trojan零预算、未占用区间、短块/暂定标记和实际短弧采样分类；修正晨昏闭合回跳邻场约束。科学选场与三夜锚点仍列明后续验收项。

- 新增独立本地 `targeted_observing/`：晨昏分组短弧与14天固定Trojan场、分块预算/预约/退化、逐曝光安全验收、执行时序门控和反馈模板。
- 冻结当前季节5个核心目标与公共文献证据；完成三夜及四季本地模拟；未部署或改变生产流水线。


本文件记录仓库中值得保留的版本级行为变化，重点覆盖服务器基线流程、
调试中确认过的默认值变更，以及会影响结果解释的输出变化。

## 2026-10-27

- 每日入口将计划生成失败与科学处理隔离，保留各段退出码和最终失败状态；支持 `ENABLE_SURVEY_PLAN=0` 单独补跑数据。
- 同步生产 IERS 自动缓存配置，增加本地下载文件的导入工具：检查预测年龄/日期覆盖，备份旧缓存并校验新表 SHA256，不放宽30天限制。

## 2026-10-22

- 小RA调查直接样本默认阈值放宽至2度并可配置，新增与2–3度转场的同夜/Dec分层对照；支持另存结果及PDF图，保留旧阈值分析。
- 增加仅RA/Dec两个子图的slew图件、可复用快照的只读归档header收集器和全年小RA分层调查；区分正常转场、可分离小角度、同场重复与其他观测程序，不改生产调度。
- 离线slew标定支持留整夜验证、整夜bootstrap和小RA非单调延迟候选；增加转场重复对照与几何覆盖敏感性，明确正常耗时预测和机械速度/卡顿成因的解释边界。
- 新增只读 header 提取与离线 slew 标定工具：比较两轴耗时模型，保留完整配对审计、分组交叉验证、块 bootstrap 和最高速度可辨识性检查；不改变生产调度参数。

## 2026-10-11

- Unknown 人工复核队列改为 pass+review；明确 reject 继续阻断，保留不足原因和已有人工决定，未上报过期包自动备份刷新。数值 PSF 引擎及历史提交记录保持。

### Unknown 形态与经验 PSF 联合筛选

- 最新规则按用户澄清改为串联接纳：形态异常直接剔除，形态正常才做 PSF；PSF 异常也剔除，仅两关均通过才进入人工环节。覆盖全部 unknown，保留逐关拒绝/证据不足原因；替代下述初版“双异常”逻辑。
- 串联版部署与 22 夜重筛完成：1589 条中剔除 842、隔离 473、通过 274；47 条已上报中剔除 31。逐关计数、旧新状态、已知漏检与不可变提交证据均保留，未开展真源误拦率研究或向 MPC 发出撤回请求。
- candidate 生成后、人工复核前增加轨迹级形态 AND PSF 多帧筛选；原始候选保留，通过与隔离结果分开输出。
- 复核打包、follow-up 关联与最终导出/提交共用当前筛选结果；缺数据或拟合失败影响判定时隔离，过期结果阻断。
- 增加历史回放及已上报轨迹对账工具，保留人工标签、历史 payload 和回执；MPC hold 不变。
- 已部署并回放 20260830..20261010 的 22 个保存夜次：1589 条中规则剔除 565、隔离待复核 185、通过 839；47 条已上报中规则剔除 22。保留已知漏检标注，命中不等同独立真伪确认。

### known ADES 质量门控与本地 schema 校验

- known export 过滤非零质量标志、无效测光和格式化后非正误差，并在去重/筛选后重检至少三次观测。
- 非空 PSV 落盘和正式 transport 前均验证固定 ADES 2017 XSD；--validate 改为纯本地，不调用 MPC 测试接口。
- 增加逐行排除原因和校验审计，保留原始报告；修复双平台测试和 20261005/06 真实回放通过，正式上报继续暂停。

### 修复 daily 中断并支持正式上报暂停

- digest2 端点仅允许 1e-12 内浮点舍入，保留原分数审计；真正非法值仍阻断。
- recovery 中失败夜停止本夜步骤、记录退出码，继续后续夜；存在失败时整轮返回非零。
- known/unknown 正式提交支持统一持久 hold，暂停期间继续提取与生成复核包，不启动提交 watcher。

## 2026-09-20

### 将 digest2 / NEW NEO 接入 unknown 主流程

- 复核包附加全体 unknown 的本地分数；最终提交冻结人工决定、校验 ADES 2017 schema 并重算，按 NoID NEO >=65 自动拆批。
- `--validate` 改为无网络的本地校验；正式提交增加逐批持久账本、明确收件检查和超时/中断对账保护。
- 历史 submitted 夜次保持终态，防止复核文件改动触发重报；评分使用独立环境，保留原生产依赖。
- 服务器部署与真实数据隔离回放通过；新增8页PPT及原理/运行说明，36项针对性测试通过。

### 区分 MPC 测试收件与格式验证

- 根据真实测试回执新增 `test_received` 状态；Submission ID 不再误标拒绝，也不等同于格式通过。
- HTTP 4xx 拒绝与网络不确定状态分开；已有收件 ID 的批次不会重发。生产上报流程未改动。

### 新增 digest2 独立测试工具

- 固定 digest2 2.8.2，按 NoID NEO >=65 与人工真假决定生成 `neo candidate` / `unclassified` 测试批次。
- 加入完整观测校验、不可变输入/依赖快照、逐批测试状态与跨进程防重试。
- 本机与服务器隔离 Python 3.10 环境验证；现有 daily、watcher、exporter、survey 和生产依赖保持不变。

## 2026-09-04

### 修复 review 后即时 follow-up 的运行环境

- `watch_submit_reviews.py` 新增 `--followup-python`，默认使用 survey 运行环境 `/home/smtpipeline/Softwares/miniconda3/bin/python`
- unknown 主流程继续使用 `heliolinc` 环境；只有 `survey.apply_followup` 切换到包含 `astroplan` 的 survey Python
- 20260904 最终计划图已按注入后的 453 行重画；follow-up footprint 使用青绿色独立显示，标题记录 55 条 follow-up exposure

### 防止并发 watcher 重复提交 unknown

- `watch_submit_reviews.py` 现在使用与 state 相邻的专用文件锁；每轮扫描拿锁后重新加载最新状态
- “检查是否完成—执行 MPC 提交—原子写回状态”在同一个跨进程事务内完成，避免多个单夜 watcher 用旧快照相互覆盖
- 生产 state 已从 watcher 日志恢复 20260830、20260901、20260902 的首次有效提交记录，并保留两次重复尝试 ID 供审计

## 2026-09-03

### 统一 known 与 survey 全天图的 RA 方向

- 修正 `plot_known_asteroids.py` 中错误的 `180-RA` Aitoff 变换，改为与 survey 图一致的标准 `[-180,180)` RA wrap
- known 的 survey coverage、全天已知小行星分布和 field yield 三类图统一显示 `210,240,270,300,330,0,30,...,150` 横轴标签
- 该改动只影响绘图坐标和标签，不改变 scheduler 计划、天区编号、匹配结果或上报数据

### 放宽 Gaia 残留坏帧门控

- 将 unknown 链生成前的整帧拒绝阈值从 `>2000` 调整为 `>3000`，减少正常密星场被保守丢弃
- `mask_gaia.py`、单夜入口和 daily 入口的默认值保持一致；仍可用 `MAX_GAIA_RESIDUAL_ROWS` 显式覆盖

## 2026-09-02

### unknown 前 Gaia 残留坏帧门控

- `mask_gaia.py` 新增逐帧 `max_residual_rows` 门控，默认值为 `2000`
  - Gaia 去除后残留数严格大于阈值时，将整帧标记为 `rejected_high_residual`
  - 被拒绝帧不写入 `mask_gaia`，并删除可能存在的同名旧输出
  - `mask_gaia.log` 记录拒绝数量、阈值和逐帧是否写出
- `run_single_night.sh` 与 `run_daily_unknown.sh` 新增并透传 `MAX_GAIA_RESIDUAL_ROWS`
- `FORCE_MASK_GAIA=1` 现在会清理目标夜旧的 `mask_gaia` 和 `tracklets_linreproj` 后完整重建，避免历史异常输出被继续复用
- 生产回放结果：
  - `20260830`：拒绝 `11/331` 帧，unknown `847 -> 41`，复核包含 41 个 GIF/125 条观测
  - `20260901`：拒绝 `20/392` 帧，unknown `1339 -> 56`，复核包含 56 个 GIF/169 条观测
- 两夜复核包均无缺失 GIF，JSON/FITS/manifest/tar 完整性验证通过；本次未自动提交 MPC

## 2026-08-09

### SHARP PASP 冻结分析交付

- 新增 `paper_analysis_20260803/`，集中保存 2026-08-03 论文快照的：
  - raw/L2/known/unknown/plan/log/review manifests 与 provenance hashes
  - P0/P1 统计程序、5 张 paper table、12 张 PDF/PNG figure
  - executed notebook、代码-稿件冲突审计、作者输入清单和 QA 报告
- 完成 128 夜 observer-location sensitivity run：
  - 历史 orbit-confirmation 位置与 960 m scheduler/known 位置之间无 `fit_ok`
    或 `is_good` 分类翻转
  - 保留短弧轨道元素不稳定警告，不把单夜元素用于种群推断
- 冻结 unknown 人工口径为 `68 -> 67 -> 58`，并区分 14,299 个
  linkage-detection memberships 与 14,159 个唯一 detection keys
- 全量验证结果为 63 PASS / 0 FAIL / 1 author-signoff SKIP；12/12 图件通过
  PNG/PDF 渲染检查；555 个冻结制品通过 SHA256 manifest 复验
- 本次交付不修改论文工程或生产 pipeline 行为

## 2026-05-14

### heliolincrr 空结果与异常 group 保护

- 单夜 linear link、orbit confirm、summary 现在能写出 0 行但 schema 完整的 FITS
  - `n_links=0` 不再触发 Astropy 空表无列错误
  - unknown catalog 即使为空也保留 JSON `[]` 和 schema-only FITS
  - unknown plot 对空 catalog 写空 summary，并以 `n_gifs=0` 正常退出
- `make_tracklet_linreproj.py` 新增 `--max-tracklets-per-group`
  - 默认值 `100000`
  - 单个 exposure group 的候选 tracklet 超过阈值时直接跳过该 group，不写 group FITS
  - `run_single_night.sh` 可用 `MAX_TRACKLETS_PER_GROUP` 覆盖默认值
- 服务器验证：
  - 临时 0-link 夜 `20990101` 成功跑完 linear link、orbit confirm、summary、assign、plot 的空结果链路
  - 真实 0-link 夜 `20260128` 和 `20260224` 已成功生成 unknown=0 的 summary 和 empty unknown FITS/JSON
  - 清理并重跑 `20260503` 后，group `073` 和 `075` 被阈值跳过
  - `20260503` 从旧结果 `688008` 条 tracklet、`1591` 条 unknown 降为 `53193` 条 tracklet、`95` 条 unknown

## 2026-04-09

### known_asteroid 上报去重保护

- `submit_pipeline_slurm.sh` 不再无条件吞掉整个 `L2/` 目录
- 新增 `known_asteroid/build_file_manifest.py`
  - 读取每个 `L2/*MP*` 文件头里的 `OBS_DATE` / `DATE-OBS`
  - 按 `Asia/Shanghai` 本地时间、`12:00` 换夜规则重判 observing night
  - 只有真正属于目标夜次的文件才进入 manifest
- `export_ades.py` 新增两层提交前去重：
  - 同一批导出内按 `(object, obsTime)` 保留一条最优观测
  - 对照 `/processed1/*/L4/*_matched_asteroids_ades.psv` 过滤已提交过的观测
- `slurm_merge_submit.sh` 现在默认把 `ROOT_DIR` 和当前 `NIGHT` 传给导出器，启用历史去重
- 背景：
  - 服务器历史提交中存在跨相邻夜次的重复上报
  - 已确认 `20251225` 与 `20251226` 两夜含大量相同 `(object, obsTime)` 观测
  - 源头原因是 `20251226/L2` 混入了 `166` 个实际属于 `20251225` observing night 的文件
  - 最近 `20260331` 到 `20260407` 的提交未发现同类重复
  - 该保护用于在上游夜目录再次重叠时，阻止重复观测继续送到 MPC

### heliolincrr RR 默认参数更新

- 将单夜 RR 的默认 `tol` 从 `0.02` 调整为 `0.03`
- 将 RR 主程序 CLI 默认 `k-neighbors-cap` 调整为 `300`
- 将单夜脚本 `run_single_night.sh` 中的 `RR_NIGHT_KCAP` 调整为 `300`
- 将单夜 RR 的默认 `max-v-kms` 从 `200` 调整为 `30`
- 将 RR 主程序 CLI 默认 `min-init-earth-au` 从 `0.02` 调整为 `0.01`
- 选择依据：
  - 当前目标从“优先压歧义”切换为“优先保召回，把噪声留给下一步轨道拟合”
  - 在 `ref-dt-days=0.05, tol=0.03` 下，`kcap=300` 相比 `kcap=200` 将
    `rr_given_tracklet` 从 `96.31%` 提升到 `97.53%`
  - 代价是 linkage 和成员规模继续增加，且 hits-only 歧义度 `p90` 从 `8`
    升到 `9`
  - 在继续固定 `ref-dt-days=0.05, tol=0.03, k-neighbors-cap=300` 后，
    `max-v-kms=30` 相比旧基线 `200` 将
    `n_links` 从 `12274` 降到 `8697`，`n_member_rows` 从 `39806` 降到 `27204`
  - 同时 `rr_given_tracklet` 从 `2247/2304=97.53%` 提升到
    `2259/2304=98.05%`，hits-only `p90` 从 `9` 降到 `8`
  - 在固定 `max-v-kms=30` 后，`min-init-earth-au=0.02` 与 `0.01`
    在 `20260220` 上结果完全一致，因此将 CLI 默认值也统一到
    单夜脚本当前使用的 `0.01`

## 2026-04-08

### heliolincrr 默认参数更新

- 在边缘壳层过滤基线下，围绕 `20260220` 完成 `vmax` / `vmin` 单夜扫描
- 将 `make_tracklet` 默认值更新为：
  - `vmax = 63.0`
  - `vmin = 3.0`
- 选择依据：
  - `vmax=63` 相比旧默认 `80`，显著提高 purity，同时只小幅降低 completeness
  - 在固定 `vmax=63` 时，`vmin` 从 `0.0` 提高到 `3.0` 的过程中，`completeness_object_fraction` 保持 `0.87391` 不变
  - 当 `vmin=5.0` 时，`completeness_object_fraction` 开始下降到 `0.86957`
- 因此 `vmin=3.0, vmax=63.0` 被认定为当前更优的默认参数组合

### 仓库结构改造

- 删除 `survey_local`、`known_asteroid_local`、`heliolincrr_local`
- 将 `survey_server`、`known_asteroid_server`、`heliolincrr_server`
  分别重命名为：
  - `survey`
  - `known_asteroid`
  - `heliolincrr`
- 仓库从“双版本并存”切换为“只保留服务器对齐版本”
- 更新根目录 `README.md`、`AGENTS.md`、`.gitignore`
  - 默认工作流改为服务器运行
  - `known_asteroid` 大依赖文件改为按服务器布局忽略
  - 删除对本地运行目录的说明

## 2026-04-07

### 项目初始整理

- 建立 `survey_local` / `survey_server`
- 建立 `known_asteroid_local` / `known_asteroid_server`
- 建立 `heliolincrr_local` / `heliolincrr_server`
- 明确本地调试版本和服务器备份版本的分工
- 补充项目级 `README.md`、`AGENTS.md`、`WORKLOG.md`、`PLAN.md`

### heliolincrr make tracklet 改进

- `pair_two_exposures()` 不再只保留第二帧中的最近邻，改为：
  - 使用 `search_around_sky()`
  - 根据两帧 `EXPSTA + 15s` 的实际曝光中点时间差计算允许分离范围
  - 保留所有满足 `vmin / vmax / dmag-max` 的候选配对
- 曝光分组中心从 `CRVAL1 / CRVAL2` 改为优先使用 `CEN_RA / CEN_DEC`
- 增加 `--skip-common-area / --no-skip-common-area`
  - 默认跳过 `common_mask_from_group_reproject()` / fallback
  - 分组后直接进入静止源扣除与两点配对
- `r-static` 默认值固定为 `2.0`
- `dmag-max` 默认值固定为 `1.0`
- 在静止源扣除之前，新增边缘壳层伪源过滤：
  - 仅删除最近边缘距离在 `300` 到 `500` 像素之间
  - 且 `Flag_ISO_Num > 0` 的 detection

### heliolincrr 输出与验证辅助

- 新增 `tracklet_completeness_purity.py`
  - 用于只基于 nightly tracklets 和 `matched_asteroids.fits`
  - 统计已知小行星完备度与 tracklet 纯度
- 修复 `merge_tracklets_night.py`
  - 临时输出文件补上 `.fits` 扩展名
  - 避免 `astropy` 无法自动识别输出格式

### 20260220 单夜基准

- 纯 `make tracklet` 基准目录：
  - `/pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only`
- 加入边缘壳层伪源过滤后的对比目录：
  - `/pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only_edgeiso`
- 主要结果变化：
  - 两点 tracklet 总数：`31925 -> 17205`
  - “两端点都是已知小行星”的纯度：`0.04448 -> 0.08184`
  - 按已知小行星个数计算的完备度：`0.8804 -> 0.8772`
  - 按已知探测点数计算的完备度：`0.9030 -> 0.8996`

### known_asteroid 服务器备份同步

- 同步补回服务器当前存在但本地备份缺失的辅助脚本：
  - `plot_known_asteroids.py`
  - `run_visual_daily.sh`
  - `update_all_matched_history.py`
  - `cron_visual.example`
- 更新 `known_asteroid/README.md`
  - 纠正当前服务器目录与历史顺序脚本不一致的描述
