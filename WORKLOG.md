# WORKLOG

## 2026-12-23

- 撰写 targeted_observing/docs/POINTING_METHOD.md 和 .tex，关联 POINTING_CHECK.md 及 e5e01cc4 源码。复算年度 6999/227/29/22 和补回对照 24747 段，明确内部留出和历史回放界限。pytest 定向 24 项通过，Tectonic 编译英文片段。按用户要求随 codex/twilight-trojan 发布，保留 main。

- 11:08 部署反向位移强疑似前置拒绝。修改 heliolincrr/{unknown_morphology,pointing_check,plot_unknown_links,package_unknown_review}.py、targeted_observing/server_pipeline.py、新增 test_pointing_routing.py 和 docs/POINTING_CHECK.md。原绘图直接读原始表，现正式命令 --reviewable-only 与数量、打包共用 reviewable_rows。旧报告照原决定，原始轨迹留存。
- smtgpu v2/runtime/pointing_gate_20261223 中 sbatch 983 首次隔离计数误导入线上旧模块，被版本校验拦住。改用暂存目录计数入口，984 两夜从原始轨迹、L1/L2、Gaia、PSF 至 GIF、digest2、ADES、tar 通过。21 日 98→82、22 日 32→30，8 条弱全部保留。verify.py 部署前后核对 112 个 GIF 字节、投票和 ID，历史正式包未改。py_compile、本地 pytest 71 项及线上 unittest 8 项通过。原代码在 original/，MPC hold 保留。下次验收首个新夜。

- 反向位移年度回放并部署。smtgpu v2/runtime/pointing_annual_20261223 下 sbatch 974/977/978/980，366 日、172 夜、6,999 条送审。初版 14 条，拥挤场改用 45/55 px 唯一匹配更多的一档并放宽长序列散差后 22 条强疑似均人判假。1,659 条已知和 C/2025 V2 有弱提示，禁止据此自动删。补回已知源 24,747 段具备足够补点和位移，强疑似 0。详见 outputs/pointing_annual_20261223/README.md。
- heliolincrr/pointing_check.py、package_unknown_review.py、tests/test_pointing_check.py 已部署并比对 SHA。979/981/982 三夜对照及两夜隔离打包通过，复用既有 FITS，投票逐字节保留。py_compile、pytest 定向 21 项和服务器 5 项通过。全套本机缺 digest2，服务器离线独立环境 40 项通过。旧 daily 4 项在改动前同样失败，测试仍依赖 v1 脚本和服务器路径。后续检查首个自动夜诊断和耗时。

- SSH 只读核查 21、22 日 submit 与 review 一致，标真 9/98、2/32。outputs/review_20261221_22 运行 nearest.py、check.py、diagnose.py、fit.py，逐帧查 L4 星历及 L1/L2。21 日扩展检出重叠为三组，22 日 36I 跟随反向跳变，均疑似伪像。36L 十帧高斯中心逐帧留一，指向与匀速 RMS 1.56″、3.08″，偏向伪像，保留复核。未改标记。

## 2026-12-22

- 复核 12/20–21。smtgpu 按 528 回放的 37 个检测点从 20 日 L4 unknown 和审核包剔除 (32309) 的 504/508/512/518/522，未重做 known。备份 v2/runtime/repair_audit/20261222_1550。21 日 Slurm 529 全量重跑 423 帧，225 颗共 1136 条，彗星和卫星无新增排除。Python 比对 ID、曝光、objID、形态摘要、tar 和 CSV 通过，20 日保留 73 票，21 日 98 条待审。两夜 complete，MPC hold。

- 15:48 完成 526、527。SSH 核对两夜 380/423 帧、1579/1136 次匹配、355/225 个目标、复核 78/98 条、tar/GIF、队列及网站链接。实拍历史更新触发 15:29 再发布 382 帧并核对 SHA。下述修复在两夜收尾后部署，保留已复核版本。
- 20 日 8 条按 JPL 327 查证。504/508/512/518/522 均为 32309，40 帧 RMS 0.168″。另三条指向相关，见 outputs/review_20261220。Aleph Query.py（mtime 3 月，11 月底已迁移）在弧度调用中按度算角距，导致高纬场边漏配。known_asteroid 为查询实例绑定正确角距。隔离 sbatch 528 完整 ASTORB 找回 40/40，补 32309 掩膜复算 238→233 恰去五条。
- 部署 targeted_observing 的 extra_ephemeris、satellite_cache、reference_guard、reference_update、server_pipeline、server_publish、activate_server_v2 及 heliolincrr/summarize_single_night.py。crontab -n 后增加日检、补画并更新原周一兜底。12/20 22:58 Conda 撤 pytz、升级 Matplotlib/Astropy，已隔离绘图并检查 IERS 新鲜度。代码备份、回放及 cron 存在 v2/runtime/repair_audit/20261222_1539。
- 本地 pytest 59 项通过。服务器 reference_guard、--local-relay、实拍 803 帧补充星历筛查、木卫一和恩克模拟阳性及合成遮罩测试通过。986 条轨道、65 颗卫星，卫星覆盖至 2027-02-01。两夜无补充遮罩。后续留意彗星历元、未覆盖的暗卫星、首个全流程自动夜；过去一年未改写。

- 14:51 查 18、19 日标真 4+2 条。SSH 只读提取 L1/L2 和 mask_gaia，outputs/review_20261218_19 中运行 check.py、diagnose.py、stamps.py。六条各留三点，指向预测 0.61–1.31″ 优于匀速；UV、W5 扩展集 84 点同帧同源。Xa 拥挤场对半径敏感，保留复核。

- 14:44 只读查 followups、复核 CSV 和 L1/L2。17 日唯一标真 00002Uy，18 日 2419 后随 5/5，复核 82/82 决定、4 真均非该场，无签名。outputs/follow_20261218_2419 下运行 check.py、stamps.py，24 张 TJN 可疑像与星场 Y 位移相关 −0.994，0401 与反向位移拟合预报相差 0.75 px，疑似鬼像。未更改复核结果，建议人工核实。

- 14:37 修复 smtgpu 发布和匹配。survey/lunar.py 用 Astropy 复现月面照明，astro_utils、visualize_nightly、plot_known_asteroids 移除 astroplan 对缺失 pytz 的依赖，色图改用 plt.get_cmap。server_pipeline 在引用锁内校验 IERS-A，match_single_night 用 --iers-file 显式加载。SSH 备份与试跑在 v2/runtime/repair_audit/20261222_1434，六个生产文件 SHA256 与本地一致。
- py_compile、pytest test_server_v2/test_reference_update 29 项通过。80 个时刻与原月相差为零。14:34:45 自动发布 382 帧，核对 TXT 哈希、5 PNG、4 帧 GIF。失败首帧实测匹配 1 条，重新 build 的两夜签名一致，sbatch 526、527 串行恢复，确认 memory.max=34359738368。待验 known、unknown、复核包和历史回填后的列表。

- 14:31 SSH 只读核查 12/15–21 的 raw、L1/L2、manifest、FITS、复核 tar 和 CSV。12/18、19 作业 5974、6464 完成，324/332 帧，复核 82/41 条中 4/2 标真。18 日缺 4 MP，19 日缺 69 张 g 平场不合格及 10 张 TJN 测光找不到 L1，逐日志确认。
- 12/20、21 分别 380、423 帧通过清单，known 子进程 IERS_Auto 预报龄超过 30 天失败。默认内置表预报龄 74 天，项目 W52 约 4 天，需核对匹配入口显式加载。12/22 noon、tick 缺 pytz，尚未发布。优先恢复发布及核验后续两夜处理。

- 按桌面 SHARP 论文图表复算 TJN 11/19–12/18 专场。核对四张 PNG 和两份 PDF 与论文目录 SHA，执行 refs.py、analysis.py、compose.py、paper_tables.py、tectonic。23 颗 1467 点，A/B/C 为 1/2/20，17365 双倍附近四阶拟合 12.67197 ± 0.00184 h。参考用缓存 LCDB、DAMIT、巡天与 TESS 表，11554 无参考。
- 复用 GOTTA 最终 ZIP 和 census/halves5 绘图，按原轴比拼接单折相、全谱及局部、UTC 实测图，三线表与图册存于 outputs/tjn_20261222/paper。盲搜主峰复现，核对折相点及误差棒、谱峰、图表顺序与 PDF 排版。后续优先复核混叠和夜间零点。

## 2026-12-21

- 17:24:56 恢复 12/21 正式列表。SSH 核对 cron_noon/cron_tick、归档和原图，绘图先缺 pytz，再因 matplotlib.cm.get_cmap 移除失败。确认尚未开拍、队列为空、几何通过，使用 16:59:38 已生成版本，仅本次进程加载缓存 pytz 并适配色图调用，持锁调用 server_publish.publish 完成原表发布。
- 445 帧单段，17:40:03 启动，首场 MP_1402。SHA256 41518082…abd3，截止前 TXT、script、current、归档和本机 outputs/smtgpu_published_20261221 一致，带时间版也已核对。观测端拉取待确认，日常绘图环境仍需修复。

- W52 星历周维护完成，服务器于北京时间 11:15:29 写入 `completed_week=2026-W52`。恢复 git/status/branch/fetch/log、WORKLOG/PLAN；专用分支 ahead 60/behind 0。依 12/19 最新 AGENTS/README 使用 EasyTier `100.100.1.94:22`（utun13），临时 known_hosts 固定批准的 smtgpu ED25519 指纹，确认正式根 `/pipeline/xiaoyunao`→Ceph `/data/pipeline/xiaoyunao`。
- 自动更新 Slurm 4 于 10:22:13 因 Lowell `Incomplete download` 失败；queue.json 是历史提交回执，squeue 无活动参考更新或 SHARP 科学作业。旧 W51 实装 SHA 一致。未重复入队，调用现有 `reference_update._relay(config, 'smtpipeline@100.100.1.94', 22, pinned_options)`，沿用 local-relay 全流程，显式覆盖仍为 .93 的入口并固定 12 GiB；无源码/配置改动。顺序官方下载 Lowell/IERS、SHA 中转验证、服务器生产解析器验证及加锁原子安装。
- 结果：ASTORB 1,603,294 条，实装 SHA `4ce9beccaf2347fe8966b1d6caabe89a12a1115ad777d00a890bd0480793995c`；IERS SHA `d5d82c50f00c07768116e124da0863c663d2eaaad82661a6950be1f19396d92c`，末 MJD 61763、预报龄约 3.137 天，未来 40 天覆盖通过。status/周 receipt 全等，两份实装独立重算 SHA 一致；previous 恰为两份 W51 文件且 SHA 正确；远端无 .relay_/.staging_/bundle_，本地中转临时目录已自动清理；enqueue 返回 `already_updated_this_week`。
- 限额实测：同 reference_command/systemd 入口 `memory.max=12884901888`；Linger=yes，未捕获实际更新峰值。物理 RAM 约 183 GiB、MemAvailable 约 153 GiB；当前 Slurm 配置与旧文档不同：smtgpu RealMemory=120000 MB/AllocMem=0，另有 smtdata、smtlogin 节点，集群活动 server/daily 在 smtdata。仅记录，不修改资源配置。
- 保护校验：cron、v2/config.json（含 MPC 暂停开关）、固定 JPL、更新模块及两份 TJN 数据 SHA 不变；未运行 scheduler、重算科学夜、解除 MPC 暂停或改动冻结轨迹。仅提交本轮 WORKLOG/PLAN 段落，保留原有未提交记录与 outputs。后续每周按最新地址和北京时间 ISO 周检查；Slurm 资源差异待独立运维核对。

## 2026-12-19

- TJN 11/19–12/18 月评估。用户确认 smtgpu EasyTier 100.100.1.94、山上 192.168.160.94。更新 AGENTS/README，严格指纹 SSH 只读查 raw、history、累计 FITS。运行 outputs/tjn_20261219 下 history、fit_month、audit、restore、experiment、plot。专场 3263 raw，71 个冻结目标匹配，51 个有合格孔径点，23 个盲搜，17365 唯一留一夜全同峰。逐夜行数、生产采样快照和 23 页 PDF 解码通过。
- /processed1 未挂载。12/01–03 排程漏 331 条匹配，232 条合格，230 条核对曝光时间通过。离线恢复令 2357 采样就绪。11/25 和 11/27–30 待查。等点数四夜模拟中档单段 30.8%、间隔 3 小时 51.7%。先核对归档，再试分段回访。无生产调整。

- 15:31 核查 12/18 夜。正式计划 407 帧，实拍 328 张，曝光覆盖北京时间 17:50:45–次日 06:31:53。YSO_ORI 为 g 46 张、r 69 张，`FOLLOW_2419` 实拍 5 张。逐名核对 raw、Ceph L1/L2 和科学 manifest，324 张配齐且全部接收。
- Slurm 5974 在末帧 L2 到位后于 06:45 自动入队，07:08:20 完成。known 2,117 条匹配、431 个对象，unknown 初选 130 条、82 条进复核包，含 249 次测量和 82 个 GIF。核对 L4 状态与队列一致，tar 逐成员回读通过，服务器网站读取器返回等待人工复核 CSV。
- 缺档为 `MP_1132_r_0100`、`MP_1265_r_0103`、`MP_1268_r_0106`、`MP_1401_r_0104`。对应上游日志均在测光时找不到正式 `.fits.fz`，L2 未生成。原图保留，本次只读。EasyTier 原地址 `.93` 超时，在线节点 `.94` 使用既有 ED25519 指纹严格校验并确认主机为 smtgpu。公网入口主机密钥不匹配。

## 2026-12-16

- 17:51 根据观测助手照片复核，界面第 0–10 行的名称和坐标与正式列表前 11 行一致。画面方位 358.698°，接近两张 17:44–17:45 原图的 358.618°、358.825°。照片未包含完整俯仰读数、告警码或时间戳，不能定位到触发瞬间。smtgpu 复查仍仅两个 MP_2605 科学原图；用户说明观测电脑当前远程不可达。
- 17:43 开场限位排查。EasyTier SSH 只读核对 `script/20261216_plan.txt`、`current_plan.txt`、常规/历史重排两个归档，SHA 均为 `cc58354a…2611`。用生产 IERS/Astropy 复算首场 MP_1395 启动高度 33.46°、整场采样最低 31.37°、视时角 +2.669 h；计划首曝为 33.18°、+2.701 h。12/13 夜 YSO_ORI 实拍曾到同方位附近、高度 31.30°、时角 +2.727 h，历史数据支持排除单凭首场目标坐标超出日常高度或时角范围。
- 17:48 快照仅收到两张科学 raw，17:44:47.881 和 17:45:17.882，均标 MP_2605（第 26 行、计划 18:17:19 首曝），前 25 行无回传。此时 MP_2605 应约 67.3°、−1.25 h，FITS 指向字段却约 53.03°、−0.05 h，RA/Dec 与目标相差约 26.8°。按曝光头核对 12/13–15 三夜 1131 张样本，前期实拍验证了字段的量级。现有服务器日志可查发布和测光，未见现场 TCS 限位码；待用 17:43–17:46 控制器日志核对实际发令、告警轴、起始姿态与 slew 路径。无生产改动。

- 经 EasyTier SSH 只读盘点 20261101–20261216 两个 YSO 固定场。按曝光名对照 raw、Ceph 和旧归档 L1/L2 与 39 份正式排程 TXT。11/11–12 的 205 张无波段后缀原图以 FITS FILTER 分类，12/02 两处理根按曝光去重。
- 常规夜 ORI 13 夜、1577 raw、1573 配齐 L1/L2；CYG 2 夜、221 raw、219 配齐。11/17 的 210 份原图用 EXPSTA 识别出 138 份错放的 11/13 曝光及 72 份真正 11/17 曝光，后者按曝光名均无对应 L1/L2。异常夜在清单单列。
- 验收：逐帧键去重、汇总和六个常规缺档回读。交付在 `outputs/yso_inventory_20261216/`。如后续使用 11/17 数据，按曝光时间和产物逐帧复核。

## 2026-12-14

- W51 星历周维护完成，服务器于北京时间 11:21:21 写入 `completed_week=2026-W51`。恢复 git/status/branch/fetch/log、WORKLOG/PLAN；专用分支 ahead 54/behind 0，保留原有未提交记录及 outputs。固定 smtgpu ED25519 指纹经 EasyTier 登录，正式根 `/pipeline/xiaoyunao`→`/data/pipeline/xiaoyunao`。
- 10:20 自动作业 3854 因 Lowell `Incomplete download` 于 10:21:53 失败，旧 W50 安装 SHA 仍一致；queue.json 是历史提交回执，squeue 无活动参考更新或 SHARP 科学作业。执行本地 `python -u -m targeted_observing.reference_update --local-relay`，Lowell/IERS 官方下载、SHA 中转校验、服务器原生解析并原子安装，未重复入队。SSH 状态查询数次超时，中转最终正常完成。
- 结果：ASTORB 1,600,142 条，实装 SHA `1783e76bec742ed9eedf85f6589f622f9e4b4e2e89fc77a386eae3f73cdb966a`；IERS SHA `74671baa82f08f085e122d98692ffd94e716f3329aef1d7187bb755d9ed77a7d`，末 MJD 61756、预报龄约 3.140 天，覆盖未来 40 天验证通过。
- 独立验收：两份实装重算 SHA 与 status/周凭证一致；previous 恰为两份 W50 文件且 SHA 对应；远端无 `.relay_`/`.staging_`/`bundle_` 残留，本地下载/中转临时目录自动清理；`enqueue` 返回 `already_updated_this_week`。同更新入口限额探针实测 `memory.max=12884901888`，未捕获实际更新峰值。可用内存约 81 GiB，Slurm AllocMem 10 GiB，Linger=yes。
- 保护校验：cron、配置、MPC hold、固定 JPL 内核和更新模块 SHA 均未改变；未手动运行 scheduler、重算科学夜或改动冻结 TJN。仅补充 WORKLOG/PLAN 并提交本轮记录。下一步按周检查 completed_week/活动作业，官方源失败再中转；当前无待人工恢复项。

## 2026-12-10

- 核查 12/01–10 全部正式排程及归档 TXT，12/09 于 15:50:57 补发，12/10 于 12:00:36 发布 412 帧。12/01–03 的 known/unknown 已完成，12/05–09 无科学原图或 L2。12/04 确认 212 张科学 raw、208 份合格 L2，逐帧对应 208 张压缩 L1。另四张 `OBJ_YSO_ORI_g_0284`–`0287` 的上游测光日志均报缺正式 `.fits.fz`，L2 未生成。11/27–30 有 374/281/336/352 张原图，两个处理根均无科学 L1/L2。
- 17:10 在 smtgpu 原子切换 `v2/config.json` 和 13 份生产源，原版和 SHA 在 `/pipeline/xiaoyunao/v2/runtime/repair_audit/processed_ceph_20261210T171008/`。新根 `/data/processed`，原图 `/raw1`，旧历史 `/processed1`；网站旧 L4 入口以链接兼容。已知动图和未知 PSF/动图按曝光名解析 `.fits.fz`，直接读取科学 HDU 的像素切片。MPC hold 保留。
- 关键验证包括两端 `py_compile`、89 项本地回归、生产目录图像 HDU 检查、隔离从 12/03 实拍 `.fits.fz` 生成并回读两类 GIF、2 个实拍 PSF 正例及旧夜形态报告校验。正式 `enqueue_processing` 提交 Slurm 3286，4 worker、32 GiB cgroup 硬上限，观测到最高约 21.4 GiB。
- 17:27:36 补跑完成。208 份共同输入、零拒绝，known 2,652 条/530 对象，unknown 初选 23 条、11 条进入复核包（34 次测量）。回读五张已知 PNG、五个已知 GIF、23 个未知 GIF 和 21 成员 tar。网站现用读取器通过旧 L4 链接读到 11 个候选，等待人工复核 CSV。校验 38 份保护文件、cron 和部署源 SHA。12/04 的 208 条曝光已写入排程历史，隔离验证 12/11 草稿 413 帧、几何检查通过。11/27–30 仍由分钟任务等待上游 L1/L2。

## 2026-12-07

- W50 星历周维护完成（15:33:31 北京时间）。固定 smtgpu ED25519 指纹经 EasyTier 登录，正式根仍为 `/pipeline/xiaoyunao`→Ceph。10:20 自动更新 3184 因 Lowell `Incomplete download` 于 10:22 失败；`queue.json` 为旧提交回执，squeue 无活动参考更新/SHARP 科学作业，未重复提交下载作业。
- 命令：恢复 git status/branch/fetch/log、WORKLOG/PLAN；核对远端 status/queue/log/squeue/free/scontrol、两端更新模块 SHA；本地 `python -u -m targeted_observing.reference_update --local-relay` 官方下载后 SHA 校验中转，由服务器原生解析、锁定参考后原子安装。ASTORB 1,598,495 条，实装 SHA `542418200699cfbe54c8316573e55399ccb4827f4f5319c6c43f0408d6ae0b27`；IERS SHA `e39100e6c73bfac1c56ec81cf08152f39bad973947b320a21edaa6ae38a7c4cb`，末 MJD 61749，预报龄 3.315 天，满足未来 40 天覆盖。
- 验证：独立重算两份实装 SHA 与 W50 receipt/status 全一致；previous 仅两份 W49 文件且 SHA 一致；无 `.relay_`/`.staging_`/`bundle_` 残留，本地下载上下文已清理；`--enqueue` 等效调用返回 `already_updated_this_week`。更新入口设置 12 GiB，本轮后续同入口探针实测 `memory.max=12884901888`（未捕获更新进程峰值）。MemAvailable 约 175 GiB、Slurm AllocMem 10 GiB、Linger=yes。sacct 未启用，采用日志/凭证验收。
- 异常/后续：中转期间 SSH 短时超时，传输最终成功；无需手工恢复。仅 WORKLOG/PLAN 记录变更，保留其他未提交记录和 outputs；未触发 scheduler、重算夜次、改变 12:00 排程、固定 JPL/TJN 或 MPC hold。下周继续核验 completed_week；服务器官方源不稳定时再按同一兜底流程。

## 2026-12-03

- 12/02 夜 GIF 收尾修复。合成中心/边缘十字复现：边缘标记触发自动缩放，`bbox_inches="tight"` 将同一 280 像素切图导成 485×485、488×437 等不同尺寸。关闭标记自动缩放并直接读取固定 Agg 画布；`resume-review` 识别已有复核包后的已知绘图失败，只恢复已知图件。30 项本地操作及 v2 测试通过，服务器 SHA 与本地一致。Slurm 1776 在标准 32 GiB 上限下于 16:31:55 完成，5 PNG 和 5 GIF 全部回读，GIF 共 84 帧、统一 616×616。19 份先前校验的科学文件、复核包、已知累积表和今晚 TXT 的 SHA 不变，处理、L4 和队列都为 complete。生产回滚及验收凭证在 `/pipeline/xiaoyunao/v2/runtime/repair_audit/known_gif_20261203T162238/`。未重跑测光或搜索，MPC hold 保留。
- `smtgpu` 日常核查。12/02 夜 253 科学 raw 与 253 L2 逐名一致，06:32 自动入队 Slurm 1774，3,707 条 known 对应 743 对象，未知初选 1、待复核 0，复核 tar 已落盘。收尾调用 `plot_known_asteroids.py:651` 写 GIF 时，Pillow 因不同帧数组形状无法 `np.stack`，总状态 failed。只读排查，待修复帧尺寸并验证只恢复收尾。11/27–30 仍为 0 L2。12/03 列表 12:00:45 自动发布、12:01:09 历史事件再发布，正式 TXT 字节一致；408 帧，17:36:31 启动，次日 06:22:40 结束，1 段、0 后随。普通版和带时间版已下载且 SHA-256 与服务器一致。

## 2026-12-02

- `smtgpu` 正式自动任务验收。经 EasyTier 核对分钟巡检、Slurm 回执、科学 manifest、L4、复核包及 noon 日志。12/01 夜 145 张科学 raw 中 143 张有 L2，缺 `OBJ_TJNL5_1984_r_0220` 和 `0221`。作业 1444 于 09:00:01 到早晨截止自动入队，09:14:19 完成 known/unknown/复核，manifest 143 接收、0 拒绝；1,496 条 known 匹配对应 261 个对象，未知 9 条初选、1 条待复核。12/02 noon 12:00:31 发布 427 帧，12:00:54 由昨夜实拍历史自动更新同一列表，TXT SHA `c2b96074…267d` 与 current、当夜和 revision 三处一致。17:36:38 开始，次日 06:21:55 结束，单段、0 后随。只读核查，未重跑。两张 L2 后续到达及观测电脑拉取待核实。

## 2026-12-01

- 全年交付验收完成。1314/1351/1352 完成全部逐夜像素检出，1315/1443 重画、合表、逐图校验，1350/1443 打包并两端 SHA-256 一致。366 夜、61,083 张合格 L1，870 张仅有原图排除。79 条候选、25 个对象、28 个检出夜；59 条有 L2 关联（7 条保留原质量标记），79 条都有独立拖尾测光。79 份科学 FITS 全为原生 100×100，79 份 PNG 全为 1000×1264 且灰度范围一致。MPC 两个编号对象中清掉 141495 的占位名 `--`。本机回读 158 个匹配图件和星表扩展，交付目录 `outputs/fastmove_annual_20261115/delivery/`，服务器 `/pipeline/xiaoyunao/fastmove/annual/products/`。

- 按最终标注要求写单行 `(编号) 完整名称`，无编号只写临时编号，并保留 54 px 主标题和固定灰度。MPC Identifier 批量核对 720 个预选对象，全部识别，其中 15 个已编号；编号、正式名称及临时编号写入独立 FITS 列。服务器对 20260122 实拍正例验证了 MPC 列、PNG 1264 高度及固定拉伸。20260308 单夜重负载分为 6 个曝光分片，20260430 的两分片小样逐条合并与原同一结果，Slurm 1351/1352 加入最终依赖。

- 切图按用户复核意见统一显示：外围背景中位置零，固定 −2.5σ 到 +5.5σ，PNG 1000×1264。目标编号和完整名称独占标题，主标题 54 px，副字 32–35 px。重画六张实拍对照且灰度中位 78–80/255，标签使用实际粗体，科学 FITS 不重写。Horizons 全年 27,206 对精算全部回读，单例混用文件/GET 接口版本确认为同一轨道后修正比较；1314/1315 跟进剩余图像和验收。

- 用户明确暂不使用只有原图的资料。取消 1254 原图补跑和 1252 三月标定，确认无残留进程。补测试验留在隔离目录供追溯，正式星表仅为原先已有可用 L1 的曝光。校核原已处理 20260206 单帧的正确起止 UTC，初选两对象在宽松门槛后均退出，恢复该帧的覆盖记录。

- 全年计算进度：857 用两幅实拍背景验证，28 个纯背景、28 个点源均未过门槛，输入 S/N=8 和 14 的拖尾分别恢复 9/28 与 20/28；860 的 2025 YW1 实测约 7.87 px、2.84 FWHM、S/N 28.8。核对上游 L2 的 SExtractor THETA_WORLD 定义并修正关联。861/862 完成 366 夜轨道扫查、1,380 个覆盖近掠积分（零失败）；本机 Horizons 文件接口分组精算 720 个目标。20251127 的反解失败追到视场外 TPV，1237 回放全部 442 条逐项判定，经数学正向反解兜底。
- 历史缺档另用生产 CCD9k 算法在 fastmove/recovery 隔离补测。20260413 用 20260412 最近有效 bias/flat/badpixel 实际生成一张 L1 和其 L2；20260312 首试定位到当夜 CAL_bias_0447 图像数据缺失，留用另 14 张有完整 FITS 字节的 bias，1252 成组重建。1254 开始分批补 86 晚已有原图的缺口。20260206 一帧 :60 曝光头以 MJD、EXPEND、EXPREQ 校核恢复 30.002 s，并单次重入预测。

- 开始兴隆已知拖尾全年重跑（20251115–20261115，首尾均含）。固定 ED25519 校验连接 smtgpu，建立隔离根 `/pipeline/xiaoyunao/fastmove`。GOTTA 最终 L1 版实为 32×32、MAD 背景伸缩后 768 PNG；SMT 旧版 `schmidt_fast_horizons_20251116_20260620` 共 586 行预测切图，沿用了 GMG 模板台址且未要求图像信号。新流程用 Horizons 327、逐帧真实 UTC EXPSTA/EXPEND、完整 TPV、2×FWHM 像素门槛及轨道误差；灰度切片以 100 原生像素为基线。核对 CCDZP 是整次积分 ADU 零点。
- 初次清点（Slurm 846）发现 Astropy gzip 打开模式全读大量 L1，改为直接解析 FITS 首部后用 850 完成 366 夜扫描。冻结 W49 ASTORB，下载并校验 43,236 行 JPL NEO 现行轨道、1,501 次 ≤0.03 au CAD，Slurm 849 建立 1,582,729 对象索引，853 完成七夜初筛。NASA 访问由本机中转，长 GET 遇 502，已验证短列表带 327、ICRF、3σ 椭圆可返回结构化数据。待真实图和注入验证、近掠动力学对照与 Slurm 全年执行。

- W49 星历兜底完成。服务器两个 IERS 源 HTTPS 超时，本机从 Lowell/IERS 下载并经固定指纹的 SSH/SCP 中转。服务器 22:06:57 原生校验并原子安装，ASTORB 1,582,606 轨道，IERS 末 MJD 61742、预报龄约 4.59 天。独立重算两份实装 SHA 与 W49 凭证一致；`--enqueue` 返回 `already_updated_this_week`。上一版各留一份且本次中转已清。`loginctl` 回读 `Linger=yes`，使限额在退出登录后可用。最终四晚积压仍无 L2，分钟任务实测等待，未入队。
- 晚间恢复正式 `/pipeline`。EasyTier 核对 `smtgpu`，`readlink`/`findmnt` 确认 `/pipeline`→`/data/pipeline`（Ceph），与 `/processed1` 迁移副本 inode/挂载不同，`/raw1`、`/processed1` 继续可读。把 15:13 已发布的 12/01 原列表、归档及图件同步回正式根，SHA `136c4c94…e5d9` 一致，未重排。Slurm 833 实测 cgroup `memory.max=34359738368`；正式路径上的 834 隔离作业生成 12/02 草稿 427 帧，6 份 11/26 L2 完成 known/unknown/复核，19 条 known、空未知复核包及 10 份已知图件。恢复 12:00 排程、分钟 tick、开机 tick、周一 10:20 周更，核对自然 tick；Codex 周一 11:10 同一任务更新为 smtgpu 指纹。生产夜处理设 4 worker、Slurm singleton、32 GiB 硬上限，星历 12 GiB。11/27–30 无 L2，作为固定积压夜等待稳定 L2/L1，未提交空作业；今晚在拍，未提前处理。35 项针对性测试通过。正式回滚备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/smtgpu_restore_20261201T215408/`，上游测光未改，MPC hold 保留。
- 用户发现积压 L2 尚未到位后，将生产范围收窄为每日列表。网站 `science_jobs` 全部 25 条及服务器 12/01 队列未见后随；发布前复查 0 有效、0 无效请求。15:13:04 发布 411 帧，17:36:48 启动、17:38:42 首曝，次日 06:20:52 结束，单段。新根 `script/current_plan.txt`、当夜 TXT、存档和 revision SHA 一致；服务器仅安装并回读每日 12:00 `run_daily.sh`。SHARP 排程代码与 `submit_followup.sh` 指向迁移根，科学处理文件在收窄范围后恢复原版，临时 aleph 适配移入备份 `/processed1/smtdata_backup_2026/admin/pipeline/xiaoyunao/v2/runtime/repair_audit/smtgpu_deploy_20261201T151124/`。22 项 v2 测试通过，MPC hold 在，11/27–30 无处理回执。未改上游或网站端；Windows 拉取未核实，后随重排依赖目前暂缓的 tick。
- `smtgpu` 隔离验收完成，目录 `/tmp/sharp_smtgpu_validation_csk8qmmz`。SHARP 新增可配置 Gaia 路径，known 图件的计划、历史和天区表从配置根传入。显式 `SMT_V2_CONFIG` 指向临时根，挂只读原 11/26 L1/L2；临时 aleph 副本更新两个旧 BSP 路径并复用原 `cutils`，ADES/digest2 用迁移副本环境。排程用复制的历史 SQLite 和现有冻结 TJN 星历索引，不含网站后随请求。12/01 草稿 411 帧，几何校验通过，TXT/JSON SHA 两端一致。11/26 38 份 L2 全通过、61 条 known 匹配，46 行 ADES 与历史文件同 SHA；未知初选和待审均为 0，复核 tar 可完整回读，known 五 PNG 和五 GIF 齐全，最终 `complete`。另用两个既有测试样本验证非空 digest2/ADES 校验。原发布、同步和历史 L4 的 159 份文件大小/mtime一致，MPC hold 字节一致。22 项本地 v2 测试和语法检查通过。日志、草稿及复核包留在 `outputs/smtgpu_validation_20261201/`，未发布、未改生产代码或定时任务。下一步如需切换，先确认生产调度和上游恢复方案。
- 已知链条复现实际故障：`from aleph.Query import Query` 导入失败，已安装的 `aleph_utils.py` 硬编码旧 `de432s.bsp` 路径；Astropy 从迁移副本的新路径直接打开同名 BSP 成功。未知轨道拟合的 `poliastro.iod.izzo`、独立 ADES 环境的 `lxml` 均可导入。这次未执行完整科学链条。
- `smtgpu` 迁移只读审计。`findmnt`、目录计数确认 NFS `/raw1`、`/processed1` 挂载路径保留；11/27–30 有 374/281/336/352 个 `OBJ_*.fits*`，标准 processed 夜目录均不存在，11/26 仍有 38 个 L2 和完整 L4。备份最后发布 11/27，最后完成小行星处理 11/26。新程序根为 `/processed1/smtdata_backup_2026/admin/pipeline/xiaoyunao`，五个关键排程/处理模块 SHA 与本仓库一致，但 `load_config` 实测仍解析到旧 `/pipeline/xiaoyunao`，新机没有 `/pipeline`，生成的 wrapper 也仍指向旧根。`smtpipeline` 无 crontab，未找到 `sbatch`/`squeue`。上游备份仍引用 Slurm 与旧 Gaia 路径。迁移副本有 ASTORB/IERS、JPL、MPC hold、digest2/ADES 运行环境；新 Gaia 目录有 12288 分片且抽样读取成功。下一步先明确调度方案、恢复上游 L1/L2，再以临时输出验证排程、known 和 unknown 后切换。未启动作业、发布或更改服务器代码、路径及定时任务。
- 将 `smtgpu` 作为临时手动 SSH 入口写入 AGENTS/README/PLAN，保留原 `smtdata` 连接记录。回读 README 命令在 zsh、bash 各登录一次，均返回 `smtgpu` / `smtpipeline`。用错误预期指纹验证拒绝登录，两种结果均清理临时 `known_hosts`。路径和定时任务待用户提供新路径后处理。
- 管理员确认临时迁移到 `smtgpu`、登录密钥已迁移。EasyTier 路由仍为 `utun13`。`ssh-keyscan` 得到与 11/29 观测一致的 ED25519 指纹 `SHA256:Ss8fRvsvTqOQnAOVr+4THX30ISENMELNuMm/JEG/x/s`，单次写入临时 `known_hosts` 并严格固定该指纹。`ssh -o BatchMode=yes` 登录 `100.100.1.93:22` 成功，返回主机 `smtgpu`、账号 `smtpipeline`。旧 `smtdata` 别名校验仍拒绝该指纹。临时文件已清理，用户说明项目路径已变并将另行提供，本次只验登录。

## 2026-11-30

- 星历周维护（11:08:40，北京时间 2026-W49）：已恢复 git status/branch/fetch/log、WORKLOG/PLAN 和自动化 memory。当前 codex/twilight-trojan 领先 origin 37 提交、未落后；保留原有 WORKLOG/PLAN 未提交条目及 outputs/。
- 命令/发现：`route -n get 100.100.1.93` 指向 EasyTier utun13；按项目 SSH 的 StrictHostKeyChecking=yes、HostKeyAlias、22 端口及 BatchMode/15秒连接超时执行只读 date/hostname/status.json/queue.json/squeue 请求，在认证前以 exit 255 拒绝。收到的 ED25519 为 `SHA256:Ss8fRvsvTqOQnAOVr+4THX30ISENMELNuMm/JEG/x/s`，与11/29未获信任指纹一致，仍不匹配旧 smtdata 主机密钥；未修改 known_hosts 或绕过校验。
- 结果/限制：无法读取服务器本周 completed_week（旧记录应由 completed_at 推算）、队列/Slurm、实装 SHA、IERS 覆盖及 previous/临时目录；W49 更新结果未知，不能认定服务器自动更新失败。11/23历史记录确认 W48 的267198因IERS源DNS失败，不能外推当前服务器状态。本次无 enqueue、下载、中转或临时包；未运行 scheduler、重算科学夜或解除 MPC hold。
- 改动/验证/下一步：仅添加本次 WORKLOG/PLAN 记录，git diff --check 与暂存差异检查通过后单独提交；自动化 memory 更新。先由管理员确认 smtdata 地址和指纹，再严格校验登录、核对 hostname 与 /pipeline/xiaoyunao。恢复后先查 W49 状态/队列：成功只核验安装SHA与IERS未来40日覆盖/预测新鲜度；已有作业跟进；无成功且无活动更新才 enqueue，官方源失败才 local-relay；科学作业结束后原子激活、仅留一份previous并清本次临时包。

## 2026-11-29

- SSH 入口核查。用户看到 EasyTier 的 `100.100.1.93` 显示为 `smtgpu`，原 `smtdata` 不在节点列表。`route` 和 `nc` 确认 EasyTier 目标经 `utun13` 且 22 端口可达，公网 `www.xinglong-naoc.cn:20093` 也响应 SSH。两入口严格校验均失败；`ssh-keyscan` 比较得到相同的 ED25519、ECDSA、RSA 指纹，且三种均与旧 `smtdata` 记录不同。当前服务的 ED25519 为 `SHA256:Ss8fRvsvTqOQnAOVr+4THX30ISENMELNuMm/JEG/x/s`。未认证登录，未改 `known_hosts`。下一步由管理员确认 `smtdata` 的当前 SSH 地址和指纹，或确认 `smtgpu` 是否是正式替代端点。

## 2026-11-25

- 11:52:04 部署非 MP 逐帧起跳。新增 exposure_pairs 的 rolling 模式，独立寻找每帧首张 >10 且 ≤60 分钟的后续非 MP 帧，用二分查找控制曝光配对数量；保持 sequence 供旧夜入口。server_pipeline 从20261125夜传 rolling。配对层保留独立两点 tracklet，现有 link 仅以共用检测端点及速度/方向条件拼接，交错无共点轨迹暂不直接合并。未更改 link 或未知候选归并规则；运行说明、CHANGELOG同步。
- 验证：py_compile、19项本地/10项服务器测试通过，含34张逐分钟曝光生成23条独立两点轨迹、拼成11条链且全部曝光有参与。使用当前三列质量、速度及10–60分钟条件对照回放11/23–24：tracklet为16,386→100,682及6,309→16,674，link为66→460及41→83，初选为27→219及8→21，待复核为16→114及3→8，全部原tracklet/初选保留、MP完全相同、质量标记逐检测核对为零、无密集组或复核超限。有效tracklet涉及曝光125→403及202→375。两worker测试的link耗时0.2–2.2秒；新增耗时主要为PSF，11/23整段由2分18秒到8分11秒，生产未作同等时长承诺。
- 部署验收：两文件SHA、六夜历史报告可读、19,242份既有图包/复核文件inode/大小/mtime不变、MPC hold在。备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/rolling_pairs_20261125T115204/`；证据 `outputs/rolling_pairs_20261125/` 含两晚两模式16份结果/日志归档及完整逐检测核验，归档回读通过。未重跑正式夜结果或GIF；下一步验收今晚观测的自然处理。

- 11:28:53 完成 known 质量筛选并部署。此前匹配入口不筛标记，ADES 仅检查 Flag；现 `match_single_night.py` 在坐标匹配前复用 clean_flags，要求已有 Flag/Flag_ISO/Flag_ISO_Num 均有限且零。全异常输入仍保留星历预测。`export_ades.py` 同步检查三列，新增针对性导出回归；更新运行说明与 CHANGELOG。
- 验证：py_compile、24 项本地及15项服务器测试、11/23–24 四张真实 L2 使用冻结星历隔离回放通过，原 6 条匹配中的 4 条带标记，新结果仅留 2 条干净匹配；额外全异常帧零匹配且保存 23 条预测。服务器导出测试使用正式模块及生产 ADES validator 解释器；最初临时副本缺相邻 validator，改用正式模块后测试默认 Python 又缺 lxml，按生产环境变量指定既有校验环境后通过，未安装新依赖。旧 11/24 匹配表按同条件为 414→401 点、49→49 对象，仅作审计，未重写历史。两文件部署 SHA 和 2,484 份历史 L4/GIF 的 inode/大小/mtime 核对通过。备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/known_clean_flags_20261125T112853/`，证据 `outputs/yield_quality_audit_20261125/`，MPC hold 在；下一步验收 11/25 夜自然处理。
- 上游标记历史及范围只读调查。20251121 实际 L2 已有三列标记（抽样 11,887 行、1,237 行 ISO 非零）。当前校准 badpixel 与 11/18 的像素 SHA 相同，整图覆盖 14.3569%，去四边 500 像素内部 0.2284%；11/24 两张真实 L1 完整 FLG 覆盖 14.3621%/14.4135%，内部 0.2348%/0.2968%，主要集中边缘，不能称整图普遍插值。11/12 校准 badpixel 覆盖 17.4499%、内部 1.2141%，也不支持最近几天掩膜突然扩大。
- 配置核对：20251130 上游备份 mep_phot.sex 为 INTERP_TYPE=NONE，当前 config1.sex 为 ALL，两者 MAP_WEIGHT、阈值 1e-7；当前代码把异常像素权重设为 1e-9。上游无 git 历史，当前配置/phot.py mtime 为 2026-01-22，仅作文件属性，无法确定切换日期或断言近期修改。已有同图插值开关实验支持伪检出机制，但不足以判定所有 BAD 区域划定有误；可供同事核查插值策略与 BAD 区真实星的测量可靠性。未修改测光侧。

- 11:16:58 上线未知输入质量标记修复。用户指定在起始 Gaia+异常源阶段移除异常标记，限定未知侧。新增 `catalog_quality.py` 共用条件，`mask_gaia.prefilter_l2` 在 Gaia 匹配前要求已存在的 Flag/Flag_ISO/Flag_ISO_Num 均有限且零，关联器防止旧缓存漏筛。形态候选与参考星、PSF参考星复用条件，候选单帧异常即拒绝。旧形态报告保留特定原引擎校验兼容。
- 验证：53项本地、3项服务器回归通过，含单独ISO异常、masked/NaN、单异常帧和旧缓存。428帧Gaia残留按同条件回放200634→67289行，单帧原始L2重新运行新Gaia入口输出341行、objID与缓存重放一致。整夜未知71→8初选，1pass+2review=3待复核，轨迹检测和100个PSF参考星全部零标记，无密集组超限。四文件SHA、六夜历史形态报告及19,242份既有图包/复核文件的inode/大小/mtime核验通过。备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/clean_flags_20261125T111658/`；证据 `outputs/clean_flags_20261125/`。下一步由11/25夜自然处理验证新入口。
- L1+L2+candidate 排查闭环。逐文件/objID核验139次检测，133次 L2 Flag_ISO=32（BAD），44/46候选至少两帧受影响，其余两条为00002Dw/00002DA。L1 的FLG扩展实测同帧9候选中心均32，主要集中探测器上边缘约200像素区域；00002E7的41×41区域1550/1681像素BAD。上游给坏像素权重1e-9，Source Extractor阈值1e-7且INTERP_TYPE=ALL，用插值图作检测/测量。未知入口仅检查检测器Flag=0，漏消费Flag_ISO及Flag_ISO_Num，因此接入插值区的星表记录。
- 隔离复现：同一0336 L1用重建的近似权重图和相同检测/去混叠参数，开启插值时9候选全部复现，窗口质心与原L2最大差0.00793像素；关闭插值后最近检测相距31.76–85.29像素。提取Source Extractor的-BACKGROUND检查图，原L1/BAD图/插值图并排目视通过，直接观察到低信号背景变成条块结构。原生产权重图已被上游清理，故不宣称原权重逐字节重放。无权重和背景权重的独立检测亦未在00002E7位置检出（最近12.21像素）。此前完整配置无PSF模型的重跑失败，改用默认基础配置并显式指定相同检测参数后完成独立试验。
- 六夜复核（18/20/21/22/23/24）至少两帧有像素质量标记的候选为56/42/83/54/82/44，证实持续出现。源码与数据一致性、全部候选关联键、插值开关位置断言、图件回读及Python编译通过。证据 `outputs/l1_l2_trace_20261125/`，临时服务器目录清理完成。后续修复应优先在未知输入及PSF参考星选取使用像素质量标志，独立检查掩膜是否过宽；本轮调查未部署生产改动。
- 上一条可见性结论更正。WCS 回算只验证 L2 坐标与同套 WCS 内部自洽，不能据此把根因归给未知筛选。读取上游 `/home/admin/pipeline/smtpipeline/photometry/phot.py`，确认 X_Win/RA_Win 直接保留 Source Extractor 窗口质心，光度也来自其输出；config1.sex 检测阈值1.5、最少5像素且启用去混叠。00002E7 三帧 L2 的 Flux_PSF/FluxErr_PSF 为11.3、13.2、11.0，但 L1 标记处以背景为主。进一步只读比较首帧 L1 和去 overscan 的 subscan，相同位置峰值分别1.86、2.17倍局部背景尺度，3像素孔径指标均负；同帧00002E9位置有明显信号。L1/L2 曝光头一致，现有证据尚未区分上游伪检出、去混叠/质心问题与光度模型误差，必须追查 L2 生成，不能称测光已排除。证据 `upstream_rows.json`、`upstream_image_pair.npz`。未改上游程序或筛选规则。
- 11/24 候选可见性复查。自然作业 428 份有效 L2 于 07:20:48 完成，日志确认 5–750″/小时、非 MP 10–60 分钟及 Gaia 双帧同星筛选生效，71 初选→46 待复核，45 为证据不足、1 形态通过。只读提取全部 139 次检测的 L1 原图切片，WCS 回算与 L2 窗口像素坐标差 <5e-10 像素。37/46 候选至少两帧的 3 像素孔径背景信号指标 <3，34/46 至少两帧中心 3 像素内峰值 <3 倍背景尺度。孔径指标仅作诊断，插值噪声相关/源泊松项未标定。00002DP、00002Dl、00002E7、00002Dy 三帧中心以噪声为主；唯一 pass 00002E9 中帧弱信号且 PSF 失败，首尾贴两颗不同 Gaia 星，现有 2/3 投票仍给 pass。根因是缺少独立原图信号存在性门槛，拟合缺证送人审及多数投票允许少量空帧，参数限制未解决此问题。
- 同夜执行核查。计划 429 帧，实拍 430（含计划外 MP 54、EP 8），按场/波段统计少 YSO r 52、晨间 MP 11，末帧北京时间 06:13:01–06:13:31。YSO g69/r17，r0133/0134 缺 L2，其余 428 全进入科学清单。known 414 匹配/49 对象，前夜 903/154；TJN 选场预报 ≤19 等的 L5 测量机会 1256→288，实匹配 862→167，MP 则 35→245。少 known 主要落在换场后的 TJN，尚未进一步分离天气/图像质量贡献。YSO 中断原因待现场记录。证据 `outputs/unknown_visibility_20261125/`，全部切片目视、计数与原图坐标回算通过。本轮只读核查和本地记录。

## 2026-11-24

- 21:58:23 经 EasyTier 部署非 MP 配对的 60 分钟上限。更新 `make_tracklet_linreproj.py` 和 `server_pipeline.py`，适用 20261124 及以后观测夜，超时自当前曝光重新起段。58 项本地测试、11/23 隔离真实 L2 命令行回放 74 条初选、两份生产源码 SHA、11/23–25 实际入口参数及五夜既有形态报告均通过。17,906 份历史 GIF、复核归档和未知产物的路径、inode、大小及 mtime 集合前后核验一致。未重跑历史夜，11/24 尚在等观测结束，MPC hold 已回读。备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/unknown_gap_cap60_20261124T215823/`。证据 `outputs/unknown_gap_cap60_cutover_20261124/deployment_receipt.txt`。后续随 11/24 夜自然处理核对输出。

- 非 MP 最长配对间隔方案。经 EasyTier 用 11/18、20–23 的原星表分别隔离重放 20、60 分钟上限，超时从后续曝光重新选帧，跑到轨道拟合后的未知初选。当前 970 条（TJN 755），20 分钟为 218（TJN 8），60 分钟为 552（TJN 337）；60 分钟净减 418 条均来自 TJN，单夜最多 181 条初选。五夜 MP 配对数量一致，实测非 MP 任意相邻配对均满足各自间隔，且无密集组超限。边界断点烟测、Python 编译及回放计数通过，两处服务器隔离目录已清。证据 `outputs/unknown_gap_cap_20261124/comparison.json`，生产参数按此前设定。建议先评估 60 分钟方案的复核表现。

- 未知关联 21:41:02 上线。修改 `make_tracklet_linreproj.py`、`unknown_morphology.py`、`gaia_candidate_gate.py`、`server_pipeline.py`。速度下限从 3 提到 5″/小时，MP 保持相邻帧，非 MP 每个指向组只走一条逐次超过 10 分钟的选帧序列。在形态与 PSF 读取前，至少两帧距同一 Gaia 源 ≤3″ 的候选拒绝。新报告记录 Gaia 身份及使用的分片签名。
- 验证：11/23 逐帧起跳回放 327 条待复核，触发 200 门槛，弃用该实现。最终序列版五夜（18、20、21、22、23）复核 134、173、173、36、64 条，全部通过官方复核计数，无密集组超限，首尾 <2″ 为 0，旧版为 285；总量 389→580，主要为 TJN 长间隔关联。旧复核清单单独回放 Gaia 可挡 189/389 条。48 项本地测试、服务器 4 项、速度/间隔断言、4 文件 SHA 及 5 夜旧报告回读通过。备份 `/pipeline/xiaoyunao/v2/runtime/repair_audit/unknown_gap_gaia_20261124T214102/`，证据 `outputs/unknown_gap_gaia_20261124/`。下一步查看自然夜次的候选来源与复核量。

- 现行未知搜寻流程核查。只读用 11/23 manifest 和 424 份 Gaia 掩膜星表回放分组，重现 26 组。组按首帧指向的 0.5° 半径归并常规复访及不同波段，组内只配时间相邻两帧，随后按共用检测点拼链。NGC869 的 g/r/i 90 帧同组，TJNL5_3874 的 51 帧横跨 114.7 分钟。153 条初选和 105 条待复核均为单组，待复核 101 条只用三帧；该夜无混波段候选。L2 窗口质心与曝光中点用于轨迹，L1 用于形态复核和图件。现有 2″ 仅用于静态源掩膜，未施加候选首尾净位移门槛。本次只核查。

- 弧长方案离线回放。以全轨迹加权拟合的首尾净位移比较硬门槛与静止/匀速模型。固定 2″ 会拦下 287/389 条近期候选及 1,347/4,311 个已知编号天体三帧窗口。试验用每轴误差下限项 0.15″ 按方和加到星表误差，Δχ²≈11.83 时，近期候选 165/389、Gaia 静态控制 1/2,696、已知目标 2,751/4,311 可过；亚角秒预期运动的已知控制只有 4/412 可过。只作筛选权衡，Gaia 对照偏向可可靠互配的星，未覆盖全部混叠和亮星伪影。
- 对预期首尾 <2″ 的 1,232 个已知连续三帧窗口，从同夜同场同波段已有测量补足 ≥4 帧且跨度 ≥8 分钟后，578 个窗口的预报和实测位移均 ≥2″，对应 147 个低位移目标中的 15 个。窗口有重叠。建议保留速度，使用净位移和局部运动显著性标注，优先确认短跨度且靠同一颗 Gaia 星的候选；弱证据保留低置信度。EasyTier 只读星表、验证轨迹投影和拟合、计数断言与 py_compile，证据 `outputs/unknown_motion_gate_20261124/`。

- 未知候选污染定位。EasyTier 只读核对生产源码 SHA、Gaia/关联日志、15 夜 928 条人审包候选；10/28–11/11 对照 402 条无首尾小于 1″，v1 的 11/12–13 高频 MP 已有 93/137，v2 的 11/18、20–23 为 197/389，其中 193 条跨度小于 5 分钟、136 条至少两帧贴同一颗 Gaia 星在 3″内、47 条形态通过。197 条的所有配对均在旧 63″/小时上限内。生产单帧 Gaia 匹配半径 1.5″；静态筛选仅覆盖一张 Gaia 掩膜后的参考表，11/23 的 64 条亚角秒候选逐条回放均因参考表没有近邻而保留。78 秒间隔的 3″/小时仅相当于 0.065″。
- 验证：11/23 两例用 L2 场星配准及真实 L1 复核，00002AZ 三帧距同一 Gaia G=13.85 星 1.63–1.96″，00002C0 配准后窗口/PSF 质心首尾位移 0.29″/0.02″。五夜 4,311 个已知编号天体连续三帧控制窗口中，实际 1,355 个首尾 <2″，窗口可重叠。逐候选/阶段回放、分类回读、配准图目视和 Python 编译通过。证据 `outputs/unknown_candidate_audit_20261124/`，服务器只读。后续先以实测误差和固定源对照验证运动显著性，再确定亮源邻域和延长基线策略。

- 图2再换为00000aG实拍三帧，图中仅保留内部编号及必要标注。兴隆L1只读取图，星场配准检验遮蔽移动目标，背景偏差小于0.41像素，首尾位移29.66角秒，三帧目标峰值超过61倍背景尺度。PNG/PDF/GIF与本地ZIP通过回读。

- 依作者复核撤下图2的00001NM鬼像例，换用已核实有真实运动的00001mX三帧。图件采用固定背景和内部编号。首尾位移29.25角秒，三帧像素峰值超过26倍背景尺度。PDF文字、PNG尺寸、GIF全帧及交付ZIP回读通过。

- 按要求更换图2为身份待定小行星候选00001NM。兴隆只读提取10/15三幅W图、人工复核记录，逐帧校准星等约17.3，55.37分钟位移18.24角秒，星场配准偏差小于0.09像素。MPC WAMO无身份，SkyBoT逐帧最近已知小行星≥502角秒。筛选时排除与(8108) Wieland等已知星历相符的亮轨迹。PNG/PDF/GIF、图注及本地交付包重绘回读通过。

- 按用户更正重绘一周年三图。图1为实拍天区和实测量，图2为同一颗(282917) 2007 LA33的三帧，图3为81,909颗已知小行星的a–e/a–i分布。全图仅保留英文轴标、时刻、图例和必要数据。轨道图保留29个远距样本，ASTORB逐对象a/e/q回核、两面板计数、PDF目视与文字、PNG像素尺寸、GIF逐帧解码和新版ZIP检查均通过。更新图注、事实表图号和Word替换稿。

- SHARP一周年新闻交付。EasyTier只读汇总原始曝光、L2 WCS、已知匹配、人工复核与MPC WAMO，复用论文e71f9f6a冻结台账并校对2f5f71d5。输出 `outputs/news_release_20261124/`，截至11/23夜为176夜、55,605张合格曝光、490.524小时、11,198.8平方度、81,909颗已知与826,722次测量。后审98条，60条对应已知、38条身份待定。11/17复制帧与异常独立帧分开，旧预测历元偏差的13,269次关联保留在归档对照。
- 验证：`py_compile`、逐曝/月/年闭合、冻结39,590张和双NSIDE覆盖重算、已知及候选分区、PDF英文文字提取与760像素目视、三帧GIF全解码、ZIP回读通过。图1用真实全视场，图3用已知(282917) 2007 LA33。待作者提供当前设备照片、研制资料和正式Word初稿。

- 12:14 黄道补拍已上线。EasyTier核对11/23正式计划，18:39:14–20:34:14连续23次TJN空选，造成115分钟空档。server_scheduler使用共享场中心黄纬±20°，按月距、全视场高度、太阳高度和时角筛选，r波段循环补拍标记FILL，按转场/读出/切片反算下一段交接，长段优先至少三轮。极短交界允许合法补回被截短的TJN帧。年度模拟对FILL采用相同几何门槛。
- 验证：本地34项、服务器22项针对性回归，py_compile和diff检查通过。服务器历史原计划回放保留368帧原指令及曝光时间，新增120帧、7场满足复访，变为单段。11/03无AM、2027/06/15短夜以及强制无TJN/YSO均通过几何和单列表回放，后者补486帧。11/24于12:14:20经267711重新发布429帧，FILL31帧，17:38:54至次日06:14:10无内部空档，读出结束离太阳−10°晨界约8秒。完整TXT重放与名义首曝偏差≤1.04秒，current及当夜TXT哈希一致。部署备份在服务器 /pipeline/xiaoyunao/v2/runtime/repair_audit/ecliptic_fill_20261124T121310/，本地证据在 outputs/ecliptic_fill_20261124/。 隔离后随测试267712的3帧按请求首曝零偏移排入，整晚为单段。初次测试脚本以≥30秒找样例遇空，改取实际补拍场后通过。组合远端测试中旧的operations夹具与已部署接口不匹配且shared_fields测试未安装，改跑服务器scheduler契约22项。三处本次服务器试算目录已清。

- 11:55 NGC869 L1转存完成。`/Volumes/Foundation/NGC869_20261123_L1.tar`与兴隆归档的24,918,312,960字节及SHA-256一致。本地tar回读90个独立成员，r/g/i各30，无残留部分文件。两端正式归档可用。

- 11:53部署用户确认的带时刻格式。人读TXT统一北京时间，无时区后缀，开头列首尾、空档及 -10°/-12°/-18° 晨昏时刻，逐条仅注明时段和曝光开始。`offline_twilight.py`复用同一台址/历表的太阳高度求根；`server_publish.py`发布时生成。11/23两处对外说明及本地副本与确认样稿逐字节一致。`py_compile`、本地27项、服务器隔离回归、11/24太阳时刻模拟及256个受保护文件SHA/mtime核对通过。备份`/pipeline/xiaoyunao/v2/runtime/repair_audit/plan_timing_format_20261124T115309/`，临时服务器目录已清。

- NGC869 L1转存：按文件名选取11/23夜90份`*.fits.gz`（r/g/i各30），通过EasyTier在兴隆生成`/pipeline/xiaoyunao/NGC869_20261123_L1.tar`，逐项核验文件名和长度；归档24,918,312,960字节，SHA-256 `ee1aefadba2d0ce8837a40b2124bec64f7fc80d63c0ffb88ded5eb40809245b9`。本机实际挂载`/Volumes/Foundation`，SFTP断点传输进行中；本地工作进程在链路中断后接续并在SHA一致时改为正式文件名。未修改测光产物。

- 09:34经EasyTier只读核查11/23夜。正式368帧，实拍按场名/滤镜/曝光时长及顺序匹配335帧（EV47、TJN136、YSO g/r各69、AM14/47）；另有NGC869 g/r/i各30张60秒及1张计划外2秒MP。第二段21:00:07首曝，较计划20:36:44晚约23分23秒；YSO换波段另有约24分28秒空档，现场原因未核实。末曝次日06:16:08。
- 426张科学命名raw有425份L1/L2，唯一缺`OBJ_MP_1529_r_0076.fits`（计划外2秒，FILTER缺失，已有subscan）；其余含NGC869 90张均进入manifest，无拒绝。末帧L2触发自然tick于06:25:06提交267707，07:46:08完成，known 903匹配/154目标，unknown初选153→复核105条/321次观测，105 GIF齐全，复核tar经`gzip -t`。证据`outputs/nightly_check_20261123/server_evidence.json`，只改WORKLOG和PLAN，后续现场原因按需查控制日志。

## 2026-11-23

- 18:15按现场流程修正空档提示：一次导入整夜总表，上一段最后一条实际拍完后手动停止，到下一段时刻从总表下一条手动继续。生成器顶部同时列出停拍前和恢复时的场名。修正运行说明、回归及今晚两处对外时间说明，回读本地副本。`py_compile`、本地27项和服务器隔离回归通过，256个受保护文件SHA及mtime核查一致。备份`/pipeline/xiaoyunao/v2/runtime/repair_audit/plan_handover_20261123T181551/`，临时目录已清。

- 18:08更新带时刻列表：按用户要求，`server_publish.py`把分段之间的空档集中写入`*_plan_with_times.txt`顶部，无空档时显示“无”。从今晚正式计划只重生成两处对外时间说明及本地副本，置顶18:39:14–20:34:14。旧时间说明、控制器TXT、分段时刻和原发布归档的256个受保护文件校验值及mtime一致。`py_compile`、本地27项、服务端模拟与SHA回读通过，临时目录已清。改动、备份和验收记录在`/pipeline/xiaoyunao/v2/runtime/repair_audit/plan_gap_header_20261123T180838/`。

- 17:40夜检：11/20–22均已完成known/unknown和复核包，完成时刻17:01:22、17:24:10、17:37:33，候选数56、94、65，清单动图缺失均为0。经EasyTier取回今晚16:59:21正式发布列表及两段控制器TXT至`outputs/tonight_20261123_current/`。已核对发布SHA、current_plan、368帧展开与分段47/321帧。两段计划启动17:39:20、20:34:14，首曝17:41:14、20:36:44，预计次日06:13:18结束。服务器只读。

- 17:03复核包核验：11/20于17:01:22整夜完成，56候选、168条观测；11/21复核包已生成，94候选、284条观测，known图件仍在收尾。两晚压缩包`gzip -t`通过，清单和动图数一致且无缺失。11/22 known已完成、正在做unknown形态筛选。证据`outputs/nightly_audit_20261123/nightly_processing_status.json`。

- 16:37:52 小行星触发改为用户指定的两阶段规则。分钟tick只回看3夜，列表结束+5分钟开始记录科学raw，连续5分钟无变化后只等末帧L2，末帧出表或次日北京时间09:00即使用可用L2提交一次。无列表用09:00开始检查。撤掉缺表告警、跨窗追踪及Slurm轮询和自动重提，历史读取异常时中午列表继续用已提交的历史。改 watcher、server_service、默认配置、回归和运行说明。生产测光沿用原入口。
- 本地35项、服务器隔离14项、py_compile和三晚现场目录回放通过。16:38自然tick记录11/22的255张科学raw，16:43:02按09:00截止规则自动提交267204，末帧为`OBJ_MP_2025_r_0333.fits`，实有同名L2。16:44复核已用253份通过校验的L2开始known，20/21的原提交编号保持。源码SHA通过、临时目录已清，旧告警随部署备份归档到`/pipeline/xiaoyunao/v2/runtime/repair_audit/nightly_cutoff_20261123T163752/`，本地证据`outputs/nightly_audit_20261123/nightly_cutoff_deployment.json`。

- 小行星 watcher 加固于 16:17:30 部署。`server_l2_watch.py`按上游 `OBJ_*.fits` 识别全部科学项目，零 L2 也列出缺帧，未结夜次跨三日窗口持续监测。`server_service.py`记录真实队列状态，保留活跃作业，并判断完成凭证是否对应此次提交。`server_defaults.json`默认缺表持续 30 分钟后记入告警 JSON 和 tick 日志。按用户澄清，工作范围限于小行星侧，未修改测光或补跑 L1/L2。
- 验证：`py_compile`、本地 29 项、服务器隔离 8 项测试通过。三晚线上输入重放为 405/405、399/399、253/255；16:18 自然 tick 写出 11/22 缺表告警且维持积压，模拟 11/26 仍纳入扫描。11/20、21 保留原 Slurm ID，无重复提交。三文件 SHA 验收、临时 staging 清理完成，MPC hold 在。现场备份和部署凭证 `/pipeline/xiaoyunao/v2/runtime/repair_audit/l2_watch_20261123T161730/`，本地证据 `outputs/nightly_audit_20261123/l2_watch_deployment.json`。
- 16:18:33 进度：267200、267201 均已完成 known，分别运行 unknown 的 Gaia 掩膜、轨道确认，复核包待生成。11/22 仍缺两份 L2，等外部产物到齐后验收自然入队和复核包。运行说明及 PLAN 同步。

- 小行星触发复查：按用户澄清，267200/267201 是 11/23 15:49:51 由 Codex 人工恢复，不能作为自然触发验收。用修复前后的 `readiness` 对服务器同一批文件只读重放，11/20 仅 `test_0076` 阻塞，11/21 仅 `test_0075/0076` 阻塞，11/22 排除同名测试帧后仍缺两张 MP。现场上游按 `OBJ_*.fits` 收帧，单帧提交后即记入 `file_done`，stdout/stderr 默认丢弃，原 266943/266944 已无 Slurm 记录且未开 accounting。267202/267203 的导入错误只解释此次补跑；已验证 `PYTHONPATH=/home/admin/pipeline` 加生产 Python 可导入原测光模块，未启动测光。证据 `outputs/nightly_audit_20261123/l2_trigger_replay.json`。
- TJN 历史复查：中午 `daily_run` 先导入实拍 L2，目标选场走 `states` 的 known 检出和合格 r 波段记录。11/20–22 夜库中有 174、178、136 张 TJN L2，后三天中午的列表发布时相应的 known 作业均未开始，前一夜目标级采样进度未反馈选场。known 合并完成可在截止前触发重排，逾截止进入次日排程。更新 PLAN 的触发验收和积压恢复条目，无服务器代码改动或新作业。

- v2 夜检（15:58，北京时间）：经 EasyTier 只读核查 11/20–22 实拍、处理及 11/23 计划。`crontab -l`、`squeue`、`scontrol`、上游日志、FITS 头、只读 SQLite、发布 SHA 与实际几何重放的证据在 `outputs/nightly_audit_20261123/`。11/20–23 均有中午发布，版本、归档和同步 TXT SHA 一致。11/20 计划 405/405，第二段首曝早 5 分 53 秒。11/21 为 399/409，少 YSO g 1 张和最后 9 张晨昏 MP，开拍晚 5 分 37 秒，另 1 张黄昏 MP 视场高度下界低于 25°。
- 11/22 有 255 张科学 raw，与发布顺序匹配 240/395。黄昏 MP 2/47，第二段首曝 22:14:07（计划 19:26:58），中间有 14 张发布列表之外的 EP 曝光。TJN 136/163，YSO g 68/69、r 10/69，晨间 MP 按序匹配 24/47，另有 1 张同一计划场的 r/30s 曝光未按序匹配。按实拍时刻和 L2 WCS 重放，16 张 YSO 低于 30° 视场高度下界，5 张 TJN 超过 −18° 太阳高度上限。现场中断和换单原因待控制端日志。11/23 仍需按两段时刻执行。
- 处理：线上已排除 `test_*`，11/20、21 的 405、399 份科学星表通过 manifest 并进入 Slurm 267200、267201，核查时在做 known，无复核包。11/22 两张 MP 均有 subscan、无 L1/L2，原作业 266943/266944 的失败阶段未见日志。补跑 267202/267203 因 `ModuleNotFoundError: smtpipeline` 失败。对现有星表逐帧核对夜次、波段、曝光时间，无新增对应异常。验证 3 日监测会在 11/26 00:00 将 11/22 移出。W48 自动更新因两个 IERS 源 DNS 失败，实装 ASTORB/IERS SHA 仍与 W47 凭证一致。MPC hold 已核实。只更新本日志和 PLAN，未在服务器写入或提交作业。

- Asteroid_site 恢复接入：本地星历 Codex 任务已通过 automation_update 改为读取 EasyTier 项目连接约定，周一 11:10 保留。reference_update.py 的本地兜底同时切到 EasyTier SSH/SCP，使用原主机密钥严格校验。本地 L2 监测与参考数据 11 项测试、py_compile 通过。
- 交接：现场上游测光仅消费 OBJ_*.fits，11/20–22 的 test_*.fits 没有 L2 属于预期。server_l2_watch.py 已部署窄范围排除，11/20 405/405 和 11/21 399/399 经 readiness 校验后进入 267200/267201，已在跑 known。11/22 科学图 255 张、L2 253 张，缺 OBJ_MP_1127_r_0078 和 OBJ_MP_1261_r_0077。两条补跑 267202/267203 在导入 smtpipeline 时退出。日志位于 /home/admin/pipeline/smtpipeline/log/repair_20261122_OBJ_MP_1127_r_0078_267202.log 和 repair_20261122_OBJ_MP_1261_r_0077_267203.log。用户接管后续 pipeline 修复，避免重复提交。此次只部署 server_l2_watch.py，原图和调度 cron 未修改。
- W48 参考表任务 267198 已失败，两个 IERS 源均因服务器 DNS 解析失败。W47 已安装文件仍通过 SHA 验证。当前工作未启动参考文件重装。

- EasyTier 连接约定与任务核查：更新 AGENTS、README、survey README、v2 运维说明及 PLAN。通过 `scp` 双向传输 8 MiB 并核对三端 SHA-256，`sftp` 批处理可列出文件，临时文件已清。`route`/`ifconfig` 确认 SSH 使用 EasyTier `utun13`，同时 `curl` 经 ClashX Pro 系统代理端口访问 Google 返回 204。核对本机自动化配置、`launchctl`、服务器 `crontab -l` 和 `squeue`。本地 SHARP 仅星历周任务；Asteroid_site 另有常驻 relay。星历提示词、`--local-relay` 及网站 relay 仍写死旧公网入口。此次记录连接约定，未修改这些配置或程序。
- EasyTier SSH 核查：本机 `route -n get 100.100.1.93` 指向 `utun13`，`nc` 验证 TCP 22 可达、20093 拒绝连接。用旧公网入口的已知主机密钥严格校验，`ssh -o BatchMode=yes` 以 `smtpipeline` 登录成功，确认主机为 `smtdata` 且 `/pipeline/xiaoyunao` 存在。更新 WORKLOG/PLAN。公网故障与 W48 星历状态待各自核查，后续服务器检查可走此入口。
- 星历周维护（11:10，北京时间2026-W48）：恢复git status/branch/fetch/log及WORKLOG/PLAN；专用分支领先origin 2提交、未落后，保留原有两份文档改动和outputs。默认SSH及清除代理、绕过SSH配置的IPv4直连均在15秒连接超时，DNS为121.26.32.218、路由en0；未能读取服务器status.json/queue.json或squeue，本周成功状态未知。
- 本地11/19凭证仅证实2026-W47安装：ASTORB SHA0539346f…70e7、IERS SHA51cb9676…dd6、末MJD61728，不作本周在线校验结果。未提交更新作业、未下载/中转或切换参考文件，无本次临时包待清；未运行scheduler、重算科学夜或解除MPC hold。改动仅WORKLOG/PLAN；验证git diff --check。下一步恢复SSH后先核对W48 completed_week（旧凭证按completed_at迁移）、安装SHA/IERS覆盖及现有Slurm作业，再决定enqueue或官方源失败后的local-relay，活动科学作业结束后才能激活。

## 2026-11-21

- 11/19夜检补记：用户确认因天气未开展科学观测，服务器仅有75张校准图。关闭该夜实拍传输排查。
- 11/20夜检：使用`ssh -F /dev/null -4 -o ProxyCommand=none -o ProxyJump=none -p 20093`并清除单进程代理环境变量重试。到121.26.32.218:20093的TCP连接超时，路由显示en0；本地无该夜结果。更新WORKLOG和PLAN。连接恢复后核对raw、发布计划、L2/L4、v2队列和候选。

## 2026-11-20

- 11/19夜检：默认SSH只读核对raw、processed、v2发布/监测状态、上游日志和squeue。09:40时/raw1/20261119/OBJ为空，CAL有75张bias/平场；processed仅subscan，无L1/L2/L4及候选包。raw/processed挂载可读，日志只有校准图入队、无OBJ入队，v2 l2_watch为no_l2，未生成科学处理队列；近期相邻目录也未见11/19夜新科学图。
- 计划已于11/19 12:02:02发布404帧，名义17:41:24至次日06:09:14；服务器未收到实拍，不能判断现场是否开拍或未传输。证据outputs/nightly_check_20261119/{server_evidence.json,pipeline_status.txt}；已核对目录/队列/发布时间与最新原图头。文件改动为本日志/PLAN，下一步从观测电脑或传输记录定位11/19科学数据；MPC hold在。

## 2026-11-19

- 星历周更/独立对话：用户要求覆盖此前月更和本聊天heartbeat。用automation_update原id automation改为cron，绑定smt_asteroid项目（local-a779a9925e04b89fb94429c495528126），每周一北京时间11:10独立新对话；配置回读kind=cron、target=project且不再含target_thread_id。服务器reference_update改ISO周due/凭证，月凭证由completed_at迁移；实际cron仅参考更新行改周一10:20，scheduler等其他行逐字核对保持。11/19成功记录迁2026-W47，enqueue探针返回already_updated_this_week无新下载/作业，下一周11/23。改reference_update/activate及周边界、跨年、迁移/重装cron测试与运行说明/AGENTS/README；本地10、服务器10项通过，py_compile/diff检查通过。下一步按周自动维护，本任务无需再运行科学处理。

- 运维验收完成（11:43）：1118经265830仅收尾恢复，于11:41:22写complete，403份输入未变；6516次known匹配/845对象，102初选→69待复核（212观测，69 GIF无缺失），known五PNG/五GIF齐全，dense_groups_excluded为空。G-only digest2故障已修，MPC持续hold；此夜known提取使用更新前ASTORB，其SHA已记录final_audit，不宣称重算为新轨道表结果。
- 月更首次闭环：265831在1118作业结束后，于11:41:38完成本地中转包的原生验证和原子安装。Lowell源11/18版1,582,254轨道，安装ASTORB SHA0539346f…70e7；IERS SHA51cb9676…dd6、末MJD61728、预报龄6.15天；v2配置切到iers_current.all，11/04冻结表不覆盖。下载gz本地解压SHA与服务器安装字节一致，清本地107MB下载包及两端stage/relay/bundle，留一份previous和凭证。服务器10:20月凭证日检/失败重试及本地月1日11:10兜底已生效。
- 最终核查：1117 L4不存在，异常marker在L4外，SQLite及known全量history均无1117；script恰为plan.txt、plan_with_times.txt、current三份，七日规则生效，原current SHA1376a8d2…8050未变。11/19 scheduler尚未运行、cron仍12点，未手动daily/plan；仅原daily265326/dashboard263236作业留下。43本地/37服务器+28隔离digest2离线测试、20部署文件SHA、py_compile/diff检查通过。证据outputs/operations_20261119/{final_audit.json,reference_download_receipt.json,download_cleanup.json,deployed_source_audit.json,20261118_plan_with_times.txt}，科学源数据/main不改；当前请求完成，未来恢复1117必须另行核验并获用户指示。

- 运维收口（进行中）：按用户11/19后续要求，tick在plan end_local前不进入L2扫描；同步script仅7日plan.txt/plan_with_times.txt+current，JSON/分段继续存服务器archive。11:14核对不可变revision SHA后移除3份sync辅助文件；1117 L4逐文件SHA校验tar归档后从原路径删除，ASTEROID_DATA_INVALID.json置于夜目录，清单/处理入口/SQLite曝光与检出/known累计统计统一跳过并清旧行，raw/L1/L2保留。
- 1118实运行排障：265827完成403份known（6516条匹配）、102未知初选/69复核对象，在11:17打包失败，根因为digest2旧G-only门槛拒绝真实r。score_unknown_digest2改接受griz+历史G，保留官方波段转V，隔离环境28离线测试通过；旧提交路径测试因真实hold阻断，不解除也不据此称通过。增加manifest验证后resume-review及search_complete收尾检查点；265830只恢复打包/known图，不重算整夜，69候选/212观测复核包已生成，known GIF仍在收尾。已核验403输入不变并迁移mtime/ctime队列签名，避免升级引发无意义重跑。
- 月更：reference_update对Lowell ASTORB/IERS先下载校验（同一原生Lowell解析器、行数/历元、IERS覆盖/新鲜度/SHA）、再受科学作业/参考锁保护原子激活；一份previous回退，冻结11/04 IERS独立保留，新IERS_current供v2。每天10:20检查本月成功凭证、失败次日重试；Codex本地兜底已建每月1日11:10。265828服务器IERS两个官方源网络失败，旧表保持；本地11:19下载成功ASTORB.gz SHA4d5897b0…b9b、IERS SHA51cb9676…dd6并SCP传入，冗余下载265829取消清部分文件；265831等待265830后使用同包验证激活。当前本地43/服务器37及digest2离线28通过；全部未发MPC请求，scheduler未手动运行。下一步核验1118 complete和月更安装、清临时包、保存凭证/文档/提交。

- L2触发改造（进行中）：用户明确12点仅指scheduler，改为每分钟独立监测已结束观测夜的raw/L2对应及120秒mtime/ctime稳定；最近3晚、从20261118起，缺L2/替换raw仍旧L2明确等待，无计划时晨间太阳≥−6°保守闭夜。新增server_l2_watch/tests，server_service去掉noon处理耦合并加同夜入队锁，defaults/运行说明/README/CHANGELOG同步；cron及原始测光未改。SSH核查正常L2最后写入多在05:16–06:05，11/18最后06:04:26，403对403；10:25单独手动提交265827，403科学清单接受，known运行中，未手动daily/plan。34本地/28服务器回归、编译和无计划太阳兜底实测通过；10:30自然tick已写ready且未重复提交。证据outputs/l2_trigger_20261119。下一步跟完known→unknown/复核包、更新结果与部署SHA并提交，MPC hold保持。

- 11/18 首晚v2观测核查：默认SSH读raw/L1/L2、实际发布revision、cron与队列。实拍403/405，11/18 17:44:21至11/19 06:00:08；EV47、TJN173（13场）、YSO g69/r67、AM47，仅YSO r少2张。403 raw与403 L1/L2文件集合闭合，所有曝光/星表均归属11/18；逐帧场名/滤镜/曝光与已发布SHA1376a8d2…8050序列比对通过。
- 质量/运行：逐帧未标记14<Mag_PSF<18恒星FWHM中位，再汇总整夜4.54″（帧中位P10–P90为4.18–5.26″）；晨昏同场复访6.0–8.7分钟。10:17尚无L4及processing_queue/20261118，新版按12:00先排当夜再提交前夜known/unknown，分钟tick正常，MPC hold在。YSO r两处额外约65秒帧间空档，少帧原因未归因。
- 文件/验证：outputs/nightly_check_20261118/{collect_observations.py,server_evidence.json,observing_summary.csv,summary.json,pipeline_status.txt}及本日志/PLAN。命令：git status/fetch/log、SSH日志/cron/squeue、Python编译及stdin采集、发布SHA/403份文件和夜次/序列独立校验。下一步核查中午自然任务的全科学known/unknown与候选；本次只读核查。

## 2026-11-18

- 全年交付完成：265345完成33×365晚（零种子历史，16基准/8乐观/8保守/1晴夜）及三振幅周期注入，265347导出33个case的曝光/检出/证书/时刻/误差/周期明细。基准P50：520颗TJN、45860条测量、73采样就绪、0.3mag盲搜回收50.5周期（P10–90=42.5–54），弱先验/待复核组4；乐观对应600.5/105/76/15，保守432/35/25/2。周期数是条件注入回收，未称新发现；模型2–1000h、V≈r、测光与天气参数见方法文档。
- 动图/数据：outputs/v2_annual_20261118/delivery，365帧/1260×630/100ms、全程log色标1–20010、左晴夜/右基准路径0，MP/TJN同四位场合并、YSO独立；共享场晴夜1171、基准中位978。初始322文件传回SHA闭合、加图后328文件验证，GIF SHA de379559820959e24651a2b0991a182cf5f972f828dde133082f42cf89ba323d。中间/终帧目视及Pillow全帧回读通过，逐场CSV含基准P10/P50/P90与覆盖比例。
- 收尾修复：短EV按实际列表启动冻结受理，预留窗口过去而尚未执行时带提前量重算未来指令；补边界测试。年度保留的少量严格邻接标志定位为已合格MP核心后附加补时曝光；本地重放2027-02-03的394帧逐行完全不变，MP_2474核心6次符合300–720s，额外2帧间隔48/40.5s。诊断改为合格访问链与原始邻接分别报告，未更改年度观测/产额。47本地、21服务器测试通过。
- 清理与现场：16:35:48核验导出8,156,993字节/SHA18ba4aa6…aa62后，删除整个/pipeline/xiaoyunao/.v2_annual_20261118_wgf5j1i3，确认不存在且只剩原daily265326/dashboard263236作业。凭证在evidence/cleanup_receipt.json；科学原图/L1/L2、生产历史及v1归档未清理。用户查看的今夜405帧、156行TXT与服务器SHA1376a8d2…8050一致，17:42启动/次日06:08结束，已给TXT/JSON/天区图；最后核查仍未变。MPC hold保留、main不变；下一步网站接入、真实测光验证和联系人确认，不自动恢复上报。

- 15:50附近年度运行：265345 year_final.log各case约150–270晚、33检查点、无error.json；265346最终缓存/原版核对已通过。1063份星历和9项静态输入SHA、Python/numpy/scipy/astropy/numba/Pillow版本已取回outputs/v2_annual_20261118/evidence。三晚实数据流绘图原型已回读3帧/1260×630/100ms，修正背景覆盖RA刻度的问题；全年交付器增加同模型hash与曝光闭合校验、逐场基准P10/P50/P90及覆盖概率。结果仍未完成/交付，必须继续265345、周期恢复、下载校验与清理。

- 短晨昏接续收尾：为TJN候选块/曝光预算加入天文晨光截止，避免短AM较晚时把亮天算入候选块而浪费前段暗夜。265343由最终265345接替，全年任务持续；265346最终核对11/18 404帧及11/2 382帧（EV45/短AM25），原版与缓存逐帧/时刻等价，公开今晚405帧未重发。模拟已走约60晚；45本地/19服务器测试通过。新增annual_v2/fast/delivery、方法说明与模拟专用Numba依赖；全年和清理仍待完成，不能据部分结果交付产额。

- 用户确认晨昏小时数可软化：优先满1小时，失败尝试原窗口内3–5次访问的短路线（可延后至30分钟），再失败才跳过；高度/月距/太阳距/cadence不放松。offline_twilight/server_scheduler及offline_defaults实现短时fallback和释放暗夜再给TJN；同时把既有最终5h时角边界前移到晨昏规划，以4.95h留余量。补2项测试，本地45项、服务器19项通过。同步/存档路径已向用户说明：script为Windows同步，survey/runtime/plans的436份历史未删；sync额外三份为plan.json/START_TIMES/segment01，今天实际执行TXT未改。
- 全年状态（15:30附近）：旧33情景265338与独立尾样本265340自然失败于3月前后的reference tracking hour-angle envelope；未人为取消用户要求继续的全年任务，已修规划约束。365晚新版几何265342完成/收尾，265343新全年（33CPU，33情景）按最新短时策略接续，265344校验11/18及11/2的缓存/原版逐帧等价。新增7晚检查点、模型hash和逐case错误日期，后续失败仅需恢复合法同版本检查点。临时根仍/pipeline/xiaoyunao/.v2_annual_20261118_wgf5j1i3；代码annual_v2/annual_v2_fast/annual_v2_delivery未提交，结果未交付，必须继续全年、生成GIF、取回SHA核验并清理临时根。正检出周期注入265339已验证0.3mag的盲搜/先验均回收；原始天气先验六年逐月值已与OUP Table3在线核对一致。

- 同步脚本滚动清理与全年模拟：默认SSH盘点script，211份旧TXT逐份与v1 external_state/script的SHA核对后移除；从20261118起保留最近10个自然夜+current，新增script_retention并接发布/每日tick，配置及2项边界测试、运行说明同步。服务器现仅今日4份产品+current。全年回归发现无整小时晨昏路线会中断整夜，offline_twilight新增默认关闭的allow_empty、server_scheduler启用；仅无曝光且唯一错误为no full-hour时明确skip，真实几何错误仍阻断，补1项验证。本地43项/服务器17项通过。
- 模拟进度/复现：20261101–20271031、4397共用场/独立YSO/无未来后随、1063冻结TJN，零种子历史；Slurm265328原版首晚398帧通过，265329模拟Numba逐帧/时刻等价通过。265330缺PYTHONPATH、265331缺未部署的weather_prior输入，均显式补齐到临时根后修复；265332暴露空晨昏窗口，265333三晚端到端通过。265334准备365晚几何完成；265335原版11/2、3分别350/349帧、AM=0，其他观测正常。265336为进一步批量缓存YSO原生标量评分取消，265337校验缓存版本逐帧等价。临时根/pipeline/xiaoyunao/.v2_annual_20261118_wgf5j1i3；下一步全年32天气/测光样本+晴夜基准、log曝光动图/注入周期结果取回校验并删除整个临时根，不污染生产历史/公开计划。

- 天区图历史底图修正：server_publish改读真实去重曝光SQLite，以WCS中心≤0.1°匹配共用场/YSO，容纳实拍约2角分指向偏差；不借旧后缀或强制最近场迁移。3029曝光中353可匹配、2676旧指向未匹配，随图保存history_mapping.json。图件已按原路径重发，405帧TXT SHA保持不变。新增RA跨零/实际偏差/旧名不串场测试，SQLite显式关闭；本地40项及服务器14项通过。更新运行说明/PLAN，下一步网站接入、12点自然任务与真实新数据继续验证。

- 后随截止补充：按用户最新要求，17:00（若已发布计划更早启动则提前）停止接收当夜新请求；之后保留当地时分转下一夜，午夜新命令也不改已开拍夜。server_common/followup/service/publish/defaults与运行说明、PLAN同步，启动时刻硬阻断发布，截止前待办仅允许开拍前收尾。补5项边界/早开拍/凌晨/SFTP/冻结/慢渲染测试，画图后再检查并预留30秒发布预算；当前overhead核实读出18秒、切片24秒、初始slew90秒、原两轴sqrt/max公式不变。三候选服务器隔离冲突测试通过，两源准点、一源+391秒，MP cadence通过；本地39项/服务器13项通过，线上tick正常；未投真实队列。

- 服务器v2上线（用户后续授权）：默认SSH盘点cron、进程、公开路径并取源码快照，与本地有7项差异先同步。v1三目录完整tar归档`/pipeline/xiaoyunao/v1/20261118_124436`，23767项/19953715200字节，SHA256 `6a673a03ee1b6c42c496e76f7acb6e992a137411b8541785e5d1b71fffb303b5`；保存原cron/停止版、发布列表及外部提交账本。检查`/pipeline`软链接后按逻辑/解析两种路径核实旧09:00及两条reboot停用；不动原始测光、dashboard、EP。
- 改动：新增targeted_observing/server_{common,followup,history,scheduler,publish,pipeline,service}、science_manifest/catalog_names、部署/归档/cron脚本与配置、冻结1063对象科学/周期先验；原三目录入口转v2，unknown submit/15夜/自主后随入口退役，修正实际中点/滤镜/宽源名与known历史同样行数重处理替换。文档SERVER_V2_20261118.md、AGENTS/README/PLAN/GOAL/PROJECT_MEMORY说明最新授权；main不变。
- 排程/网站：4397共用场，FOLLOW_dddd，JSON按观测夜隔离、逐次持久事件及全队列重排；无请求不自动生后随。保护已开始前缀/后随块和YSO剩余配额；动态TJN依据实拍3029曝光、35候选/260有效r点及cadence/基线/相位，不以计划计数。正式11/18 405帧（EV47/TJN173/YSO138/AM47），17:42–次日06:08:05，geometry/留场/MP复访通过，单段且script两处/runtime一处TXT SHA一致，图件原路径可读。
- 发现/修复：旧TJN写死场与时钟；旧glob漏非MP；长曝光固定+15秒；wrong_night空已知却跑unknown；旧FITS编号masked值中断历史；同样行数重处理未刷新全量known；尾部同场填充破坏晨昏cadence。现使用同manifest/实际中点/真实历史，空错误夜明确false，晨昏保留独立验证序列；无安全填充则明确分段等待，不杜撰WAIT。开拍后追加3候选测试旧后随不重拍、新源偏8秒、YSO138不重复。
- 命令/验证：git状态/fetch/历史、SSH cron/ps/squeue/源码SHA、archive_v1、install_server_v2与activate_server_v2；本地39项针对性+14项known导出质量回归通过，后者传输为mock无真实MPC请求；py_compile/bash -n/diff --check通过。Slurm265321/265325隔离真实9帧（MP/TJN/YSO各3）known→unknown→review通过，unknown=0；265323验证五张known图/五GIF；历史seed265324完成。MPC hold在；11/17现存旧L2被v2写no_valid/known_complete=false，不称新夜已处理。
- 自动化/后续：12:00 daily、每分钟tick、reboot恢复安装；Asia/Shanghai系统时区及分钟cron自然触发已核实。网站提交命令`/pipeline/xiaoyunao/v2/submit_followup.sh`、状态/分段协议见运行说明；第一份当夜新列表已发布。下一步观察首次12点自然触发/真实新数据与网站接入，联系人后续确认；不自动恢复MPC、不重跑全年。本轮证据在outputs/v2_rollout_20261118，不入git；保留其他对话未提交的原始图恢复记录。

- v2首阶段：读11/03持续晨昏/整夜会话、11/11固定场及11/16网格对话，GitHub连接器读专用分支README/RC1说明。最新用户要求YSO独立；MP/TJN同后缀同中心，未来服务器仅全科学数据单夜known/unknown，后随/跨夜/unknown上报迁网站，MPC仍暂停；未来允许服务器v1归档，本轮不实施。
- 改动：targeted_observing/data/shared_fields_20261116冻结4397场FITS与TAN manifest（SHA c6a8894c…2eb213，同原交付）；新增shared_fields/shared_night及6项测试，offline_twilight.make_plan增加可选网格参数、默认旧行为保留。更新AGENTS/README/GOAL/PROJECT_MEMORY/PLAN及V2_FIELDS_AND_DAILY_LISTS_20261118.md，不改main/生产三目录，无SSH。
- 发现：旧整夜入口写死TJN606/400/436与21:52/01:40，只是试验拼接；正式日调度须接活动场/YSO预约/预算及最终重放。新网格MP保留中心黄纬±20°共1848候选。2357名义覆盖内但0.16°质量留边不足，不能直接继承旧科学结论。pipeline筛选需同一夜级科学manifest，不能只改MP glob；known/unknown夜次必须一致。
- 命令/验证：git status/branch/fetch/log；fetch因GitHub SSL失败，本地起点49859273领先缓存origin10提交，未宣称同步。python3 -m py_compile三模块；unittest shared_fields/offline/full_night/fixed_full_night共26项通过；shared_night --date 2026-11-18真实生成，EV7场47张、AM6场47张逐曝光几何通过，94帧TXT解析与冻结中心回查通过，TAN模型对照与4397中心自包含通过；git diff --check通过。
- 产物：products/shared_grid_probe_20261118（不入git），TJN全暗夜成员筛选353对象/277场，未筛可见性，不是整夜执行表。剩余/下一步：完成配置化TJN预算、YSO预约和整夜重放；再做全数据单夜pipeline、网站交付与提交拆分；归档部署及联系人后续确认。本轮里程碑仅提交本地输入/代码/文档，不发布列表或上报。

- 旧图入库时间追查：SSH stat/findmnt及collect_file_times.py核对343文件（342科学+start）。mtime全与11/13同名文件一致，为11/13 18:01–11/14 06:01；ctime集中11/18 05:48:01–05:58:51，全部inode不同。NFSv3不提供birth；结合两份完整FITS SHA相同，推断为保留mtime的旧图批量复制。目录ctime为11/17 23:54:50。
- 列表验算：本地13/14号交付TXT与逐帧表均通过manifest SHA核对。黄昏47/47、清晨前30/30与13号顺序/曝光一致；对14号分别0/47与5/30相同，400/436场55/50张及边界曝光也只与13号完全一致。证据在outputs/nightly_check_20261117/{file_times.json,file_times.csv,plan_comparison.csv,file_times_and_plan_summary.json}。
- 原因边界：raw1挂载NAS 192.168.160.92:/volume1/raw1，文件属UID1026；L1于今日06:23–09:00、L2于06:25–09:01新生成，上游按当天目录名读取旧图。检查可读入口、cron与相关复制脚本/历史，未找到具体传输命令；当前账号不能读auth/syslog，NAS传输审计未接入。已验证Python编译、343份元数据闭合和计划逐段比较；下一步核对NAS/观测电脑05:48–05:59的复制或同步记录，实际昨晚新图仍待定位。

- 11/17 夜检：用户确认昨晚执行 14 号列表。默认 SSH 只读核查 /raw1/20261117/OBJ 的342张和全部L2，曝光时间均归属11/13夜，342份raw头与/raw1/20261113同名文件一致；两个完整FITS SHA256相同，另对400场0070四处分离像素块复核一致。14号列表首场MP_1711/1840/1841，服务器该批首场仍为13号的1837/1836/1835；11月归档未找到14号首场的新曝光。真实昨晚数据位置待确认。
- 流程：204份MP L2全部因wrong_night被known清单剔除，空清单仍被标known_complete，unknown读取该批产生739初选（647 pass/27 reject/65 review），712超过200门槛后跳过复核打包；不能据此判定11/17的新候选。MPC hold在。文件：outputs/nightly_check_20261117/{collect_remote.py,server_evidence.json}及本日志/PLAN；命令：git状态/fetch/历史、SSH FITS头/星表/日志、SHA256和像素块核对，Python编译。待确认观测电脑原图及传输路径，再按实际夜次处理。

## 2026-11-16

- 用户确认今后小行星巡天、YSO 监测、TJN 监测和超新星监测采用兴隆 18° 版共用网格。更新项目 `AGENTS.md`、`README.md` 和 `PLAN.md`，登记 FITS 路径、四字符编号、目标坐标迁移原则和复现命令。用 `shasum -a 256` 及 FITS 回读核对 4397 场及字段格式。各任务的迁移由对应对话接续，当前为文档更新。

- TAN 缝隙检查。用 `python3 -m targeted_observing.audit_equatorial_tan <全天FITS> targeted_observing/data/tjn_wcs_evidence_20261111.json <输出目录>`，用 12 张实拍 TPV 的像素边界测得代表性 TAN 宽高 2.96083° × 2.95594°、方位角偏差 −0.312°。对原始 5808 场，用球面半空间和自适应单元求缝隙，最细 1/256°。两极均漏盖，最近赤道的缺口在 |Dec| 约 81.56°。总缺口约 3.96 平方度，北侧约 1.29 平方度。604 点与 Astropy TAN 逐点一致。图及审计 JSON 在 `outputs/equatorial_allsky_20261116/`。
- 兴隆可观测性筛选。以站纬 +40.393° 和指向中心最高仰角 ≥18°，删除 1411 场，剩 4397 场，最南中心赤纬 −29.61246°。更新 `build_equatorial_allsky.py`，两份 FITS 的 `field_id` 均为 4A 文本，去掉 `legacy_field_id`。兴隆版编号 0001–4397，FITS 格式、逐行回读及保留行的几何一致性通过。两极缝隙诊断采用筛选前的指向，未调整任何指向。

- 改排赤道平行全天网格。找到 `../2026v01/survey_v2/footprints.py` 和 `config.py`，确认本地旧表由 9216×9232、1.16″/px、10% 重叠的赤纬条带生成，仅保留黄纬 ±20°。新入口 `python3 -m targeted_observing.build_equatorial_allsky survey/footprints/equatorial_footprints.fits outputs/equatorial_allsky_20261116` 去掉黄纬筛选，最北加 1 带 4 场填补约 0.325° 的极冠。数字 ID 1–5808，按赤纬从南至北、带内按赤经递增。
- 验证。旧代码取消筛选复算的 5804 个中心、角点和条带索引与新表前 5804 行完全一致。旧 1976 场全部命中且坐标差 0°，对应关系列为 `legacy_field_id`。FITS 回读、赤经接缝及两极赤道矩形覆盖、5808 个边框及图件目视通过。产物在 `outputs/equatorial_allsky_20261116/`。本次是几何表，未计算逐场可见天数。

- 按用户要求暂去补缝场。用 Astropy Table 按原 FITS 的 `NOLD + NGRID` 截取前 5791 行，`NGAP` 设为 0，再调用 `plot_catalog` 重画。移除 5792–8685，保留原场 1855、延伸场含黄极 3936。FITS 行字节、编号与格式回读一致，图件目视通过。产物在 `outputs/mp_allsky_20261116/`，文件名含 `no_gap_fill`。

- 全天图改用 FITS 的逐场四角边框。更新 `targeted_observing/extend_mp_allsky.py`，以橙色绘制 1855 个原场，蓝色绘制 6830 个新增场。直接调用 `plot_catalog(Table.read(...), ...)` 重绘。已核对 8685 个闭合边框、353 个 TAN 边框、273 处投影接缝和图件目视，FITS SHA256 一致。最终图为 `outputs/mp_allsky_20261116/mp_allsky_footprints.png`。

- 全天 MP 天区。用默认 SSH 只读核对生产 FITS 的 SHA256，与本地历史快照一致。用 `../Code/ASAS/generate_footprints.py` 的黄纬 ±20°、2.9696° × 2.97218° 视场和 10% 线性重叠复现 1855 场。新脚本 `targeted_observing/extend_mp_allsky.py` 延伸黄道交错行、加两个黄极场并补名义角点间隙。新增 6830 场，续号 1856–8685。
- 验证。Python 编译、真实 FITS 生成及回读、原表 1855 条二进制行一致、字段格式一致、生产读取函数、全天自适应覆盖及两极和赤经接缝的 300004 个附加探针通过。图件目视通过。全表 8685 场，产物在 `outputs/mp_allsky_20261116/`。
- 旧表 `visible_day` 原值保留。按存档 `visible_days.py` 重算 2025 年兴隆可见天数，标量抽查与批量一致，但旧字段有 1402 项未复现，最大差 51 天，出现在高度门槛附近。新增字段使用重算值。离线交付，后续接入需按 ID 扩展历史，核查实际指向限制并统一可见天数口径。
- 关键命令为 `python3 -m py_compile targeted_observing/extend_mp_allsky.py` 与 `python3 targeted_observing/extend_mp_allsky.py paper_analysis_20260803/snapshot/provenance/survey_fov_footprints_with_visibility.fits outputs/mp_allsky_20261116 --iers outputs/recovery_20261027/finals2000A_usno.all`。

## 2026-11-15

- 11/14 兴隆夜检：北京时间 11:33 默认 SSH 只读检查，raw1/processed1 挂载可读，均无 20261114 夜目录，复核包也未生成。上游 main_daily 日志无当夜图像入队记录；09:00:52 cron 明确因缺处理目录跳过 known/unknown，双段退出 0，MPC hold 仍在。已核对 11/15 常规计划三处 SHA 一致。现场未开拍或数据未落盘的原因尚无记录，下一步从观测控制日志确认。证据：`outputs/nightly_check_20261114/server_evidence.txt`。
- 补记 11/13 夜检：实拍 342/418，黄昏 47/47、特洛伊 606/400/436 各 22/55/50、YSO g/r 各 69、清晨 30/48。342 张均有 L1/L2，204 张 MP 入流程，已知 410 颗/7,844 次。86 条初选，25 拒绝、21 通过、40 证据不足；61 条人审全部标 0，61 GIF/185 点核验通过。306 与 (346080) 2007 UJ130 的站心 Horizons 差 2.56–3.70″、赤经运动反向，排除匹配。证据：`outputs/nightly_check_20261113/`。

## 2026-11-14

- 三晚特洛伊周期核查：阅读本项目四段相关对话，默认SSH stdin只读315张L2和known匹配；11/11非MP的TJ_test按冻结Horizons+实际中点补回17365/4722各33点。五重点目标443次检出，身份偏差<0.773″；只有17365连续三晚，后两晚共同四颗。
- 新增targeted_observing的collect_trojan_photometry/audit_trojan_periods/plot_trojan_period_audit及docs/TROJAN_PERIOD_AUDIT_20261114.md。固定105–125颗参考星差分、光行时/距离校正、四种测光/谐波/夜零点/逐夜删除核查：17365保守78点，光度重复约6.32h，双峰自转候选约12.64h，不能声称唯一或正式精度；其余四颗不足定周期。
- 验证：三文件py_compile、315/443/1772行与唯一键/中点/SHA闭合；合成12.670h回收12.6700006h，实测拟合和两图目视。用户要求仅参考RAA风格，最终保留原两图内容/相位范围/拟合，不使用误解后的重组图。完整产物在targeted_observing/products/trojan_period_20261114，不入git。
- 未改服务器文件、生产/main或观测列表；下一步继续436/400场补旋转相位，精细污染/相机位置校正后再判断唯一周期。来源图为gotta_asteroid_1/revise1的25745面板，仅只读参考。

## 2026-11-13

- 11/12 兴隆夜检：默认 SSH 只读核对原始 FITS、L1/L2、已知清单、复核包及 cron。实拍 383 张，黄昏同一 50 张脚本按场名与曝光时间完整执行两轮，清晨按计划顺序拍到 7/49；TJL5 606/400/436 各 81/40/34 张，YSO g/r 各 31/30 张，两组 EP 各 30 张。383 张均有 L1/L2；262 张 MP 均入已知匹配，1″ 共 5,677 次/388 颗，1.5″ 掩膜 6,060 次。09:39:41 双段退出 0。
- 未知初选 111，筛除 35、通过 42、证据不足 34；76 待人审（75 来自 TJL5），239 点及 76 GIF 校验通过，复核表均空白。用全队列像素/局部星表及切图找伪源：71 条 CCD 最大位移不超过 2 像素；17 位于亮星溢出列，129 是坏列附近的偏移源，468 在另一指向复现同像素；345/348 与不同固定星近邻拼接相符，540 前后两组各自近乎静止。115（00002gb）扩至 5 帧，36–43 颗局部参考星校正后 9.18 分钟移动 6.38″，角速度约 43″/h。MPC 327 站 10′/V≤24 逐帧查询与 SkyBoT 均无可靠对应，优先复核，身份未定。
- 时间戳：核对生产 _header_mid_mjd 及全部 239 点，均为 EXPSTA+15s；其中 236 点为 120 秒图，早于真实中点约 45 秒。外部星历查询使用 FITS 实际中点。SSH 只读执行、Python 编译、名单/形态 SHA/计数、GIF 解码、局部相对天测和回执核验通过。证据在 `outputs/nightly_check_20261112/`。MPC hold 仍在；后续用独立观测复核 115，生产长曝光时标单独处理。

## 2026-11-12

- 11/11 兴隆夜检：默认 SSH 只读统计原始 FITS、L1/L2/L4 与 cron，并按用户编辑的 451 帧脚本展开比对。实拍 385 张科学图（脚本内各段共 355 张，另两组 EP 各 15 张）。黄昏 MP 50 张，前 49 张逐项一致，末张计划 MP_1832、实际 MP_1831；M31 104/104、TJ_test 33/102、YSO_ORI 144/144（g/r 各 72），清晨 MP 按序拍到 24/51。MP 原始 74 张、15 场，其中 73 张进入已知匹配，共 81 次/31 颗。MP_1831_0080 有 subscan，日报记录作业 263218，L1/L2 缺失，作业输出指向 /dev/null，失败细节未定位。
- 未知判断：两条均来自 MP_1529 的三帧。7（00002fo）两帧源宽为局部参考的 3.04/4.27 倍，自动拒绝。6（00002fn）虽 NoID 100，但三次检出 CCD 最大间距仅 0.041 像素；抽查四个指向 16 帧，13 帧在同一像素位置 0.08 像素内检出，确认是固定探测器伪源；同场第四帧沿天球外推最近源差 35″，与人审 is_real=0 一致。MPC MPChecker（327、10′、V≤24）与 SkyBoT 均无可靠对应。
- 验证：`python3 -m py_compile`、SSH stdin 执行采集、文件集合与复核哈希/计数闭合、两条 GIF 逐帧目视、MPC/SkyBoT 回执及重复像素校验。09:07:16 双段退出 0，保留 0，MPC hold 仍在。证据在 `outputs/nightly_check_20261111/`。后续如需恢复 0080，从上游 subscan→L1 排查；非 MP 的 311 帧不在本次移动源流水线范围。

## 2026-11-11

- 调焦收口清理：用户决定今晚5.88开拍，暂以曝光时长为工作假设、细调延期。只清理focus范围；默认SSH只读确认/tmp/smt_focus_*为空。保留4个主程序模块及本次最终结果，移除validate_synthetic/review_morphology测试复核脚本、缓存/日志/重复验证/单帧自排名/临时cutout，共68文件；体积约17.4MB→8.5MB。
- 验证与续接：保留12帧逐源表和摘要共24文件，清理前后SHA完全一致；校验结论与远程清理证据汇总results/provenance.json，新增最终索引。修正说明中的已删除路径，替换旧0083截白预览为完整峰值图；主程序AST/入口检查通过，无需重测。main/生产/用户outputs及另一任务新增fcb771ed保持；后续仅按用户新要求再精调。

- G/Z 5.88检查：按用户指定及对应文件名测0092G、0093Z（均60.005s），陈旧r头保留；CLI扩展g/z，不改生产。G1562源D50=1.339″/D80=2.256″，Z1483源1.345″/2.374″；亮端max54392/54376，仍用去overscan45000阈值。
- 四波段同源：新增compare_passbands.py，在独立服务器临时目录对r0083/i0091/G0092/Z0093完全共同1207源、16区域比较；相对r的D50为i1.2796/G1.2839/Z1.2546，260个共同中亮高S/N源复核G1.2877/Z1.2618。G右侧较差（同源分区1.226–1.600″），Z1.253–1.497″；三张非r全局D50接近，不能剥离seeing/60s时长与滤镜焦差。
- 验证交付：py_compile、真实G/Z执行、所有源/分区计数闭合、输入/返回SHA、图件目视；修复Z预览裁切为固定边距，源表/测量不变，保留跨波段输入摘要快照与绘图变更SHA。结果在focus/results/20261111_{g,z,passbands}，默认SSH确认/tmp/smt_focus_*为空。旧r/i结果/main/生产/用户outputs不改；后续如需归因可补同场5.88的r60秒对照，不自动操作设备。

- i滤镜确认：用户明确“已切到i，头信息没更新”；将0091本地摘要/比较图/报告/对照说明归属更新为i，保留header_band=r、override及确认来源，不修改服务器FITS。band_confirmation.json记录元数据变更前后SHA；2390源表SHA及所有测量值不变，单帧报告回读band=i通过。无服务器连接/重测，i单帧检查完成，最佳焦点仍需后续同波段扫焦。

- i候选图检查：用户要求看i；服务器新图focus-5.88-I_0091.fits为60.005s，但FILTER/CHANNEL均r，已询问现场确认，暂按unconfirmed保留，不凭名字覆盖头。后续0092名字为G，未纳入i。新增--band r/i/unconfirmed与显式header override、混合波段拒绝，独立结果目录focus/results/20261111_i。
- 实测：0091可靠源2390，D50=1.350″/D80=2.339″，椭率0.0585；与r0083匹配1646源、16区D50比1.2782/D80比1.3021；468个高S/N中亮源D50比1.2772，各区均变宽。raw最大54326、亮端平台仍低于65535头，沿用去overscan后45000阈值；图件目视无显示截白。
- 验证与边界：py_compile、真实0091服务器运行、混合波段拒绝、源表/摘要/图返回SHA、临时目录清理通过。r结果和生产不改。当前仅一张I命名曝光，无法选i最佳焦点；与r曝光时长/时刻不同，不归因滤镜焦差。现场滤镜确认待答，报告ASSESSMENT.md与versus_r0083.json保留全部限定。

- 0083肉眼疑似失焦复核：用户追问subscan前原图是否影响观感。新增focus/review_morphology.py，默认SSH stdin内存执行、只读5幅raw，486个跨帧共同未饱和源41×41切图传回本地；远程无程序/产物写入。原图与去overscan各扣局部背景后的差RMS/星峰值P50=0.0264%，统一灰度几乎一致。
- 发现与修正：旧预览99%分位截白会制造胖白核，measure_focus改完整峰值显示（测量/既有排序不变）。同星PSF叠加显示0083内侧较尖、右侧偏斜/近三角；分区D50 0.948–1.268″（约34%），区域最优曝光不同。0083是全场折中最优，不能声称全面合焦；轻微离焦/焦面不均/其他像差尚不能独立区分。
- 验证：py_compile；486源/16区闭合、raw–corrected差分统计、原/扣除/截白四列、PSF叠加与分区图目视检查。结果/切图在focus/results/20261111/morphology_review；观测范围仍至0088，未改生产/原图。后续若要判像差需现场对称离焦/复拍及光路检查，不自动操作设备。

- r调焦定稿：用户明确“就用到0088”，最终比较范围固定0080–0088，无需等待整晚结束。最终选focus-5.88_0083.fits（1788可靠源，D50=1.061″/D80=1.807″；同星分区相对0080为0.8450）；0082/0084仅小幅落后，单波段焦扫不独立归因seeing/滤镜焦差。新增--final-through连续范围/全帧可排序检查，仅重算比较并传回，不重测原图。更新最终报告、图及PLAN；临时目录清理和SHA复核通过。

- 调焦工具首阶段交付：追加到0088共9帧，校正后每帧1644–1803源；0083仍最佳，0082/0084同星D50约高1.28%/1.55%，0087/0088更差。固定像素切图、空间图及比较图目视检查；平移匹配200/200、已知尺寸比/覆盖拒绝测试通过；源计数闭合、所有摘要代码SHA、返回文件SHA通过。
- 清理与续接：默认SSH确认/tmp/smt_focus_*为空，初始临时目录及执行器各次临时目录均已清理；本地保留代码、结果、校验和清理凭证。现场仍未确认拍完，报告暂定，后续用focus/run_remote.py传新增r帧即可服务器增量测量并与本地历史源表比较。未改生产目录、main、用户outputs；未推送GitHub。

- 调焦校正：亮度–尺寸图暴露实际饱和低于头值。0083 raw最大54422、亮星约53800平顶，SATURATE头却为65535；去overscan后约51000平台，改45000保守屏蔽并重测全部帧。0080–0086仍0083领先（1788源，D50=1.061″，D80=1.807″，相对首幅0.8450）；首幅校正版1754源与raw独立处理13列完全一致。新增真实低于头值的饱和平顶模拟验证通过，证据在focus/results/20261111。

- r调焦首轮开发：用户授权独立focus/与服务器临时执行；已恢复git状态/历史、fetch确认0 ahead/behind，生产目录和main不动。只读核查首幅subscan实际为.fits.gz及raw focus命名被生产预处理跳过；新增measure_focus/compare_focus/run_remote/validate_synthetic与说明。
- 首版测量（后经饱和修正，见新增记录）：全幅16放大器、SEP检测、局部天空、D50/D80增长曲线、S/N/饱和/混叠/边缘筛选、同星匹配、4×4区域等权、亮星交叉与bootstrap。首幅1832源；0080–0085每幅1832–1894源，0083暂居首，D50=1.066″/D80=1.814″，匹配首幅1786源；0082/0084同星D50分别比0083大1.23%/1.35%，非独立焦点因果验证。
- 验证：python3 -m py_compile focus/*.py；服务器解析高斯/Moffat D50误差0.18–2.65%，环状源/饱和/宇宙线测试通过。首幅raw与subscan独立路径1832源13列完全一致。临时执行器保存SHA并校验传输、finally清理；完整结果留focus/results/20261111，不入git。
- 待续：现场尚未确认拍完，0086新曝光已出现，继续追加；仅暂定排序，不能由一次焦扫区分视宁度/焦差原因。最终范围确认后重排、核验临时目录清理。

- 隔离纠正：用户要求main及本地/服务器生产目录均不得修改。核实380b777b曾在专用分支内改heliolincrr两个已有文件及新增helper，现将其全部恢复954e43d5，复制适配到targeted_observing/unknown_pipeline并切换新入口/测试；取消新副本服务器默认root，要求显式输入输出。git diff 954e43d5 -- survey known_asteroid heliolincrr为空；main指针保持2d5a4694，未连接服务器。
- 今晚审阅：新增offline_night_report，从已验收11/11计划生成晨昏原格式列表、原MP足迹路线/同历元地平图、高度/曝光/复访统计及ZIP；无改动年度排程。EV6场30张/7.42分钟，AM4场20张/5.00分钟，R30；北京时间18:02:05和次日05:15:52启动。图件已检查并调整标签/地平局部范围；最终61项测试通过，今晚50行列表与年度验收源逐字一致，ZIP CRC/逐文件SHA通过。生产三目录与954e43d5 diff为空、main ref未变。

- 离线MP完成：365夜/730窗口、674可排（均5访）/56空窗、16,790帧/668场；窗口cadence中位6.15分钟、名义去重面积4,947deg²。200天气回放P50为1,591个≥3有效帧场次；静态列表超时继续执行越界帧P50=1，已明确操作截止限制。原304个Trojan块全部时间兼容。
- 交付与复验：offline_delivery回读730份R八列列表、原MP坐标/曝光/日期/哈希，导出2,199成员5.09MB ZIP及紧凑报告/图；CRC/SHA全部通过，图已查看。最终targeted61项通过；py_compile/bash -n/git diff通过。修改README/GOAL/PLAN标明实时方案已被替代，保留旧历史。下一步现场少量试拍离线标定；未连接服务器，用户outputs未改。

- 离线MP实现：用户说明控制软件无实时链路，明确改为提前固定脚本并确认滤镜R。新增offline_twilight/offline_annual/offline_delivery/offline_processing/config及1855场冻结原表；理论R先验、低空/方向假设、5秒档位、原MP条带/闭合成本优化、预定两启动时刻，纯顺序列表无WAIT。
- 工程：实际EXPSTA/EXPEND或EXPOSURE/EXPTIME求中点，合并primary时标/extension WCS，缺/矛盾时间拒绝；旧unknown入口速度改可覆盖且默认3–63不变，新离线入口读3–750。未改生产环境或连接服务器。
- 验证：py_compile、bash -n、10项新契约测试（实际配对器15/150/700等、下限不降、跨午夜/5/10/30秒/HDU/MP映射/RA跨零/路线/导出）；此前全targeted59项通过。扩展heliolincrr测试61项有27项因缺digest2依赖报错，记录为环境限制。
- 排程：试跑发现候选只取最近太阳会漏掉月距/低空限制外的可行组，扩大候选种子和尺寸4–12。固定列表加入300秒延迟包络、首转场提前容差；开始或晚15分钟启动提前写入清单。全年正在运行。2-opt边界代价和常量缓存优化不改目标，11/11完整plan逐项一致；resume按配置/grid/IERS哈希及验收复用并修复中断导出。
- 下一步：完成365夜/200回放、报告/图/覆盖/旧Trojan兼容/ZIP、最终验收提交。缓存及全部运行输出留products，用户outputs不改。

- MP晨昏补充评估：确认25度/原MP/不扩黄纬/保留速度下限，拟定真实双轴路线与几何+背景反馈控制。读取Patat 2006原文Table1，计算R参考17.635/19.233/20.319/20.670 mag/arcsec²（−10/−12/−14/−15），不冒称兴隆r标定。
- 验证：扫描30夜头缓存，无背景/增益/线性上限，R58条且未核token。默认IERS近似计算曾告越界，改用项目冻结iers_20261104.all复算四季太阳交点，无越界；−10较−12早约11–15分钟，夏至到−18约64.32分钟。明细在products/mp_twilight_design_20261111/early_twilight_reference.json。
- 更新GOAL/PLAN及MP_TWILIGHT_DESIGN_20261111.md；git diff检查。当前仅设计与评估，无调度/生产代码变更、无服务器连接、无新全年模拟。下一步离线控制器/时间速度回归及MP代表夜，再年度模拟；r背景、快门最短时间、相机线性范围为未取得的标定输入。

- 11/10 兴隆夜检：SSH 读取 raw FITS 头、计划、L2/L4、cron 和复核包。北京时间 18:00:50–次日 06:00:47，122 场、508/523 次曝光，实际序列与计划前 508 项一致，末尾 15 次未拍。508/508 有 L2 并完成已知匹配，507 帧有匹配，1″ 共 10,254 次/3,564 颗。cron 09:56:01 双段退出 0。164 条初选筛成 15 pass、65 review、84 reject，80 条复核对应 243 次测量/80 GIF，人工保留 141、143、1169。
- 身份核对：MPC MPChecker 按 327 站、10′、V≤24 查询 143/1169；IMCCE SkyBoT 逐帧交叉查 141/143，JPL Horizons 按曝光中点复核 1169。1169＝(8108) Wieland，三帧差 0.133/0.068/0.073″，服务器预报偏 2.143/2.100/2.095″，漏出 1.5″ 掩膜。143 的 7 个 MPC 近邻均不符，SkyBoT 最近 2014 EW217 仍差 187–221″ 且赤经运动反向；143 首帧宽度为局部 2.29 倍，余两帧参考星不足，仍待图像复核。141 也无 SkyBoT 近邻匹配，图像处于亮星附近。证据在 `outputs/nightly_check_20261110/`，复核 CSV/manifest 哈希、raw–L2 文件集合及逐帧星历计算已核验。生产记录及 MPC hold 保持，待追查掩膜漏配及形态不足轨迹。

- 晨昏方案收敛：用户否决双口径，并提出亮天光短曝光与四场短弧问题。核对Bolin 2024/2025原文（3–7分钟、4/5访）及Sheppard 2022（28秒、2–4分钟）；数分钟可构建短弧，不能等同于独立定轨。更新GOAL/PLAN为单一方案，建议8分钟重访、目标5访/最低3访及背景反馈5/10/30秒，均待本地实现验证。
- 工程风险：本地unknown入口vmax=63 arcsec/h，_header_mid_mjd固定start+15s，不适合直接承接短曝光/快速近太阳目标。已列入适配要求；不修改生产。仅源代码/原文核对与文档diff检查，无新调度模拟或现场背景标定，未宣称cadence/关联性能通过。

- 晨昏原始曝光时段核查：默认 SSH 只读并发读取 `/raw1` 54,544 个标准 MP FITS 头的 `EXPSTA/EXPEND`，按 UTC+8 当地中午切分实际观测夜，再与太阳中心 −18° 晨昏交点比较。171 个实际有可读曝光的夜晚中，首帧相对昏影中位 −0.30 h、末帧相对晨光中位 +0.32 h（即晨光后）；46 夜末帧提前晨光 ≥2 h。MPC 已识别 54 条轨迹所在的 34 夜，末帧提前 ≥2 h 的 6 夜（2.55–9.27 h），6 夜在晨光前 2 h 内结束，22 夜拍至晨光后；这 6 夜含 7 条已识别轨迹，其余 28 夜仍为近昏 21/近晨 8 条（各距边界 ≤2 h），不能仅用提前结束解释差异。10 个零字节文件和 1 个异常 `:60` 时间头不纳入边界；95 条候选代表时刻均在对应原始曝光首末之间。文件：`outputs/candidate_twilight_20261111/{raw_exposure_boundaries.py,raw_exposure_boundaries.json,analyze_raw_exposure_boundaries.py,raw_exposure_twilight_by_night.csv,raw_exposure_twilight_summary.json}`。命令：SSH 运行并发读取脚本、`python3 -m py_compile`、本地分析脚本及候选交叉核对。下一步如需归因观测助手，应查当夜日志/停机原因；本轮仅验证曝光时间。
- MPC已识别天体晨昏图：复用已核实的 WAMO 身份交叉表，从筛后 89 条人审保留轨迹中取 54 条已识别目标（179 次测量、34 夜，pass 51/review 3）；新增与原两图共轴、共分箱的 PNG/PDF 三联图及逐条 `in_mpc_identified_plot` 标记。命令：`python3 -m py_compile outputs/candidate_twilight_20261111/rescreen/plot_after_screening.py`、`python3 outputs/candidate_twilight_20261111/rescreen/plot_after_screening.py`。图件目视通过；以观测夜、轨迹标识、关联 ID 三字段验算 54+35=89、179+110=289，三组 PNG/PDF 齐全。轨迹 ID 单独跨夜重复，不作唯一键。下一步按新数据批次重算。
- 晨昏一致性核查：git status/branch/fetch/log后对照survey和targeted_observing的scheduler/config/joint_twilight/feedback及两次服务器原表快照。当前TW自由中心未复用MP；旧流程RA排序非单轴保证；新默认完整5访，无3访计划降级，质量统计仍4点/12分钟。
- 原表发现：1855场，10/22与11/09来源SHA一致，1855个不同Dec；仓库equatorial_footprints为1976场，同ID不同坐标，不可替代。读取表头/前三行及SHA交叉核验，无服务器连接。更新GOAL和PLAN登记待实现边界；本次无调度代码变更或新运行结果。

- 晨昏重绘：按用户指示把旧 PNG/PDF 移出交付目录。用服务器已部署的串联筛选器在隔离临时目录补跑 35 夜的 59 条缺报告轨迹。逐帧对齐原始文件名、objID、轨迹 ID 和 MJD（start 或 +15 秒口径）。原候选文件和 MPC hold 哈希复验一致。
- 补筛结果：44 条双通过，6 条形态拒绝，2 条形态证据不足、7 条 PSF 证据不足。其余 36 条复用逐轨迹现行报告。按既有人审保留且未被规则拒绝的口径，全样本 89 条（67 pass、22 review）。11/11 重新查询 MPC WAMO，60 条身份与 11/09 一致，其中 6 条已在本次形态拒绝中剔除，再扣除剩余 54 条已识别轨迹得 35 条（16 pass、19 review）。
- 验收：`outputs/candidate_twilight_20261111/rescreen/` 保存补筛代码、报告、MPC 交叉表和逐轨迹纳入标志。两套图沿用 −18° 及同一轴范围和分箱，编译、95 条样本集合闭合、筛选路径、旧图移除、两组 300 dpi PNG/PDF 和目视检查通过。待定对象仍按人工复核保留口径跟踪。

- 候选晨昏图：按用户确认的太阳中心高度 −18°，用 11/09 冻结的 95 条人工保留轨迹、307 次测量和兴隆调度站址，计算每条轨迹的名义曝光中点中位时刻到最近晨昏边界的时间差及站心太阳距角。结果为近昏 54、近晨 41，29 条距边界不超过 1 小时，太阳距角中位数 148.97°。1 条代表时刻在天文昏影结束前 4.25 分钟。
- 运行 `python3 outputs/candidate_twilight_20261111/plot_candidate_twilight.py`。编译、54 夜交点及交越方向、独立球面夹角、逐条 UTC 时间差、图件和 95 条/307 次闭合均通过。PNG/PDF、逐条 CSV 和来源哈希留在同目录。后续数据批次可沿同口径重算。

## 2026-11-09

- 17:53–17:56 补齐图件：SSH 只读提取服务器 ASTORB 中 80,248 个匹配身份及 168 夜预报表；沿 10/19 原绘图程序补轨道分布、角速度/太阳距角、日心/地心距离、0–1″ 天测残差、名义匹配比例 5 图。轨道目录哈希与上版相同，原有身份要素逐项一致。
- 结果与验收：主带 76,920 颗，按 q<1.3 AU 分组的近地小行星 219 颗。独立核对轨道分组与 801,575 条匹配行闭合、名义匹配 801,568/17,175,159=4.667%，上一版重合夜和逐星等箱计数一致。5 张补图目视通过，17 组 PNG/PDF 文件与图包通过校验。
- 交付：`outputs/survey_statistics_20261109/live/SHARP巡天完整图件与统计表_20261109.zip` 包含 13 张更新统计图及 4 张原示例，附索引、轨道分组和统计表。观测窗口沿用核查至 11/08、最近数据 11/03 的快照。

- 17:29–17:35 复查：默认 SSH 恢复。只读导出 raw/L2 与天区表、逐夜正式 matched FITS、汇总 FITS 绘图列、候选/人审及上报回执。截止 11/08，最近有数据的夜为 11/03。较 10/27 增 6 夜、2,637 帧、40,769 条匹配。
- 实时统计：172 夜、54,544 个标准原始文件、1,444 场/10,480.81 平方度。已知匹配 168 夜 801,575 条/80,248 颗，其中 45,976 颗至少两夜。初选 10,734 条；10/11 后 15 夜筛选 1,735 条，拒绝 951、通过 157、待判 627。人审保留 95 条/307 次测量/54 夜。
- MPC：用 WAMO GET 核对 137 个轨迹 ID 和 51 个块 ID，49 块返回。8/30、9/02 本地重报 ID 未返回，轨迹键可检索对应较早批次，分别记账。按 327 站、轨迹 ID、20 秒/1″ 与本地测量核对，60 条对应 23 个已知天体（12 彗星、7 卫星、4 小行星），35 条未核实身份。113 条已发表测量中发现标记为 0。服务器 hold 仍在。
- 验证与交付：`outputs/survey_statistics_20261109/live/` 的 Word 和图包取代快照版。按原绘图代码重绘 8 组 PNG/PDF，图件与 Word 两页均目视检查；逐夜与 FITS 历史表闭合，逐颗去重、独立增量、MPC 逐条配对、压缩包及脚本编译通过。剩余事项是等待未定身份和未发表记录后续更新。

- 目标：更新 SHARP 常规巡天的观测、已知匹配、移动源候选统计及配套图件，沿用 10/19 版英文论文图样式。
- 来源：运行 git status/branch/fetch/log 并读取项目记忆。默认 SSH 多次在 20093 端口超时，本地既有代理未完成 SSH 握手。以 10/19 全量快照、10/22 原始文件清单、10/27 恢复和筛选存档及 10/28 巡检快照按观测夜重建。
- 结果：截至 10/27 共 166 夜、51,907 帧 MP 原始图像、162 夜 760,806 条正式 1″ 匹配记录、160 份夜级记录的 10,076 条自动初选。10/26–27 的 875 帧只有 MP 前缀计数，严格标准文件名、1,444 场和约 10,481 平方度覆盖复算到 10/21。串联筛选 9 夜 1,077 条，拒绝 614、通过 96、待判 367。逐目标去重截至 10/18（75,967 颗），人工复核样本截至 10/15（84 条轨迹，其中 6 条关联同一彗星），正式发现数待核验。
- 交付与验证：`outputs/survey_statistics_20261109/` 内含 Word、PNG/PDF、逐夜/月统计、来源哈希和重算脚本。Python 编译、原始归档与上一版逐夜重合范围计数核对、已知/初选/筛选独立求和、6 组 PNG/PDF 完整性、Word 内嵌图及两页渲染目视检查通过。
- 下一步：SSH 恢复后补查 10/28–11/08，重取逐目标 FITS、人工复核与 MPC 证据并重绘相关图。服务器与生产流程保持原状。

## 2026-11-05

- final_review: 读取“木星特洛伊+晨昏”最新答复，基于5250252d冻结调度与质量门槛。只读检查Pal 5 New的step5_stream_model.plot_density_track_summary及rcParams，新增plot_style统一当前图件。
- atlas_B: 从B_plot_data重绘365夜/37264曝光，378组PDF及300 dpi PNG，提交13页和365页矢量图册及日期浏览预览；61个无Trojan夜保留原原因。A图册独立保留。抽查发现夜图图例重叠，调整为固定画布底部后重绘。
- statistics: final_sampling_stats与final_twilight_bins从保存结果重算。B名义年驻场135秒、同场轮巡中位1325秒。C特殊任务相位/精度限制与B/C原结论相符。晨间45–55度五访95.1平方度、十访0；逐曝光站心球面像素分箱。
- validation: py_compile、51项unittest、图册页数及378组输入hash/DPI、13页渲染与五类代表夜、分箱计数守恒和角色期望计数校验。详细口径与复现见FINAL_REVIEW。
- next: 现场r精度、零点、污染与饱和、读出/转场和快速目标管线确认。年度设计已阶段冻结。

- task: 读取续接对话及Downloads执行清单/SHARP_resume_20261105.zip，按P0/P1继续本地模式；基线a5cb945与GitHub同步，用户outputs/保留，未连接服务器。
- recovery: 恢复既有selected_nominal全部365夜；导出6137夜块场行/37078曝光、来源SHA和365输入hash；四个原审查绘图工具入review_tools，完成365逐夜图与全年/月度图，13页PDF及日期索引。
- repairs: annual_selection按独立对象收益比较所有时段，保留pick_legacy；完成机会开关与科学权重解耦，预测读同一quality配置；非默认阈值/重叠反例回归通过。
- validation: 原42项测试通过；新增8项续接契约测试通过。同菜单/种子全年200实现去重修复基准37/43/48、乐观57/64/72（P10/P50/P90），原36/42/47、55/62.5/70；不能把局部反例收益解释成年产额20%。
- results: A/B/C/D全部365×200完成，中位42/47/44/39，A200计数逐项复现原基线；科学实际份额9.73%/18.54%。Thymbraeus/Paeon采样代理C为99.5%/87.5%，物理解仍未知；完整16候选可见性审计和全母表选择函数交付。
- twilight: EV5/AM10后对齐365夜独立5秒验证成功，200因果天气与19/20/21三深度移动恢复完成；双侧实际有效帧实现0面积4344.88→3512.23deg²，条件短弧率提高但距日角中位67.89→69.59°，不宣称更靠近太阳。
- verification: 51项unittest通过；新B名义年365夜/37264曝光独立5秒验收全部通过，原基线37078保留；A/B/C/D账本闭合、前缀科学份额不超限，统一晨昏/预约/TJ时间账本闭合。13页PDF渲染及全年/月图/代表夜图目视无裁切；378图与日期索引完整。
- commands: review_tools.export_plot_data/plot_exported_plan/publish_atlas；annual_visibility --free-centres；annual_simulation --continuation A/B/C/D；annual_morning_alignment；unittest。
- issues: stdin multiprocessing spawn失败后改模块CLI；PDF使用bundled Python。后对齐首帧开销起点导致独立验证报错，显式记录起始等待后全年重验通过；末年恢复列用可空布尔避免False字符串误判。CLI禁止continuation混入不同场数/预算，避免命名冲突覆盖配对结果。
- remaining: 现场r/饱和/污染/控制token、真实测光/形状模型/事件预报仍待输入；>100科学目标未达，不降低门槛。代码与比较里程碑4605b372已保存；B轻量导出365夜/6138场记录/37264曝光，声明完整源SHA并与HEAD核对。归档PDF标为binary、源CSV保留CRLF和hash；完成GitHub专用分支同步，不改生产。

## 2026-11-04

- annual_delivery: 完成science25_v3主队列、24组标准策略各365夜×200天气实现；8组全晴名义对照；365夜组合37078曝光独立5秒几何/时间/版本验收通过。合格前缀重新计算realization0共37对象通过；全24组累计质量单调、对象去重与时间账本闭合。
- science_result: 四场驻场两张基准36/42/47、乐观55/62.5/70颗质量光变（P10/P50/P90），标准24组均0/200达101。三形状总体注入基准盲搜正确且唯一24/28/32；与质量光变分开。四小时八场+假定0.01mag实验102.9/117/128.1、达101频率92%，未改正常预算。
- twilight_result: 五访/十访各730名义窗口、146000因果执行记录；名义去重6180.93/3812.19平方度，天气实现0实际有效帧去重4344.88/2694.80平方度；nside512/1024差异列明。移动源三深度、五速度/星等含拖线、月光、气团、seeing和+1/+3传播；真值关联上限不称真实链接或NEO发现率。
- fixes_final: 质量累计不再被后续低精度伴随帧撤销；点/夜已够的目标等待21日时释放致密采样，之后补齐；复算实际时移几何，晨昏按field ID累计三有效夜。有效面积重放补prepare以兼容早期菜单缺timing_valid；报告CSV采用可空布尔避免末年右删失混型。
- files: annual_simulation/periods/period_yield/timing/twilight_queue/delivery/effective_area/report；annual_coverage/weather/visibility/defaults；docs/annual_reports两报告、七图和审查表；GOAL/README/PLAN/CHANGELOG。原生产代码、outputs/与缓存保留。
- validation: 35项unittest通过，年度模块py_compile；主计划365夜独立5秒校验；有效面积逐窗口曝光/短弧数与执行账本一致；图件已目视检查；最终报告生成器强制24组完整性与质量/时间闭合。最终git差异检查通过；交付提交包含源码和审查摘要，缓存仍忽略。
- commands: annual_simulation --save-curves/--nominal；annual_periods与annual_period_yield；annual_coverage --causal --limiting-mag 19/20/21；annual_delivery；annual_effective_area；annual_report。完整产品在ignored products/annual，源码与审查摘要同步专用分支。
- remaining: 百颗是未达到的条件科学指标，不冒称达成；真实r/CCD污染/控制token/快速NEO管线待现场。两份报告明确模型及未建模项。仅本地，无服务器连接。

- annual_progress: 1063/1063全年站心星历成功；12历元独立1h查询检验6h插值，最大0.511角秒；365夜双晨昏名义模式完成并逐曝光验证。全量母表16445行保留拒绝理由；H>=14排除对象的二体最亮界没有V<=19.2对象。
- simulation: 完成2/3/4/6场×1/2张驻场×3精度情景×200相关天气实现；首轮固定40度避月作为diagnostic归档，主几何改为原30/40度相位规则。预算3/4小时和额外精度探索仅为申请敏感性，不改变标准两小时上限。
- queue_revision: 引入文献软权重、已知未来几何/历史月天气的完成机会评分，修复点/夜已够但等待21天基线时仍过度拍摄的低效；v2在等待期转向新对象并回访。v1已完成部分保留诊断，未完成进程已明确停止；v2统一重跑中。
- quality: 实测模拟时间、点误差、夜间相关零点、坏点/云/晚到/读出/转场、外部预约；输出逐对象质量、逐夜账本和独立的周期/振幅注入。周期唯一性额外要求±1%局部周期移动也超过delta-chi2=9，仍只作启发式、真值可验证的注入指标。
- twilight: 三有效夜锚点反馈队列、14日历史可行菜单、HEALPix去重和移动源0.1–5deg/day注入；实际延时后采用30秒网格完整曝光几何mask。修复局部变量mask遮蔽函数导致的UnboundLocalError，重跑两策略；没有修改生产检测速度范围。
- validation: 32项测试通过后又补基线等待/返回与实际几何网格回归；新测试已执行。完整年度材料、最终主队列结果与独立复验仍进行中，不能把早期诊断数当最终申请结论。

- task: read_thread恢复后取得最新两轮GPT Pro正文；范围改为一年365夜/730窗口及百颗质量光变目标，归档annual_requirements_pro/review_pro_20261104，更新GOAL/PLAN。正文所引用额外附件尚未取得，不冒称已读。
- repairs: execution迟到后刷新曝光target_states；共用几何和独立验收都复验黄纬；支持Trojan AABB及完整cadence分布；晨昏四场十访；2223已知周期控制源/22180别名复核，保留原LCDB质量。
- sources: 全量16445 TJN的每周二体宽松筛选得到1063年度Horizons候选；USNO新IERS覆盖至2027-11-05；引用MNRAS 2022 Table3历史月可观测率，明确不是测光夜率。年度下载与全年晨昏模拟进行中。
- development: annual_defaults/sources/twilight/trojan/visibility/weather与四项年度契约测试；35日campaign、7日场版本、共同相关天气、质量门槛函数。年度引擎仍在开发，不是完成的科学产出。
- validation: 29项全套测试通过（含4项年度契约）；AABB测试20点/场、135/525s交替；四场十访40曝光通过独立5s校验；两种晨昏和两种Trojan三夜冒烟成功，年度visibility三夜冒烟成功。
- commands: python3 -m targeted_observing.annual_sources --workers 2；annual_twilight --workers 4；annual_trojan --days 3 --limit 60 --fields 2 --workers 2；unittest discover。完整数据/运行结果在ignored cache与products/annual中，不入git。
- remaining: 完整年度星历/八方案与自适应队列模拟、约200天气实现、去重面积/移动恢复、周期振幅注入和两份报告；未完成不能以候选1063替代科学产量。仅本地，无服务器连接。

## 2026-11-03

- task: 网络恢复后读取GPT Pro对02005c58的最新审查并落实本地修改；原文归档review_pro_20261103.md
- sources: 对话接口成功；Library三个包未提供下载路径，直接用官方VizieR IDIA取得TESS9912行和Hipparcos V<6补表4992行；原字段/URL/hash可复核。TESS交集52TJN/7候选，34零宽区间，5旧核心无命中
- changes: review_data/science保留上下界/完整宽度/备选周期并纳入DAMIT；bright_stars/contamination及plan输出计划访问亮星风险；joint_twilight联合A/B、局部修复和三夜前瞻；retention贯通设计/排程/验收，移除单场22点上限；compare_campaigns/review_run及测试、文档、小型输入
- findings: HIP27989在主场；18054原三夜最近21.52/17.85/10.57角分；7/8锚点回归成功。备选含22180/2223和加4792组合，远转场后17点/390s，部分目标85.7%留场12夜；保留原基线作比较，不将几何点视为测光可用点
- validation: py_compile；21项unittest；review_run生成9计划并独立验42个Trojan夜块。开发中修正空tracks调用KeyError及新增target_states导致CSV列不齐，统一所有曝光列；最终证据以products/pro_review/tests.log、verification.json为准
- commands: python3 -m targeted_observing.{review_data,compare_campaigns,review_run}；unittest discover；git diff --check。缓存/运行产物忽略；未连接服务器
- remaining: 真实r误差/污染/有效点率须现场；Gaia缓存区域有限，Hipparcos补表不是完整无污染证明；科学角色仍需文献人工判定，候选池仅已有60对象；减场回退/数字ID接口仍未启用
- docs_sync: GOAL当前参数同步移除22点上限/全小时留场/TESS缺表旧描述，保留历史清单并标识；文档差异检查通过
- next: 审阅三组科学取舍；未来有真实图像后量化风险与精度，再决定替换冻结campaign及现场适配


- task: 接收用户提供的四份原附件，对照本地原型，明确已符合/需修正/待输入；用户继续找TESS2025重分析表
- recovery: status/branch/fetch/log确认codex/twilight-trojan与origin同步于3b54aa45；仅原有outputs/未跟踪；未连接服务器
- files_changed: 四附件及SHA256归档、SPEC_ALIGNMENT审计；targeted_observing配置/调度/独立审计/产品/反馈/测试；GOAL/README/RESULTS及根PLAN/CHANGELOG
- fixes: 允许TJ预算0，输出未占用区间/暂定分配/partial_dense；邻场3.2→附件暂定3.5度并校验闭合回跳；实际≥4访且中点跨度≥720秒短弧采样标记。统一空闲计算窗口与序列化毫秒精度，修复测试发现的亚毫秒碎片；清除复用输出目录时残留的已停用块CSV/空计划旧总表
- findings: 原科学角色权重、14天全轨迹留场和仅相邻不重叠场对选择不同于附件；保留旧两场作基线待重评，未凑未知周期比例。新闭合限制后11/06黄昏锚点由6/8变0/8，需要三夜联合选场，不能称附件完全验收
- validation: py_compile与15项unittest通过；三夜80/100/120曝光、启动夜/春分/夏至零预算40/80/80曝光独立5秒审计通过；TJ仍20点/场、330.88秒cadence；原附件副本hash一致；git diff --check
- commands_run: python3 -m targeted_observing.plan（输出到products/spec_alignment_20261103）；python3 -m unittest discover -s targeted_observing/tests -v；python3 -m py_compile；git diff审阅。缓存/产品继续忽略，旧产品和生产目录未动
- remaining: 科学角色/权重/≥80%计划访问留场联合实现、晨昏备选/替换理由/面积/三夜锚点、2–3场回退、数字ID/配置映射/元数据；附件中的现场发布和首夜不在本地范围
- next_step: 优先科学选场对比及三夜联合设计；TESS表收到后入证据库重评，不阻塞前述开发。同步GitHub专用分支，继续不部署


- task: 根据当日GPT Pro完整问答建立详细goal，在独立子目录实现晨昏+木星特洛伊模式，仅本地开发测试并同步GitHub
- recovery: git status/branch/fetch/log；原分支codex/unknown-morphology相对origin/main ahead32/behind0，无upstream；从aa0ddf24建立codex/twilight-trojan，保留原有未跟踪outputs/；未连接服务器
- files_changed: 新增targeted_observing/的配置、天区/星历/调度/独立验收/执行门控/产品/反馈/测试和文档；更新AGENTS本地模式例外、README、PLAN、CHANGELOG；原survey/known_asteroid/heliolincrr代码未动
- sources: read_thread取得今天完整问答；原4份交接MD/YAML未传入，从正文重建配置并注明。取得JPL TJN16445对象、排名60对象逐小时站心Horizons、LCDB2023/Li2025/DAMIT/2026模型/TESS DR1/USNO IERS/Gaia亮星；TESS2025重分析CDS下载SSL/502失败，保留缺口
- implementation: 晨昏各60分钟，2组4场各5访r30，清晨B→A；Trojan连续最多120分钟r120，预约扣除及90/60分钟退化；14天固定版本/目标轨迹、全足迹高度>30和月距、实际曝光中点、分块manifest。控制token缺失拒绝TXT，不接旧follow-up/冷却，早到wait/晚到重验/超时abort仅dry-run
- findings: 两个L5场(89.349997,+8.554764)、(88.572544,+11.019328)，5核心留场14日，每夜可排2小时。实测slew正常分支+2s设预算下限后每场20点/330.88s cadence；不强报22点。低银纬约-8度，主场有G4.67亮星，需现场污染评估
- local_validation: Python编译、11项边界/预约/退化/执行门控测试通过；11/03、04、06三夜80/100/120曝光独立5秒全足迹审计通过；四季代表夜几何审计通过；图件已目视改为分区放大。11/03晨间无合格组、11/04仅B、11/06完整；11/06黄昏保留6/8锚点。14日星历/逐夜窗口及Gaia查询完整性核验通过
- commands_run: python3 -m targeted_observing.{fetch_sources,design_campaign,plan,seasonal,campaign_visibility,contamination}；python3 -m py_compile；python3 -m unittest discover -s targeted_observing/tests -v；git diff --check。运行产物在targeted_observing/products/，缓存在cache/，均忽略；data/仅版本化小型科学输入及模板
- remaining_issues: 原附件、TESS重分析表未全；r合法token/定时控制/CCD方向坏区光晕/真实r测光精度待现场。18054不能据未命中称未知周期。现生产3–63arcsec/h不代表快NEO已可搜；MPC hold和生产部署不属本轮
- next_step: 本轮完成本地模式与GitHub专用分支交付；按反馈审阅首批天区；未来获准接现场后确认token/计时契约，用3个有效夜数据一次调整一个主要参数

## 2026-10-28

- task: 09:34–09:35 CST只读检查今日自然cron、今晚计划、昨晚科学处理及昨日修复状态
- files_changed: WORKLOG.md、PLAN.md；采集脚本和完整来源快照在`outputs/runtime_check_20261028/`，不入库；未改生产代码、数据或人工决定
- commands_run: git status/branch/fetch/log及origin/main对比（ahead31/behind0，无upstream）；默认SSH读取cron/survey/daily/match日志、known状态/筛选报告/复核manifest，检查raw/L2、计划hash、IERS缓存、部署文件、Slurm及MPC保护文件
- runtime: 09:00:01自然启动，09:31:57总入口done，survey_exit_code=0/processing_exit_code=0；main无ERROR/Traceback，survey无IERS警告。昨日报告的5个部署文件hash与本仓库一致，缓存仍为10/23预测起点/MJD61336，未放宽30天检查
- plan: 今晚504条，09:00:30发布，runtime/日期发布/current三个TXT hash均bb764e89cc1bf96e69d23749536c56ef6ac5008dc32148924d40691b65ad135d；follow-up active=0/inserted=0。仅验证服务器发布，未验证观测电脑拉取或逐曝光高度策略
- processing: 10/27 raw474/L2=474/manifest474/DONE474，匹配无ERROR/WARN/Traceback；all134972、正式matched3926、mask15为4242行，实际FITS行数与status一致。41条初选中形态拒18/PSF拒1，reject19=46.34%，pass5/review17，共22条人工候选、66次测量/22 GIF
- validation: 原始catalog SHA与筛选报告一致，分类/复核行数闭合，评分均ok，全部GIF共66帧解码通过，tar成员与gzip CRC通过；19个既有MPC/hold文件hash未变，10/27无新增MPC文件、无提交watcher，hold保持。当前Slurm仅既有上游daily/server服务，目标夜计算已结束
- remaining_issues: 今日无新的运行阻塞；10/26上游缺5份L1/L2、既有逐曝光高度边界和观测电脑拉取问题沿用此前记录，本轮未修改
- next_step: 本次巡检完成；继续正常每日任务与人工复核，MPC上报继续暂停

## 2026-10-27

- task: 只读统计形态+PSF串联上线后近期逐夜过滤数量；以10/11..26的8个有报告观测夜为口径，reject计过滤，review仍进人审
- screening_counts: 初选1036，形态拒绝556、PSF追加拒绝39，共595（57.4324%）；pass91/review350，共441进入人工，平均每个有报告观测夜过滤74.375条。逐夜拒绝：10/11=1、13=102、15=76、18=160、19=130、20=7、21=81、26=38；10/11仅1条初选
- validation: SSH逐候选重算counts/reason，全部8夜policy相同、原始catalog SHA匹配、pass+review与复核manifest一致，分类和总数闭合；无报告的10/12/14/16/17/22..25均无MP raw/L2，不能记成有观测但过滤0。10/1..10为按现规则历史回放，本次上线后统计不纳入；旧已提交复核包口径可能与回放报告不同，不用旧包替代筛选报告
- files_changed: WORKLOG/PLAN；只读采集脚本、逐日来源hash/JSON及汇总在`outputs/screening_counts_20261027/`；图用于对话，不入库；未改生产/人工状态/上报。下一步：本次数量查询完成，维持MPC hold，误拦率与候选真实性不能由本统计推出

- recovery_completed: 16:44:29 CST，10/26补跑及正常入口复用验收全部完成；396/396逐帧DONE、无match错误/警告，all139348条、正式matched2748条、mask15为3036条；matched有355份非空parts、mask15有359份非空parts，全部396份all parts齐全
- unknown_results: 18469个tracklet、470条关联链；扣已知后129条初选，串联筛选pass4/reject38/review87，91条进入人工、274次测量；正式review包含91 GIF、274行full/ADES FITS，评分均ok，CSV候选数一致。复核路径`/pipeline/xiaoyunao/heliolincrr/review_packages/20261026`，tar在其父目录
- rendering_recovery: 原串行GIF过慢，16:38只终止精确匹配的绘图PID718687，初次入口按预期记录rc143；在独立目录用未修改绘图器8进程生成129 GIF，10份串行已有图hash全部一致，合并summary/图后生成复核包，再复跑processing-only入口；最终`processing_final.log`明确survey_exit_code=0/processing_exit_code=0及daily pipeline done，未重跑科学关联/重分配trkSub
- final_validation: 正式known各表行数与status一致；91候选/CSV/FITS/GIF映射闭合、逐张解码274帧、tar全部成员与gzip CRC通过；5个部署文件hash与仓库一致；19个既有MPC/hold文件hash不变，10/26无新增MPC提交文件、无watcher。最终凭据`outputs/recovery_20261027/final_validation.json`；服务器同名证据在`data/heliolincrr/recovery_20261027/`
- remaining_limits: 原始401份中5份未生成上游L1/L2（0351/0348/0352/0345/0349），本次处理了全部现有396份L2，缺失清单在`input_completeness.json`；既有计划14次低于30deg的问题与观测电脑拉取状态仍待独立跟进。本次授权的IERS更新、今晚计划发布、昨晚补跑和入口解耦均已完成，MPC暂停持续有效

- task: 用户授权直接恢复IERS、当晚计划和10/26处理，并解耦两条流程、保持MPC暂停
- files_changed: `survey/astro_utils.py`同步现生产自动缓存配置；新增`survey/import_iers.py`；修改`heliolincrr/run_daily_pipeline.sh`、针对性测试、README/CHANGELOG/PLAN；证据在`outputs/recovery_20261027/`
- iers: 本机主源仍HTTP400；USNO与Astropy官方维护仓库均下载成功，选择更新的USNO表，预测起点2026-10-23/MJD61336，20024行、末端MJD61707；SHA256=95a61292c957fa74ed624bd4f7a84b1b984077e412b43ed39b99e092f38de9da。本机校验、传输校验、服务器导入/缓存hash与今晚UT1/极移检查通过，未放宽30天限制；旧缓存备份在`survey/runtime/iers_backups/20261027T081258847508Z`
- plan_recovery: 隔离历史副本运行今晚CLI成功、无警告；16:14:39正式wrapper成功，501曝光/113独立场/167个cycle-field组合，每组合3次；UTC10:14:35..21:30:35。runtime/日期发布/current三个TXT同hash=86ec6ffa431e6b6225ef8104c3a4331200b95c994ef7747dc0f35606e55e6e06；未插入后随，active=0。观测电脑端拉取仍需其本地证据
- plan_quality_limit: 独立本机用同一新IERS表重算，时间递增/日期/重复次数/月距metadata一致且全部满足月距，最小余量0.05093deg；既有窗口50%可见筛选并非逐曝光30deg硬切，14行低于30deg、最低24.234deg，明细留`plan_validation.json`，本次不改既有天区策略。首次服务器向量QA进程segfault，转本机同表重算完成；正式scheduler标量时刻运行正常
- decoupling: survey与processing各自保留退出码，survey非零仍继续处理、整轮最终非零；正常7夜恢复和单夜模式都隔离错误，保留Bash errexit；新增`ENABLE_SURVEY_PLAN=0`支持仅补数据。原子部署前核对旧hash并备份到服务器`data/heliolincrr/recovery_20261027/`
- validation: 本机及服务器heliolinc各6项daily/hold/失败隔离回归通过；Python编译/bash-n/diff-check通过；新鲜表dry-run通过、过期日期输入拒绝。19个既有MPC/hold文件hash不变；新脚本不改变上报策略
- recovery_in_progress: 16:15:08以`ENABLE_SURVEY_PLAN=0 ENABLE_RECOVERY_PROCESSING=0 START_SUBMIT_WATCHER=0`补10/26；396个L2全部manifest保留，无错夜/缺时间；Slurm array255223/finalize255224，24并发，submit=false。日志`data/heliolincrr/recovery_20261027/processing_recovery.log`；等待known完成后自动进入unknown与复核包生成
- next_step: 等待并验收396帧known、unknown筛选/复核包完整性及保护文件hash，再记录最终恢复结果；MPC hold继续保留

- task: 只读巡检近期每日运行，核实用户反馈的计划未更新及昨晚处理结果缺失
- files_changed: WORKLOG.md、PLAN.md；日志、只读检查脚本、逐日状态快照保存到 `outputs/runtime_check_20261027/`，不提交运行产物；未改生产代码、缓存、计划或数据
- commands_run: git status/branch/fetch/log、origin/main 对比（当前分支无 upstream，ahead27/behind0）；默认 SSH 检查 cron、survey/daily/known 日志、计划 SHA256、raw/L2/L4、known status/review manifest、IERS 缓存元数据、Slurm 与磁盘
- findings: 10/18–24 survey 均成功；10/25、26、27 的 09:00 任务均以 exit1 退出。IERS 缓存预测起点 MJD61308=2026-09-25，超过 auto_max_age=30；主下载源 HTTP400、USNO 备用源 DNS/超时失败，随后 local_night_window_utc 的 UT1 转换抛 ValueError。表尾到 2027-10-02 不代表预测足够新鲜
- plan: runtime 与发布目录均无 20261025/26/27_plan；`/pipeline/xiaoyunao/script/current_plan.txt` 仍为10/24 09:00:30的495行，与20261024_plan及runtime TXT逐字节/SHA一致（7555c29d57d621ca84ca495b45ce7f30354aea99155434a1dafe1e3e02359686）；TXT不含观测日期，直接拿current文件可能误用旧表。未验证观测电脑本地文件
- processing: 总入口 set-e 先执行survey，失败使known/unknown整段未启动；10/26已有401个MP原始文件、396个MP L2文件，L4为空，无known状态/当日处理日志/unknown复核包。10/22–25未发现MP raw/L2。10/18–21 known status均标complete，复核包分别95/73/24/53条、缺GIF均0；本轮仅做状态/日志巡检，未重新核验全部测量质量
- validation: 连续三天原始异常日志与入口执行顺序闭合；旧表三处hash一致；确认10/26数据存在而下游产物不存在。10/19–24 daily日志无ERROR/WARN/Traceback；磁盘有充足剩余，cron每天自然触发，非cron漏跑。MPC_SUBMISSION_HOLD仍存在
- remaining_issues: IERS刷新失败尚未修复，今晚计划亦缺失，10/26处理待恢复；本分支astro_utils仍为10/19维护前版本，不得用它覆盖生产，部署基线在独立nightly-maintenance工作树/2bce0a18
- next_step: 以现生产维护基线更新并验证可靠的新鲜IERS数据；隔离生成并验收当晚计划后发布，再补10/26 known/unknown，保持MPC暂停；将survey失败与科学处理解耦并增加计划日期新鲜度检查，避免同类故障同时阻断两链

## 2026-10-22

- task: 按用户补充将小RA范围放宽到2deg，重新检查直接样本与匹配耗时
- files_changed: `survey/investigate_small_ra.py`、`survey/README.md`、WORKLOG/PLAN/CHANGELOG；新产物另存 `outputs/slew_calibration_20261022/expanded/ra_under2/`，旧<1deg结果保留
- commands_run: `python3 -m py_compile survey/investigate_small_ra.py`；离线调查 `--use-archive --direct-ra-max 2 --output .../ra_under2`；70对原始header独立算术/严格邻接复核、原队列一致性和新分层效应独立重算；图目视检查
- findings: RA非零<2且Dec<2、两端约30s、唯一曝光且标准指向共70对/13夜/6种几何（原<1为14对/5夜，新增加56对）。实际Dec均<0.81deg，RA0.396/0.763/1.105/1.294/1.469/1.851deg；各组T中位17.352/18.121/19.969/21.849/23.015/23.505s；全部范围16.114..26.025s。T扣除前帧曝光与14.47s读出，筛选没有正时间上限，未见这批样本的长耗时分支
- conditional_comparison: 同夜/0.5deg Dec层（每组>=5对），RA<2 vs2..3共26夜483/300对，耗时差+0.02936s、整夜bootstrap95%[-0.11461,+0.18226]；1..2 vs2..3共18夜241/211对，-0.01805s、区间[-0.27114,+0.18696]。原<1/<0.1/<0.03队列及正常模型数值不变；主比较未检出额外总耗时上升
- validation: 70对全部从冻结原始header重算时间/RA跨零/Dec，邻接与质量标志通过；14对旧样本完全保留；6种角度仅报告时四舍五入，数值计算仍用原精度；新统计独立重算通过，PNG/PDF导出及PNG目视通过。源码与离线输出有hash记录，未再读取远程像素或改变生产参数
- remaining_issues: 仅6种小角度几何，<1deg仍14对；同时Dec运动与端点时间不能确认中途往复修正，未检出慢分支不能排除偶发微调故障
- next_step: 交付2deg范围证据图与结果，后续若需机械成因再核对控制/编码器日志

- task: 按用户要求绘制仅RA/Dec两个拟合子图，并扩展至全部近一年可用巡天文件调查小RA慢分支
- files_changed: `survey/analyze_slew.py`, 新增 `collect_slew_archive.py`、`investigate_small_ra.py`，更新README/WORKLOG/PLAN/CHANGELOG；所有快照、逐帧/逐对CSV、PNG/PDF、核验在 `outputs/slew_calibration_20261022/expanded/`，一周双子图在 `week/slew_axis_fits.*`
- commands_run: git状态/分支/fetch/log；SSH清点20251101..20261021所有OBJ文件；服务器现用1855天区表筛选后核验原始header；复用11388份快照、8线程只读主header块补齐39644份；另读7146份其他科学流及邻帧header；近期留整夜正常拟合、全年同夜/Dec分层比较、500次整夜bootstrap
- figure: 一周2037对绘为1×2 RA/Dec拟合图，去除验证/残差两个下方子图；新增近期30夜9835对同款双子图。PNG及矢量PDF均保留；未裁剪原位图，也未改生产调度
- coverage: 全部文件索引184夜60503个FITS；MP文件164夜51032份，51022份可读、10份不可读（抽核为空文件），50210对严格连续MP曝光。查出273份重复时序记录（12/25→26为166份，4/13→14为107份，所有重复组header SHA一致），主比较隔离别名及相邻对，不跨删失帧重接；去重后50749份唯一可读曝光键。全年header对服务器天区表核对只有5份非标准/陈旧指向，主比较剔除其相邻对并保留审计；不能用仓库旧equatorial天区表代替现场表
- direct_evidence: 全年实际header确认仅14对RA非零<1deg且Dec<2deg的正式30s转场，跨5夜、两组几何。RA0.39629deg：8对，Dec0.17257deg，T中位17.352s/16.114..19.317；RA0.76317deg：6对，Dec0.33138deg，T中位18.121s/16.902..19.978。T均扣除曝光和14.47s读出；未见这两角度的分钟级慢分支，不能以两角度拟合完整微调曲线
- conditional_comparison: 两端均30s、正时间、不跨坏帧/非标准指向；保留>180s长等待。在同夜、0.5deg Dec位移层中至少各5个样本对照。RA<1 vs1..3deg：92夜，3882/2542对，组内中位耗时差加权均值+0.0218s，整夜bootstrap95%[-0.0613,+0.0985]；>5s额外等待率差-0.1594个百分点，区间[-0.8635,+0.3788]个百分点
- finer_angles: RA<0.1 vs0.3..1deg：49夜，661/1559对，时间差+0.0496s，95%[-0.0602,+0.1772]；RA<0.03对照仅12夜108/479对，时间差-0.0223s、95%[-0.2866,+0.2246]。未检出小RA系统性额外变慢/等待率升高；属于所选观测几何条件关联，不是机械轴置信带或卡顿成因确认
- ancillary_limits: 其他科学程序探针7146份无读取错误，只找到2个非零RA小角度/小Dec转场（EB1538，0.25/0.125deg，120s曝光），T216.989/227.488s；同流零净位移也有109.998s等待，保持单列，不能混入自动巡天轴速拟合。同场零净位移990对中66对T>30s，端点不能确认是否重发goto或中途修正
- normal_extension: 20260829..20261021的32个有OBJ日期中30夜可拟合，9835对；T=9.24145+max(11.92277sqrtRA,12.22922sqrtDec)，留整夜绝对误差中位0.4971s、P90=1.2592s。该正常拟合不用于将所有小RA转场直接标为无异常
- validation: py_compile；快速header读取与astropy.getheader抽核20份完全一致；匹配效应合成恢复、RA跨零/同字段差值、零事件bootstrap退化防护通过；全年计数/来源唯一性/重复时序隔离/邻接和50对原始pair算术、匹配统计独立重算、最终图目视验证已完成；去重不改变主对照结果；原始图像与生产参数未改
- remaining_issues: 已穷尽这段可用巡天归档；可分离的RA<0.1deg运动仍缺少小Dec对照，微调若在Dec到位前完成将被遮蔽。没有检出普遍慢分支不等同排除偶发控制振荡，净指向差不能重建中途往复路径
- next_step: 双子图与全年调查交付；若要确认具体控制故障，下一步对照现有到位/控制/编码器日志及已定位长间隔，不继续用同类重复小RA大Dec样本冒充独立轴速标定

- task: 将slew标定扩展到20261015–20261021一周，检验巡天模式、跨夜稳定性和小RA微调候选分支
- files_changed: `survey/analyze_slew.py`, `survey/README.md`, `WORKLOG.md`, `PLAN.md`, `CHANGELOG.md`；7份header快照与全部新产物在 `outputs/slew_calibration_20261022/week/` 及其父目录，不提交运行产物
- commands_run: git状态/分支/fetch/log；SSH默认Python只读提取六个新日期（2个空日期），复用10/21快照；7种基础+3种非单调小RA候选稳健拟合，天区转场/时间块5折及留整夜验证，500次整夜bootstrap，机械vmax及微调幅度剖面，重复转场对照与几何敏感性；再次SSH核实服务器scheduler按RA排序
- coverage: 7个日历夜中10/15、18、19、20、21有OBJ，16/17无OBJ；2050帧=2044标准MP+6非标准帧。2037有效转场；5个每夜首帧、6个非标准边界、2个>180s科学间隔单列；无序号缺帧/header失败，DATE逐帧为OBS_DATE向下取整秒
- result: `T=9.1148+max(11.9542*sqrt(dRA),12.3044*sqrt(dDec))`，角度deg/时间s，T已减前帧曝光与14.47s读出；117对RA/1920对Dec主导，Dec94.26%。现行场序按RA排序，与多数小RA、大Dec转场的观测几何一致；轴标签仍以模型为条件
- cross_night: 平方根留整夜绝对误差中位0.5296s/P90=1.2928s，恒速线性0.8774/2.1722s；逐夜留出中位0.501..0.551、P90=1.218..1.346s。全样本RMSE4.8176s，保留14个|residual|>5s异常；所有2037对均进入稳健拟合/验证
- uncertainty: 500次整夜bootstrap条件95%区间t0[8.952,9.256]、kRA[11.850,12.053]、kDec[12.252,12.352]，仅5个实际夜次，不包含硬件系统误差。纳入357.972/212.985s两个长间隔后参数[9.11795,11.95329,12.30375]，常规间隔上限不主导正常分支
- micro_branch: RA<1deg共1682对，最小RA0.00275deg；对应Dec至少2.496deg，RA<1且Dec<2仍0对。0.1/0.3/1deg尺度的非单调附加延迟候选没有实质跨夜预测提升，幅度剖面存在遮蔽区，不能将最优幅度当实测微调时间
- repeat_controls: 10/20的1594→1855，RA0.09746deg/Dec5.89214deg，T135.131s，其他23次通常约38.4s；0555→0958，RA0.353deg/Dec8.03555deg，T161.097s，其他8次约43s。确认偶发额外等待，但header不能独立归因于RA、控制振荡或天气/软件
- vmax_limit: 梯形模型全样本RA v≈0.706deg/s；移除仅5个RA>30deg样本后优化器可返回≈3.10且速度上限失去约束，移除重复0937→0955也变≈1.09。复杂模型未实质改善留整夜预测，不将该值报告为机械最高速度
- validation: py_compile；合成非单调分支可恢复参数、零RA位移不触发候选延迟、跨零、独立重算5个留出夜预测和统计闭合通过；4张最终PNG目视检查，修正微调图标题裁切与symlog标注；原始文件只读、生产调度参数未改
- remaining_issues: 尚不能分离小RA微调时间或确认机械峰速；少量长耗时需控制日志解释，不能以低典型误差忽略长尾
- next_step: 本次周测试完成；可用公式描述本周正常转场，若要确认微调机制，优先对照已定位异常时刻的控制/编码器/到位日志；进一步加普通巡天夜数仍需关注独立几何覆盖

- task: 按用户补充复核RA小角度可能反复微调/卡顿，修正单调模型的解释边界
- files_changed: `survey/README.md`, `WORKLOG.md`, `PLAN.md`；新增小RA分箱CSV及可辨识性JSON至现有one_night产物目录；未改拟合参数或生产代码
- commands_run: 复查461对的RA分箱、Dec位移、交叉验证残差；构造被max完全遮蔽的附加RA延迟，逐箱独立数值核验预测不变
- findings: RA<1deg共393对，Dec位移2.573..17.227deg；RA<1deg且Dec<2deg为0对。最小RA位移0.06983deg，更小角度无样本。旧模型的RA/Dec主导标签以单调假设为条件，不能当作微调慢分支不存在的证据
- validation: RA0.2..0.5deg的228对，即使在旧模型RA分量上统一增加11.84s，max后的整段耗时仍完全不变；该数字是构造的不可辨识性示例，不是实测微调延迟。其余小RA分箱同样存在遮蔽区间
- interpretation: 用户报告是重要先验；RA小角度可以有非单调微调/等待分支，不能强制sqrt外推到该区间。端点header只能反映总耗时，不能确认是否反复修正、回差或具体控制故障
- remaining_issues: 本夜不能独立标定小RA微调耗时；正常分支拟合与交叉验证数值保持，机械解释及主导轴标签须附条件
- next_step: 若继续小角度分支标定，在已允许的一周范围优先寻找RA小且Dec也小的转场，匹配Dec位移及移动方向比较；缺这种几何覆盖时，仅增加重复曝光不能解决可辨识性，需控制日志/编码器或已有单轴原始测试

- task: 按用户收窄范围，用20261021一夜真实巡天header精细标定slew，先不扩周
- files_changed: 新增 `survey/extract_slew_headers.py`, `survey/analyze_slew.py`；更新 `survey/README.md`, `WORKLOG.md`, `PLAN.md`；快照/CSV/JSON/PNG/PDF位于 `outputs/slew_calibration_20261022/`，不提交产物
- commands_run: SSH默认Python只读提取全部OBJ主header；本机py_compile、稳健多模型拟合、按110种有向天区转场分组及连续时间块各5折验证、300次15转场块bootstrap、两轴vmax剖面；独立合成/边界检查与图片目视验收
- data: 463帧=462标准MP+1测试帧，序号41..503连续、header错误0；461对连续科学曝光全部进入稳健拟合/验证，无按残差删点。OBS_DATE有毫秒；DATE逐帧恰为其向下取整秒，时间差差异std0.393s；同字段固定时间偏移做差抵消
- result: `T=9.102+max(12.086*sqrt(dRA),12.369*sqrt(dDec))`，角度deg、时间s，T已减前帧曝光与14.47s读出。RA/Dec主导27/434对（模型判断）；主导角范围RA2.27..62.05deg、Dec2.55..20.00deg，长RA端稀疏
- validation: 平方根模型天区分组CV绝对误差中位0.523s/P90=1.400s，恒速并行线性0.800/2.068s；连续时间CV为0.532/1.373s。自由幂律指数约0.557/0.554，复杂梯形模型未明显改善预测；平方根为本次选定的简约有效模型。全样本CV RMSE5.284s，长尾不能用典型误差掩盖
- uncertainty: 300次块bootstrap条件95%区间t0[8.872,9.358]、kRA[11.957,12.333]、kDec[12.258,12.475]；仅反映本夜/模型统计变化。改用TEL坐标系数差<0.001；读出均值±1s只平移t0∓1s。两轴vmax高速端目标函数平坦，不能报告机械最高速度；sqrt形状与加减速主导一致，但不是独立加速度实测
- anomalies: 0168→0169=-15.82s、0217→0218=+108.33s、0437→0438=+18.50s、0442→0443=-14.44s（相对模型）；原始header目标和实际坐标均正常，原因未明。两次短时偏差接近一个读出时间，不能据此认定读出重叠或改写用户给定假设
- validation_details: RA跨零、无噪声参数恢复、梯形分段连续性、固定时标偏移抵消、测试帧打断邻接均通过；最终两张PNG逐张目视通过；未改生产脚本/调度参数/观测数据
- remaining_issues: 一夜可标定常见角度的有效平均速度/耗时，不能确认机械峰值、极小位移或跨夜稳定性；常数项不等同于直接测得稳定时间
- next_step: 本次一夜试验完成；若后续需要跨夜泛化或机械vmax，按用户允许扩最近一周并优先检查大角度RA/Dec转场与分段速度可辨识性，不仅增加重复小角度样本

- task: 判断能否仅从巡天相邻曝光 header 反推 RA/Dec slew 速度
- files_changed: `WORKLOG.md`, `PLAN.md`；未改生产程序或原始数据
- commands_run: git status/branch/fetch/log（fetch成功；当前分支无upstream，相对origin/main ahead21/behind0）；SSH只读检查20261021原始FITS的11份header及服务器survey配置
- findings: raw含DATE（注释为UTC开快门、整数秒）、OBS_DATE（毫秒、注释为控制系统发送时刻）、EXPOSURE、OBJ_RA/DEC、TEL_RA/DEC、HOURANG/OBLST；RA数值按小时解释。服务器scheduler仍固定readout15s/slew35s。用户给定读出均值14.47s且读出不slew
- validation: 按序号抽查最早8帧，DATE递增；首两次目标位移分别为(2.691°,0.1049°)/(0.8205°,2.6366°)，减前帧EXPOSURE及14.47s后剩27.527/31.527s。仅为样本核验，未测得机械速度或完成全夜拟合
- method: 在赤道仪且两轴同时启动/独立到位的假设下，整体拟合T=t0+max(|ΔRA|/vRA,|ΔDec|/vDec)，不预标主导轴；轴角不乘cos(dec)，天空角距另算。真实机械RA位移还涉及HA/LST与跟踪定义；加减速、稳定/等待及读出波动可能混入T
- remaining_issues: 两轴是否并行、时标语义、固定开销、位移范围/主导分支覆盖尚待核实；单对曝光不足以唯一反演，纯运动速度/加速度不能由端点时间直接确定
- next_step: 如继续数值标定，提取完整曝光流并核验时标，先拟合含固定开销的两轴有效模型，检查两分支覆盖、残差与可辨识性，再决定是否增加加速度项；暂不修改调度参数

## 2026-10-19

- task: 按用户指定删原图11/13/14，换9月天区及双筛选真源，图10纵轴改0–1，并补充GOTTA联合光变研究
- files_changed: `WORKLOG.md`, `PLAN.md`；原路径Word改为12页/13图；`expanded/`新增9月宽场、00001mX原生裁切/筛选证据/绘图脚本；16图旧稿与builder已备份
- commands_run: git status/branch/fetch/log及项目记忆；fetch遇GitHub TLS失败，未影响本地编辑；只读查看 `gotta_asteroid_1/revise1/main.tex` 及WORKLOG/PLAN；SSH读取20260901 L1和当前筛选、人审表；目标重绘、bundled python-docx及render_docx
- findings: 图1选择20260901 `OBJ_MP_1318_0151`（Kazbegi/Al Chwarizmi/2004 CZ50/2000 WT12）；原图15改为00001mX（现图12），约17.20等、28.64角秒/小时、61分钟三帧；现行serial-morphology-psf-20261011报告三帧形态与PSF均normal，人审is_real=1，raw SHA与筛选一致
- content: 删除三图但保留相关科学统计文字；GOTTA部分补充原型望远镜和兴隆施密特的联合光变、LS/PDM及P/2P、24目标先导样本和12/12分类；未自行改合作者负责的物理周期或不确定度，未改GOTTA项目
- validation: 两个天测残差面板纵轴0–1；三幅替换图逐图检查；最终12页全部目视通过，13幅图连续编号，已删图hash不在DOCX；无表格/页眉页脚/手动分页；SHA256 `2ad4f7c70d268dc636aa4d6bba1d9619709ce17cd74ecdd7206540e63eb2962d`
- remaining_issues: 无文档交付阻塞；生产程序/数据/人审/hold未改
- next_step: 以本次13图稿为当前交付，按用户后续修改继续处理

- task: 按用户反馈恢复论文的完整科学内容，扩充已知小行星/未知候选统计并新增streak示意，保留纯中文正文加英文图
- files_changed: `WORKLOG.md`, `PLAN.md`；当前Word仍为 `outputs/exhibition_20261019/SHARP小行星巡天项目_中文介绍_20261019.docx`；新增脚本/数据/16图及验收位于 `expanded/`，四图旧稿已备份
- commands_run: 逐项核对论文12图与科学章节；SSH只读提取当前轨道/候选/逐帧预报和L1图像；Python重算/原论文函数制图；bundled python-docx生成及render_docx两轮；三人分担全部14页目视检查
- known_results: 727133条/75967颗；主带72829、近地207；角速度中位28.28角秒/小时、太阳距角151.49度、日心/地心距离2.51/1.65 AU；名义匹配727127/15733526=4.62%；残差中位0.252角秒；至少2夜43763颗
- candidate_results: 初选9538条；当前人工接受且排除既有假源/当前规则reject后保留84条、269次测量、47夜，其中6条对应C/2025 Y1；弧长中位75.76分钟、拟合RMS 0.155角秒、星等17.99、角速度17.37角秒/小时；00001L5三帧直接取20261013 L1
- observing_results: 49853帧/161夜/1444天区；沿论文NSIDE512 footprint并集算法重算面积10480.8105平方度；新增月度统计、20261018宽场及四个真实目标裁切
- scientific_fixes: 太阳距角采用同一地心GCRS目标与太阳方向，修正旧脚本转ICRS导致的原点混淆；分开表述不同天体的最大180次测量与最多25夜；streak明确为相同总光量的PSF运动卷积合成示意，不虚构机器学习性能
- validation: 论文12幅图对应内容均有当前图；新增月度/名义匹配比例/候选亮度速度/streak共16图；14页全部目视通过，正文4477字符，无表格/页眉页脚/手动分页；最终DOCX SHA256 `30775a85cafe94b80782081954a4722accd12c3eb58e4917efa7c7ed40e70c39`
- remaining_issues: 无本次文稿阻塞；光变、图像相减、多夜及streak研究仅按实际进展叙述；生产程序/数据/人工决定/MPC hold未改
- next_step: 以扩充的16图稿为当前交付；后续按用户意见修订或沿论文样式更新数据

- task: 按用户论文初稿修订展示Word为纯中文正文加图，取消报告排版/来源与审计说明，补充多夜HelioLinC和streak机器学习
- files_changed: `WORKLOG.md`, `PLAN.md`；最终稿 `outputs/exhibition_20261019/SHARP小行星巡天项目_中文介绍_20261019.docx`，新数据/绘图脚本/4图/验收在 `revision/`，初版保留
- commands_run: 读取用户20260830论文PDF及原绘图脚本；SSH只读重提727133行所需列和10/18 Hapke三幅L1原生280像素裁切；运行原fig03及相同photometry/revisit绘图段；bundled python-docx和render_docx
- key_findings: 实际论文科学图为Times New Roman/rainbow/viridis等redraw脚本风格；新HEALPix NSIDE64全计数727133、对象75967、至少2夜43763；三帧保持原review灰度/绿色十字/DejaVu Serif，原点0定位验证通过
- content: 只保留项目科学叙述和最新主要观测数字；加入15日窗口多夜关联及streak机器学习研究，不添加训练性能或多夜成功数量；图注孔径星等不误称实际g滤光片
- validation: 三张统计图原绘图段/字体及合计检查通过；最终4页全部目视检查，4幅英文图，无表格、页眉页脚、手动分页；DOCX SHA256 `5d238fdb962884e8d000d9c76b721805e5875735c8cd46b41e1ca9bfe5e7d4b0`
- remaining_issues: 无本次文档交付阻塞；生产状态和MPC hold未改
- next_step: 以此纯文本加图稿为当前交付；后续按用户文字修改继续沿用论文插图样式，更新数据重绘

- task: 为正在进行的 SMT 黄道面小行星巡天制作中文 Word 展板内容稿，全部图表按服务器最新数据重绘
- files_changed: `WORKLOG.md`, `PLAN.md`；交付、只读提取脚本、快照、6幅PNG/SVG及渲染验收均在 `outputs/exhibition_20261019/`，不提交运行/图像产物
- commands_run: git status/branch/fetch/log；当前分支无 upstream，相对 origin/main ahead17/behind0，未合并其他工作分支；读取 `codex/mpc-incident-20261011` 的最新巡检记录；SSH只读列举raw/L2、读取逐夜known/unknown与L1；本地重新制图、bundled python-docx生成及render_docx逐页验收
- findings: 截至20261018，标准raw49853帧/161夜/1444场，标准L2=49169，全部MP L2=49535（158夜）；known157夜727133匹配行/75967目录身份，43763个身份至少2夜；累计表8个关键列逐夜精确一致。匹配行含6条同身份重复和11条同检测多身份额外行，未称独立发现/完整高质量天测
- screening: 20260830..20261015的25份报告共1873条=reject1021/pass303/review549；可人工852。20261018的255条触发>200数量门控，未进入完整筛选/复核，不并入分母；MPC hold仍在
- figures: 最新raw天区图、当前流程图、月度曝光与known累计、known跨夜次数、20261018 (3549) Hapke真实三帧、近期候选分流；三帧从L1重新裁切并对齐天球窗口，未复用旧图/GIF
- validation: 核对各层算术、known逐列一致性、25份筛选输入SHA；独立文案审查后修正流程顺序/重筛措辞；7页最终PNG全部目视通过，DOCX内6幅图无缺失。首次渲染缺中文字体，任务级fontconfig指向系统字体后解决，未改生产环境
- deliverable: `outputs/exhibition_20261019/SMT小行星巡天项目_中文展板内容与最新统计_20261019.docx`；核验 `qa/final_validation.json`；附可直接上展板的中文短文、来源索引和统计边界
- remaining_issues: 展板尺寸、单位署名/标识尚未指定；本次为内容与图表Word稿。生产质量问题和hold均保留，未重跑、未发消息、未恢复上报
- next_step: 本次文档交付完成；后续按展板尺寸与团队署名安排正式大幅排版，数据更新时重跑只读提取并重新核验，不能沿用旧数

## 2026-10-11

- task: 将证据不足的 review 候选纳入常规人工核验，核实未来入口，并按用户授权准备 MPC 撤回/错误观测与台站恢复处理请求
- files_changed: 新增 `heliolincrr/unknown_review_gate.py`；修改 package/export/digest2/daily、门控测试与 README；同步 WORKLOG/PLAN/CHANGELOG
- commands_run: SSH 核对 cron/生产 SHA；16 项门控回归本机/服务器通过，39 项 digest2 回归隔离环境通过，本机 3 项 daily/hold 通过；备份后原子部署；实际复核包刷新与导出验收进行中
- key_findings: 数值筛选引擎及 PSF 缓存保持不变；pass+review 进入人工，共 747/1589，reject842 继续剔除。manifest 保留逐源 status/reason；完整人工决定和 transport 复查防止旧 CSV 绕过 reject，review 必须人工接受才能提交
- deployment: 14:48 CST 7 个文件部署，备份与 receipt 在 `/pipeline/xiaoyunao/data/heliolincrr/review_routing_deploy_20261011.u7OYWBi9`；锁定 213 个原始/审计/提交/hold 文件 hash，未改数值源码。未上报旧包刷新前备份，保留现有决定；过期 GIF 移到包外备份，有提交记录的历史包不覆盖
- schedule: 服务器 cron 每天 09:00 和 reboot recovery 调用 run_daily_pipeline -> run_daily_unknown；单夜 Step6b、existing-package 快速路径均执行筛选；快速路径新增复核路由刷新。普通 unknown 与 NEO 共用入口
- mpc_request: 已整理英文正文、34 条轨迹/108 次观测附件。33 条/105 次请求撤回或标错（4 条人工确认假源/13 次；29 条自动可疑/92 次），F5 的 3 次单列继续 hold；包含普通 unknown、精确时刻/坐标/大小写编号和历史重复批 ID；未把自动拒绝等同独立真伪确认
- external_status: Jira 门户导航成功但 DOM/AX/截图连续超时，未提交任何表单。Gmail 与 QQ 代理邮箱均未找到原信；用户明确先不用 Gmail，只用既有 `wsgp2024@163.com`。未发现已连接的 163 权限，已排队打开 163 登录页并请求用户登录；尚无邮件或工单发出
- remaining_issues: 复核包刷新/实际导出验收待完成；MPC 联系等待 163 登录或可用 Jira 操作。MPC_SUBMISSION_HOLD 继续保留，不能把此次联系视为获准恢复上报
- latest_instruction: 用户随后要求邮件正文必须先确认；任何邮件/Jira 发送均等待此次正文的明确确认。163 登录尝试未完成，未发送；凭据不写入文件、日志或 Git。实际生产 CLI 的隔离 pass+review 双目标验收已 local_validated，network_requests=0，模拟人工标签仅在临时验收目录。
- next_step: 完成服务器刷新和 hash/人审决定核验，记录最终结果；先展示正文等待用户确认，再继续 163 登录、核实原信 Reply-To 和发送/工单回执

- task: 按用户澄清改为串联接纳：形态异常直接剔除且不拟合；形态正常才做 PSF；两关均正常才进入人工环节，覆盖所有 unknown
- files_changed: `heliolincrr/unknown_morphology.py`, `tests/test_unknown_morphology.py`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`, `CHANGELOG.md`
- commands_run: SSH 核对现网源码/hold；py_compile 与本机 12 项针对性回归通过；读取上一版逐夜/逐目标审计，查阅 MPC 官方文档
- key_findings: 上版是两关均异常才剔除，与用户此次明确的串联接纳不同；新版本 `serial-morphology-psf-20261011` 保持原逐帧阈值与 >=2/3 多数规则，增加逐关原因。形态不足直接 review，形态通过而 PSF 不足也是 review；不把拟合失败当假源
- validation: 本机/服务器 heliolinc 各 12 项通过，包含形态拒绝时 PSF 不执行、形态正常时 PSF 强制执行、两关各自拒绝、缺失隔离、生产导出/打包/transport 不能绕过筛选
- deployment: 13:35 CST 原子部署 3 个文件并核对 hash；源码和 22 夜旧筛选输出均备份至 `/pipeline/xiaoyunao/data/heliolincrr/serial_morphology_deploy_20261011.s1t1upg5`；回放前 202 个受保护文件与上次完全一致，MPC hold 存在。按服务器 48 核空闲情况使用 3 夜×8 workers 回放，主 pipeline 默认仍为 4 workers
- replay_execution: 辅助预计算增加两组各 6 workers，复用同一源码与逐夜锁，历史回放并发上限 36；`ps`/`/proc/pressure/io`/mount 核实耗时主要为 NFS 原图读取，未改挂载或生产并发。约 14:25 CST 全部完成，服务器已无本次计算进程
- results: 20260830..20261010 的 22 个保存夜次共 1589 条 = reject842/pass274/review473。形态直接拒绝 761、形态不足 101；727 条形态正常全部进入 PSF，其中拒绝 81、通过 274、不足 372。剔除率 53.0%；21 个非空夜平均 40.1 条/夜、中位数 37、范围 2..125；隔离 29.8%，两关通过 17.2%。8 个无保存 catalog 的夜目录沿用缺失清单，未重建 linking
- submitted_results: 47 条已上报 = reject31/pass16/review0，规则命中 66.0%；NEO candidate 11 条 = reject10/pass1，unclassified 4 条全 reject，旧分类 unknown 32 条 = reject17/pass15。20261002–05 共 15 条 = reject14/pass1（F5 通过），Di/Do 是新增 PSF 拒绝；旧人工假源 nP 新增被 PSF 拦下，o2 被形态拦下，oI/oj 仍双通过，保留漏检证据
- final_validation: 1589 条串联路径/判定重算通过，形态结果逐条与上版一致；761 个形态拒绝及 101 个不足均未拟合，727 个正常轨迹全部尝试 PSF；22 夜输入签名有效、202 个受保护文件 hash 不变、3 个部署文件 hash 匹配。实际 20261010 复核包为 9 条/27 观测/9 GIF，tar 全部可读；20260909 旧人工接受 5 条经新门控只导出 2 条/8 观测，实际 CLI --validate 的本地 ADES/digest2 校验通过，无提交或撤回请求
- artifacts: 服务器 `/pipeline/xiaoyunao/data/heliolincrr/serial_morphology_replay_20261011`；本地 `outputs/serial_morphology_20261011/audit/` 含逐夜分关统计、全体/47 条已上报的旧新对照、31 条待看图确认清单、22 份逐帧报告与验证记录。37-member 审计包已下载、安全解包并核对 SHA256 `9cfabc4c80c20c3b28950289db8669262f8db46375b724a3d84353d7f5332e45`
- mpc_guidance: 查到官方 NEOCP Observations 工单入口 https://mpc-service.atlassian.net/servicedesk/customer/portal/12/create/160 与 General Support https://mpc-service.atlassian.net/servicedesk/customer/portal/13/create/144；可请求 MPC 核查/撤回或标错，未查到公开自动撤回接口。用户问能否撤回只作流程核实，本次未发工单/消息，也未改提交账本
- remaining_issues: 两个已有人工假源 oI/oj 仍漏检；reject 是规则筛出的疑似假源，review 是证据不足，均不等同独立真伪确认。上版 565/1589、22/47 仅保留为历史对照；不开展阈值扩展或真源误拦率试验，历史人工包/后随状态保留
- next_step: 本次串联接入及重筛已完成；维持 MPC hold。后续是否联系 MPC 撤回、处理已知漏检或研究真源保留率，按用户进一步要求执行

- task: 按用户授权将轨迹级形态 AND PSF 筛选接入主流程，并从 20260830 起回放已有 unknown；暂不扩展真源误拦概率研究
- files_changed: 新增 `heliolincrr/unknown_morphology.py`, `replay_unknown_morphology.py`, `tests/test_unknown_morphology.py`；修改单夜/daily、package、export、digest2 transport、follow-up 关联与 README；同步本日志/PLAN/CHANGELOG
- commands_run: git status/branch/fetch/log；核对服务器源码 hash，建立 `codex/unknown-morphology`；Python/Bash 语法、10 项门控回归、3 项 daily/hold 回归、服务器独立 digest2 runtime 39 项回归；5 个旧试验 stamp 拟合数值逐项对齐；真实 20260830 通过集临时 package 回放
- key_findings:
  - 固定规则沿用上次试验：形态 ratio>1.5 && Class_ANN<0.1，PSF width>1.3 && delta_chi2>=9；两套规则分别 >=2/3 帧、至少 3 帧，轨迹级 AND。只拟合形态可疑轨迹的全部曝光，不新增拖线 PSF
  - 原始 unknown JSON/FITS 保留；L4 新增 screened/quarantine JSON 和逐帧审计。pass 进正常复核，reject/review 隔离；输入/规则过期阻断，最终导出及实际 transport 重检，旧人工 1 不能绕过
  - 从正式 batch 冻结 catalog/PSV/hash 与旧收件回执/导出快照确认，20260830..20261010 已上报 unknown 为 47 条轨迹；回放工具验证提交快照与原始候选一致，单独报告通过/规则剔除/证据不足
  - 第一夜 20260830：41 条候选为 pass21/reject15/review5；6 条已上报中 pass4/reject2。临时复核包仅 21 条通过轨迹/63 观测/21 GIF，未覆盖历史复核文件
  - 全部回放完成：20260830..20261010 共 22 个有保存 catalog 的夜次（含 20260922 空表），1589 条候选 = pass839/reject565/review185；47 条正式收件轨迹 = pass25/reject22/review0，规则命中率 22/47=46.8%，不是独立确认的假源比例
  - MPC 此次质疑的 11 个 NEO 候选中 reject9/pass2，未拦住 00001EM/00001F5；20261002–05 全部 15 条已上报轨迹为 reject11/pass4
  - 复查已有人工假源标签：00001o2 被剔除，但 00001nP/00001oI/00001oj 通过；它们形态异常帧数未达多数，因此未进入 PSF，属于现规则已知漏检。带原始人工标签与 PSF 是否执行的 47 条明细在 submitted_candidates_annotated.csv；不能把 pass 当真源
  - 20260904/05/13/15/16/17/23 和 20261009 共 8 个已有夜目录没有保存的 unknown catalog，已明确列为 no_saved_catalog；本次不重建 linking/orbit，不扩展真源误拦率试验
- validation: 新增 10 项在本机/服务器 heliolinc 均通过；3 项 daily/hold 本机通过；39 项 digest2/transport 在服务器已有隔离 runtime 通过（仅模拟 transport，测试进程使用独立 hold 路径）。本机完整旧 suite 因 digest2 缺失未通过；服务器初次混用 site-packages/生产 hold 的尝试后改用正确环境完成既有回归，生产环境未安装或升级依赖
- deployment: 2026-10-11 12:34 CST，9 个源码/测试文件逐一核对原 hash、备份后原子替换，新 hash 全一致；备份 `/pipeline/xiaoyunao/data/heliolincrr/morphology_deploy_20261011.sm1jt1/backup`，receipt 同目录；README 已备份同步；MPC_SUBMISSION_HOLD 保持
- final_validation: 部署后的真实 20260830 export --validate 从旧人工接受的 6 条中过滤为 4 条/12 观测，完整本地 ADES/digest2 校验通过，network_requests=0；1589 条轨迹判定重新核算、22 份输入签名有效、202 个原始/人工/提交/hold 文件 hash 未变、9 个已部署文件 hash 匹配。所有回放/预计算进程结束，32-member 审计归档已取回并安全解包验证
- artifacts: 服务器 `/pipeline/xiaoyunao/data/heliolincrr/morphology_replay_20261011`；本地 `outputs/morphology_replay_20261011/` 含全候选/已上报/逐夜 CSV、22 份逐帧报告、audit_summary.json、verification.json 和完整 tar.gz；归档 SHA256 `1f449db71ab38cba293916a4448160bcda3978d2baa1cf1d5adb6a8d6af6f21b`；生产入口验收在 `outputs/morphology_deployment_20261011/smoke_verification.json`
- remaining_issues: 旧人工复核包显示内容保留，导出按新通过集过滤；规则存在上述已知漏检，reject 仍只称疑似假源，185 条 review 因不足以判定而隔离。未恢复 MPC 上报、未改历史标签/后随状态、未发送消息
- next_step: 本次接入与历史回放已交付；保持 MPC hold，真源误拦概率研究待用户另行提出；后续规则改进须保留本次固定版本与漏检证据

- task: 核查并修复 known ADES 两批因 rmsRA/rmsDec=0.0000 被拒收；用户明确仍不上报，鬼像筛选留在另一个对话
- files_changed: `known_asteroid/export_ades.py`, `known_asteroid/validate_ades.py`, `known_asteroid/tests/test_export_quality.py`, `known_asteroid/README.md`, `WORKLOG.md`, `PLAN.md`, `CHANGELOG.md`；原始逐行审计、修正版/排除表/校验结果保存在 `outputs/known_ades_rejection_20261011/`
- commands_run: git status/branch/fetch/log；SSH 对账 MPC ID/原始 PSV/FITS；重现旧 PSV 的 XSD 错误；py_compile、双平台质量/传输回归；默认 known Python 调用已有隔离 lxml worker 对两夜离线重导出，部署后再次烟测
- key_findings:
  - `2026-10-06T01:10:32.969_0000CF58` = 20261005；`2026-10-07T01:33:48.200_0000CFL1` = 20261006。原 PSV 分别 6759/7352 条，各 4 条坏观测；本地 ADES 2017 schema 重现邮件全部 7/8 项零误差字段错误
  - 源 FITS 的 RAErr_Win/DECErr_Win 非零；转 arcsec 后约 2.4e-5..5.7e-5，四位小数使其中 15 个字段变成 0.0000。8 条均 Flag!=0；6 条 Mag_Aper4=99 且负 flux，另 2 条 Mag_Aper4 约 2.64/2.88。exporter 只检查有限值且只对 rmsMag 检查 >0，没有 Flag/flux/99/格式化后误差门控
  - 修复：要求 Flag==0、正且有限 flux/fluxErr、有效测光/坐标/时刻，以及序列化前后严格正的三个误差；不添加人为误差下限。质量筛选与两级去重后重新要求每个对象 >=3 次观测；逐行写 excluded.csv 和统计 audit.json
  - 每个非空 PSV 在原子落盘前用固定官方 2017 XSD 本地验证；--validate 不再向 MPC 测试接口发请求；正式 transport 再验证并发送同一内存快照。服务器 known 默认 Python 没有 lxml，使用已经部署的 digest2_runtime 独立 Python 作 schema worker，没有安装/升级依赖
  - 20261005 修正版 6152 条/1559 个对象；原上报剔除 607 条，其中质量相关 339 条、其余 268 条因对象不足 3 次。20261006 修正版 6659 条/1546 个对象；剔除 693 条，其中质量相关 385 条、其余 308 条因对象不足 3 次。没有新增观测，所有保留行逐字段未变
- validation: 本机/服务器各 14 项针对性回归通过；之前 3 项 daily/hold 回归仍通过；两夜原始 PSV 分别稳定失败 7/8 项、修正版完整 XSD 通过；每对象 >=3，所有 rms 严格正且无 mag=99；生产路径重导出与隔离 PSV 逐字节一致；部署前后原 PSV/回执 hash 未变，hold 实测阻断，无 MPC 正式或测试请求
- deployment: 2026-10-11 10:08 CST；备份与纠正稿 `/pipeline/xiaoyunao/data/heliolincrr/incident_20261011_f1q_hiwq/known_ades_rejection_dsfe87d4`；新增 rejected_submissions.json 按用户邮件记录已拒收，两份旧回执作为收件证据保留；纠正稿未覆盖 L4 原件，也未重报
- remaining_issues: schema 通过不是天测科学质量保证，未拟合系统误差；这两批在 MPC 仍为 rejected；上次 20261007/08/10 补跑继续，尚未全部验收。用户已澄清封禁邮件是候选未被后随确认，不再按已知身份误判方向追查
- next_step: 保持 MPC hold；完成积压复核包验收，等待独立鬼像筛选/天测质量整改与明确恢复上报指令后再对账重报

- task: 暂停假源/PSF 研究，排查 MPC 暂停处理与新列表缺失；修复确定的 daily 中断并冻结正式提交
- files_changed: `heliolincrr/{score_unknown_digest2.py,digest2_pipeline.py,run_daily_pipeline.sh,run_daily_unknown.sh,tests/}`, `known_asteroid/{export_ades.py,run_daily.sh}`, `README.md`, `CHANGELOG.md`, `PLAN.md`, `WORKLOG.md`；证据与一次性 recovery 脚本在 `outputs/incident_20261011/`
- commands_run: git status/branch/fetch/log（origin/main 无新增，当前分支 ahead 9）；SSH 检查 cron、Slurm、daily/submit 日志、L4/复核包、计划文件与生产源码 hash；逐帧只读比对 15 条已上报轨迹；隔离测试、真实 20261006 评分回放、备份后原子部署
- key_findings:
  - 用户提供的 MPC 原文是因四批亮 NEO 候选未获定向后随确认，暂停处理台站 327 的观测并转入 whatcode；不是“确认已知小行星”或账号登录封禁的证据。四批为 0000CET4/CEe1/CEuM/CF5v，共 11 个 trkSub：AE；BL/Bx；CB/Ck/Dv；DK/DW/E5/EM/F5（均前缀 00001）
  - 20261002–05 共 15 条已上报轨迹/46 次检测（11 个 neo candidate、4 个 unclassified）均无同 frame/objID 的 mask15 记录；当夜保存的旧库预测最近也相差至少 65.27 arcsec。不能据此确认 known 漏扣，也不能据旧库排除已知身份；`astorb.dat` mtime 仍为 2026-04-02，未更新
  - 20261007–11 每天计划正常生成并发布；20261010 为 471 行，`/pipeline/xiaoyunao/script/20261010_plan.txt` 与 runtime 同 hash。20261011 为 474 行。助手实际查看路径/所指列表尚待确认
  - 20261006/00001F9 的 digest2 Raw/NoID 均复现为 `100.00000000000001`；严格 `<=100` 检查导致 20261007–11 每天重复评分失败。89 个 unknown 中其余 88 个有效。package 异常通过 `set -e` 终止整轮 daily，20261007/08/10 的 360/445/426 张 MP L2 因而未进入 known/unknown；20261009 无 MP L2
  - 修复仅允许 [0,100] 端点 1e-12 内舍入并保存未修正分数；非有限/实质越界仍阻断。daily 按夜隔离失败，失败夜内部仍立即停止，后续夜继续且整轮最终非零退出
  - 新增持久 MPC hold：`/pipeline/xiaoyunao/data/MPC_SUBMISSION_HOLD`；unknown 账本/transport 与 known formal transport 均检查；daily 在 hold 期间只提取，unknown 不启动 submit watcher。未改 cron、假源规则、人工决定或历史提交状态
- validation: 本机 3 个 daily/hold 回归通过；隔离服务器 39 个 digest2 测试与 3 个 daily/hold 测试通过；89/89 真实回放成功，其余 88 条分数记录完全一致，未生成提交批；生产 Python/Bash 语法检查及 known/unknown hold 实测通过，无 MPC POST
- deployment: 2026-10-11 09:49 CST；备份 `/pipeline/xiaoyunao/data/heliolincrr/incident_20261011_f1q_hiwq`，6 个源码新旧 hash 已记账；部署前后历史 MPC 账本与 review_submit_state hash 相同
- recovery: 20261006 package 已恢复并验收：89 个候选、269 条 obs、89/89 GIF、无缺图；89/89 分数成功，tar 98 个 members 可完整读取；历史 MPC state hash 再验未变。正在以每夜 12 个 Slurm task 上限补跑 20261007/08/10 known，随后串行 unknown；强制 hold、关闭 watcher/follow-up，逐夜检查 match 日志完成数与错误；详情 `recovery_status.json`
- independent_check: 按 JPL SB Identification 官方文档对 AE 首帧尝试 327/.1 deg halfwidth/two-pass/24 mag 查询，90s 读取超时即停止，其余对象未请求；没有获得新的独立已知身份结论，证据保存在 outputs 下，不接入生产
- remaining_issues: 本次修复只解决数值边界/调度中断与停止新提交，未解决 MPC 所指测量质量；假源研究按用户要求暂停；未向 MPC/Jira 发消息，未恢复上报；复核包补跑待验收
- next_step: 验收补跑的 manifest/GIF/评分、确认所有正式提交账本未变化；进一步身份核验或天测整改需结合具体证据推进，不把 digest2 高分当作新发现证明

## 2026-10-05

- task: 按最新“先试试”要求，隔离比较联合像形规则与追加原图 PSF 确认；未部署
- files_changed: `WORKLOG.md`, `PLAN.md`；提取/拟合/阈值对照/模板重采样脚本及 JSON/CSV/PNG 保存在 `outputs/psf_confirmation_20261005/`；生产代码、数据、人工决定及上报状态未修改
- commands_run: SSH 使用 heliolinc Python 只读提取 L1/L2；本地 `compare_psf_confirmation.py`、`summarize_comparison.py`、`check_template_sensitivity.py`；py_compile、输入身份/基线规则/模板排除/有限值断言、图件目视复核
- key_findings:
  - 样本为 5 个原候选 + Cm 的全部 19 次观测，以及原先 11 个误拦 known 三帧窗口涉及的 27 次独立观测，共 46 组/1191 个 51x51 stamps；45 组经验 PSF 有效，Honeycutt/20261004/OBJ_MP_1594_0320 只有 20 颗参考星，不足以另留验证星，记为未评估
  - 每组用最近 20 颗干净恒星建模板、5 颗留出恒星检验；225/225 留出拟合收敛，模板的留出宽化中位数 0.939–1.010。拟合以恒星 PSF 为基准比较固定宽度/自由宽度模型，没有加入快速目标拖线 PSF
  - 探索门限 `width_scale>1.3 && delta_chi2>=9`：若要求同帧同时满足原联合规则和 PSF 异常，则 CB 只命中 1/3，原 5 源只剩 4 个触发
  - 在轨迹级作 AND：原联合规则 >=2/3 帧异常，且独立 PSF 判据在全部帧中 >=2/3 异常（至少 3 帧、至少 2 帧），AE/BL/Bx/CB/Ck 仍全部触发，PSF 分别命中 2/3、3/3、3/4、2/3、3/3，Cm 为 3/3。CB 两套指标支持的帧不同，逐帧 AND 会丢失跨帧证据
  - 上述轨迹级附加条件使原 6353 个 known 窗口中的 11 个误拦窗口全部不再触发；追加 AND 不可能新增原先未触发的窗口，因此只拟合这 11 个窗口的 27 次观测，未拟合其余 6342 个窗口。Honeycutt 缺一帧 PSF，但另两帧已排除多数异常，因此没有未决窗口
  - 敏感性：宽度门限提高至 1.35 会放过 Bx；delta_chi2 提高至 16 会放过 CB。对 Bx/0237 和 CB/0179 各重采样 100 次参考星，拟合均收敛；Bx 宽度 5/50/95 百分位为 1.280/1.323/1.359，82/100 次超过当前门限；CB 为 1.417/1.435/1.463，100/100 超过门限。这里只检验模板选择敏感性，不是完整置信区间
- validation: 1191/1191 stamps 形状和有限值通过；46/46 请求与结果身份对齐；45/45 有效源不在模板内、拟合收敛且未触及检查的位移/宽度上界；225 次留出和 200 次模板重采样拟合收敛；四个诊断脚本语法检查通过，计数与输出图复核通过
- remaining_issues: 阈值及组合方式在同一小样本上探索，11 个窗口重叠，不能声称零误杀或前瞻完备率；候选尚未独立证实为 ghost；delta_chi2 不解释为已校准显著性；Bx 有边界敏感性；未评估快速/拖尾源，按用户要求不开发额外拖线 PSF
- next_step: 固定比较方案后，在独立历史夜次和更多真实/伪源上检验保留率及边界稳定性；当前结论支持 PSF 作为轨迹级二次确认，生产阈值尚未冻结。最新任务止于试验，不接入在线自动剔除

- task: 评估 PSF/像形能否拦截本次疑似 ghost，做原图拟合与三夜已知小行星隔离回放
- files_changed: `WORKLOG.md`, `PLAN.md`；5 个只读诊断/汇总脚本、原生 L1 stamps、拟合残差图和 JSON/CSV 在 `outputs/psf_feasibility_20261005/`；生产代码/阈值/真假决定/上报状态未修改
- commands_run: SSH 读取 20261002/03/04 L2 与 known matched；先比对 19 帧/378 条 known 对照，再以 6 workers 只读评分 975 张 L2；提取 5 张 L1 的 194 个 51x51 stamps；本地 scipy 经验 PSF 拟合；py_compile、独立样本/计数断言与图件目视检查
- key_findings:
  - L2 已含 `Chi2_PSF`, `FWHM`, `Class_ANN`，unknown 前处理未做像形门控；现有 `Chi2_PSF` 约 1e-11..1e-9，定义未追溯，不能当作标准约化 chi-square 套固定阈值
  - 原图试验：每帧最近的 20 颗孤立高信噪比恒星构建经验 PSF（最远约 554–1459 pix），候选/已知对照未参与模板；另 50 颗恒星独立检验。共拟合 5 个候选单帧、39 个已知小行星单帧、50 颗留出恒星，94/94 拟合收敛
  - AE/BL/Bx/CB/Ck 相对经验 PSF 的自由宽化系数约 2.01/1.46/1.55/1.44/1.87；50 颗留出恒星约 0.92–1.04。候选固定 PSF 的约化 chi-square 仍约 0.99–1.55，qfit 与暗弱 known 有重叠，故单独 chi-square/qfit 无法可靠剔除
  - 探索规则：同帧局部干净恒星 FWHM 中位数归一化后 ratio>1.5 且 Class_ANN<0.1，至少 3 次有效观测、至少 2 次且 >=2/3 帧同时异常才标记轨迹。AE/BL/Bx/CB/Ck 分别命中 2/3、3/3、3/4、2/3、3/3，追加 Cm 为 3/3；这是风险标记，不是 ghost 成因或天体真伪确认
  - 三夜共 18,156 条 known match；Flag=0、14<Mag_PSF<21 后 16,982 条参与评分，314 条缺足够局部参考星，211 条检测触发单帧规则
  - 按 object-night 汇总，3022 组 >=3 次有效检测中 1 组触发；该分母会被长序列稀释，不能直接等同于三点 tracklet 误杀率
  - 更贴近 unknown 的验证：按同一已知天体时间排序，取连续三帧、跨度 <=2 h、参考星均有效的 6353 个窗口，11 个触发（0.173%，涉及 8 个 object-night）。这些窗口重叠且相关，不是独立抽样或未来 NEO 完备率保证；已知匹配身份沿用生产匹配结果
- validation: 194/194 原生 stamps 形状/有限值通过；94/94 独立测试源不在各自 20 星模板内，拟合收敛且指标有限；三夜评分去重、总数和窗口统计对账通过；5 个诊断脚本 parse 通过；残差图只展示圆形拟合区域，已目视复核
- remaining_issues: 尚未验证快移 NEO/拖线 PSF、彗星、拥挤重叠及跨季节数据；未追溯原 Chi2_PSF 定义；尚未把原图 PSF 残差计算批量接入生产；假源样本仍小且未确认成因，不可声称所有鬼像都能清除
- next_step: 将像形作为上报前可解释的风险隔离条件，保留原始检测；先回看 11 个误拦窗口并补拖线/混合源模型及历史/注入测试，再决定生产门控。当前证据支持隔离复核，不支持永久自动删源

- task: 核查同行反馈未被后随找回的 `00001AE/BL/Bx/CB/Ck`，提取原始 GIF 和逐帧截图，排查 tracklet 伪源线索
- files_changed: `WORKLOG.md`, `PLAN.md`；原始 GIF、截图、复核/上报证据和只读诊断脚本保存在 `outputs/tracklet_audit_20261005/`；服务器代码、人工决定、提交和 follow-up 状态未改
- commands_run: git status/branch/fetch/log（当前分支比 origin/main 前进 6 commits，无远端待合并提交）；SSH/SCP 读取三夜 review package、L4 JSON/PSV/逐批收件账本、16 张 L2 星表局部邻星与 Gaia；对源外邻星做 RANSAC+迭代裁剪仿射像素配准；Pillow 原始 GIF 逐帧截取；SHA-256 和 ZIP CRC 检查
- key_findings:
  - 映射：AE=20261002/link254；BL=20261003/link725；Bx=20261003/link590；CB=20261004/link390；Ck=20261004/link98。五源均在人工接受集和正式 neo candidate 收件账本内；未发现这五项编号/观测映射串错
  - 5 张 GIF 共 16 个不同曝光帧，源文件完整；本地/服务器 5 个相关生产源码 hash 一致
  - 初看 AE/BL/Ck 近似静止的印象被定量配准推翻：AE/BL/Bx/CB/Ck 相对恒星速度分别约 14.71/15.23/28.71/23.23/19.74 arcsec/h，与星表运动一致。每个非参考帧使用 234–394 颗邻星，配准 RMS 0.14–0.17 pixel；不能归因为整场 WCS 平移或把它们直接判作静止恒星
  - 仍有共同伪影疑点：候选 FWHM / 同帧局部 15<Mag_PSF<19、MagErr_PSF<0.1 源的 FWHM 中位数，AE=1.72–2.42、BL=1.46–1.71、Bx=1.56–1.74、CB=1.16–1.84、Ck=2.06–2.90；这些慢速源在 30 s 曝光内的预测拖线只有约 0.12–0.24 arcsec
  - 候选在探测器上的首末帧位移，与仿射配准推得的局部恒星漂移近乎反向（方向余弦 -0.88 至 -0.99），提示随指向变化的反射/ghost 等伪影，尚未找到具体母星或光学/图减成因
  - 次夜 20261004/link111=`00001Cm` 在 Bx 同一天区呈近似重复轨迹；按相同 UTC 时刻在 Bx 前夜弧内插值，三点相距约 2.1/4.1/5.4 arcsec。这是异常重复线索，不是已确认跨夜关联，也不能仅凭单夜线性外推排除真实近地天体
  - `mask_gaia.py` 做 Flag/Mag/Gaia/整帧残留门控，`make_tracklet_linreproj.py` 保留 FWHM 但不按像形筛选；当前链路缺少针对这类移动非恒星伪影的专门门控。没有证据把具体软件 bug 或五源全假作为定论
- validation: 5/5 原始 GIF 远端/本地 SHA-256 相同；16/16 GIF 帧可解码；ZIP CRC 通过；逐帧拼图和 Bx/Cm 对照图已目视检查；局部像素配准和星表运动互相一致
- remaining_issues: 需查看 L1/L0 像形与亮星/ghost 几何关系、更多同场曝光的完整轨迹；未获取同行跟随的具体目标/时刻/搜索范围，未验证其未检出原因；未更改生产筛选规则、撤回上报或向同行发送消息
- next_step: 先交付 5 GIF 和截图供同行复核；优先用 Bx/Ck/Cm 同场连续数据追溯伪影来源，再在隔离环境验证形态/ghost 门控及真实小行星保留率

## 2026-09-23

- task: 审计 digest2 上线后两晚 unknown 流程的实际运行状态
- files_changed: `WORKLOG.md`, `PLAN.md`；服务器仅同步 README/设计/说明文档，未改生产代码或数据；只读审计快照在 `outputs/digest2_health_20260923/remote_report.json`
- commands_run: git status/branch/fetch/log 与计划恢复；SSH 读取 20260921/22 复核包、评分 CSV/manifest、submit CSV、逐夜状态/账本和 20260921–23 日志；核对服务器九个已部署文件 SHA-256；对比逐目标分数；恢复 SSH 后备份旧 README 并同步三份说明文档
- key_findings:
  - 20260920 没有观测夜目录，daily 正常跳过；20260921 有 15 unknown/45 观测/15 GIF，15 个成功评分，其中 13 个 NoID NEO ≥65；CSV 与 manifest 分数逐项一致
  - 20260921 完整人工决定把 15 个全部判为 0；watcher 正常记为 `no_observations`，无正式 MPC 账本/POST，符合真假门控
  - 20260922 unknown 为 0，复核包和空评分 CSV 正常生成；未启动提交 watcher 是现有 `unknown_count=0` 分支的预期行为
  - 20260922/23 的 daily 与 unknown 日志无异常栈/ERROR/WARN；九个生产源码与部署 hash 一致；没有运行中的 digest2/unknown watcher
  - 上次 SSH 超时遗留的服务器说明文档已同步，原 README 备份在 `digest2_deploy_20260920/README_before_docsync_20260923.md`
- validation: 全部 15 条评分状态为 ok，15/15 manifest 对账一致；人工 15/15 判否；两日 pipeline 都运行至 `daily pipeline done`；docs 同步前后 SHA-256 核对
- remaining_issues: 两夜没有人工接受的 unknown，因此正式 `neo candidate` 拆批、MPC 回执与 NEOCP 后续处理尚无生产样本可验
- next_step: 首个接受真源的新夜出现后，按逐批账本和 MPC 邮件核对 `obj_type`、Submission ID 与后续处理

## 2026-09-20

- task: 按最新授权将 digest2 接入服务器 unknown 主流程，并交付原理/流程 PPT 与 Markdown
- files_changed: `heliolincrr/digest2_pipeline.py`, `ades_submit.xsd`, `ades_submit.SOURCE.md`, exporter/package/watcher/wrapper、生产测试、README/设计文档、`DIGEST2_PIPELINE_UPDATE.md`；8 页 PPT 与验证回放产物放 outputs
- commands_run: 固定官方 2017 schema；py_compile；本机/服务器各 36 项 unittest；独立 digest2 venv 离线安装；服务器真实 20260910 数据在 /tmp 回放 package/export；备份核对旧 hash 后部署；生产入口再次对临时目录本地验证；PPT Artifact Tool 创建、结构校验与逐页渲染检查
- key_findings:
  - 复核包先给全部 unknown 评分，最终接受集冻结复核决定并重算；NoID NEO >=65 自动 neo candidate，其余 unclassified；错误阻断
  - --validate 改为本地 schema/完整性/评分校验，不把 MPC 测试收件 ID 当格式通过；正式提交逐批先落 sending，明确 ID 后 received，超时/中断不自动重发
  - 修复历史 submitted 夜次因 review/manifest signature 改变而可重发的漏洞；共享状态和旧回执保护保留
  - 现有参考 schema 实为2022，不能验证2017 PSV；另取官方 a66d4963 提交的2017原文并记录来源/hash
  - runtime: /pipeline/xiaoyunao/data/heliolincrr/digest2_runtime/env；原 heliolinc 依赖未升级；备份: /pipeline/xiaoyunao/data/heliolincrr/digest2_deploy_20260920
- validation: 36/36 双平台 PASS；120目标/372观测/120 GIF 完整包回放；真实人工4目标18观测进入候选批；部署后实际生产入口 --validate PASS；7个历史已上报夜次保护通过；共享 state SHA-256 未变；此次正式 POST=0；8页PPT通过结构/字体/布局检查
- remaining_issues: 首个新夜的正式邮件/NEOCP结果待实际运行；网页分数列未新增（分数在包内CSV/JSON和manifest）；曝光起点与中点约15s的科学时间约定未修正；模型/配置升级需回放
- closeout_note: 部署后烟测成功后，SSH在额外拉取日志/上传README与说明MD时超时（10s、15s重试均失败）；不影响已完成代码部署。服务器文档镜像同步待网络恢复；部署成功回显及9个代码hash复核已保存本地 outputs/digest2_production_20260920/deployment_receipt.json
- next_step: 按原人工复核/cron入口运行，核对新夜的逐批正式回执；不重发本次历史测试数据

- task: 实测 MPC 测试接口回执，区分请求接收与字段格式验证
- files_changed: `heliolincrr/validate_neo_batches.py`, `heliolincrr/tests/test_digest2_rehearsal.py`, `heliolincrr/DIGEST2_TESTING.md`, `WORKLOG.md`, `PLAN.md`, `CHANGELOG.md`; 测试请求/回执保存在 outputs
- commands_run: git status/branch/fetch/log；构建两目标六观测格式样本；仅向 `/submit_psv_test` 发送 2 个正常分类批和 2 个损坏格式对照；py_compile 与 25 项 unittest
- key_findings:
  - `neo candidate` / `unclassified` 分别收到测试 ID `2026-09-20T03:52:14.232_00000kOY` / `2026-09-20T03:52:16.547_00000kOZ`，正文没有格式通过声明
  - 过短文本被 HTTP 400 size-range 检查拒绝；但有效长度/头部、RA=NOT_A_NUMBER 的批次仍得到 `2026-09-20T03:52:59.895_00000kOa`
  - 原分类器仅识别 Submission format valid，错误地把收件 ID 判为 rejected；修复为 test_received / format_confirmed=false，禁止自动重发且不等同于 validated
  - HTTP 4xx 明确拒绝与网络不确定状态分开记录；低分样本的临时 is_real=1 仅为格式 fixture，不修改真实复核为否的结论
- validation: 本机 25/25 PASS；保存初始误分类账本及原回执后离线重判，两条正常请求无重发；真实正式提交请求数 0，服务器主流程无改动
- remaining_issues: 即时测试 ID 不能证明 ADES 字段/schema 校验通过；尚未做真实上报或 NEOCP 发布，不能据此声称进入候选队列
- next_step: 建立独立 ADES 字段/schema 校验，再准备生产接入与正式逐批回执处理；继续保持用户要求的隔离测试边界

- task: 按用户要求实现 digest2 独立测试版，不改服务器 main pipeline
- files_changed: `heliolincrr/score_unknown_digest2.py`, `heliolincrr/validate_neo_batches.py`, `heliolincrr/tests/test_digest2_rehearsal.py`, `heliolincrr/requirements-digest2-test.txt`, `heliolincrr/DIGEST2_TESTING.md`, `heliolincrr/NEO_INTEGRATION.md`, `heliolincrr/README.md`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - git status/branch/fetch/log，创建 `codex/digest2-rehearsal`；只读 SSH 复制两夜 PSV/catalog/review 并核对 SHA-256，使用服务器 exporter 的 `build_obs_rows` 只读导出 20260910 全部未知观测到本机
  - 本机临时 venv 安装 digest2 2.8.2；py_compile；21 项 unittest；七目标/整夜评分、官方 classify_file 对照、三次重复性及分流集合检查
  - 在服务器 `/tmp/smt-digest2-rehearsal-20260920.4ihjJN` 建独立 Python 3.10 venv；PyPI 直连下载慢后改本机 wheelhouse + scp + 离线源码编译；运行相同 21 项测试及两夜 125 目标回放
- key_findings:
  - 七个 MPC 点名目标 NoID NEO 均 >=65：nF=70.9705, nP=99.4856, o2=99.7659, oI=99.8908, oj=73.5258, ua=99.9713, vy=99.2807
  - 20260910 全部 120 轨迹/372 观测：107 高分、13 低分；真实历史 CSV 只允许 4 条进入候选批、116 条被人工门控排除。单独应用 09-04 假源决定后，nP/o2/oI/oj 四条虽高分仍被排除
  - digest2 2.8.2 支持 PSV；采用官方 parser 保留 G->V 转换，并检查其是否丢行。NoID 与 Raw 不可混用，nF/oj 的 Raw 分别仅 40.65/16.92
  - 固定输入、模型、配置和 ObsCodes；缺行/缺目标/重复历元/未知站点/非有限分数显式阻断；两个批次测试状态独立落盘，超时或中断不自动重发
  - Linux/macOS 两夜 125 个目标的 Raw/NoID 分数差为 0，依赖文件 hash 与分流完全一致；服务器生产 heliolinc 仍未安装 digest2
- validation:
  - 本机和隔离服务器各 21/21 PASS；9 个历史上报目标与官方 classify_file 逐项完全一致；120 个目标三次评分一致
  - 已验证 64.9/65/65.1 边界、真假门控、残缺观测、输入/payload 改动、模拟部分失败/中断、双进程恰好各批一次和默认无网络
  - 测试前后生产 exporter/watcher hash 一致；无生产代码/定时任务/复核状态改动，无 MPC POST
- remaining_issues: 未接入正式入口/网页展示；未调用真实 MPC 测试接口；未来曝光中点约定、NEOCP 身份分流和正式逐批提交账本/旧状态迁移仍待实施。历史回放保持原时间，不等于重新确认真源
- next_step: 审阅 `heliolincrr/DIGEST2_TESTING.md` 与 `outputs/digest2_rehearsal_20260920/`；继续在隔离环境验证 MPC 测试回执，再准备正式接入补丁，按用户要求暂不部署主流程

- task: 核查 `00001nF` 的 20260909/10 后随 tracklet 是否已跨晚关联
- files_changed: `WORKLOG.md`, `PLAN.md`（仅本地记录；生产数据/代码未改）
- commands_run: 只读 SSH 核对 follow-up state、09/10 unknown daily 日志、L4 unknown JSON、Gaia-mask 星表和逐晚 tracklet FITS；对两晚后随 tracklet 做线性外推交叉检查
- key_findings:
  - 两晚各有 5 张 L2 后随星表；09/10 分别有 61/59 条两端均来自 `MP_FU_00001nF` 图像的逐晚 tracklet，但两晚 L4 unknown link 均无对应图像，`associated_links=[]`，运动模型仍只拟合 20260902 的 3 个测量点
  - 09 日数据的自动关联在 09 月 10 日 09:41 运行；全夜匹配 1 条（非本源）。10 日数据的关联在 09 月 11 日 09:46 运行；全夜匹配 3 条，但本源已于 09:00 reconcile 达到两晚成功而设为 `complete`，关联函数只遍历 `active` 源，因此未检查本源
  - `complete` 只由每晚 L2 文件数是否至少 5 决定；现有主流程只做逐晚 link，后续启发式回挂仅消费当晚 unknown link，不做原始 tracklet 的跨晚轨道拟合
  - 按 09 月 02 日三点线性外推，09/10 后随去 Gaia 星表在预测点 30″ 内均无源；两晚 61×59 条 tracklet 的互相线性外推虽有 2 对落在 30″ 内，但位置远离原目标外推轨迹，不能认定为 `00001nF`
- validation: 只读核查；未修改服务器状态、代码或观测产物，未确认目标跨晚关联
- remaining_issues: 需人工确认后随图像中的真实目标并用三夜测量做轨道/非线性拟合；修正 `complete` 源在后随数据进入 L4 前被关联逻辑排除的时序问题
- next_step: 如需继续，先定位后随图像中的同一移动源，再离线检验 09 月 02/09/10 的轨道一致性，验证后再改自动流程

- task: 调查 MPC 高 digest2 来信要求，设计 unknown 的 NEW NEO 接入
- files_changed: `heliolincrr/NEO_INTEGRATION.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: `git status/branch/fetch/log`; 阅读 unknown export/review/watcher/daily；浏览官方 digest2 教程及提交文档；GET `/submit_psv` 核对表单；SSH 连接超时
- key_findings:
  - main 与 origin/main 同为 `2dffff5e`，已有未跟踪 `outputs/` 保持不动
  - exporter 当前整批使用 `obj_type=NEO`，没有 digest2；官方表单 New NEO Candidate 实际值为 `neo candidate`
  - 分类应使用 NoID NEO >=65，保持人工真源门控；复用最终 ADES 观测输入，评分错误不能按低分放行
  - 拆批要求逐批持久化回执/去重；当前 watcher 只有整夜状态且以进程退出码推断 submitted，需要一起改造
  - 已有审计记录 unknown 时间早约 15 s；需核对当前服务器修复状态后统一评分/上报时间
- validation: 已核对官方 HTML radio value、Python API 和本地调用链；本次仅文档设计，未运行 digest2、未调用 MPC POST、未修改生产代码
- remaining_issues: SSH 无法连接，未核实生产版本/依赖及 `00001vy`、`00001ua`；网页分数展示需定位实际消费者
- next_step: 按接入设计先做服务器基线核对和七目标离线回放，再实现评分、拆批和逐批账本

## 2026-09-04

- task: 按人工复核结论停用 20260902 四个假源 follow-up，仅保留 `00001nF`
- files_changed: `WORKLOG.md`, `PLAN.md`; server runtime state/plan/plots updated
- commands_run:
  - 确认 20260904 尚无 L1/L2，备份 follow-up state、runtime/date/current 三份计划后执行人工停用
  - 将 `00001nP`, `00001o2`, `00001oI`, `00001oj` 标为 `abandoned`，原因 `human_review_false_positive`，并把当晚 attempt 标为 `cancelled`
  - 从 20260904 JSON/text/current plan 删除 20 条对应行，按每条 80 秒回收后续时间，并重新生成 7 张 cycle 图、总图和 GIF
- key_findings:
  - `00001nF` 保持 active 且今晚仍有 5 条；四个假源计划行均为 0
  - 最终计划 433 行，其中 follow-up 35 行、7 个 source；相对旧计划回收 1600 秒
  - 20260903 review 的 106 条候选全部判否，watcher 正常写入 `no_observations` 并退出；此前恢复的五夜提交状态未被覆盖
- validation:
  - runtime/date/current 三份文本计划均为 433 行且 SHA-256 相同；四个假源命中 0、`00001nF` 命中 5
  - JSON 时间非递减；新总图标题为 `total_exposures=433`, `followup_exposures=35`
  - 操作前快照保存在 `/pipeline/xiaoyunao/survey/runtime/followup/manual_pass_20260904T102257`
- remaining_issues:
  - 观测控制端是否会热加载更新后的 `current_plan.txt` 仍取决于控制端行为；本次在首条计划执行前约 9 小时完成发布
- next_step: 回复 MPC：四个目标为假源，只有 `00001nF` 尚可能真实并继续监测；后续提交前加入 digest2 检查

- task: 核查 MPC 高 digest2 提醒中 20260902 linkage 226/446 与人工“否”标签不一致
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 对比服务器 `20260902_submit.csv`、`20260902_unknown_review.csv`、review manifest、masked JSON、ADES 和 watcher 提交日志
  - 逐项核对 `linkage_id -> trkSub`，并检查两份 CSV 的时间戳、哈希、行序和全部 decision 差异
- key_findings:
  - 当前人工 review CSV 只接受 `00001nF`, `00001oj`, `00001oI`；226=`00001nP` 和 446=`00001o2` 均为 0
  - 实际用于 MPC 的 submit CSV 把上述五个目标全部写成 1；masked JSON/ADES 与该 submit CSV 一致，因此 exporter 没有映射错位
  - 两份 CSV 同为 167 行且仅 226/446 两处 decision 不同；submit CSV 10:28 写成、10:30 提交，当前 review CSV 15:29 才保存
  - 现有流程缺少 review->submit 快照的来源哈希和逐项操作审计，无法仅从服务器区分“提交快照使用旧页面状态”和“提交后再把两项改为否”
  - 226/446 已被错误的 submit 快照摄入 follow-up state，并在 20260904 最终计划中各占 5 条 exposure
- validation:
  - manifest 映射确认 226=`00001nP`、446=`00001o2`；最终 masked JSON 正好包含 submit CSV 的五个 accepted links
- remaining_issues:
  - 增加提交前 accepted 列表确认、review source hash/时间戳和不可变 submit snapshot 审计；在用户确认前不移除 226/446 的 follow-up
- next_step: 用户确认 226/446 确为误报后，告知 MPC 只确认另外三个目标，并决定是否立即从 follow-up 状态/今晚计划移除这两个源

- task: 修复多个 review watcher 并发覆写共享提交状态造成的 unknown 重复上报
- files_changed: `heliolincrr/watch_submit_reviews.py`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 在 `watch_submit_reviews.py` 中为每个 state 增加独立 `*.lock`，每轮扫描在锁内重新读取状态，并把已完成检查、MPC 提交和原子状态落盘纳入同一事务
  - 用 8 进程并发写入和 2 watcher 同 CSV dry-run 回放验证不会丢键或重复进入处理
  - 服务器短暂停止 20260903 watcher，备份旧 state，部署新版后从 `review_submit_watch.log` 恢复与当前 CSV/manifest 签名一致的首个完成记录
  - 恢复后使用原参数启动 20260903 watcher，并在服务器 `heliolinc` Python 下重复双进程 dry-run
- key_findings:
  - 状态已恢复为 `20260620`, `20260830`, `20260831`, `20260901`, `20260902` 五夜；0830/0901/0902 均为 `submitted`
  - 0830 保留首次有效 `...CANm`、记录后续重复尝试 `...CAVp`；0902 保留首次有效 `...CANi`、记录后续重复尝试 `...CAVq`；0901 恢复 `...CAW0`
  - 独立 lock 文件避免原子 rename 更换 state inode 后锁失效；锁覆盖外部提交，因而两个 watcher 不能同时通过“未提交”检查
- validation:
  - 本地和服务器双 watcher 回放均为 `concurrent_scan_exactly_once=PASS 1`；8 进程状态合并保留 8/8 个键
  - 本地与服务器脚本 SHA-256 均为 `e684733968853c70f35fa6f9f702ee07d3415eea83d272c534687885f2c6e4f7`
  - 新 watcher PID 2381984 正常运行；首次扫描后恢复的五夜记录仍完整，20260903 保持 pending，测试未调用 MPC
- remaining_issues:
  - 进程若恰好在 MPC 接收成功后、状态落盘前被强制终止，仍存在外部提交无法原子提交的固有小窗口；本次由旧快照覆写造成的确定性重复已消除
- next_step: 等 20260903 人工复核生成 submit CSV 后，确认 watcher 只提交一次且 state 新增该夜记录；20260905 检查首晚 follow-up 数据

- task: 修复 review watcher 的 follow-up Python 环境、重画 20260904 最终计划，并追查 unknown 重复上报
- files_changed: `heliolincrr/watch_submit_reviews.py`, `heliolincrr/run_daily_unknown.sh`, `survey/visualize_nightly.py`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 对照 9 月 3/4 日 `review_submit_watch.log`、submit CSV signature、MPC reply 和共享 state，复原 20260830/20260902 两批提交时间线
  - 为 watcher 增加独立 `--followup-python`，daily 入口默认传 `/home/smtpipeline/Softwares/miniconda3/bin/python`
  - 修改 survey plot 对 follow-up 行使用 `followup_selected_field_id`，并以青绿色单独标出 follow-up footprint
  - 本地 `py_compile`、`bash -n`、mock command 断言；服务器 dry-run `survey.apply_followup`，重启 20260903 watcher并核对实际命令行
  - 用最终 453 行 plan 重画 20260904 的 7 张 cycle PNG、总图、GIF 和 manifest
- key_findings:
  - `20260902` 首次正式 submission `2026-09-03T02:30:50.780_0000CANi`，次日同 CSV 重交为 `...CAVq`；`20260830` 首次 `2026-09-03T02:46:30.633_0000CANm`，次日重交为 `...CAVp`
  - 多个单夜 watcher 启动时各自只加载一次共享 `review_submit_state.json`，随后每 5 分钟用自己的旧内存副本整体覆写；0901 watcher 在两次首次提交后把 0830/0902 的 submitted 记录抹掉，导致次日重启时再次提交
  - 当前共享 state 只剩 `20260620`、`20260831`，甚至缺少今天已提交的 0830/0901/0902，说明重复风险仍存在；本任务按用户要求先确认原因，尚未改写状态并发模型
  - follow-up 即时调用失败与重复提交是两个独立问题；前者已改为 survey 默认 Python，服务器 dry-run 不再缺 `astroplan`
  - MPC 提醒的 `00001nF`, `00001nP`, `00001o2`, `00001oI`, `00001oj` 全部来自 20260902，分别对应 linkage 12/226/446/820/705
- validation:
  - 本地与服务器三份修改文件 SHA-256 一致；新 watcher PID 2380417 的命令行含 `--followup-python /home/smtpipeline/Softwares/miniconda3/bin/python`
  - 20260904 新总图显示 `total_exposures=453`, `followup_exposures=55`，11 个 follow-up source 的 footprint 均可见；生产 PNG/GIF 已于 09:59 更新
- remaining_issues:
  - 必须给 `review_submit_state.json` 增加跨进程锁/事务式 reload，或改成每夜独立 state；在修复前 recovery watcher 仍可能再次提交已上报夜次
  - 需要恢复 0830/0901/0902 已提交记录，且不能把 MPC 拒绝的第二个 ID误当成有效首次提交
- next_step: 用户确认后修复共享提交状态的并发覆盖并从日志恢复首次 submission 记录；人工复核 20260902 五个高 digest2 候选后回复 MPC

- task: 核查 20260903 观测夜的 daily 运行、3000-row Gaia 门控和 follow-up 实际执行情况
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 只读检查服务器 L1/L2/L4 数量、survey/known/unknown 日志、Slurm/进程、known status 与 MPC reply
  - 解析 `mask_gaia.log` 的 370 帧残留分布，并抽查 17 个 rejected frame 的 `N_WCS`/`NMATCH`
  - 对照 20260903/20260904 plan JSON、`current_plan.txt`、L1/L2 `MP_FU_*` 和 `followup_state.json`
  - 等待 106 个 unknown GIF 和 review package 完整生成，并逐成员读取 tar 验证
- key_findings:
  - 20260903 获得 370 张 L1/L2；known 于 09:13 完成，10139 条 matched associations，MPC submission ID `2026-09-04T01:13:13.382_0000CAVs`，无 IERS/traceback
  - 3000-row 门控保留 353 帧、拒绝 17 帧；保留帧残留最大 2518，拒绝帧残留 3647..72761、中位 22118，17 帧集中在 8 个 field
  - rejected 中 `OBJ_MP_1298_0042` 为明显异常解：`N_WCS=132`, `NMATCH=20`；其余多数 WCS 匹配量尚可但残留暴涨，符合杂散光/鬼像污染
  - 353 帧合计 419178 个 Gaia residual detections，形成 1532 条 link；known subtraction 后 106 条 unknown，低于安全阈值 200
  - 20260903 计划和实际 L1/L2 都没有 `MP_FU_*`，昨晚确实没有 follow-up 观测
  - 20260904 状态机有 11 个 active source：20260830 六个、20260902 五个；今晚计划已插入 55 条 follow-up（每源 5 条），最终 453 行且与发布的 `current_plan.txt` 哈希一致
  - review watcher 的即时 follow-up 调用使用 `heliolinc` Python，因缺少 `astroplan` 报错；本次 09:00 survey daily 使用默认 Python 成功摄入 11 源并排入今晚计划，因此目标未丢失，但 09:00 后复核的同日即时插入目前不可靠
- validation:
  - unknown daily 于 09:45 完成；review package 含 106/106 GIF、319 条观测、0 missing
  - review tar 为 75006112 bytes、112 members，逐成员完整读取无错误；20260903 submit watcher 已启动
- remaining_issues:
  - 修复 review watcher 调用 follow-up 时的 Python 环境，使网页复核后能真正立即更新当天计划
  - survey 图在基础 398 行计划生成后才注入 55 条 follow-up，因此当日 plan 图仍不包含 follow-up 标记，文本计划本身正确
- next_step: 今晚后检查 11 个源各自是否获得 5 张 `MP_FU_*` L2，并修复/验证 watcher 的即时 follow-up 环境

## 2026-09-03

- task: 统计 20260902 图像的月距/高度/方位角，并修复 scheduler/known 全天图的 RA 坐标不一致；审计迟到复核的 follow-up 行为
- files_changed: `known_asteroid/plot_known_asteroids.py`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 只读扫描服务器 329 个 L2 header，按台址和逐帧 `DATE-OBS` 计算月距、目标高度角、方位角；在本机 `/tmp` 生成三张临时分布图和逐帧表
  - 比较 20260902 plan JSON 与实际 L2 field，并审计 survey/known 两套 Aitoff RA 变换
  - 读取 `survey.followup`、`survey.apply_followup` 和 review watcher 的状态机；核对服务器 follow-up state、当日计划和 watcher 进程
  - 本地 `py_compile`、RA 映射断言和合成图验证；部署 known 绘图修复后，在服务器 `/tmp` 生成真实 20260902 校正预览并立即清理
- key_findings:
  - unknown 链成员帧明显偏向较小月距：月距与每帧 link 使用次数 Pearson `r=-0.338`；40--50 度区间 89 帧中 67 帧进入 unknown 链，100--120 度区间为 66 帧中 18 帧
  - 高度角相关性很弱 `r=+0.070`；方位角存在次级集中，220--240 度区间有 86% 帧进入 unknown 链，符合西南方向杂散光/鬼像的人工判断
  - 20260902 实际 80 个 field 全部属于计划 102 个 field，`observed-not-planned=0`；仅有计划尾部 22 个 field 未执行，因此 scheduler 未指向错误天区
  - known 图旧变换把 RA 做成 `180-RA`，例如 RA=300 度画到内部 -120 度；survey 使用标准 wrap，RA=300 度应在内部 -60 度并标为 300。该坐标反向是两图视觉错位的根因
  - follow-up 在 review submit 完成后由 300 秒 watcher 立即把真源摄入状态机，并尝试写入当前北京时间日期的计划；发现夜晚于当前计划夜且年龄小于 10 天即可排程
  - 每个源每夜要求 5 个可观测 slot、累计 2 个实际获得至少 5 张 L2 的成功夜；少于 5 张记失败并继续尝试，满 10 天放弃
- validation:
  - known 三类 Aitoff 图已统一采用 survey 的 `210,240,...,330,0,...,150` RA 轴；本地与服务器代码哈希一致，真实 20260902 校正预览显示 cyan detections 与计划天区方向一致
  - 服务器临时预览已删除；月距/高度/方位角结果只保留在本机 `/tmp/smt-20260902-moon-geometry`，未在服务器留下分析脚本或结果
  - 当前 follow-up state 为 0 个 source，20260903 plan 为 397 行且 0 个 follow-up；20260830、20260901、20260902 watcher 均带 follow-up 参数运行
- remaining_issues:
  - 若当天计划已被望远镜控制端缓存，review 后改写 `current_plan.txt` 不保证控制端会在当夜重新读取；需与观测端确认 reload 行为
  - follow-up 两日外推仍是短弧线性模型，当前只检查高度角，不检查月距，也未显式传播位置不确定度
- next_step: 等实际 review 产生 true source 后，核对当天/次日计划中的 `MP_FU_*` 行和次日 L2 成功计数；继续监测 3000-row Gaia 门控

- task: 调查 20260902 的 167 条 unknown link，并将 Gaia 残留坏帧门限放宽到 3000
- files_changed: `heliolincrr/mask_gaia.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/run_daily_unknown.sh`, `README.md`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 对比 20260830..20260902 的 mask、tracklet、link 和 known-subtraction summary，按 field、曝光组合、轨道与运动方向拆分 20260902 unknown
  - 检查 6 个门控拒绝帧的 N_WCS/NMATCH/WCS RMS，并对高产 field 候选做宽半径 Gaia 最近邻、当前 SkyBoT 和 GIF 抽查
  - 本地执行 `py_compile`、两个 shell 入口 `bash -n` 及 3000/3001 行边界测试；经 SSH 分阶段部署三份程序并核对哈希
- key_findings:
  - 20260902 共 329 帧，旧门限保留 323 帧；得到 324279 个 Gaia 残留源、9078 个 tracklet、1359 条 link，其中 167 条为 unknown
  - 167 条分散在 44 个 field，最高为 `0926=19`、`1328=14`、`1463=11`；159/167 仅含 3 次观测，不是单帧坏 WCS 导致的组合爆炸
  - 相比 20260901，保留帧更少但 Gaia 残留总量高 25.3%、tracklet 高 22.9%；候选的黄道纬度绝对值中位数由 13.9 度降到 8.5 度，符合更密集的小天体视场
  - 高产 field 候选到最近 Gaia 源的典型距离为数十角秒；对 `0926`/`1328` 共 33 条链的当前 SkyBoT 抽查无 30 角秒内已知目标，因此不是 Gaia 漏删或旧 astorb 位置小偏差的直接产物
  - 服务器 `astorb.dat` 停留在 2026-04-02，仍需单独建立日常更新；167 条中 49 条短弧初轨不物理，最终真假仍以人工 GIF 复核为准
  - 旧门限拒绝的 6 帧残留仅 2012..2219，且 WCS/NMATCH 正常，说明 2000 对正常密场偏保守
- validation:
  - 默认门限已统一为严格 `>3000`：3000 行保留、3001 行拒绝，同名旧输出删除测试通过
  - 本地和服务器三份运行程序哈希一致；服务器暂存目录已清理
  - 按用户要求未重跑或覆盖 20260902 的任何运行产物
- remaining_issues:
  - 需要观察下一个生产夜在 3000 门限下的 rejected 帧和 unknown 数量
  - `astorb.dat` 自动更新及三点短弧的进一步质量判据尚未实现
- next_step: 下一次 daily 完成后核对 mask 日志、异常帧天测指标和 review package；人工复核 20260902 的 167 条候选

## 2026-09-02

- task: 增加 Gaia 残留数坏帧门控，并重建 20260830/20260901 unknown 复核包
- files_changed: `heliolincrr/mask_gaia.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/run_daily_unknown.sh`, `README.md`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `py_compile`、两个 shell 入口 `bash -n`，并用 2000/2001 行合成表验证阈值边界及旧输出删除
  - 经 SSH 将三份运行程序部署到 `/pipeline/xiaoyunao/heliolincrr`，服务器环境复验后清理部署临时目录
  - 对 20260830、20260901 设置 `FORCE_UNKNOWN=1 FORCE_MASK_GAIA=1 MAX_GAIA_RESIDUAL_ROWS=2000`，关闭 submit watcher/follow-up 后完整重建 mask、tracklet、link、orbit、unknown、GIF 和 review package
  - 逐夜复核 JSON/FITS/catalog/manifest/GIF/tar 数量，完整读取 tar 成员并计算 SHA-256
- key_findings:
  - `mask_gaia.py` 现在默认整帧拒绝 Gaia 去除后残留数 `>2000` 的星表；被拒绝帧不写入 `mask_gaia`，日志记录 `rejected_high_residual`、阈值和是否写出
  - `FORCE_MASK_GAIA=1` 现在先清理目标夜可再生的 `mask_gaia` 与 `tracklets_linreproj`，避免历史坏帧文件被复用；daily 入口显式透传阈值和 force 参数
  - 20260830 拒绝 11/331 帧，unknown 从旧的 847 条降为 41 条；20260901 拒绝 20/392 帧，unknown 从旧的 1339 条降为 56 条
  - 新结果与事前链成员诊断完全一致；两夜均降到 `MAX_UNKNOWN_LINKS_AFTER_KNOWN=200` 以下
- validation:
  - 本地与服务器三份运行程序 SHA-256 一致；服务器 `mask_gaia` 日志分别为 `320 accepted + 11 rejected` 和 `372 accepted + 20 rejected`
  - 20260830/20260901 保留帧最大残留分别为 1183/1972；所有 rejected 帧与最终 unknown 链成员交集为空
  - 20260830 package：41 links、41/41 GIF、125 ADES/full rows、0 missing；tar 29,203,333 bytes，SHA-256 `43ebe33d2d2b99829e0fcf8a91612f7056fba05a884d64c8eaaa82e2bbbe6aae`
  - 20260901 package：56 links、56/56 GIF、169 ADES/full rows、0 missing；tar 39,660,083 bytes，SHA-256 `572628c1eb1fa0489a992bf81a88dce9cad6fec5330b93ffa908518ac72ff2ab`
- remaining_issues:
  - 上游 L1 天测错解本身尚未修复；当前门控是 unknown 侧的防爆保护
  - 两夜复核 CSV 仍需人工判定，未启动 MPC submit watcher，也未自动提交 unknown
  - 20260829 另有 IERS 过期造成的 known subtraction 不完整，不能直接套用本次两夜重建结果
- next_step: 人工检查两个 review package 并填写 submit CSV；上游继续增加 astrometry 质量门控

## 2026-09-01

- task: 深查 20260829/30 异常 Gaia-mask 星表、IERS 失败和 Slurm/资源竞争可能性
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 检查服务器 uptime/reboot、kernel OOM、Slurm preemption/accounting、sysstat CPU/内存及图减 daily job 启动时间
  - 比较异常帧与同 field 相邻正常帧的 L1/L2 WCS、pixel scale、PV distortion、NMATCH、astrometric/photometric RMS 和源坐标最近邻
  - 对 19 个 >5000-row Gaia residual 帧逐帧计算 WCS 网格差异，并按残留数整理 `/raw1` 原图路径
- key_findings:
  - 服务器自 2026-08-17 08:35 CST 连续运行；8 月 31 日 09:00 附近无 reboot/OOM。Slurm `PreemptMode=OFF`，09:10 load average 9.50/48 CPU、可用内存约 512 GB；图减 `daily` job 234332 到 13:40 才启动，因此没有证据支持断电、抢占或被图减任务挤掉。
  - IERS 是 Astropy 用于地球自转、UT1 和极移修正的时标/定向表。20260829 的并行 known jobs 在缓存超过 30 天时有 192 次拒绝预测插值；新 `finals2000A.all` 于 2026-08-30 09:13:55 下载，之后帧及后续夜恢复。该问题独立于 L1 天测异常。
  - 最严重帧 `20260830/OBJ_MP_1431_0072` 的 WCS pixel scale 为 1.494 arcsec/pix，正常相邻帧约 1.155；NMATCH=13（正常相邻帧 583），CCDZP/ZPRMS=29.0802/1.4982（正常 27.1387/0.0797）。去平移后的 WCS 网格相对正常帧中位差 1189 arcsec、最大 1871 arcsec，属于灾难性错解。
  - 第二严重帧 `20260829/OBJ_MP_1430_0046` 为 1.285 arcsec/pix、NMATCH=14、ZPRMS=1.3713；WCS 网格中位差 505 arcsec、最大 798 arcsec，同样是灾难性错解。
  - 其余 17 帧中心 pixel scale 约 1.155，但相对同 field 最佳帧的 WCS 网格 p90 差为约 1.54..12.62 arcsec、最大可达 34.57 arcsec；高阶畸变/局部天测误差足以让大量恒星落出 1.5 arcsec Gaia mask。
  - 异常 WCS 已写在 `/processed1/<night>/L1/*.fits.gz` 的 IMG/FLG HDU，并原样进入 L2；根因位于上游 L1 astrometric calibration/quality gate，不是 unknown linkage 或 Gaia-mask 本身。原始图像仍需人工检查云、拖线或背景结构是否诱发错解。
- validation:
  - 灾难性帧与同 field 前后正常曝光独立比较；源提取预筛选量仍约 12.7 万，但 Gaia residual 达 108945，排除“真实源数突然增加”
  - 19 帧均有 WCS 空间差异达到或超过 1.5 arcsec mask 尺度；两帧灾难性解同时被 pixel scale、NMATCH、ZPRMS 和跨曝光 WCS 四项证据确认
- remaining_issues:
  - 需检查 `/raw1` 原图确定云/拖线/读出结构等触发因素，并定位上游 astrometry solver 为何接受 NMATCH=13/14 的解
  - 建议增加 pixel-scale、minimum NMATCH、ZPRMS、WCS cross-exposure consistency 和 Gaia residual fraction 的 L1/L2 发布门控
- next_step: 用户先人工检查按残留数排序的原图；确认后再修改上游天测质量门控并在隔离目录重做 20260829/30

- task: 调查今早对 20260830/20260831 两个观测夜连续上报，以及近期 unknown 未发布的问题
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 按多机器规则检查本地 git 状态/分支/远端历史，并读取 `WORKLOG.md`, `PLAN.md`
  - 服务器只读检查 cron、daily/known/unknown 日志、L2/L4 时间戳、Slurm 队列、MPC reply、unknown summaries 和 review packages
  - 对比 20260829..20260831 Gaia-mask 每帧残留数、known match 完整度及 unknown 阈值结果
- key_findings:
  - 20260830 已在 8 月 31 日 `09:09:58 CST` 完成 known merge，但最终 ADES/reply 未生成；daily 等待 8 小时后于 `17:02` 跳过 unknown。失败位于 final export/submit 阶段，不是未处理 L2。
  - 9 月 1 日 7 天 recovery 先补交 20260830（submission ID `2026-09-01T01:01:23.006_0000CAD0`，2566 rows/695 objects），再正常提交 20260831（ID `2026-09-01T01:17:13.602_0000CAD4`，3949 rows/894 objects）；不是同夜重复上报。
  - 首次 finalize 作业 stdout/stderr 配置到 `/dev/null`，Slurm accounting 未启用且 job 已清除，因此无法恢复其精确异常；当前证据只能定位到 merge 之后、report products ready 之前。
  - 20260826 无 MP L2、20260827 无 L2、20260828 无 processed night；20260829/30 分别产生 325/847 个 unknown links，超过 `MAX_UNKNOWN_LINKS_AFTER_KNOWN=200`，因此安全停止、未生成 review package，并非候选为零。
  - 20260829 known matching 有 192 次 IERS predictive-table 过期错误，363 帧仅 171 帧写出 all-asteroid parts，导致 known subtraction 不完整。
  - 20260829 有 8 个、20260830 有 11 个 Gaia-mask 异常星表残留超过 5000 rows，分别贡献当晚残留的 50.11% 和 74.47%；同一 field 的相邻曝光可从约 600 rows 跳到 108945 rows，指向单帧 astrometry/reduction 异常并造成 tracklet 组合爆炸。
  - 20260831 无 >5000-row 异常星表，得到 57 条 unknown/178 次观测；review package 和 57 个 GIF 于 `09:33 CST` 完整生成，submit watcher 已启动。
- validation:
  - 本地与服务器 6 个 daily/known/unknown 关键脚本 SHA-256 一致
  - 两个 MPC reply、ADES 行数/对象数、L4/review 时间戳和 manifest 数量已独立复核
  - 20260829..31 summary、mask log、known status 和实际文件数量相互闭合
- remaining_issues:
  - 修复前无法精确解释 20260830 首次 finalize 的异常类型；需要持久化 finalizer 日志、记录退出状态并为 MPC `curl` 设置超时/重试
  - 需要在 unknown 前增加 per-frame Gaia-mask/L2 残留异常门控，并回查 20260829/30 的坏帧 astrometry/reduction
  - 20260829 需更新/固定 IERS 数据后重跑完整 known subtraction，再决定是否重建 unknown package
- next_step: 先设计最小生产修复并 dry-run 验证，再由用户确认是否部署及是否重跑 20260829/30

## 2026-08-30

- task: 根据作者复核意见，废弃首版画法并直接依据 GOTTA 源码完整重绘 SHARP 图件
- files_changed:
  - 重绘 `SHARP_local_analysis_figures_20260830/figures/` 中全部最终图；最终保留 12 组 PDF/PNG，删除 Figure 05c
  - 新增 `scripts/redraw_image_figures.py`, `scripts/redraw_scientific_figures.py`, `scripts/export_workflow_data.py`, `scripts/gotta_reference_source/`, `GOTTA_SOURCE_MAP.md`
  - 修正 candidate table 的 calibrated magnitude 命名和 orbit-link distance join；更新审计、README、GPT handoff、QA 和复现入口
- commands_run:
  - 逐个读取 GOTTA 的 `make_fig1_review.py`, `make_ecliptic_healpix.py`, `make_orbit_revision.py`, `generate_paper_products.py`, `redraw_text_only.py`，保存源文件快照与 SHA-256
  - 按 GOTTA 原始 zscale/背景扣除、HEALPix、轨道类别 marker/color、density scatter/colorbar 和 histogram 代码重绘
  - Figure 02 恢复早期完整 SHARP workflow；Figure 06 直接抽取作者指定 GIF 的 3 帧为 1x3，不增加内容
- key_findings:
  - 旧 linkage table 的 `best_distance_au` 误用了半长轴列；现已改为 join `orbit_links.parquet` 的 `hypo_r_au`
  - 星等是定标后的 `g_aper`，不再使用 instrumental magnitude 描述
  - Figure 05 原纵轴会裁掉 RMS=1.514 arcsec 的候选，现以全样本最大值设置上界
- validation:
  - GOTTA 五个源文件快照哈希已写入 `audit/gotta_style_provenance.json`
  - 12/12 PDF 均为单页并通过 Poppler 渲染；12 张全尺寸渲染及完整 contact sheet 人工检查无裁切、重叠、空白或不可读面板
  - Python `py_compile`、`sh -n`、58-row candidate table、12 PDF/12 PNG 配对和全目录 SHA-256 复验通过
- remaining_issues: 时域 Figures 07/08 仍等待 `MISSING_INPUTS.md` 所列 calibrated-source manifests
- next_step: 把新的桌面 ZIP 交给 GPT Pro，旧 ZIP 不再使用

- task: 按 GPT Pro 新结构要求完成 SHARP 本地统计复核、GOTTA 风格正式图件和独立交接包
- files_changed:
  - 新增 `SHARP_local_analysis_figures_20260830/`：13 张 PDF/PNG 图、3 张主表、完整 figure data、审计、脚本、QA 和 GPT handoff
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 读取 `CODEX_LOCAL_ANALYSIS_AND_FIGURES_20260830.md` 与 11 页结构修订 PDF，逐页渲染检查占位图需求
  - 只读同步并哈希生产 ASTORB、4 张 L1 和 3 张 L2；用冻结 Parquet 重算对象/候选统计
  - 用当前 `orbit_confirm_links.py` 及 poliastro 0.17 重跑普通候选和 C/2025 Y1 距离格点；渲染并检查全部 PDF
- key_findings:
  - 13 项 baseline 全通过；known 为 534,780 detection associations / 58,482 unique identities，candidate 为 58 linkages / 179 measurements / 34 nights
  - 冻结 known 表中的距离和太阳伸距列全空，已从精确 ASTORB 根数与 Astropy 太阳位置重新计算，未补造数据
  - 当前代码仍不统一：scheduler/known matcher 为 960 m，但 `heliolincrr/orbit_confirm_links.py` 仍为 868.221 m；本包保留并审计该差异
  - 未找到合格时域 source manifest，因此不生成 Figures 07/08，并给出最短缺失输入清单
- validation:
  - 13 PDF 全部通过 `pdfinfo` 并以 Poppler 成功渲染；13 PNG 均为 300 dpi 输出
  - Figure 06 固定参考星最大配准偏移 0.445 arcsec，小于 0.8 arcsec QA 阈值
  - QA contact sheet 人工检查通过；全目录 SHA-256 manifest 和 ZIP 完整性检查通过
- remaining_issues:
  - 时域光变/差分图等待作者提供显式 calibrated-source manifests
  - 论文需由 GPT/作者处理 868.221 m 与 960 m 的当前代码冲突；本任务不改生产代码或论文
- next_step: 上传桌面 ZIP 给 GPT Pro，并让其先读 `GPT_HANDOFF.md` 与 `README.md`

## 2026-08-27

- task: 将 SHARP PASP 完整初稿、正式图表和论文修订证据整理为 GPT Pro 上传包
- files_changed:
  - 新增 `paper_analysis_20260803/reports/GPT_HANDOFF_INSTRUCTIONS.md`
  - 新增 `paper_analysis_20260803/reports/GPT_HANDOFF_PACKAGE_CONTENTS.md`
  - 新增桌面归档 `/Users/yunaoxiao/Desktop/SHARP_PASP_GPT_handoff_20260827.zip`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 解包原始 `SHARP_PASP_draft.zip`，保留完整 LaTeX 工程并填入 12 张正式 PDF/PNG 图
  - 汇集 5 张 CSV/TeX 表、最终报告、紧凑证据摘要、QA、figure data 和 executed notebook
  - 生成包内逐文件 SHA-256 manifest，重新解压后逐项复核并运行 `unzip -t`
- key_findings:
  - 正式 PASP 入口为 `manuscript/manuscript.tex`；`manuscript_preview.tex` 仅为预览入口
  - 上传包刻意排除 5.7 GB 行级快照、原始图像和日志，但保留 GPT 修订论文需要的冻结统计与解释边界
- validation:
  - 包内 147 个受管文件 SHA-256 全部通过，另有 manifest 本身，共 148 个文件
  - 12 PDF + 12 PNG 图、5 CSV + 5 TeX 表及所有关键说明/正文文件均存在
  - ZIP 完整性通过；大小约 19 MB；SHA-256 `ea863cd8d095ab2ba94d5634460eeff5abfb09e2b5aafa3bbc2b00474a4f5802`
- remaining_issues:
  - 本轮不修改论文；作者仍需处理 `AUTHOR_INPUTS_REQUIRED.md` 中的外部 TODO
- next_step: 将 ZIP 上传 GPT Pro，并让其先读 `START_HERE.md` 后修改 `manuscript/`

## 2026-08-26

- task: 为 PowerPoint 导出较小且高质量的 H.264 MP4 版本
- files_changed:
  - 新增推荐版 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_ppt_2560x1600_crf18_20260826.mp4`
  - 新增预览 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_ppt_2560x1600_crf18_20260826_preview.jpg`
  - 保留全分辨率试验版 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_ppt_3840x2400_crf16_20260826.mp4`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 用 ffmpeg/libx264 编码 `3840×2400`, 5 fps, CRF 16 和 `2560×1600`, 5 fps, CRF 18 两版 H.264/yuv420p MP4
  - 用 ffprobe 检查 codec/profile/pixel format/分辨率/帧率/时长/帧数
  - 用 ffmpeg 对推荐版做全帧 SSIM/PSNR 和解码检查，并人工检查中间帧预览
- key_findings:
  - 天文 cutout 的随机噪声逐帧变化，`3840×2400` CRF 16 仍为 `205,437,029` bytes，不比 GIF 小
  - `2560×1600` 已高于常见 1080p 投影分辨率，文字、时间和绿色标记仍清楚，文件降到 `83,687,194` bytes
- validation:
  - 推荐版为 H.264 High/yuv420p，`2560×1600`, `5 fps`, `60` 帧, `12.0 s`
  - 相对同分辨率参考：SSIM `0.995937`，PSNR `44.570131 dB`
  - 比 200 ms GIF 小 `58.3%`；SHA-256 `aa8adb6da4e53669b2e705d4b82f439a5ec5a2ce9e1d5bbd0d72b809d47172d8`
- remaining_issues:
  - MP4 循环需在 PowerPoint 的 Playback 中设置 Automatically + Loop Until Stopped
- next_step: 在目标 PPT 中嵌入推荐版并从当前幻灯片试播

- task: 为 60 帧 known asteroid 5×8 合成 GIF 增加 `200 ms` 帧时长
- files_changed:
  - 新增 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_60frame_200ms_20260826.gif`
  - 新增 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_60frame_200ms_20260826_manifest.csv`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 解析 0 ms 成品的 GIF block，只把 60 个 GCE delay 从 `0` 改为 `20` centiseconds
  - 用 Pillow 和 ffmpeg 复核帧数、帧时长、循环、画布及全帧解码
  - 对比 0 ms/200 ms 两版的 60 个解码画面哈希和二进制差异
- key_findings:
  - 200 ms 版只改动 `60` 个 delay 字节，图像数据、格位和逐帧取模序列均未重新编码
- validation:
  - `60` 帧、`200 ms/帧`、总循环 `12,000 ms`、无限循环；画布 `3880×2425`
  - 两版 60 个解码帧 SHA-256 逐帧一致；ffmpeg 解码无错误
  - 文件大小 `200,735,375` bytes；SHA-256 `9f16457df310231cd38fd3f3a8198d660fae217dc6ec3beeca614df72b010154`
- remaining_issues: 无
- next_step: 在目标网页实际播放确认 12 秒循环速度

- task: 按逐帧取模规则重建 40 图、60 帧、0 ms 的 known asteroid 5×8 循环 GIF
- files_changed:
  - 新增桌面成品 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_60frame_0ms_20260826.gif`
  - 新增取帧清单 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_60frame_0ms_20260826_manifest.csv`
  - 新增静态预览 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_60frame_0ms_20260826_preview.jpg`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 逐文件复核输入 GIF 的真实帧序列，确认编码器已合并生成代码尝试追加的两个相同末帧
  - 将不整除 60 的帧数仅用原始帧均匀抽样到约数：`7/8/9→6`, `17/18/19→15`, `22→20`
  - 对每个全局帧 `k` 使用 `k % used_frames` 选择每个格子的源帧，生成 60 张完整 `5×8` 合成帧
  - 用 Pillow、GIF block parser 和 ffmpeg 检查完整画布、取帧对应、GCE delay、循环和解码
- key_findings:
  - 先前“所有 GIF 均保留两个重复末帧”的推断不成立；源码虽追加重复帧，但 GIF 编码结果中已合并，现有 `4..22` 帧都是真实编码帧
  - 60 帧方案不插入重复停顿帧、不做图像混合，只对 10 个不整除 60 的序列均匀舍弃少量源帧
  - 整图第 `k` 帧的每个格子均独立按帧号取模，但输出本身始终是一张完整合成图像
- validation:
  - 画布 `3880×2425`、布局 `5×8`、GIF image blocks `60`、解码后唯一完整帧 `60`
  - Pillow duration 为 `0 ms`；逐块解析得到 `60` 个 GCE，delay 全为 `0` centiseconds；`loop=0` 无限循环
  - `40×60=2400` 次格位/源帧取模检查全部通过；ffmpeg 全量解码无错误
  - 文件大小 `200,735,375` bytes；SHA-256 `ec2e48da102ad21314ca094c9e1118e25aa7bbfdba9a6a44a08458b508cc3a01`
- remaining_issues:
  - GIF 标准允许 0 delay，但具体查看器可能自行设置最小显示时间；文件内部延时字段已确认是 0
- next_step: 使用目标网页/浏览器实际播放一次，确认该查看器对 0 delay 的呈现速度符合预期

- task: 检查 50 张 known asteroid cutout GIF，精选 40 张并合成为无缝 5×8 循环大 GIF
- files_changed:
  - 新增桌面成品 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_20260826.gif`
  - 新增筛选/位置清单 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_20260826_manifest.csv`
  - 新增静态预览 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_top40_mosaic_5x8_20260826_preview.jpg`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 用 Pillow/NumPy 检查每个 GIF 的科学帧数、标记覆盖、目标局部信号、对比度和清晰度
  - 用连通黑区和 Hough line 指标扫描跨帧裁切/线状伪迹，并对高风险序列制作全帧 contact sheet 人工复核
  - 将不同帧数 GIF 按完整播放相位映射到 `22` 帧主时间轴，原尺寸无间隔拼成 `5×8`
  - 用 Pillow 和 ffmpeg 解码复核最终 GIF，检查画布、帧数、帧时长、循环标记和 manifest 布局覆盖
- key_findings:
  - 原 50 张 GIF 的 duration 元数据均为 `0 ms`；总帧数为 `3..22`，去掉结尾停顿帧后的科学帧为 `1..20`
  - 剔除 `5` 个明显黑色裁切/卫星划痕序列、`3` 个只有 1 个科学帧的静态序列，以及 `2` 个剩余目标信号较弱序列
  - 最终采用统一相位而非简单截断：每个入选 GIF 在 `11 s` 主循环中完整播放一轮，短序列自动均匀延长
- validation:
  - 成品画布 `3880×2425`，严格等于 `8×485` by `5×485`，40 个 cell 无空位或额外间距
  - `22` 帧均唯一，`500 ms/帧`，总时长 `11,000 ms`，`loop=0` 无限循环
  - Pillow 与 ffmpeg 全帧解码通过；manifest 为 `40 selected + 10 excluded`
  - 文件大小 `73,734,124` bytes；SHA-256 `f38d521068be938aee270c5a846c00c0f97631bdf4b15bb6270e04c7a8aafa06`
- remaining_issues: 无
- next_step: 如用于网页且 70 MB 过大，可另导出降采样轻量版，不替换当前全分辨率成品

- task: 从 daily known asteroid 可视化产物中选取最近 50 张 cutout GIF，打包并下载到本地桌面
- files_changed:
  - 新增桌面归档 `/Users/yunaoxiao/Desktop/known_asteroid_cutout_gifs_latest50_20260826.tar.gz`
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 按多机器规则检查 git 状态、分支、远端历史，并读取 `WORKLOG.md`, `PLAN.md`
  - 服务器扫描 `/pipeline/xiaoyunao/known_asteroid/plots/<night>/top??_*.gif`
  - 选择最近 10 个各有完整 5 张 GIF 的观测夜，生成带 `README.txt` 和 `MANIFEST.csv` 的 tar.gz
  - 用 `scp -P 20093` 下载归档到本地桌面，并逐文件复核大小和 SHA-256
- key_findings:
  - 服务器当前有 `129` 个 known plot 夜次、共 `630` 张 daily top GIF
  - 本次夜次为 `20260715`, `20260620`, `20260617`, `20260611`, `20260601`, `20260530`, `20260529`, `20260528`, `20260512`, `20260509`
  - 每晚 5 张由 `plot_known_asteroids.py` 按当晚匹配观测次数排序生成
- validation:
  - 归档包含 `50` 张 GIF、`10` 个夜次、`50` 行 manifest，GIF 文件头/尾和逐文件 SHA-256 全部通过
  - 本地归档大小 `42,730,312` bytes；SHA-256 `92159222672df24a5f420cf166ee5005696d58c80d9faa53012610320f966986`
- remaining_issues: 无
- next_step: 如需人工精选，可从该 50 张中再按画面质量、移动显著度或目标类型筛选子集

## 2026-08-09

- task: 完成 SHARP PASP 初稿所列 P0/P1 数据冻结、统计、表格、代码冲突审计和全部 12 张论文图
- files_changed:
  - 新增 `paper_analysis_20260803/`：冻结快照、分析程序、5 张表、12 张图、执行后 notebook、QA、报告和 SHA256 manifest
  - 更新 `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 按多机器规则核对 git/远端状态；只读审计本地与服务器生产代码、cron、日志、raw/L2/L4/review/MPC 相关产物
  - 服务器只读收集 `20251115..20260715` manifests/stage counts，并在独立临时目录完成 128 夜替代站点 orbit-confirmation sensitivity run
  - 本地生成 known recovery/residual/random-shift、unknown funnel/cross-night/JPL、scheduler、operations、twilight、ADES midpoint correction 和 blinded-known proxy
  - 生成 Table 1--5、Figure 1--12、executed notebook、figure contact sheet；运行独立 validator 和全量 SHA256 复验
- key_findings:
  - 当前代码并非只有 960 m：scheduler/known 为 `117.575 E, 40.393 N, 960 m`，orbit-confirmation 为 `117.575 E, 40.394239 N, 868.221 m`；L1/L2 的 GMG site header 是上游模板污染
  - 替代站点全 128 夜重跑在 87,850 条 link、正式 4,762 条和保留 58 条中均为 0 个 `fit_ok/is_good` flip；但部分极短弧轨道元素高度不稳定，不可作种群推断
  - known 名义预测去重后 `13,310,546`，1 arcsec 匹配 `534,780`（`4.017716%`）；径向残差中位数 `0.263406 arcsec`
  - unknown 全链为 68 复核标真 -> 67 提交冻结 -> 58 后验保留；`14,299` 是 linkage-detection memberships，全球唯一 detection key 为 `14,159`
  - 58 条只是 single-night linkages；线性运动筛选为 37 个候选 component；其中 6 条在两遍 JPL 数值查询中关联 C/2025 Y1，不能替代 MPC 身份/认定
  - scheduler 的 `95.1743%` 只定义在 7,833 帧 plan-active acquired cohort（7,455 matched）；历史 near-Sun 实现的太阳距排序被 RA 排序覆盖
- validation:
  - snapshot assembler: `complete`，555 个 artifact 全部 SHA256 复验通过
  - independent validator: 63 PASS / 0 FAIL / 1 SKIP；唯一 SKIP 是 author quality-mask sign-off
  - figure QA: 12/12 PNG、12/12 单页可渲染 PDF、12/12 PASS；已人工检查 3x4 contact sheet
  - Python 语法、目标 smoke tests、表格 52 项闭合、executed notebook 6/6 code cells 无 error
- remaining_issues:
  - 需要作者/台站确认正式 surveyed MPC 327 坐标/基准面并签字确认 science-night quality mask
  - 需要上游 reduction/depth/effective-mask/header 文档、MPC 58+9 逐行状态、C/2025 Y1 与 15 s 时间更正政策
  - image-level injection、CPU/RAM、天气/设备效率缺少外部证据；当前报告均明确标为 unavailable/conditional proxy
- next_step:
  - 作者先回复 `paper_analysis_20260803/reports/AUTHOR_INPUTS_REQUIRED.md` 的最小决策模板
  - GPT Pro/作者据 `MANUSCRIPT_CODE_CONFLICTS.md` 和 Table/Figure 产物修订论文文字；不要把 linkage/component/JPL association 写成 discovery count

## 2026-08-03

- task: 为项目论文讨论整理端到端程序、观测和统计结果
- files_changed: `PAPER_PROJECT_SUMMARY.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 按多机器规则检查 `git status`, branch, fetch 和 recent log，读取 `WORKLOG.md`, `PLAN.md`, `README.md`
  - 读取 survey/known/unknown README、入口脚本和关键参数代码
  - 读取此前项目总结与巡天统计 Codex threads
  - 服务器只读扫描 `/raw1`, `/processed1`, survey plans/history, known/unknown L4, review packages, MPC reply 和 follow-up state
  - 本地读取后验删除 9 条假源后的 unknown photometry CSV 和 twilight/moon summary
  - 比较本地和服务器 17 个 survey/known/unknown 关键文件的 SHA-256
- key_findings:
  - 标准巡天科学数据为 `41074` 帧、`134` 夜、`342.28 h`，覆盖 `1430` 场；此前 HEALPix 去重面积 `10387.43 deg2`
  - 当前 known 1 角秒产品为 `534780` 次匹配、`58482` 个对象；有 MPC reply 的 `122` 夜包含 `348568` 条 ADES、`29488` 个对象
  - unknown 自动候选 `4762` 条；初次提交 `67` 条/`206` 次观测，后验去掉 `9` 条假源后论文样本为 `58` 条/`179` 次探测/`34` 夜
  - 自动 follow-up 已部署，但 `followup_state.json` 仍无 source，真实 follow-up 为 `0`
  - 论文最稳妥定位是端到端巡天系统与运行表现，不应把 `58` 条 single-night links 表述为 confirmed discoveries
- validation:
  - raw、L2、known matched、ADES、reply、unknown submit 和后验清洗样本分别独立计数
  - 17 个关键程序文件本地/服务器 SHA-256 全部一致
  - 明确区分 ADES generated 与有 MPC submission reply 的口径
  - 明确区分初次 `67` 条提交与后验 `58` 条高可信分析样本
- remaining_issues:
  - 未核对 MPC/WAMO 最终 ingest、designation 和 9 条后验假源的后续处理
  - 未完成 unknown completeness/injection-recovery
  - follow-up 尚无真实观测闭环
- next_step:
  - 团队根据 `PAPER_PROJECT_SUMMARY.md` 确认论文主线和数据冻结口径
  - 再据此制作正式 paper snapshot、图表和正文大纲

## 2026-06-26

- task: 暂缓 Agent Mail unknown 通知开发
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - `git status --short --branch`
  - `git branch --show-current`
  - `git fetch --all --prune`
  - `git log --oneline --decorate --graph -n 15 --all`
  - 读取 `WORKLOG.md`, `PLAN.md`
- key_findings:
  - 用户决定暂时不开发 reviewed unknown 通过 check 后的 Agent Mail 通知
  - 原调研方案保留为 deferred reference，避免后续误当作 active objective
- validation:
  - 未改生产代码，未部署服务器
- remaining_issues:
  - 无；后续如重新启用，需要先决定服务器授权还是本机 worker
- next_step:
  - 继续保持现有 unknown review/submit/follow-up 流程，不接入邮件通知

- task: 调研 Agent Mail 用于 reviewed unknown 真源通知的接入点
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 读取 Codex thread `019efde1-0f62-7a42-8bab-5eb860596541` 的项目总结
  - 本地检查 `git status`, `git fetch --all --prune`, `git log`
  - 读取 `heliolincrr/watch_submit_reviews.py`, `submit_reviewed_unknown.py`, `export_unknown_ades.py`, `package_unknown_review.py`, `summarize_single_night.py`, `run_daily_unknown.sh`
  - 服务器只读检查 `ssh -p 20093 smtpipeline@www.xinglong-naoc.cn 'command -v agently-cli; command -v npm; command -v node; python --version'`
- key_findings:
  - 最合适通知挂点是 `heliolincrr/watch_submit_reviews.py` 成功处理 `<night>_submit.csv` 之后
  - 该时刻已知道 `is_real=1` 的 unknown links，且 state JSON 已有按 submit CSV/manifest signature 去重机制
  - 轨道和观测信息已在 `/processed1/<night>/L4/<night>_unknown_links.json` 里，包括 `trk_sub`, `linkage_id`, `n_obs`, `n_tracklets`, `rms_arcsec`, `a_au`, `ecc`, `inc_deg`, `lin_speed_arcsec_per_day`, RA/Dec/MJD 列等
  - review package manifest 里已有 GIF 相对路径和同一批核心轨道字段，适合生成邮件摘要
  - 服务器当前 PATH 未发现 `agently-cli`, `npm`, `node`；Agent Mail CLI 目前只确认在本机 macOS 授权
- validation:
  - 未改生产代码，未发送邮件
  - 只读确认 watcher/follow-up/submit 链路现有状态
- remaining_issues:
  - 需要决定邮件发送部署方式：服务器安装授权 Agent Mail CLI，或本机/独立 worker 轮询服务器 state 后发送
  - 需要确定通知收件人、是否每 link 一封还是每夜 digest、是否附 GIF/ADES 片段
- next_step:
  - 设计并实现一个可配置 notifier，优先接在 `watch_submit_reviews.py` 的 DONE status 后置动作中

## 2026-06-24

- task: 新增 reviewed unknown 真源 follow-up 调度和关联入口
- files_changed: `survey/followup.py`, `survey/apply_followup.py`, `survey/run_daily.sh`, `survey/README.md`, `heliolincrr/associate_followup_links.py`, `heliolincrr/watch_submit_reviews.py`, `heliolincrr/run_daily_unknown.sh`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地检查 `survey/scheduler.py`, `survey/io_utils.py`, `survey/run_daily.py`, `heliolincrr/watch_submit_reviews.py`
  - 服务器抽查 reviewed unknown submit masked JSON 字段
  - 本地 `python3 -m py_compile survey/followup.py survey/apply_followup.py heliolincrr/associate_followup_links.py heliolincrr/watch_submit_reviews.py`
  - 本地 `bash -n survey/run_daily.sh && bash -n heliolincrr/run_daily_unknown.sh`
  - 本地 `/tmp` smoke：合成 `20260624` true link，向 `20260625_plan.json` 插入 `5` 条 `MP_FU_...`；合成 unknown link 成功关联回 follow-up 源
  - `rsync` 部署更新到 `/pipeline/xiaoyunao/survey` 和 `/pipeline/xiaoyunao/heliolincrr`
  - 服务器 `py_compile` 和 `bash -n`
  - 服务器 `survey.apply_followup --date 2026-06-24 --dry-run`
- key_findings:
  - follow-up 仅 ingest `20260624` 及之后新完成 check 的 true unknown 源，不回追历史 backlog
  - follow-up 状态文件为 `/pipeline/xiaoyunao/survey/runtime/followup/followup_state.json`
  - 每个源要求两个实际满 `5` 帧的夜；少于 `5` 帧记 failed 并继续排；从发现夜起满 `10` 天仍未完成则 abandoned
  - follow-up 目标名为 `MP_FU_<trkSub>_MP####`，保持进入 known/unknown MP 输入，同时保留 field id 供历史曝光统计解析
  - `watch_submit_reviews.py --enable-followup` 会在网页 submit 被处理后立即重跑 `survey.apply_followup --only-ingest-night <night>`，可白天更新当晚 `current_plan.txt`
  - `run_daily_unknown.sh` 会在 unknown link 生成或已有 package skip 时调用 `associate_followup_links.py`，按预测位置把新 link 关联回 active follow-up 源
  - 当前服务器 dry-run：`active_sources=0`, `inserted_rows=0`, 历史 review 目录均因 `start_night=20260624` 被跳过
- validation:
  - 本地和服务器语法检查通过
  - 本地 smoke 插入 `5` 条 follow-up 观测行，状态记录为 `planned`
  - 本地 smoke 关联脚本对合成 unknown link 返回 `matches=1`
  - 服务器 dry-run 未改写真实计划或状态
- remaining_issues:
  - 真实天上链路还没等到 `20260624` 之后的新 true submit 源验证
  - 当前预测为线性 RA/Dec 外推；后续若轨道解算接入，可替换 active 源的 `motion_model`
- next_step:
  - 等下一次新真源 submit 后检查 `followup_state.json`、`current_plan.txt` 中 `MP_FU_...` 行和第二天 L2 实际帧数 reconcile

- task: 确认 `20251116..20260617` reviewed unknown 补报全部完成
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 读取 `/pipeline/xiaoyunao/data/heliolincrr/review_submit_backlog_20251116_20260617.json`
  - 扫描 `/pipeline/xiaoyunao/heliolincrr/review_packages/*/*_submit.csv`
  - 检查 `review_submit_backlog_20251116_20260617.log` 尾部
- key_findings:
  - 历史补报 watcher state 已完成：`review_packages=122`, `complete=122`, `pending=0`, `failed=0`
  - 顺序上从 `20251116` 连续完成到 `20260617`
  - 状态细分：`submitted=35`, `no_observations=87`
  - submit CSV 共 `116` 个、`4743` 行，`is_real=1` 为 `67`，`is_real=0` 为 `4676`
  - submit CSV 无 blank/invalid `is_real`
  - watcher 日志尾部写出 `status=complete`，进程已退出
  - 最后一批正式 unknown submit 包含 `20260508`, `20260509`, `20260512`, `20260529`, `20260530`, `20260601`
- validation:
  - state 更新时间 `2026-06-24T07:31:03+00:00`
  - `failed_nights=[]`, `pending_nights=[]`, `manifest_error_nights=[]`
- remaining_issues:
  - 历史区间补报本身无剩余 pending；后续只需处理新 daily unknown check 包
- next_step:
  - 后续如果需要阶段性汇总，导出 `submitted=35` 的 unknown ADES/真源 GIF/测光表

## 2026-06-23

- task: 检查上午断电后 reviewed unknown 补报和 daily pipeline 状态
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查 `date`, `uptime`, `last -x reboot -n 8`, `crontab -l`
  - 读取 `/pipeline/xiaoyunao/data/heliolincrr/review_submit_backlog_20251116_20260617.json`
  - 检查 `/pipeline/xiaoyunao/data/heliolincrr/daily_logs/20260623_daily_pipeline.log`
  - 检查 `cron_daily_pipeline.log`, `reboot_recovery_daily_pipeline.log`, `reboot_review_submit_backlog.log`
  - 检查 `/processed1/20260622` 和 `20260623_plan`
  - 扫描 `20251116..20260617` submit CSV 的 blank/invalid `is_real`
- key_findings:
  - 服务器 `2026-06-23 12:28 CST` 重启；上午断电确实发生
  - `2026-06-23 09:00 CST` cron daily pipeline 在断电前正常跑完
  - `2026-06-23 12:38 CST` `@reboot` daily pipeline 又自动补跑并完成
  - `20260623` 观测脚本已生成并发布，`n_exp=285`
  - 昨晚目标夜 `20260622` 无 `/processed1/20260622`，known/unknown 因 missing night dir 正常 skip
  - 历史补报 watcher 已由 `@reboot` 自动恢复；当前 PID `12242`
  - `reboot_review_submit_backlog.log` 记录两次启动尝试，但当前只有一个 watcher 进程，无重复运行
  - 当前补报 state：`review_packages=122`, `complete=76`, `pending=46`, `failed=0`
  - 状态细分：`submitted=19`, `no_observations=57`
  - submit CSV 共 `70` 个、`3138` 行，`is_real=1` 为 `35`，`is_real=0` 为 `3103`，无 blank/invalid
- validation:
  - `20260623_daily_pipeline.log` 中 09:00 和 12:38 两次 run 均显示 `daily pipeline done`
  - 当前 `watch_submit_reviews.py` 历史补报进程仍在运行
  - state 更新时间为 `2026-06-23T08:23:53+00:00`
- remaining_issues:
  - 剩余 `46` 个 pending review package 等待网页 submit CSV
  - 服务器反复断电会导致 daily pipeline 重复跑当天 survey plan，但当前行为是幂等且可接受
- next_step:
  - 继续观察 pending submit CSV 出现后的 watcher 自动处理
  - 如后续担心重复生成 survey plan，可给 daily pipeline 增加同日 reboot skip 条件；当前不需要

## 2026-06-22

- task: 检查断电后 daily/review watcher 恢复状态
- files_changed: `heliolincrr/run_daily_unknown.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查 `date`, `uptime`, `last -x reboot`, `crontab -l`
  - 读取 `/pipeline/xiaoyunao/data/heliolincrr/review_submit_backlog_20251116_20260617.json`
  - 检查 `/pipeline/xiaoyunao/data/heliolincrr/daily_logs/20260622_daily_pipeline.log` 和 `reboot_recovery_daily_pipeline.log`
  - 检查 `/processed1/20260621`、`/pipeline/xiaoyunao/survey/logs/20260622.log` 和 `20260622_plan`
  - 重启历史补报 watcher：`run_review_submit_backlog_watch.sh 20251116 20260617`
  - 部署更新后的 `run_daily_unknown.sh`，对已有 package 夜 `20260620` 做恢复 smoke
  - 更新服务器 crontab，新增历史补报 watcher 的 `@reboot`
- key_findings:
  - 服务器 `2026-06-22 10:20 CST` 重启；`09:00` cron 因关机错过
  - `@reboot` daily pipeline 在 `2026-06-22 10:31 CST` 自动补跑，符合设计
  - daily pipeline 生成当天观测脚本 `20260622_plan`，`n_exp=282`
  - 昨晚目标夜 `20260621` 无 `/processed1/20260621`，known/unknown 均因 missing night dir 正常 skip
  - recovery 回看 `20260615..20260621`：缺数据夜 skip，`20260617/20260620` 已有 report/review package 幂等 skip
  - 历史补报 watcher 进程在重启后丢失；它不在 crontab `@reboot` 中，已手动重启
  - 重启后 watcher 处理了新出现的 submit CSV，状态从 `complete=62,pending=60` 更新为 `complete=68,pending=54,failed=0`
  - 当前历史补报状态：`review_packages=122`, `submitted=14`, `no_observations=54`, `pending=54`, `failed=0`
  - 当前 submit CSV 共 `62` 个，`2794` 行，其中 `is_real=1` 为 `22`、`is_real=0` 为 `2772`，无 blank/invalid
  - `run_daily_unknown.sh` 原先在已有 review package 时直接 return，不会重启该夜 submit watcher；已改为已有正 unknown package 时仍确保 watcher 启动
  - 服务器 crontab 已新增：`@reboot sleep 900 && ... run_review_submit_backlog_watch.sh 20251116 20260617`
- validation:
  - 本地和服务器 `bash -n heliolincrr/run_daily_unknown.sh` 通过
  - 服务器 `TARGET_NIGHT=20260620 START_SUBMIT_WATCHER=1 ./run_daily_unknown.sh 2026-06-21` 未重跑 unknown，只对已有 review package 启动 submit watcher
  - 当前历史 watcher PID `201618` 正在运行
  - `20260622_daily_pipeline.log` 显示 `[2026-06-22 10:31:41 CST] daily pipeline done`
- remaining_issues:
  - 服务器在 `09:00` 关机时只能依赖 `@reboot` 补跑；今天补跑时间为 `10:31`
  - 历史补报仍有 `54` 个 pending review package 等待网页 submit CSV
- next_step:
  - 下次重启后确认 `reboot_review_submit_backlog.log` 中历史 watcher 自动启动
  - 继续检查 pending submit CSV 出现后 watcher 是否自动上报或记录 no_observations

- task: 按 DESI MWBP 参考 deck 风格重调中文 PPT
- files_changed: `/Users/yunaoxiao/Desktop/smt_asteroid_project_status_cn.pptx`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 查看参考页 `/Users/yunaoxiao/Desktop/desi_mwbp_et.pptx` 的预览风格
  - 将中文页改为灰色标题带、左对齐白字标题、扁平白底细线框
  - 去除中文页卡片阴影和圆角，调整中文字体层级
  - 渲染中文 PNG 预览并检查布局
  - `unzip -l /Users/yunaoxiao/Desktop/smt_asteroid_project_status_cn.pptx`
- key_findings:
  - 参考 deck 更接近学术汇报页面：顶部深灰标题带、白底主体、图片/文本直接铺排，少卡片化 UI
- validation:
  - 中文预览无明显遮挡或溢出
  - PPTX 包内仍包含两张 GIF
  - known/unknown GIF 均保持 `3` 帧、总时长 `3000 ms`
- remaining_issues:
  - 未在 PowerPoint app 内做实际播放测试
- next_step:
  - 用户审阅新版中文视觉风格

- task: 生成项目状态 PPT 中文版本
- files_changed: `/Users/yunaoxiao/Desktop/smt_asteroid_project_status_cn.pptx`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 基于英文版 artifact-tool 脚本生成中文文本版本
  - 渲染中文 PNG 预览并检查布局
  - `unzip -l /Users/yunaoxiao/Desktop/smt_asteroid_project_status_cn.pptx`
  - 检查 known/unknown GIF 帧时序
- key_findings:
  - 中文版本保留英文版布局、右侧 GIF 和统计数字
  - known/unknown GIF 均为 `3` 帧、总时长 `3000 ms`、duration `[600, 600, 1800]`
- validation:
  - 中文预览无明显遮挡或溢出
  - PPTX 包内包含 `ppt/media/image.gif` 和 `ppt/media/image2.gif`
- remaining_issues:
  - 未在 PowerPoint app 内做实际播放测试
- next_step:
  - 如需正式汇报，可打开中文 PPTX 检查中文字体替换和 GIF 播放效果

- task: 修订桌面项目状态 PPT 的 GIF 时序和文字
- files_changed: `/Users/yunaoxiao/Desktop/smt_asteroid_project_status.pptx`, `/Users/yunaoxiao/Desktop/top03_Bakhchisaraj_20260528.gif`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 检查桌面 PPTX 包内 `ppt/media/image1.GIF` 和 `image2.GIF`
  - 用 PIL 检查 known/unknown GIF 帧数和 duration
  - 将 `top03_Bakhchisaraj_20260528.gif` 改为 3 帧、`600/600/1800 ms`，与 unknown GIF 一致
  - artifact-tool 重新生成 `/Users/yunaoxiao/Desktop/smt_asteroid_project_status.pptx`
  - 渲染 PNG 预览并检查版式
- key_findings:
  - 桌面 known GIF 原始为 `19` 帧且每帧 duration 为 `0 ms`，导致 PowerPoint 中播放/速度异常
  - unknown GIF 为 `3` 帧、总时长 `3000 ms`
- validation:
  - 修改后 known 和 unknown GIF 均为 `3` 帧、总时长 `3000 ms`、duration `[600, 600, 1800]`
  - PPTX 包内仍包含两张 GIF
  - 预览确认 known caption 已改为 `Bakhchisaraj`，模块底部文字恢复上一版
- remaining_issues:
  - 未在 PowerPoint app 内做实际播放测试
- next_step:
  - 在 PowerPoint 中打开桌面 PPTX，确认 GIF 自动播放效果

- task: 生成项目状态单页英文 PPT
- files_changed: `outputs/smt_asteroid_project_status.pptx`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - inspect 参考 deck `/Users/yunaoxiao/Desktop/desi_mwbp_et.pptx`
  - 从服务器下载 known GIF：`/pipeline/xiaoyunao/known_asteroid/plots/20260529/top01_2000_GK1_20260529.gif`
  - 使用本地 checked unknown GIF：`/Users/yunaoxiao/Desktop/true_unknown_20251116_20251231/gifs/20251208_00000cR_link1115_20251208.gif`
  - 服务器统计 known ADES/FITS 和 reviewed unknown watcher state
  - artifact-tool 生成并渲染 `outputs/smt_asteroid_project_status.pptx`
  - `unzip -l outputs/smt_asteroid_project_status.pptx`
- key_findings:
  - 参考 PPT 为白底、顶部居中标题、少量大块图文的汇报风格；流程图截图只适合作为逻辑关系参考
  - 服务器 known daily GIF 位于 `/pipeline/xiaoyunao/known_asteroid/plots/<night>/`
  - 当前统计口径：known ADES `354237` 次探测、FITS 去重 `58224` 个已知小行星对象；reviewed unknown watcher state 中正式 submitted unknown links 为 `22`
- validation:
  - 已渲染 PNG 预览并人工检查版式
  - PPTX 包内包含 `ppt/media/image.gif` 和 `ppt/media/image2.gif`
- remaining_issues:
  - 未做 PowerPoint 内播放测试；GIF 已嵌入 PPTX
  - 统计数字来自当前服务器产物快照，后续 daily/review watcher 继续运行后需要刷新
- next_step:
  - 用户审阅单页内容和措辞后再微调标题或示例 GIF

## 2026-06-21

- task: 排查 09:00 自动任务只跑 survey、未进入 unknown，并改为总入口 cron
- files_changed: `heliolincrr/run_daily_pipeline.sh`, `heliolincrr/watch_submit_reviews.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查 `crontab -l`、`survey/logs/20260621.log`、`known_asteroid/runtime/logs/20260621_daily.log`
  - 检查 `/processed1/20260620/L4` known/unknown 产物和 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260620`
  - 服务器同步 `/pipeline/xiaoyunao/known_asteroid/export_ades.py`，运行 `py_compile` 并确认支持 `--dedup-history-root/--current-night`
  - 部署更新后的 `/pipeline/xiaoyunao/heliolincrr/run_daily_pipeline.sh` 并运行 `bash -n`
  - 用 `RECOVERY_LOOKBACK_DAYS=1 WAIT_KNOWN_REPORT_INTERVAL_SEC=30 WAIT_KNOWN_REPORT_TIMEOUT_SEC=3600 run_daily_pipeline.sh 2026-06-21` 做自动链路 smoke
  - 更新服务器 crontab 为 `0 9 * * * .../heliolincrr/run_daily_pipeline.sh`，并新增 `@reboot sleep 600 .../run_daily_pipeline.sh`
  - 部署更新后的 `watch_submit_reviews.py`，重启历史补报 watcher 和 `20260620` 单夜 watcher
- key_findings:
  - 早上 unknown 没触发的直接原因是服务器 cron 仍是旧的两条：`survey/run_daily.sh` 和 `known_asteroid/run_daily.sh`，没有切到 `heliolincrr/run_daily_pipeline.sh`
  - `20260620` known extraction 在 09:00 已触发并完成，生成 `all_asteroids=60293`, official matched `2931`, mask15 `3274`
  - known ADES/reply 初始缺失；根因是服务器 `export_ades.py` 旧版本不接受 `slurm_merge_submit.sh` 传入的 dedup 参数，finalize 失败且 Slurm stdout/stderr 指向 `/dev/null`
  - `run_daily_pipeline.sh` 已改为 known daily 之后等待 official known report 产物；只有 `<night>_matched_asteroids_ades.psv` 和 `<night>_mpc_reply.txt` 就绪，或 status 明确 official matched 为 `0` 时，才进入 unknown
  - 自动 smoke 完整跑通 `20260620`：known report 写出后自动进入 unknown，生成 `19` 条 unknown link、`19` 张 GIF、review package 和该夜 submit watcher
  - 生成的 review package：`/pipeline/xiaoyunao/heliolincrr/review_packages/20260620/20260620_unknown_review_manifest.json`，`n_catalog_rows=19`, `n_gifs_copied=19`, `n_gifs_missing=0`
  - 网页随后生成 `20260620_submit.csv`；19 条均为 `is_real=0`，单夜 watcher 自动写出 submit masked/ADES/stats，并以 `no_observations` 完成，未向 MPC 提交 unknown obsData
  - 历史补报 watcher 曾出现 `20260114` 失败，原因是 `20260114_submit.csv` 中 `00000Dc` 的 `is_real` 为空
  - 已删除坏的 `20260114_submit.csv` 并清掉该夜 failed state；网页随后重新生成完整 submit CSV，62 条全为 `0`，watcher 自动处理为 `no_observations`
  - `watch_submit_reviews.py` 已改为对 `blank/missing/unknown is_real` 等确定性输入错误自动删除对应 `<night>_submit.csv`，状态回到 pending；CSV 或 review package mtime/size 变化后仍会重新处理
  - 历史补报 watcher 当前 `complete=59`, `pending=63`, `failed=0`
  - 当前 crontab 只有总入口和 reboot recovery；旧 survey/known cron 已移除，避免重复跑和不同入口状态不一致
- validation:
  - 本地 `bash -n heliolincrr/run_daily_pipeline.sh` 通过
  - 服务器 `bash -n /pipeline/xiaoyunao/heliolincrr/run_daily_pipeline.sh` 通过
  - 服务器 `py_compile /pipeline/xiaoyunao/known_asteroid/export_ades.py` 通过
  - 本地和服务器 `py_compile heliolincrr/watch_submit_reviews.py` 通过
  - 本地 smoke 验证 `blank is_real values` 失败会触发 submit CSV 删除并标记 `invalid_submit_removed`
  - 自动 smoke 日志显示 `[2026-06-21 11:53:31 CST] daily pipeline done`
  - `review_submit_state.json` 显示 `20260620` 为 `no_observations`，summary `complete=1`, `failed=0`, `pending=0`
  - 历史 watcher 新 PID `2605614`，state summary 为 `complete=59`, `pending=63`, `failed=0`
  - crontab 已确认：
    - `0 9 * * * cd /pipeline/xiaoyunao && /bin/bash /pipeline/xiaoyunao/heliolincrr/run_daily_pipeline.sh >> /pipeline/xiaoyunao/data/heliolincrr/daily_logs/cron_daily_pipeline.log 2>&1`
    - `@reboot sleep 600 && cd /pipeline/xiaoyunao && /bin/bash /pipeline/xiaoyunao/heliolincrr/run_daily_pipeline.sh >> /pipeline/xiaoyunao/data/heliolincrr/daily_logs/reboot_recovery_daily_pipeline.log 2>&1`
- remaining_issues:
  - `20260620` unknown 网页 check 已全假完成，不需要上报 unknown
  - `20260620` known 已正式生成 ADES/reply；需按 MPC reply 内容后续确认是否 accepted
  - 历史补报 watcher 仍在等待剩余人工 check submit CSV
- next_step:
  - 明早检查 `/pipeline/xiaoyunao/data/heliolincrr/daily_logs/cron_daily_pipeline.log` 和对应 daily log，确认 09:00 cron 自然触发
  - 继续让网页生成剩余 pending 夜的 submit CSV；遇到不完整 submit 时 watcher 会删除并等待重生

## 2026-06-20

- task: 复查 `20260111` known matched 异常少
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查 `/processed1/20260111/L4/*known*` 夜级产物和 `known_asteroid_parts`
  - 读取 merged `all_asteroids/matched_asteroids/matched_asteroids_mask15`，按相邻夜对比行数和星等分布
  - 抽样 `OBJ_MP_0841_0279`, `OBJ_MP_1093_0003`, `OBJ_MP_1094_0030`, `OBJ_MP_0955_0049` 计算 known candidate 到 L2 catalog 最近邻距离
  - 对抽样文件按亮候选估计 per-frame 平移后重新计算近邻匹配数量
- key_findings:
  - `20260111` 有 `347` 个 MP L2 输入，known candidate 不少：`all_asteroids=106042`
  - matched 明显异常少：official `1.0"` 只有 `180` 行，mask15 `1.5"` 只有 `419` 行
  - 相邻夜对比：`20260109=2731/3017`, `20260110=4516/4992`, `20260112=4900/5459`, `20260114=9501/10177`（official/mask15）
  - 候选星等分布与相邻夜基本一致；亮候选 `mag<=18/19` 在相邻夜 mask15 匹配率约 `0.6..0.8`，`20260111` 只有 `0.002..0.004`
  - 抽样亮候选最近邻显示每帧有约 `8..11"` RA 方向系统偏移，DEC 偏移较小；Win/PSF 坐标表现相同
  - 抽样 per-frame 平移校正后，`<=1.5"` 匹配明显增加（例如 `OBJ_MP_0841_0279` 从 `0` 到 `8`）
  - `20260111_known_asteroid_status.json` 缺失，说明该夜 status 需要补写，但不是 matched 少的根因
- validation:
  - 只读检查；未改服务器数据产物
  - 已停止两次过慢的只读统计脚本，未留下额外进程
- remaining_issues:
  - 需要回查 `20260111` L2 astrometric solution/WCS 为什么有约十角秒级系统偏移
  - 在修复 L2 天测或明确 per-frame astrometric correction 之前，不建议把该夜 known/unknown 上报作为可靠结果
- next_step:
  - 检查该夜上游 astrometry/SCAMP/solve 日志或对 L2 catalog 用 Gaia 做外部残差评估

- task: 检查 `20251116..20251231` reviewed unknown 自动上报状态，并导出真源 GIF/测光星表到桌面
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/review_submit_backlog_20251116_20260617.json`
  - 手动触发 `watch_submit_reviews.py --only-night 20251231`，把全假夜记录为 `no_observations`
  - 用服务器临时脚本读取 submit CSV、review manifest、masked unknown JSON 和 L2 catalog FITS，生成真源 GIF 包和测光星表
  - 下载到 `/Users/yunaoxiao/Desktop/true_unknown_20251116_20251231`
  - 删除服务器 `/tmp/build_true_unknown_package.py`、`/tmp/true_unknown_20251116_20251231_20260620T062216Z*` 和本地 `/tmp/build_true_unknown_package.py`
  - 重新跑全区间 watcher scan 刷新全局 state summary
- key_findings:
  - `20251116..20251231` 共 `37` 个 review package，已全部完成，`failed=0`
  - 该区间真源共 `20` 条 link、`60` 次探测
  - 有正式 submitted 真源的夜次：`20251121`, `20251124`, `20251125`, `20251203`, `20251204`, `20251207`, `20251208`, `20251209`, `20251214`, `20251215`, `20251216`, `20251217`
  - 本地输出包含 `20` 张 GIF、`true_unknown_links_20251116_20251231.csv`、`true_unknown_detections_20251116_20251231.csv` 和 FITS 版 detection 表
  - 全局补报 watcher state 当前 summary：`review_packages=122`, `complete=42`, `pending=80`, `failed=0`
- validation:
  - 本地 `gifs/*.gif` 数量为 `20`
  - link CSV 为 `21` 行含表头，即 `20` 条真源 link
  - detection CSV 为 `61` 行含表头，即 `60` 次探测
  - 临时脚本 summary `errors=[]`
- remaining_issues:
  - `2026` 年剩余 `80` 个 pending review package 等待网页 submit CSV
- next_step:
  - 继续让后台 watcher 处理后续 submit CSV；需要阶段性导出时复用相同字段口径

- task: 完善断电恢复和 reviewed unknown 补报 watcher，并启动历史补报监控
- files_changed: `heliolincrr/watch_submit_reviews.py`, `heliolincrr/run_review_submit_backlog_watch.sh`, `heliolincrr/run_daily_unknown.sh`, `heliolincrr/run_daily_pipeline.sh`, `known_asteroid/run_daily.sh`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `python3 -m py_compile heliolincrr/watch_submit_reviews.py heliolincrr/submit_reviewed_unknown.py heliolincrr/export_unknown_ades.py`
  - 本地 `bash -n heliolincrr/run_daily_unknown.sh heliolincrr/run_daily_pipeline.sh heliolincrr/run_review_submit_backlog_watch.sh known_asteroid/run_daily.sh`
  - 同步脚本到服务器并运行服务器端 `py_compile`/`bash -n`
  - 服务器确认 `20260617` unknown daily 已完成，`unknown=0`，check package 已生成
  - 服务器启动历史补报 watcher：`/pipeline/xiaoyunao/heliolincrr/run_review_submit_backlog_watch.sh 20251116 20260617`
- key_findings:
  - `20260617` 已写出 `/processed1/20260617/L4/20260617_unknown_links.json/.fits`，unknown link 为 `0`
  - `20260617` check 包已写出 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260617/20260617_unknown_review_manifest.json`
  - 当前 `20251116..20260617` 有 review package `122` 个，其中 positive `115` 个、zero unknown `7` 个；启动时已有 submit CSV `10` 个
  - `watch_submit_reviews.py` 现在只处理已有 review manifest 的夜次；zero unknown package 自动记录 `no_observations`
  - 历史补报 watcher 使用 state `/pipeline/xiaoyunao/data/heliolincrr/review_submit_backlog_20251116_20260617.json` 和 log `/pipeline/xiaoyunao/data/heliolincrr/daily_logs/review_submit_backlog_20251116_20260617.log`
  - 首轮处理后已完成 `17/122`：`14` 个 `no_observations`，`3` 个 `submitted`
  - 正式 unknown submissions：`20251121` -> `2026-06-20T05:00:14.546_0000C0eY`; `20251124` -> `2026-06-20T05:02:22.435_0000C0ea`; `20251125` -> `2026-06-20T05:00:53.443_0000C0eZ`
  - `20251124` 初次 validate 遇到 `curl: (56) Recv failure: Connection reset by peer`，重启 watcher 加 `--retry-failed` 后重试成功
  - `run_daily_unknown.sh` 现在只在 check 包生成且 `n_catalog_rows > 0` 后启动该夜专属 submit watcher；unknown=0 不挂 watcher
  - `run_daily_pipeline.sh` 现在 survey 只跑 `RUN_DATE` 当天；known/unknown 按 `RECOVERY_LOOKBACK_DAYS` 回看实际数据夜补处理，避免补生成断电期间中间夜的 survey plan
  - known MPC 上报仍使用 `1.0"` official matched FITS；`known_asteroid/run_daily.sh` 仅新增 zero matched status 的幂等跳过
- validation:
  - 本地和服务器语法检查通过
  - `20260617` daily unknown 真实 run 完成且生成 zero-unknown check package
  - 历史补报 watcher PID `2530505` 正在后台运行，summary 为 `complete=17`, `pending=105`, `failed=0`, `review_packages=122`
- remaining_issues:
  - cron 尚未实际安装
  - 历史补报 watcher 仍需继续等待剩余 `105` 个 positive check package 的 `<night>_submit.csv`
  - high-unknown skip 夜仍需单独复盘
- next_step:
  - 继续让网页按夜生成 `<night>_submit.csv`；watcher 会自动上报真源或记录全假完成
  - 安装 cron 前再跑一次 `run_daily_pipeline.sh` 的受控 smoke，确认 recovery lookback 不会重复提交已完成 known

- task: 新增 daily unknown 自动化和 submit CSV watcher，并强制 unknown 使用 1.5 角秒 known mask
- files_changed: `known_asteroid/merge_night_parts.py`, `heliolincrr/summarize_single_night.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/run_daily_unknown.sh`, `heliolincrr/run_daily_pipeline.sh`, `heliolincrr/watch_submit_reviews.py`, `heliolincrr/submit_reviewed_unknown.py`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `py_compile`/`bash -n` 检查相关 Python 和 shell 脚本
  - 服务器确认 `/pipeline/xiaoyunao/known_asteroid/match_single_night.py` 含 RA wrap 多中心查询，`slurm_match_one_file.sh` 默认 `MASK_SEP_ARCSEC=1.5`
  - 同步新脚本到服务器并做服务器 `py_compile`/`bash -n`
  - 服务器 smoke：`summarize_single_night.py 20260103 --require-mask15` 输出临时 summary，确认使用 `20260103_matched_asteroids_mask15.fits` 且 `unknown_count=1`
  - 服务器 smoke：`merge_night_parts.py 20260605 --outdir /tmp/known_status_smoke` 写出 `20260605_known_asteroid_status.json`，确认 `known_complete=true`, `mask_rows=0`
  - 服务器 smoke：`TARGET_NIGHT=20260103 run_daily_unknown.sh 2026-01-04` 幂等跳过已有 check 包
  - 服务器 dry-run：`watch_submit_reviews.py --start 20251116 --end 20260617 --dry-run --validate --submit` 发现已有 submit CSV 并构造命令
  - 启动 `20260617` 真实 daily unknown 后台测试：PID `2528388`，log `/pipeline/xiaoyunao/data/heliolincrr/daily_logs/unknown_daily_20260617_smoke_20260620_124135.log`
- key_findings:
  - 服务器 known 匹配代码已经是 RA wrap 修复版；后续 known Slurm 默认生成 1.5 角秒 `_matched_asteroids_mask15.fits`
  - `merge_night_parts.py` 现在额外写 `/processed1/<night>/L4/<night>_known_asteroid_status.json`，供 unknown 区分“known 未完成”和“known 完成但 1.5 mask 为空”
  - `summarize_single_night.py --require-mask15` 不再 fallback 到 1 角秒 official matched；缺 mask15 时只在 status 明确 empty mask 时继续
  - `run_single_night.sh` 默认 `REQUIRE_KNOWN_MASK15=1`
  - `run_daily_unknown.sh` 会等待 known mask15/status ready，再运行 unknown、画 GIF、打 review package
  - `run_daily_pipeline.sh` 串起 survey daily、known daily、unknown daily；适合 09:00 cron 和 `@reboot` recovery
  - `watch_submit_reviews.py` 可扫描 `<night>_submit.csv`，用 state JSON 去重，按需 validate/submit reviewed unknown
- validation:
  - 本地和服务器语法检查通过
  - 20260103 smoke 使用 mask15，`unknown_count=1`
  - 20260605 known status smoke 可表达 known complete + empty 1.5 mask
  - daily unknown 对已有 review package 夜次幂等 skip
  - watcher dry-run 未真实 validate/submit，只写测试 state 并打印命令
  - `20260617` 测试已确认找到 `/processed1/20260617/L4/20260617_matched_asteroids_mask15.fits` 并进入 `mask_gaia`
- remaining_issues:
  - 尚未把 cron 实际改到服务器；建议先人工跑几天或手动安装 cron 后观察日志
  - `20260617` daily unknown 后台测试仍在运行，需后续检查是否成功生成 check 包
  - `watch_submit_reviews.py --submit` 尚未真实运行；正式开启前可先用 `--validate` 跑一晚确认 MPC test response
  - high-unknown skip 夜仍需单独复盘
- next_step:
  - 用 `watch_submit_reviews.py --only-night <checked-night> --validate` 做一次真实 MPC test validation
  - 确认后用 `--submit --follow` 开始补 `20251116..20260617` 已完成 submit CSV 的上报

- task: 在人工筛选后的 unknown ADES 上报入口默认加入 `logSNR`
- files_changed: `heliolincrr/submit_reviewed_unknown.py`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 检查 `export_unknown_ades.py` 现有 `compute_logsnr()` 与 `--include-logsnr`
  - 服务器抽查 `20260220`, `20260103`, `20260218` 的 L2 FITS 列
  - 同步 `submit_reviewed_unknown.py` 到服务器并运行 `py_compile`
  - 服务器 smoke export：`export_unknown_ades.py 20260103 --out /tmp/20260103_unknown_logsnr_smoke.psv --include-logsnr`
- key_findings:
  - L2 catalog 稳定包含 `Flux_Aper4` 和 `FluxErr_Aper4`，可直接计算 `log10(Flux_Aper4 / FluxErr_Aper4)`
  - `export_unknown_ades.py` 已能计算和写出 `logSNR`，但最终入口 `submit_reviewed_unknown.py` 此前未默认透传
  - 已改为 `submit_reviewed_unknown.py` 默认传 `--include-logsnr`；新增 `--no-logsnr` 可临时关闭
- validation:
  - 本地和服务器 Python 语法检查通过
  - smoke PSV 表头包含 `logSNR`
  - `20260103` smoke 输出三行 `logSNR=1.36,1.26,1.16`
- remaining_issues:
  - 后续对真实 submit CSV 夜次应先跑 `submit_reviewed_unknown.py <night> --validate`，确认 MPC test validation 接受 `logSNR`
- next_step:
  - 待人工 submit CSV 出现后，用默认入口生成带 `logSNR` 的 reviewed ADES PSV 并 validate

- task: 停止误用的 unknown GIF 重建流程，改回 mask-only 优先
- files_changed: `heliolincrr/remask_unknown_with_known.py`, `heliolincrr/plot_unknown_links.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 停止 `unknown_remask_after_known_full_20260620_0346` 主进程和残留 `plot_unknown_links.py 20251221`
  - 服务器检查 log 中已完成夜次的 `assigned_new`，确认当前完成行均为 `0`
  - 本地和服务器 `python -m py_compile heliolincrr/remask_unknown_with_known.py heliolincrr/plot_unknown_links.py`
  - 同步修复后的 `remask_unknown_with_known.py` 和 `plot_unknown_links.py` 到服务器
  - 对 `20251220` 做 smoke run，确认打印 `[skip] plot_unknown_links.py existing_gifs_ok=20`，`n_gifs_missing=0`
  - 用 `plot_unknown_links.py --linkage-id` 只补 `20251221` 缺失的 `8` 张 GIF
  - 重打 `20251221` review package，确认 `n_gifs_copied=38`, `n_gifs_missing=0`
  - 启动严格 mask-only run：`remask_unknown_with_known.py 20251222 20260617 --skip-plots --require-existing-gifs`
- key_findings:
  - 本次 remask 不应生成新增 unknown link；已完成日志中 `assigned_new=0`
  - 之前脚本默认删除 `plots/<night>/unknown_link_*_<night>.gif` 后重画，这是为清 stale artifact 做的过度保守逻辑，不适合本轮 mask-only
  - 已改为默认只清 `review_packages/<night>`，保留源 GIF；只有缺当前 link 的源 GIF 时才补图
  - 新增 `--skip-plots --require-existing-gifs` 严格模式，缺源 GIF 时不打不完整 review package
  - `plot_unknown_links.py` 新增可重复的 `--linkage-id`，用于只补指定 link 的 GIF
  - `20251221` 曾被旧残留 `plot_unknown_links.py` 清图后部分重画；已只补缺失 linkage_id `186,188,226,235,278,291,292,294`
  - 严格 mask-only run 已完成，状态表 `119` 行：`done=91`, `skip=28`, `error=0`
  - done 夜 unknown link 合计 `3379`
  - 所有 done 夜均 `assigned_new=0` 且 `n_gifs_missing=0`
  - `20260103` 在最终 mask 下为 `unknown_count=1`
  - high-unknown skip：`20251226=366`, `20260111=378`, `20260528=926`, `20260611=653`
  - missing-input skip：`20260203`, `20260209`, `20260214`, `20260221`, `20260307`, `20260312`, `20260314`, `20260402`, `20260408`, `20260414`, `20260415`, `20260417`, `20260418`, `20260421`, `20260505`, `20260510`, `20260513`, `20260514`, `20260515`, `20260531`, `20260602`, `20260605`, `20260612`, `20260617`
- validation:
  - 本地和服务器 Python 语法检查通过
  - `20251220` smoke run 未重画 GIF，复制 `20/20`，`n_gifs_missing=0`
  - `20251221` package 复制 `38/38` GIF，`n_gifs_missing=0`
  - 严格 mask-only run 中未出现 `plot_unknown_links.py` 子进程；只运行 summary/package
  - 最终 status TSV 无 `error` 行，无 `assigned_new != 0`，无 `n_gifs_missing != 0`
- remaining_issues:
  - high-unknown skip 夜 `20251226`, `20260111`, `20260528`, `20260611` 需要单独复盘
  - missing-input skip 夜需确认是否本来无 MP 输入/无 unknown 输入，还是需要补跑上游
- next_step:
  - 以 `done=91` 的 review package 作为新一轮人工 check 输入
  - 对 skip 夜按 high-unknown 和 missing-input 两类分别复盘

## 2026-06-19

- task: 停用批量 driver，修复 finalize 不覆盖旧夜级 FITS，并改为逐夜手动推进
- files_changed: `known_asteroid/slurm_merge_submit.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 停止 `known_wrapfix_20260619_122524` driver 进程及其 `submit_pipeline_slurm.sh` 子进程
  - 取消旧逻辑提交的 pending `ka_merge` jobs
  - 同步修复后的 `slurm_merge_submit.sh` 到服务器并运行 `bash -n`
  - 对已离队 array 夜次逐夜运行 `FORCE_MERGE=1 FORCE_EXTRACT=1 ./slurm_merge_submit.sh <night> false`
- key_findings:
  - 旧 `slurm_merge_submit.sh` 只有当夜级 all/matched/mask15 缺失时才 merge；在 `FORCE_EXTRACT=1` 重跑时，旧夜级 FITS 已存在，导致 finalize 跳过 merge，remask 后续仍会读旧夜级 mask15
  - 修复为 `FORCE_MERGE=1` 或 `FORCE_EXTRACT=1` 时无条件 merge 覆盖夜级 all/matched/mask15
  - 已手动强制 merge 新产物到 `20251206`；`20251207..20260104` array 仍 active，尚未完成夜级新产物
- validation:
  - `20251116..20251206` 对应夜级 all/matched/mask15 时间戳已更新为 `2026-06-19 14:22..14:35`
  - 未提交 MPC
- remaining_issues:
  - 需要继续等待 `20251207..20260104` 已提交 array 离队后逐夜 merge
  - `20260105` 及之后尚未按新手动流程提交
- next_step:
  - 不再使用 `run_known_rematch_then_unknown_remask.sh` driver；后续按夜次提交/等待/merge，再统一 unknown remask

- task: 让 RA wrap 修复后的 remask 自动清理旧错误 GIF/review 包
- files_changed: `heliolincrr/remask_unknown_with_known.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `python3 -m py_compile heliolincrr/remask_unknown_with_known.py`
  - 同步 `remask_unknown_with_known.py` 到服务器 `/pipeline/xiaoyunao/heliolincrr/`
  - 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python -m py_compile /pipeline/xiaoyunao/heliolincrr/remask_unknown_with_known.py`
  - 服务器检查 `known_wrapfix_20260619_122524` progress、Slurm 队列和 review/GIF artifact timestamps
- key_findings:
  - `known_wrapfix_20260619_122524` 仍在 known 提交阶段，unknown remask 尚未提交，脚本修改会被本轮 remask 使用
  - 旧错误 GIF/review 包仍存在于 `plots/<night>` 和 `review_packages/<night>`，且 package 脚本不会自动删除多余旧文件
  - 已改为 remask 每个夜次打包前默认删除 `plots/<night>/unknown_link_*_<night>.gif` 和整个 `review_packages/<night>`，再重画 GIF、重建 review package
- validation:
  - 本地和服务器 Python 语法检查均通过
- remaining_issues:
  - 需要等 `known_wrapfix_20260619_122524` known finalize 全部完成后，确认 remask status 中 `n_gifs_missing=0` 且 review package timestamps 均来自新 run
- next_step:
  - 继续监控 known 提交/队列；remask 完成后复查旧错误 GIF/review 包是否已被替换

- task: 停止旧 GIF repair、清理旧 submit，并启动 RA wrap 修复后的全量 known/mask15/remask
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器停止 `/tmp/repair_unknown_gifs_20260619.sh` 及其 `plot_unknown_links.py` 子进程
  - 删除 `/pipeline/xiaoyunao/heliolincrr/review_packages/*/*_submit.csv` 和 review submit 派生产物
  - 删除 `/processed1/<night>/L4/*_unknown_links_submit_*` 派生产物
  - 启动 `RUN_ID=known_wrapfix_20260619_122524`：`run_known_rematch_then_unknown_remask.sh 20251116 20260617 20251116 20260617`
- key_findings:
  - GIF repair 停止前正在处理 `20251119`
  - 清理前 review package 下残留旧 submit CSV：`20251116_submit.csv`, `20251118_submit.csv`
  - 当前服务器最新有 MP L2 的夜次到 `20260617`
  - 新 run 使用 `FORCE_EXTRACT=1`, `MAX_PARALLEL=16`, `MASK_SEP_ARCSEC=1.5`, 不提交 MPC
- validation:
  - `pgrep` 未见实际 `repair_unknown_gifs/plot_unknown_links/package_unknown_review` 进程
  - review package submit 相关文件剩余数 `0`
  - `/processed1/<night>/L4/*_unknown_links_submit_*` 剩余数 `0`
  - 新 run 已提交首批 Slurm jobs：`20251116` array `224874` / finalize `224875`，`20251118` array `224909` / finalize `224910`
- remaining_issues:
  - 需要等待 known finalize 全部离队后确认 dependent unknown remask job 是否启动
  - 本轮会覆盖旧 known/mask15/remask 产物；人工 check 必须等待本轮 review packages 完成后重做
- next_step:
  - 继续监控 `known_wrapfix_20260619_122524` 的 known log、driver log、Slurm queue 和 remask status

- task: 修复 known 提取跨 RA=0 时只查到一侧导致 `20260103` 新 unknown 仍为已知小行星
- files_changed: `known_asteroid/match_single_night.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - NERSC 临时目录用 `20260103` 当前 unknown link 的实时 RA/Dec 做 JPL first-pass 候选查询，并对最近候选用 Horizons 精算；临时目录和脚本已删除
  - 服务器检查 `/processed1/20260103/L4/20260103_unknown_links.json` 与 `*_matched_asteroids_mask15.fits`
  - 服务器对 `OBJ_MP_1060_0055_cat.fits.gz` 做 aleph RA center 实验：`0.0/360.0/359.47/358.8/1.0`
  - 本地 `python3 -m py_compile known_asteroid/match_single_night.py`
  - 同步 `match_single_night.py` 到服务器并运行服务器 `py_compile`
  - 服务器临时重跑 `20260103 OBJ_MP_1060_0055_cat.fits.gz` 到 `/tmp/known_wrap_check_20260103`，检查后删除
- key_findings:
  - 当前 remask 后的 `20260103` unknown 中，`00001iF`, `00001iG`, `00001iH`, `00001iI` 分别与 JPL 已知小行星 `2125 Karl-Ontjes`, `2728 Yatskiv`, `3856 Lutskij`, `1989 Tatry` 在三帧内相差约 `0.3..1.0"`，仍应被 known mask 扣除
  - 这些对象在新 known 表中被匹配到了 `OBJ_MP_1195_*`，但没有匹配到当前 unknown 使用的 `OBJ_MP_1060_*`
  - `OBJ_MP_1060_*` 是跨 RA=0 视场；之前把 query center 强制设为 `RA=0` 后，Lowell/aleph 只返回 0 度右侧对象，漏掉 RA `358..359` 度左侧对象
  - 对同一帧用原始 WCS 中心 `RA≈359.47` 查询时，`2125/2728/3856/1989` 都能被 aleph 返回
  - 修复为跨 RA=0 时同时查询原始 WCS 中心、`RA=0` 和 `RA=359`，再对 ephemeris 去重
- validation:
  - 临时重跑 `OBJ_MP_1060_0055_cat.fits.gz` 后，`Karl-Ontjes`, `Yatskiv`, `Lutskij`, `Tatry` 均进入 `all_asteroids`、official `matched_asteroids` 和 `matched_asteroids_mask15`
  - 临时 matched 行对应当前 unknown 的 `objID=1606,1624,3605,4498`
- remaining_issues:
  - 服务器当前历史批量产物仍是旧 RA=0 单中心查询生成的，需要重新跑 affected known/mask15 和后续 unknown remask
  - 之前的 `known_rematch_20260618_111935` remask 结果不能作为最终人工 check 输入
- next_step:
  - 至少重跑 `20260103` known + unknown remask，确认当前 5 条 unknown 变为只剩 `00000wD`
  - 再决定是否对全量 `20251116..20260617` 重新跑 known/mask15/remask

- task: 汇总 1.5 角秒 known mask 对旧 unknown link 的影响
- files_changed: `WORKLOG.md`
- commands_run:
  - 服务器读取 `known_rematch_20260618_111935_unknown_remask_status.tsv`
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl`，按 `created_utc < 2026-06-18T00:00:00Z` 统计旧 link identity
- key_findings:
  - 统计口径为 remask `status=done` 的 `121` 夜；这些夜当前 unknown 总数 `4840`
  - 当前 `4840` 条中 `4624` 条复用旧 `trkSub` identity，`216` 条为新生成 identity
  - 对应旧结果中这些夜共有 `4917` 条 identity；本次 1.5 角秒 mask 扣掉旧 link `293` 条
  - 净变化为 `4840 - 4917 = -77` 条；即旧 link 删除 `293` 条，同时新 link 增加 `216` 条
  - 旧 link 被扣除分布于 `42` 个夜次；新 link 分布于 `11` 个夜次
  - 四个 high-unknown skip 夜 `20251226`, `20260111`, `20260528`, `20260611` 未进入 assign/package，未纳入旧/新 identity 对比
- validation:
  - `assigned_new + reused_existing = 4840`，与当前 done unknown 总数一致
- remaining_issues:
  - `20260217` 产生 `127` 条新 link 且 GIF repair 仍在运行，需优先人工复查该夜质量
  - JPL 复查 `20260103` 当前 5 条时，直接调用 JPL SB Identification API 超时；后续应固定使用此前已验证的临时程序口径，不再临场改 API 参数
- next_step:
  - 基于本次汇总优先复查新增 link 夜次，尤其 `20260217`, `20251217`, `20251120`, `20251119`, `20260103`

- task: 删除 remask 前旧人工 submit CSV 和旧 submit 派生产物
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器列出 `/pipeline/xiaoyunao/heliolincrr/review_packages/*/*_submit.csv`
  - 删除 20 个旧 `<night>_submit.csv`
  - 删除旧 submit 派生产物：`*_unknown_links_submit_ades.psv`, `*_unknown_links_submit_masked.fits`, `*_unknown_links_submit_masked.json`, `*_unknown_links_submit_stats.json`
  - 精确验证 20 个目标夜次无旧 submit 文件残留，并确认 review package 下全局 `*_submit.csv` 数量为 `0`
- key_findings:
  - 旧 submit CSV 夜次为 `20260101`, `20260102`, `20260103`, `20260104`, `20260105`, `20260106`, `20260107`, `20260108`, `20260109`, `20260110`, `20260112`, `20260114`, `20260115`, `20260116`, `20260117`, `20260119`, `20260120`, `20260121`, `20260122`, `20260512`
  - `20260103` 和 `20260512` 还存在旧 submit masked/ADES/stats 产物，已一并删除
  - 这些标签均对应 known 修复/remask 前的旧 unknown review 包，不能作为新结果完成筛选的证据
- validation:
  - 目标 20 夜 `remaining_targeted=0`
  - `/pipeline/xiaoyunao/heliolincrr/review_packages` 下 `*_submit.csv` 剩余数量为 `0`
- remaining_issues:
  - 所有 remask 后 positive unknown 夜次需要基于新 review package 重新人工 check
  - GIF repair 后台任务仍需完成后复查缺图夜次
- next_step:
  - 待 GIF repair 结束后，重新统计 review package 的 `n_gifs_missing`
  - 重新分发新 review package 给网页人工筛选

## 2026-06-18

- task: 修复 remask 后 review package 不重画 GIF 导致的新 unknown 缺图问题
- files_changed: `heliolincrr/remask_unknown_with_known.py`, `WORKLOG.md`
- commands_run:
  - 本地 `python -m py_compile heliolincrr/remask_unknown_with_known.py`
  - 同步 `remask_unknown_with_known.py` 到服务器并运行 `py_compile`
  - 服务器启动 `/tmp/repair_unknown_gifs_20260619.sh`，对缺 GIF 的 11 夜重跑 `plot_unknown_links.py` 并重打 `package_unknown_review.py`
- key_findings:
  - remask 会重建 unknown JSON/FITS，但此前 package 阶段只拷贝既有 `/pipeline/xiaoyunao/heliolincrr/plots/<night>/unknown_link_<id>_<night>.gif`
  - 当 known remask 改变 unknown link 集合或 linkage_id 时，新 linkage 没有对应旧 GIF，导致 review package 中 `n_gifs_missing > 0`
  - 这不是 JSON 字段写坏；`image_names/objids` 在程序内按分号拆分，手工检查时逐字符打印是检查脚本误用字符串造成的
  - `remask_unknown_with_known.py` 已改为默认在 package 前调用 `plot_unknown_links.py` 按当前 unknown JSON 重新生成 GIF；如需跳过可显式 `--skip-plots`
- validation:
  - 本地和服务器 Python 语法检查通过
  - 服务器 GIF repair 后台进程已开始处理缺图夜次，首先处理最重的 `20260217`
  - 已单独优先补完 `20260103`：重跑 `plot_unknown_links.py` 后写出当前 `5` 条 unknown 的 GIF，重打 review package 后 `n_gifs_copied=5`, `n_gifs_missing=0`, `review_full_rows=15`, `review_ades_rows=15`
- remaining_issues:
  - GIF repair 仍在运行，完成后需复查 11 个缺图夜次的 review manifest/package 是否 `n_gifs_missing=0`
- next_step:
  - repair 完成后更新/复查 remask status 或单独记录 GIF repair status

- task: 复查 `20260103` remask 后 unknown 数仍为 5 的原因
- files_changed: `WORKLOG.md`
- commands_run:
  - 服务器读取 `/processed1/20260103/L4/20260103_unknown_links.json`
  - 服务器检查 `/processed1/20260103/L4/20260103_matched_asteroids_mask15.fits`
  - 服务器读取 `20260103` remask 后 summary 和 review/submit CSV
- key_findings:
  - remask 后 `20260103` 当前 unknown 为 `5` 条，但不是旧人工 submit 中的 `00000wE..00000wI` 仍然残留
  - 新的 mask15 known 表已包含旧 JPL 命中的 `1522 Kokkola`, `2220 Hicks`, `168 Sibylla`, `1795 Woltjer`, `8219 (1996 JL)`，这些旧 known false unknown 已被扣除
  - 当前 unknown 由旧的 `00000wD` 加新分配的 `00001iF`, `00001iG`, `00001iH`, `00001iI` 组成
  - summary 分类从旧版本的 `fit_ok all_same=64`, `mixed_with_non_asteroid=4`, `all_non=6` 变为 `fit_ok all_same=69`, `mixed_with_non_asteroid=0`, `all_non=5`；即旧 5 条 known false unknown 被扣掉，同时原先 4 条 mixed link 在新 mask 下变成 all_non unknown
  - `/pipeline/xiaoyunao/heliolincrr/review_packages/20260103/20260103_submit.csv` 仍是旧网页标签，包含旧 `00000wD..00000wI`，不能用于新 remask 后上报
- validation:
  - 当前 review CSV 只有 `00000wD`, `00001iF`, `00001iG`, `00001iH`, `00001iI` 五行且 `is_real` 为空
- remaining_issues:
  - 新出现的 `00001iF..00001iI` 需要重新人工 check，必要时再用 JPL/Horizons 临时核查
- next_step:
  - 后续上报前以新 review CSV/submit CSV 为准，旧 submit CSV 仅作历史参考

- task: 续跑 known/mask15 driver，并让 batch 遇到缺 L2 夜次时跳过而不是退出
- files_changed: `known_asteroid/submit_pipeline_slurm.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器按三分类口径检查 known/mask15 进度
  - 服务器从 `20260205` 启动 `RUN_ID=known_rematch_20260618_111935` driver
  - 本地 `bash -n known_asteroid/submit_pipeline_slurm.sh known_asteroid/run_known_rematch_then_unknown_remask.sh`
  - 同步 `submit_pipeline_slurm.sh` 到服务器并运行 `bash -n`
- key_findings:
  - 上一轮 driver 已退出，原因是 batch 走到缺 L2 的 `/processed1/20260203/L2` 时 fatal
  - 这种无 L2 夜次属于不适用/跳过，不应终止整个批处理
  - 已改为遇到缺 L2 时输出 `[SKIP] <night> missing L2 dir` 并继续后续夜次
- validation:
  - 本地和服务器 `bash -n` 均通过
  - 旧 driver 停止后，已从 `20260205..20260617` 重启新 driver
- remaining_issues:
  - 新 driver 启动后仍需确认 `20260205` 之后是否成功写入 manifest/array/finalize
- next_step:
  - 确认新 driver 成功越过缺 L2 夜次后，继续监控 known/mask15 完成夜次和最终 unknown remask 启动

- task: 修复 `sbatch` warning 污染 job id 导致的 20260106 finalize dependency 失败
- files_changed: `known_asteroid/submit_pipeline_slurm.sh`, `known_asteroid/run_known_rematch_then_unknown_remask.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `bash -n known_asteroid/submit_pipeline_slurm.sh known_asteroid/run_known_rematch_then_unknown_remask.sh`
  - 同步两个 Slurm 脚本到服务器并运行 `bash -n`
  - 服务器 `scancel 191015` 清理 20260106 没有 dependent finalize 的残留 array
  - 服务器从 `20260106` 重启 `RUN_ID=known_rematch_20260618_111935` driver
- key_findings:
  - Slurm 曾在 array job 成功提交时向 stderr 写入 `Slurm temporarily unable to accept job, sleeping and retrying`，随后 stdout 返回 job id `191015`
  - 旧 `submit_sbatch` 使用 `2>&1` 合并 stdout/stderr，导致 `ARRAY_JOB` 变成 warning 文本加 job id 的多行字符串
  - 后续 `--dependency=afterok:${ARRAY_JOB}` 因 dependency 字符串非法而连续失败，driver 停在 `20260106`
  - 修复后 stdout/stderr 分离；成功时只解析纯数字 job id，stderr warning 仅记录
- validation:
  - 本地和服务器 `bash -n` 均通过
  - 新 driver 进程已从 `20260106..20260617` 启动，旧坏 array `191015` 已取消
  - `20260106` 已重新提交成功：array `195437` / finalize `195438`
- remaining_issues:
  - 新 driver 仍受 Slurm 临时可用性影响，需后续确认 `20260106` 之后夜次是否持续提交
- next_step:
  - 继续按三分类口径监控 known/mask15 完成夜次

- task: 为批量 known 重跑补 Slurm submit retry，并从 `20251228` 续跑
- files_changed: `known_asteroid/submit_pipeline_slurm.sh`, `known_asteroid/run_known_rematch_then_unknown_remask.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `bash -n known_asteroid/submit_pipeline_slurm.sh known_asteroid/run_known_rematch_then_unknown_remask.sh`
  - 同步 retry 修改到服务器 `/pipeline/xiaoyunao/known_asteroid/`
  - 服务器从 `20251228` 重新启动 `RUN_ID=known_rematch_20260618_111935` driver
  - 服务器统计 known submit log、Slurm 队列和 remask status 文件
- key_findings:
  - 原 driver 停在 `20251228`，原因是 Slurm `sbatch` 临时返回 `Resource temporarily unavailable`
  - 已给 known submit 脚本和 known/remask driver 加 `submit_sbatch` retry，默认重试 `12` 次、间隔 `60s`
  - retry 后 `20251228` 成功提交 array `190635` / finalize `190636`
  - 最新统计时 known finalize 已提交到 `20251230`，范围内 `150` 夜中 unique finalize 已提交 `38` 夜，剩余 `112` 夜未提交
  - 当前 mask15 夜级产物 `18` 夜；unknown remask 尚未开始，符合等待所有 known finalize 离队后再启动的设计
- validation:
  - 本地 `bash -n` 通过
  - 服务器进程仍在运行：`run_known_rematch_then_unknown_remask.sh` 调用 `submit_pipeline_slurm.sh`
- remaining_issues:
  - known 提交仍在推进，后续需继续检查是否再遇到 Slurm 临时拒收或队列限制
  - remask status TSV 尚未生成
- next_step:
  - 继续监控 driver 推进到 `20260617`，然后检查 remask job 是否启动并完成

- task: 分离 known 官方上报匹配与 unknown 1.5 角秒扣除，并启动批量重跑
- files_changed: `known_asteroid/match_single_night.py`, `known_asteroid/merge_night_parts.py`, `known_asteroid/slurm_match_one_file.sh`, `known_asteroid/submit_pipeline_slurm.sh`, `known_asteroid/slurm_merge_submit.sh`, `known_asteroid/run_known_rematch_then_unknown_remask.sh`, `known_asteroid/README.md`, `heliolincrr/summarize_single_night.py`, `heliolincrr/remask_unknown_with_known.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `python -m py_compile known_asteroid/match_single_night.py known_asteroid/merge_night_parts.py heliolincrr/summarize_single_night.py heliolincrr/remask_unknown_with_known.py`
  - 本地 `bash -n known_asteroid/slurm_match_one_file.sh known_asteroid/submit_pipeline_slurm.sh known_asteroid/slurm_merge_submit.sh known_asteroid/run_known_rematch_then_unknown_remask.sh`
  - 同步 known 和 heliolincrr 修改到服务器并运行同等语法检查
  - 服务器临时重跑 `20260102 OBJ_MP_0682_0283_cat.fits.gz` 到 `/tmp/known_dual_check`，检查后删除
  - 服务器启动 known/remask 批处理 driver：`RUN_ID=known_rematch_20260618_111935`
- key_findings:
  - 已按用户要求分离两套 known matched 产物：`*_matched_asteroids.fits` 保持官方上报 `1.0"`；`*_matched_asteroids_mask15.fits` 用于 unknown 扣除 `1.5"`
  - `match_single_night.py` 一次 aleph 查询同时写 official 和 mask15，避免重复查询
  - `merge_night_parts.py` 和 Slurm finalize 会合并 official 与 mask15；`export_ades.py` 仍只使用 official `*_matched_asteroids.fits`
  - `summarize_single_night.py` 默认优先使用 `*_matched_asteroids_mask15.fits`，不存在时才回退 official
  - 新增 `remask_unknown_with_known.py`：复用既有 RR/orbit 产物，只用新的 mask15 known 表重建 unknown JSON/FITS、复用/分配 7 位 `trkSub`，并重打 review package
  - 新增 `run_known_rematch_then_unknown_remask.sh`：先提交 forced known batch，再以所有 finalize job 为依赖提交 unknown remask
- validation:
  - 临时验证中 `OBJ_MP_0682_0283` official `1.0"` matched 为 `5` 行且不含 `3331 Kvistaberg`；mask15 为 `9` 行且包含 `3331 Kvistaberg`
  - 本地和服务器 Python/bash 语法检查均通过
  - 临时目录 `/tmp/known_dual_check` 已删除
  - 初版后台 driver 与残留 submit 进程发生并发，重复提交了 `20251130..20251203` 的部分 job；已停止残留进程并取消重复/坏 job `185697..185706`
  - 修正 driver 为轮询 finalize job 队列、全部离队后再提交 remask，不再用旧 job id dependency
  - 新版 driver 从 `20251203` 干净续跑，`20251203` 正常 job 为 array `185799` / finalize `185800`，`20251204` 正常 job 为 array `185847` / finalize `185848`
- running_jobs:
  - 已提交首段 known：`20251116..20251120`
  - 后台 driver 继续提交 known：当前新版 driver 从 `20251203..20260617` 续跑
  - driver 完成提交并轮询全部 known finalize job 离队后，会提交 remask：`20251116..20260616`
  - logs: `/pipeline/xiaoyunao/known_asteroid/runtime/logs/known_rematch_20260618_111935.log`, `/pipeline/xiaoyunao/known_asteroid/runtime/logs/known_rematch_20260618_111935_driver.log`
  - remask outputs: `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/known_rematch_20260618_111935_unknown_remask.log`, `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/known_rematch_20260618_111935_unknown_remask_status.tsv`
- remaining_issues:
  - 批处理仍在运行，需后续检查 driver 是否完成、remask job id、remask status TSV 和高 unknown skip 夜次
  - 旧 submit CSV 只能作为人工判断参考；修复后 review package 需要重新交给网页筛选或映射旧标签
- next_step:
  - 等 known finalize 和 dependent remask 完成后，抽查 `20260102/20260103` 的旧 JPL 命中对象是否从 unknown 中消失
  - 汇总 remask 后各夜 unknown_count 和 review package 完整性

- task: 排查人工真源与 JPL 已知小行星重合导致的 known 提取漏检
- files_changed: `known_asteroid/match_single_night.py`, `known_asteroid/slurm_match_one_file.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地参考 `/Users/yunaoxiao/Desktop/fast_move_gotta/refine_with_horizons.py` 的 JPL/Horizons API 调用方式
  - 从服务器抽取 `20260101..20260107` submit CSV 中 `is_real=1` 的 unknown link，并按用户要求追加 `20260110 00000BM`
  - 本地用 JPL Small-Body Identification API 对人工真源做临时交叉检查，中途按用户要求停止
  - 服务器检查 `/processed1/<night>/L4/known_asteroid_parts/*_all_asteroids.fits` 与 `*_matched_asteroids.fits`
  - 服务器临时重跑部分 known match 到 `/tmp/known_fix_check_20260102` 和 `/tmp/known_fix_check_20260103`，检查后删除
  - 本地和服务器 `python -m py_compile known_asteroid/match_single_night.py`
  - 同步修复到服务器 `/pipeline/xiaoyunao/known_asteroid/`
- key_findings:
  - JPL 临时检查确认至少 `6` 条人工真源实际为已知小行星：
    `20260102 00000wn -> 3331 Kvistaberg`,
    `20260103 00000wE -> 1522 Kokkola`,
    `20260103 00000wF -> 2220 Hicks`,
    `20260103 00000wG -> 168 Sibylla`,
    `20260103 00000wH -> 1795 Woltjer`,
    `20260103 00000wI -> 8219 (1996 JL)`
  - `20260103 00000wD` 与 `20260104 00000wK` 在已完成的临时 JPL 查询中未见匹配；其余目标未继续查询
  - 根因 1：`match_single_night.py` 对 L2 catalog BINTABLE 使用 `NAXIS1/NAXIS2` 作为图像尺寸；实际这是表行字节数和表行数，导致视场中心/半径错误
  - 根因 2：Lowell/aleph 查询中心接近 `360 deg` 且视场跨 RA=0 时会漏掉 0 度另一侧对象；`20260103` 的 `Kokkola/Hicks/Sibylla/Woltjer/8219` 属于这一类
  - 根因 3：默认匹配半径 `1.0"` 太紧，`3331 Kvistaberg` 在当前 Lowell/aleph 预测下距实际检测点约 `1.03..1.30"`，被过滤掉
  - 修复：BINTABLE 使用传入的 `--nx/--ny`；跨 RA=0 视场改用 `RA=0` 查询中心并重算查询半径；后续拆分为 official `1.0"` matched 和 unknown-mask `1.5"` matched
- validation:
  - 修复后临时重跑 `20260102` 三张 `OBJ_MP_0682` 曝光，`3331 Kvistaberg` 均进入 matched
  - 修复后临时重跑 `20260103` 的 `OBJ_MP_0925_0081` 和 `OBJ_MP_1060_0083`，`1522/2220/168/1795/8219` 均进入 matched
  - 本地和服务器 `py_compile` 均通过
  - 本地与服务器 `/tmp` 未保留临时 JPL/known 验证脚本或结果目录
- remaining_issues:
  - 已有 known matched、unknown links、review package 均是在修复前生成的，受影响夜次需要重跑 known 提取和后续 unknown 扣除/打包
  - 需要评估全量历史中跨 RA=0 视场和 `1.0"` 半径漏检造成的 unknown 污染范围
- next_step:
  - 先重跑用户已人工检查的 `20260101..20260107` 和 `20260110` 的 known/unknown 链路，确认人工真源中已知小行星被扣除
  - 再决定是否全量重跑 known extraction 后重建 unknown review packages

- task: 确认早期 MPC unknown submit 来源并删除 8 位 trkSub 备份
- files_changed: `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器删除 `/pipeline/xiaoyunao/data/heliolincrr/backups/trksub_8char_20260618_094807`
  - 服务器统计 `/processed1/20260220/L4/20260220_unknown_links_ades.psv`
  - 服务器统计 `/processed1/20260220/L4/20260220_unknown_links.json`
  - 服务器统计 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl` 中 `20260220` 记录
- key_findings:
  - 用户确认 `2026-05-14T03:00:19.564_0000Bx4c` 是早期 MPC submit 时间/ID，不是观测时间
  - 该 submit 对应 `20260220` unknown 正式提交，提交时未做人工 check
  - 早期记录显示当时提交版本为 `34` 条 unknown link、`102` 行 ADES obsData，包含旧 `00000001` 形式 ID；迁移后对应 7 位形式为 `0000001`
  - 当前服务器上的 `20260220` 产物是后续 full remask 覆盖后的版本：`29` 条 unknown link、`87` 行 ADES obsData，history 中 `20260220` 也为 `29` 条
  - 删除前备份目录大小为 `6.6G`；用户确认不需要保留后已删除
- validation:
  - 服务器确认 `/pipeline/xiaoyunao/data/heliolincrr/backups/trksub_8char_20260618_094807` 已删除
  - 当前 `20260220_unknown_links_ades.psv` 表头后 obsData 行数为 `87`
- remaining_issues:
  - 早期已发往 MPC 的 8 位 `trkSub` 记录无法通过本地文件迁移自动更改 MPC 端记录
- next_step:
  - 后续所有 unknown submit 使用 7 位 `trkSub`，并先经过 submit CSV 人工 check

- task: 将 unknown `trkSub` 从 8 位改为 MPC 要求的 7 位，并迁移服务器产物
- files_changed: `heliolincrr/assign_unknown_trksub.py`, `heliolincrr/summarize_single_night.py`, `heliolincrr/export_unknown_ades.py`, `heliolincrr/package_unknown_review.py`, `heliolincrr/migrate_trksub_7char.py`, `heliolincrr/README.md`, `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `rg` 搜索 `trkSub` 8 位硬编码和文档
  - 本地 `python3 -m py_compile heliolincrr/assign_unknown_trksub.py heliolincrr/summarize_single_night.py heliolincrr/export_unknown_ades.py heliolincrr/package_unknown_review.py heliolincrr/submit_reviewed_unknown.py heliolincrr/migrate_trksub_7char.py`
  - 服务器审计 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl`
  - 服务器备份 `/pipeline/xiaoyunao/data/heliolincrr/backups/trksub_8char_20260618_094807`
  - 服务器 dry-run `/pipeline/xiaoyunao/heliolincrr/migrate_trksub_7char.py --dry-run`
  - 服务器正式运行 `/pipeline/xiaoyunao/heliolincrr/migrate_trksub_7char.py`
  - 服务器重打 `/pipeline/xiaoyunao/heliolincrr/review_packages/*_unknown_review.tar.gz`
  - 服务器用 `submit_reviewed_unknown.py 20260103` 和 `submit_reviewed_unknown.py 20260512` 做 dry run
  - 服务器限定搜索 `2026-05-14T03:00:19.564`, `0000Bx4c`, `000Bx4c`
- key_findings:
  - MPC 实际要求 `trkSub` 不超过 `7` 字符；此前实现为固定 `8` 位 managed base62
  - 服务器 history 共 `4917` 条，迁移前全部为 `8` 位且首位均为 `0`，最大 `000001hj`
  - 迁移策略为删除首位 `0`，保留 base62 序列值和历史 identity 关系不变，例如 `000000xP -> 00000xP`
  - 代码已改为 managed `7` 位 base62，通用校验改为 `1..7` 字符
  - 服务器迁移改写 history、unknown JSON/FITS/PSV、review CSV、submit CSV、review manifest/FITS、combined FITS/CSV，并重命名 GIF 文件
  - review tar.gz 已全部重打，共 `120` 个
  - postcheck dry-run 结果为 `changed_files=0`, `changed_items=0`, `renamed_files=0`
  - `20260103` submit dry run 输出 `6` 个 7 位 `trkSub`、`18` 行 ADES obsData
  - `20260512` submit dry run 输出 `1` 个 7 位 `trkSub`、`3` 行 ADES obsData
  - 现有服务器 L4 PSV/reply 中未找到 `2026-05-14T03:00:19.564`, `0000Bx4c` 或 `000Bx4c`
  - 项目记录中此前真实 unknown submit 指向 `20260220`；当前 `/processed1/20260220/L4/20260220_unknown_links_ades.psv` 已迁为 7 位，且不包含该 2026-05-14 观测时间
- validation:
  - 服务器 history 迁移后 `length_counts={7: 4917}`, first5 为 `0000001..0000005`, last5 为 `00001hf..00001hj`
  - 抽查 `20260103_unknown_review.csv`, `20260103_submit.csv`, `20260512_submit.csv` 均为 7 位
  - 抽查 `20260103` GIF 文件名和 tar 内部文件名均为 7 位
  - combined CSV old 8 位 token count 为 `0`
  - 未运行 MPC validate，未正式 submit
- remaining_issues:
  - 已经发往 MPC 的历史提交无法在 MPC 端通过本地迁移回改；如需纠正已提交记录，需要按 MPC 规则另行处理
  - 用户提供的 `2026-05-14T03:00:19.564_0000Bx4c` 未在当前服务器提交产物中定位到源文件
- next_step:
  - 后续人工 check 和 unknown submit 统一使用 7 位 `trkSub`
  - 若需要继续追查 `0000Bx4c`，需要用户提供 MPC 返回邮件/网页上下文或本地原始提交文件

- task: 排查 `20260103` unknown 6 条 link 全部为真源的原因
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/20260103/analysis/20260103_single_night_summary.txt`
  - 服务器读取 `/processed1/20260103/L4/20260103_unknown_links.json`
  - 服务器检查 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260103/20260103_unknown_review.csv`
  - 服务器检查 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260103/20260103_submit.csv`
  - 服务器统计 unknown 所在 L2/mask_gaia 文件行数、known matched 分布、tracklet group 分布
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/20260103/rr_links/orbit_confirm/orbit_links.fits`
- key_findings:
  - `20260103` 来自全量批次 `unknown_full_remask_20260514_171651`，状态为 `done rc=0 unknown=6 review_full_rows=18 ades_rows=18`
  - review CSV 和 submit CSV 中 6 条均为 `is_real=1`
  - summary 显示 `tracklets_total=718`, `links_total=79`, `orbit_fit_ok=74`, `unknown_fit_ok_catalog_rows=6`
  - link 分类为 `all_same_asteroid=64`, `mixed_with_non_asteroid=4`, `all_non_asteroid=11`；fit_ok 后 `all_non_asteroid=6`
  - 5 条非已知 link 在 orbit 阶段失败，`fail_reason=max_v`
  - masked catalog 共 `118` 个 MP 文件、`31948` 行，平均每文件约 `271` 行；unknown 所在文件 `101..411` 行，没有 dense group 爆炸
  - 6 条 unknown 集中在 fields `0924`, `0925`, `1060`，每条均为 `3` 个观测点、`2` 条 tracklet 组成
  - `20260103` 更像是低假阳性压力且 orbit filter 有效的夜次，不是处理异常
- validation:
  - review manifest `n_gifs_missing=0`, `review_full_rows=18`, `review_ades_rows=18`
  - unknown 所在文件均有少量 known matched detections，known subtraction 正常工作
- remaining_issues:
  - 部分单夜 orbit 元素为高偏心/负半长轴，可能是 3 点短弧拟合退化；人工真源判断仍需以 GIF/后续复测为准
- next_step:
  - 可把 `20260103` 作为人工 check 质量较好的正例夜次，用于测试 submit CSV 到 ADES validate 流程

## 2026-06-17

- task: 接入网页 `<night>_submit.csv` 到 unknown 人工筛选后导出/上报链路
- files_changed: `heliolincrr/export_unknown_ades.py`, `heliolincrr/submit_reviewed_unknown.py`, `heliolincrr/README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器查找 `/pipeline/xiaoyunao/heliolincrr/review_packages/*/*_submit.csv`
  - 服务器抽查 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260512/20260512_submit.csv`
  - 本地 `python3 -m py_compile heliolincrr/export_unknown_ades.py heliolincrr/submit_reviewed_unknown.py heliolincrr/package_unknown_review.py`
  - 本地 `scp -P 20093 heliolincrr/export_unknown_ades.py heliolincrr/submit_reviewed_unknown.py heliolincrr/README.md smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/`
  - 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python submit_reviewed_unknown.py 20260512`
  - 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python -m py_compile export_unknown_ades.py submit_reviewed_unknown.py package_unknown_review.py`
- key_findings:
  - 服务器当前已有一个 submit CSV：`/pipeline/xiaoyunao/heliolincrr/review_packages/20260512/20260512_submit.csv`
  - 该文件表头为 `tracklet_id,is_real`，共 `28` 条判定，其中 `1` 条为真源、`27` 条为假源
  - `export_unknown_ades.py` 新增 `--submit-csv` 模式，默认读取 `<review-root>/<night>/<night>_submit.csv`
  - `--submit-csv` 模式会强制要求每个 unknown link 都有明确 `0/1`，并只保留 `is_real=1`
  - 新增 `submit_reviewed_unknown.py` 作为人工 check 完成后的单夜入口；默认只生成 masked 产物和 ADES PSV，不 validate、不 submit
  - `20260512` dry run 生成 `1` 个 masked unknown link 和 `3` 行 ADES obsData
- validation:
  - 本地和服务器 `py_compile` 均通过
  - 服务器 dry run 产物存在：
    - `/processed1/20260512/L4/20260512_unknown_links_submit_masked.json`
    - `/processed1/20260512/L4/20260512_unknown_links_submit_masked.fits`
    - `/processed1/20260512/L4/20260512_unknown_links_submit_ades.psv`
    - `/processed1/20260512/L4/20260512_unknown_links_submit_stats.json`
  - 未运行 MPC validate，未正式 submit
- remaining_issues:
  - 需要选定第一批人工 check 夜次，批量生成 `<night>_submit.csv`
  - 真正提交前应先对目标夜运行 `submit_reviewed_unknown.py <night> --validate`
- next_step:
  - 对已生成 submit CSV 的夜次先 dry run，再 validate；确认 reply 正常后才显式 `--submit`

- task: 统计 2025 年 unknown/review 产物并调整短期优先级到人工 check
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器统计 `/processed1/2025*/L4/*_unknown_links.json`
  - 服务器统计 `/pipeline/xiaoyunao/heliolincrr/review_packages/<night>/<night>_unknown_review.csv`
  - 服务器检查 2025 年 review manifest、GIF 缺失和 `*_unknown_review.tar.gz`
- key_findings:
  - 2025 年共有 `37` 个夜次有 unknown/review 产物
  - 其中 `35` 个夜次 `unknown_count > 0`，`2` 个夜次为 zero unknown
  - 2025 年 unknown link/review CSV 行合计 `1948`
  - 2025 年 review CSV 当前未填写：`filled=0`, `is_real=1` 为 `0`, `is_real=0` 为 `0`
  - 2025 年 review manifest 和 CSV 均完整，GIF 缺失合计 `0`
  - 2025 年 `*_unknown_review.tar.gz` 共 `37` 个，均在 `/pipeline/xiaoyunao/heliolincrr/review_packages/` 根目录
  - 用户确认 daily recovery/monitor 等 unknown 自动化稳定后再做；当前重点转回人工 check
- validation:
  - 服务器逐夜输出 `night, unknown, filled, real, false, blank`
  - 抽查 `20251116` per-night review 目录，确认 CSV/FITS/manifest/GIF 目录存在
- remaining_issues:
  - 2025 年 `1948` 条 review CSV 尚未人工填写
  - 需要确定网页人工 check 的分发顺序和完成判定
- next_step:
  - 优先推进 2025 年 review CSV 人工 check，尤其跳过 zero unknown 夜 `20251128`, `20251201`

- task: 排查高 unknown 夜次、`20260605` known-only 自动触发缺失和服务器重启后的 daily 补跑
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器统计 `20260528`, `20260611` 及正常对照夜的 summary、tracklet/link classification、unknown group/file 分布
  - 服务器统计 `/processed1/20*/L4/*_unknown_links.json` 和 review package manifest 覆盖夜次
  - 服务器检查 `crontab -l`、`known_asteroid/run_daily.sh`、`known_asteroid/runtime/logs/20260605_daily.log`
  - 服务器补跑 `known_asteroid/submit_pipeline_slurm.sh --batch false --submit-mpc false --max-parallel 2 20260605`
  - 服务器检查 `uptime -s`, `who -b`, `last -x reboot shutdown`
  - 服务器手动补跑 `/pipeline/xiaoyunao/survey/run_daily.sh 2026-06-17`
  - 服务器手动补跑 `/pipeline/xiaoyunao/known_asteroid/run_daily.sh 2026-06-17`
- key_findings:
  - `20260528` 高 unknown 不是单纯 known catalog 缺失；`tracklets_total=92792`, `links_total=1170`, `unknown_count=1168`，link class 主要为 `all_non_asteroid`
  - `20260528` 异常集中在 group `47` 及 `OBJ_MP_1428_0236/0287/0309`，少数文件组合生成极大量 tracklets
  - `20260611` 有大量 known link 被识别；`tracklets_total=267450`, `links_total=1319`, `unknown_count=653`，其中 `all_same_asteroid=636`, `all_non_asteroid=653`
  - `20260611` unknown 集中在 groups `57`, `59`, `61` 及 `OBJ_MP_1698`, `OBJ_MP_1434`, `OBJ_MP_1828` 对应文件组
  - 当前有 unknown JSON 的夜次共 `120` 个，其中 `114` 个 positive unknown、`6` 个 zero unknown，unknown link 合计 `4917`
  - review manifest 覆盖同样为 `120` 夜，manifest detection/ADES 行合计 `14784`，GIF 缺失合计 `0`
  - review CSV 共 `120` 个，`4917` 行；已填写 `110` 行，其中 `is_real=1` 有 `15` 条，`is_real=0` 有 `95` 条
  - `20260605` 未自动跑 known-only 的直接原因是缺少 `20260606_daily.log`；按 `run_daily.sh` 逻辑应由 `2026-06-06 09:00` 的 cron 处理 target night `20260605`
  - 手动补跑 `20260605` known-only 后仅生成 `20260605_all_asteroids.fits`；两个 MP 文件均无 matched detections，因此仍无 matched FITS，unknown wrapper 会继续按 `missing_known_matched` 跳过
  - 服务器 `2026-06-17 16:00:12` 重启，早于重启的 `09:00` cron 不会由普通 cron 自动补跑
  - 已手动补跑 `2026-06-17` survey daily，生成 `/pipeline/xiaoyunao/survey/runtime/plans/20260617_plan.json/.txt` 和发布版 `/pipeline/xiaoyunao/script/20260617_plan.txt`
  - 已手动补跑 `2026-06-17` known daily；target night 为 `20260616`，因 `/processed1/20260616` 缺失而安全 skip
- validation:
  - 服务器确认 `/pipeline/xiaoyunao/script/current_plan.txt` 已更新为 `20260617` 计划
  - 服务器确认 `/pipeline/xiaoyunao/known_asteroid/runtime/logs/20260617_daily.log` 存在且记录 `target_night=20260616`
  - 未对 unknown 做 validate 或 submit
- remaining_issues:
  - `20260528`、`20260611` 需要进一步决定是人工排除异常场、加 dense group 策略，还是按更严格源密度/tracklet 限制重跑
  - 需要新增 daily recovery/check wrapper，避免服务器 09:00 关机或 cron miss 后无人发现
  - unknown daily、review package、人工筛选完成后的上报 watcher 仍未正式接入 crontab/recovery
- next_step:
  - 实现一个幂等的 daily monitor/recovery 脚本，检查 survey plan、known daily、unknown/review/submit request 的缺口并按策略补跑
  - 将高 unknown 夜次纳入单独异常夜清单，避免自动流程误上报

- task: 恢复服务器连接后处理 `20260514` 之后新增 unknown 夜次
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查旧批次 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313_status.tsv`
  - 服务器审计 `/processed1` 中 `20260514` 之后 L2、MP L2、known matched、unknown/review 产物
  - 服务器启动 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260617_161428.log`
  - 服务器运行 `known_asteroid/submit_pipeline_slurm.sh --batch false --submit-mpc false --max-parallel 2 20260605`
  - 服务器修正 `unknown_after_20260514_20260617_161428_status.tsv` 中临时 PSV 表头多计的 `ades_rows`
- key_findings:
  - 旧批次 `unknown_after_20260514_20260603_162313` 已不在运行，状态表只有表头，日志停在 `20260528 mask_gaia`
  - 新批次 `unknown_after_20260514_20260617_161428` 已完成，未 validate，未 submit
  - `20260528` 完整跑到 summary 后因 `unknown_count=1168 > 200` 被保护性 skip
  - `20260529` 完成：`unknown=29`, `review_full_rows=87`, `ades_rows=87`, GIF 缺失 `0`
  - `20260530` 完成：`unknown=21`, `review_full_rows=63`, `ades_rows=63`, GIF 缺失 `0`
  - `20260601` 完成：`unknown=19`, `review_full_rows=57`, `ades_rows=57`, GIF 缺失 `0`
  - `20260605` 初始缺 known matched；补跑 known-only 后两个 MP 文件均无 matched detections，只生成 `20260605_all_asteroids.fits`，仍不进入 unknown
  - `20260611` 完整跑到 summary 后因 `unknown_count=653 > 200` 被保护性 skip
  - 成功夜均写出 unknown JSON/FITS、ADES PSV、review package manifest/tar
- validation:
  - 状态表：`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260617_161428_status.tsv`
  - 日志：`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260617_161428.log`
  - `pgrep` 确认本轮 unknown 相关后台进程已退出
  - 抽查 manifest：`20260529`, `20260530`, `20260601` 的 `n_gifs_missing=0`，tar/JSON/FITS/PSV 均存在
- remaining_issues:
  - `20260528` 和 `20260611` unknown 数过高，需要单独复盘是否是数据/known subtraction/mask/场区问题
  - `20260605` 只有 2 个 MP 文件且无 known matched，当前未形成 unknown 产物
  - 本轮仍是手动批处理，正式 daily unknown wrapper 尚未实现
- next_step:
  - 抽查 `20260529`, `20260530`, `20260601` review package 内容并交给网页筛选
  - 单独复盘 `20260528`、`20260611` 的高 unknown 原因
  - 若 `20260605` 后续需要处理，先决定是否允许 no matched detections 写 schema-only matched 文件

- task: 尝试检查服务器 unknown 新夜次处理进度并纳入新增观测
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git status --short --branch`, `git branch --show-current`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`
  - 本地读取 `WORKLOG.md`, `PLAN.md`
  - 本地尝试 `ssh -p 20093 smtpipeline@www.xinglong-naoc.cn`
  - 本地尝试 `nc -vz -w 10 www.xinglong-naoc.cn 20093`
  - 本地尝试 `ping -c 3 www.xinglong-naoc.cn`
- key_findings:
  - 本地 `main` 仍比 `origin/main` ahead 2，未发现本地未提交代码改动
  - `www.xinglong-naoc.cn` 可 ping 通，解析到 `121.26.32.218`，3 次 ping 均成功
  - SSH 端口 `20093` 连接超时：`nc` 返回 `Operation timed out`
  - 默认 SSH 连接最终被本地 `127.0.0.1:7890` 代理关闭
  - 未能进入服务器，无法确认 `unknown_after_20260514_20260603_162313` 是否完成，也无法审计或启动新增观测夜次处理
- validation:
  - 仅完成本地网络连通性检查；服务器端无可验证结果
- remaining_issues:
  - 需要服务器 SSH 端口或本地代理恢复后再继续
  - 恢复后第一步应检查旧 PID/状态表，再审计 `/processed1` 中新增夜次
- next_step:
  - 连接恢复后运行：
    - `cat /pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313_status.tsv`
    - `pgrep -af 'unknown_after_20260514|run_single_night|mask_gaia.py|plot_unknown_links|package_unknown_review|export_unknown_ades'`
    - 审计 `/processed1` 中 `20260601` 之后有 L2、MP L2、known matched 但缺 unknown/review 产物的夜次

## 2026-06-03

- task: 启动 `20260514` 之后新观测夜次的 unknown 处理，先产出结果但不上报
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器审计 `/processed1` 中 `20260514` 之后夜次的 L2、MP L2、known matched、unknown/review 产物
  - 服务器后台启动 `unknown_after_20260514_20260603_162313`
  - 服务器检查 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313.log`
  - 服务器检查 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313_status.tsv`
- key_findings:
  - 可处理新夜次为 `20260528`, `20260529`, `20260530`, `20260601`
  - `20260515`, `20260531`, `20260602` 无 L2，未纳入本轮处理
  - 四个目标夜均有 MP L2 和 `/processed1/<night>/L4/<night>_matched_asteroids.fits`
  - 启动时四个目标夜均无 unknown JSON/ADES/review manifest/tar
  - 后台 PID 为 `388129`
  - 日志：`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313.log`
  - 状态表：`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313_status.tsv`
  - 处理策略：`EXPORT_UNKNOWN_ADES=0`, `VALIDATE_UNKNOWN_MPC=0`, `SUBMIT_UNKNOWN_MPC=0` 跑 `run_single_night.sh`；随后打 review package 并导出 ADES PSV，但不 validate/submit
  - 最后一次成功检查时 `20260528` 正在 `mask_gaia`，已写出 `46/279` 个 masked MP catalog
  - 随后 SSH 连接经本地 `127.0.0.1:7890` 代理多次 reset/timeout，未能继续确认进度
- validation:
  - 已确认后台任务启动，`20260528` 的 `run_single_night.sh` 和 `mask_gaia.py` 进程存在
  - 状态表当时仍只有表头，尚无完成夜次
- remaining_issues:
  - 需要网络恢复后继续检查 PID、状态表和日志
  - 若 `20260528` 长时间卡在 `mask_gaia`，需停止本轮后台任务并改用较小 `nproc` 或单文件定位
- next_step:
  - 重新连接服务器后执行 `cat /pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_after_20260514_20260603_162313_status.tsv`
  - 检查是否存在 `/processed1/20260528/L4/20260528_unknown_links.json` 和 review package manifest/tar

- task: 查看服务器小行星盲搜、人工复核和 unknown 上报进展
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git status --short --branch`, `git branch --show-current`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`
  - 本地读取 `WORKLOG.md`, `PLAN.md`
  - 服务器检查 `pgrep -af 'run_unknown_full_remask|run_single_night|run_daily_unknown|plot_unknown_links|package_unknown_review|export_unknown_ades|submit'`
  - 服务器统计 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651_status.tsv`
  - 服务器检查 review package、combined summary、review CSV 人工填写情况、crontab 和 unknown MPC reply 文件
- key_findings:
  - 当前无 unknown full remask、单夜 unknown、review package、ADES export 或 unknown submit 进程在跑
  - 最新完成全量为 `unknown_full_remask_20260514_171651`，范围 `20251119..20260514`，完成时间 `2026-05-15T16:41:11+08:00`
  - 状态表共 `177` 行：`done=115`, `skip=62`
  - done 夜累计 `unknown_count=4764`, `review_full_rows=14325`, `ades_rows=14325`
  - skip 原因：`no_l2=56`, `no_mp_l2=2`, `missing_known_matched=1`, `unknown_links_after_known_gt_200=3`
  - combined 产物校验通过：link rows `4764`, detection rows `14325`, per-night mismatches `0`
  - review packages 共 `117` 个 manifest/tar，包含早期 `20251116` 和 `20251118`；合计 review CSV 行 `4848`
  - 已有人在 6 个 review CSV 中填写 `is_real`：总计 `52` 条已判定，其中 `4` 条为 `1`，`48` 条为 `0`
  - `run_single_night.sh` 和 `export_unknown_ades.py` 已有 review CSV 过滤、validate 和 submit 开关，但默认 `EXPORT_UNKNOWN_ADES=0`, `VALIDATE_UNKNOWN_MPC=0`, `SUBMIT_UNKNOWN_MPC=0`
  - crontab 目前只有 `known_asteroid/run_daily.sh`，没有 unknown daily wrapper
  - 未发现 `*_unknown_mpc_reply.txt` 或 `*_unknown_validate_reply.txt`，只有常规 known-object MPC reply
- validation:
  - 服务器 combined summary 显示 `per_night_mismatches=0`
  - review package manifest required outputs 缺失数为 `0`
- remaining_issues:
  - 人工复核只完成少量夜次的一部分条目，尚未形成全量筛选结果
  - 人工筛选后的 unknown ADES 未重新导出/validate/submit
  - 正式 daily unknown wrapper 和 crontab 尚未接入
- next_step:
  - 先完成人工复核目标夜次，再用 `export_unknown_ades.py --review-csv --require-review --validate` 做测试验证；确认无误后才显式 `--submit`

## 2026-05-16

- task: 合并全量 unknown 人工复核包 FITS，生成 `4764` 条 link 的总表并传到桌面
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651_status.tsv`
  - 服务器按状态表 `done` 夜次合并 `/pipeline/xiaoyunao/heliolincrr/review_packages/<night>/<night>_unknown_review_full.fits`
  - 本地 `scp -P 20093 smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/review_packages/combined/unknown_full_remask_20260514_171651_* /Users/island/Desktop/unknown_review_combined_20260516/`
  - 本地 `wc -l /Users/island/Desktop/unknown_review_combined_20260516/unknown_full_remask_20260514_171651_unknown_review_links_4764.csv`
- key_findings:
  - 按状态表 `done` 夜次合并，不混入旧 review package
  - 状态表期望 unknown link 数为 `4764`，生成 link-level FITS 共 `4764` 行
  - 状态表期望 review full detection 行数为 `14325`，生成 detection-level FITS 共 `14325` 行
  - 每夜 link 数与状态表逐夜核对无差异：`per_night_mismatches=0`
  - `done` 夜次共 `115` 个，其中 `6` 个为 zero-unknown done night
- validation:
  - 本地 CSV 为 `4765` 行，扣除表头后为 `4764` 条 unknown link
  - 本地目录 `/Users/island/Desktop/unknown_review_combined_20260516/` 已包含 link FITS、link CSV、detection FITS 和 summary
- remaining_issues:
  - 该合并表尚未加入长期自动产物生成流程
- next_step:
  - 后续若 daily wrapper 固化，可把这类全量合并表作为审计产物自动生成

- task: 同步本地 `main` 到 `origin/main`，恢复 PPT 本地改动，并记录 unknown full remask 完成统计
- files_changed: `known_asteroid/make_ppt_known_object_plots.py`, `heliolincrr/plot_orbit_fit_diagnostic.py`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git stash push -u -m "preserve ppt local changes before syncing main"`
  - 本地 `git merge --ff-only origin/main`
  - 本地 `git stash apply stash@{0}`
  - 本地 `python3 -m py_compile known_asteroid/make_ppt_known_object_plots.py heliolincrr/plot_orbit_fit_diagnostic.py`
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651.log`
  - 服务器统计 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651_status.tsv`
- key_findings:
  - 本地 `main` 已从 `492fcc6` 快进到 `013b4da`
  - PPT 本地改动已应用回当前 `main`
  - `PLAN.md` 冲突已按远端 `heliolincrr` 主线为基础解决，并保留 PPT 素材旁支状态
  - `unknown_full_remask_20260514_171651` 已在服务器完成，完成时间为 `2026-05-15T16:41:11+08:00`
  - 状态表共 `177` 行：`done=115`, `skip=62`
  - skip 原因为：`no_l2=56`, `unknown_links_after_known_gt_200=3`, `no_mp_l2=2`, `missing_known_matched=1`
  - 完成夜次累计 unknown link 数为 `4764`
  - 状态表最后一行为 `20260514 skip rc=0 no_l2`
- validation:
  - 已确认当前没有仍在运行的 `run_unknown_full_remask` / `run_single_night` / `plot_unknown_links` / `package_unknown_review` / `export_unknown_ades` 任务
  - `python3 -m py_compile known_asteroid/make_ppt_known_object_plots.py heliolincrr/plot_orbit_fit_diagnostic.py`
- remaining_issues:
  - 还需系统审计全量重跑的 review package、ADES 行数和 skip 夜次
  - 还需新增正式 daily unknown wrapper
- next_step:
  - 提交并推送本次同步后的 PPT 改动和状态表统计记录

## 2026-05-15

- task: 更新 unknown 人工复核包输出文档
- files_changed: `OUTPUTS.md`, `WORKLOG.md`
- commands_run:
  - 本地 `rg -n "review|unknown|复核|package|人工" OUTPUTS.md`
  - 本地 `sed -n '1,240p' OUTPUTS.md`
  - 服务器检查 `/pipeline/xiaoyunao/heliolincrr/review_packages/20251116/`
- key_findings:
  - 服务器实际复核包除 GIF、CSV、manifest 外，还包含 `*_unknown_review_full.fits` 和 `*_unknown_review_ades.fits`
  - 原 `OUTPUTS.md` 的 unknown 人工复核包段落漏记这两个 FITS
- validation:
  - 以 `20251116` 复核包目录和 tar 内容确认文件结构
- remaining_issues:
  - 无
- next_step:
  - 后续若 review package 再增加产物，同步更新 `OUTPUTS.md`

- task: 查看服务器 unknown full remask 进度
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git status --short --branch`, `git branch --show-current`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`
  - 本地读取 `WORKLOG.md`, `PLAN.md`
  - 服务器检查最新 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_*.log`
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651_status.tsv`
  - 服务器检查 `pgrep -af 'run_unknown_full_remask|run_single_night|plot_unknown_links|package_unknown_review|export_unknown_ades'`
  - 服务器统计 `/pipeline/xiaoyunao/heliolincrr/plots/20260218/*.gif`
- key_findings:
  - 本地 `main` 与 `origin/main` 对齐；`WORKLOG.md` 和 `PLAN.md` 有未提交的进度记录改动
  - 全量任务仍为 `/tmp/run_unknown_full_remask_from_20251119.sh`，PID `1653862`
  - 最新日志仍为 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651.log`
  - 状态表当前累计 `done=73`, `skip=18`
  - skip 原因：`no_l2=14`, `no_mp_l2=1`, `unknown_links_after_known_gt_200=3`
  - 状态表最后完成/跳过行是 `20260217 skip rc=20 unknown_links_after_known_gt_200`
  - 当前正在跑 `20260218` 的 `plot_unknown_links.py`
  - `20260218` 已写出 unknown JSON/FITS，扣 known 后 `unknown=124`
  - `20260218` `trkSub` 分配 `assigned_new=124`, `history_records_before=3596`
  - `20260218` 当前 GIF 进度为 `18/124`
- validation:
  - 服务器确认 `/processed1/20260218/L4/20260218_unknown_links.{json,fits}` 已存在
- remaining_issues:
  - `20260218` 仍未完成 GIF/review package/状态表收尾
  - 需要继续监控是否顺利进入 `20260219` 及后续夜次
- next_step:
  - 等 `20260218` 完成后检查 status 行、review full rows、ADES rows 和 review package tar

## 2026-05-14

- task: 恢复会话并查看服务器 unknown full remask 进度
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git status --short --branch`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`
  - 本地读取 `WORKLOG.md`, `PLAN.md`
  - 服务器检查最新 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_*.log`
  - 服务器检查进程 `ps -fp 1653862,1654354,1655084`
  - 服务器统计 `/pipeline/xiaoyunao/heliolincrr/plots/20251119/*.gif`
- key_findings:
  - 本地 `main` 与 `origin/main` 对齐，恢复前无未提交改动
  - 旧记录中的 PID `1652847` 已不在；当前全量任务为 `/tmp/run_unknown_full_remask_from_20251119.sh`，PID `1653862`
  - 最新日志为 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651.log`
  - 用户更正：`20251119` 应继续处理，不再视为跳过夜次
  - `20251119` 已写出 unknown JSON/FITS，扣 known 后 `unknown=67`，低于 `MAX_UNKNOWN_LINKS_AFTER_KNOWN=200`
  - `20251119` 正在运行 `plot_unknown_links.py` 生成 GIF，最近检查为 `14/67`
  - 状态表 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_20260514_171651_status.tsv` 当前仍只有表头，说明该夜还未收尾
- validation:
  - 服务器进程确认主脚本、`run_single_night.sh 20251119` 和 `plot_unknown_links.py 20251119` 均在运行
- remaining_issues:
  - GIF 生成较慢，需继续监控 `20251119` 是否完成 review package/ADES 导出并进入下一夜
- next_step:
  - 继续 tail 最新日志和 status TSV；待 `20251119` 完成后检查 `unknown_count`, `review_full_rows`, `ADES PSV` 行数

- task: 用新 Gaia mask 规则清理并全量重跑 `20251115..20260514` unknown 链路
- files_changed: `heliolincrr/mask_gaia.py`, `heliolincrr/merge_tracklets_night.py`, `heliolincrr/package_unknown_review.py`, `heliolincrr/run_single_night.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `python3 -m py_compile heliolincrr/package_unknown_review.py heliolincrr/merge_tracklets_night.py ...`
  - 本地 `bash -n heliolincrr/run_single_night.sh`
  - 服务器同步 `mask_gaia.py`, `merge_tracklets_night.py`, `package_unknown_review.py`, `run_single_night.sh`
  - 服务器验证 `package_unknown_review.py 20260220 --out-dir /tmp/review_pkg_full_test_20260220`
  - 服务器启动 `/tmp/run_unknown_full_remask_20260514.sh`
- key_findings:
  - `mask_gaia.py` 已改为同时用 `RA_Win/DEC_Win` 和 `RA_PSF/DEC_PSF` 匹配 Gaia，任一坐标对在阈值内即删除静止源
  - `run_single_night.sh` 使用 `--match-arcsec 1.5`
  - `package_unknown_review.py` 现在除 GIF 和两列 review CSV 外，还写 `*_unknown_review_full.fits`，逐 detection 包含 `RA_Win/DEC_Win`, `RA_PSF/DEC_PSF`, `trk_sub`, `linkage_id`, detection 所属 tracklet、整条 link 的 tracklet 列表和轨道摘要
  - `merge_tracklets_night.py --allow-empty` 可为无 group/no tracklet 夜写 schema-only `tracklets_ALL`
  - `run_single_night.sh` 遇到 0 tracklet 会继续写 0-link/orbit/summary/unknown 空结果，不再 fatal
  - 初始全量脚本从 `20251115` 启动；`20251115` 生成 `882` 个 unknown 后进入 GIF 阶段，用户判断该晚结果有问题
  - 已终止 `20251115` 当前运行，清理 `20251115` 的 `mask_gaia`, `tracklets_linreproj`, `rr_links`, `analysis`, plots, review package, unknown JSON/FITS/ADES 和刚写入的 `trkSub` history
  - 已重启全量脚本，改从 `20251116` 跑到 `20260514`
  - `20251116` 完成：`unknown=11`, `ades_rows=33`, `review_full_rows=33`
  - `20251118` 完成：`unknown=73`, `ades_rows=219`, `review_full_rows=219`
  - `20251119` orbit confirm 得到 `fit_ok=1481/1493`，扣除 known 后仍有 `67` 条 unknown；用户判断该晚也不可信；已终止并清理该晚 unknown/过程产物
  - 曾临时按 orbit `fit_ok>200` 跳过，用户纠正为应在扣除 known 之后判断；现已撤销 orbit fit_ok 阈值
  - `run_single_night.sh` 新增 `MAX_UNKNOWN_LINKS_AFTER_KNOWN`，默认 `200`；summarize/扣 known 后若 unknown catalog 行数超过阈值，返回 skip code `20`，并删除该晚 unknown/ADES 输出
  - 已启动新续跑脚本从 `20251120` 继续，保留已有 `trkSub` history，不重置 `20251116` 和 `20251118` 编号
  - 全量脚本会清理旧 unknown/heliolincrr 产物和 scoped `/tmp` 测试目录，保留 `/processed1/<night>/L1/L2` 和 known matched
  - 全量步骤顺序为：mask Gaia -> tracklet/merge -> link -> orbit confirm -> summarize/扣 known -> assign `trkSub` -> GIF -> review package -> ADES PSV；不 validate、不 submit
- validation:
  - 服务器 `20260220` review package 测试成功：`n_catalog_rows=34`, `n_gifs_copied=34`, `review_ades_rows=102`, `review_full_rows=102`
  - `20260220_unknown_review_full.fits` 可读，包含 `RA_Win`, `DEC_Win`, `RA_PSF`, `DEC_PSF`, `source_tracklet_ids`
- remaining_issues:
  - 新全量后台任务仍在运行，PID `1652847`
  - 当前续跑从 `20251120` 开始
  - 最新日志/状态表需用 `ls -t /pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_full_remask_*.log`
- next_step:
  - 监控 `20251120` 是否完整通过；全量完成后审计每晚 `unknown_count`, `review_full_rows`, `ADES PSV` 行数和失败/跳过原因

- task: 追查 `20260414` 缺 known matched FITS 的原因
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 服务器检查 `/processed1/20260414/L4`
  - 服务器查看 `/pipeline/xiaoyunao/known_asteroid/runtime/logs/20260414_daily.log` 和 `cron.log`
  - 服务器读取 `/processed1/20260414/L2/*MP*` FITS 头的 `OBS_DATE`, `DATE-OBS`, `EXPSTA`, `MJD` 并按 known_asteroid manifest 规则重算 observing night
- key_findings:
  - `/processed1/20260414/L4/20260414_file_manifest.txt` 是 0 字节，`known_asteroid_parts/` 为空，因此没有 per-file match 产物可合并
  - cron 日志显示 2026-04-15 09:00 提交 `20260414` known 流程，manifest 结果为 `total=105 kept=0 skipped_wrong_night=105 skipped_no_time=0`
  - `20260414/L2` 的 105 个 MP catalog 全部按 FITS 头时间被分配到 observing night `20260413`
  - 样例：`OBS_DATE=2026-04-13T16:35:03.116 UTC`，即北京时间 `2026-04-14T00:35:03+08:00`，按 12:00 换夜规则归属 `20260413`
  - 2026-04-14 09:00 的 daily log 显示 target_night=`20260413`，但 `/processed1/20260413` 不存在，因此跳过
  - 直接原因不是 matcher 失败，而是目录名 `20260414` 与 known_asteroid 的 observing-night 归属规则不一致，且实际应归属的 `/processed1/20260413` 目录不存在
- validation:
  - 服务器统计确认 `assigned_nights {'20260413': 105}`
- remaining_issues:
  - 需要决定是否按 observing night 建 `/processed1/20260413` 并迁移/软链接数据，或允许 known_asteroid 对这种目录错位夜做显式 override
  - 在修正 known matched 前，`20260414` heliolincrr unknown summary 仍不可信
- next_step:
  - 设计最小安全补跑方案：优先不移动原始数据，使用 manifest override 或临时目标夜处理 `20260414/L2` 为 `20260413` 的 known matched，再决定 heliolincrr 是否应随 observing night 重算

- task: 推送修复、补齐空结果夜次、重建 `20260503` GIF，并审计 `20251115..20260514` 覆盖
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run:
  - 本地 `git push origin main`
  - 服务器 `assign_unknown_trksub.py 20260503 ...`
  - 服务器 `plot_unknown_links.py 20260503 ...`
  - 服务器 `package_unknown_review.py 20260503 --make-tar`
  - 服务器 `SKIP_PLOTS=1 ASSIGN_UNKNOWN_TRKSUB=0 ... bash run_single_night.sh 20251128`
  - 服务器 `SKIP_PLOTS=1 ASSIGN_UNKNOWN_TRKSUB=0 ... bash run_single_night.sh 20260412`
  - 服务器 `SKIP_PLOTS=1 ASSIGN_UNKNOWN_TRKSUB=0 ... bash run_single_night.sh 20260430`
  - 服务器 Python 审计 `/processed1/20*/L2` 和 `/pipeline/xiaoyunao/data/heliolincrr/20*`
- key_findings:
  - 已将本地 `main` 推送到 GitHub，远端从 `b1c39c5` 更新到 `a98e9e7`
  - `20260503` 新 catalog 共 `95` 条，`assign_unknown_trksub.py` 全部复用已有 `trkSub`，`assigned_new=0`, `reused_existing=95`
  - `20260503` 已重新生成 `95/95` 个 unknown GIF，review package manifest 显示 `n_gifs_copied=95`, `n_gifs_missing=0`
  - `20251128`, `20260412`, `20260430` 已补齐 empty unknown FITS/JSON，其中 `20260412` 是 0-link 空结果，三晚均 rc=0
  - `20251115..20260514` 有 MP L2 数据的夜次共 `122` 个；当前 `120` 个完成 compute 链路
  - 未完成 compute 链路的夜次剩 `20251201` 和 `20260414`
  - `20251201`: 有 known matched 和 `39/39` 个 mask_gaia 输出，但没有重复视场，`make_tracklet` 得到 `n_groups=0`，没有 `tracklets_ALL`
  - `20260414`: 有 summary/unknown catalog，但缺 `/processed1/20260414/L4/20260414_matched_asteroids.fits`，summary 中 `matched_detections_total=0`，因此 unknown 扣已知小行星不可信
- validation:
  - `20260503`: `gif_count=95`, `summary_unknown_count=95`, `catalog_rows=95`, `trk_sub_empty=0`, review tar exists
  - 覆盖审计 CSV 写到服务器 `/tmp/heliolincrr_stage_audit_20251115_20260514_after_repair.csv`
- remaining_issues:
  - 需要决定 `20251201` no-repeat-field 夜是否写成成功空 summary/empty unknown catalog
  - 需要先补跑 `20260414` known_asteroid match，再重跑 heliolincrr summary/unknown 扣除
- next_step:
  - 补 `20260414` known matched 后重跑 unknown
  - 给 no-tracklet/no-group 夜次增加正式空结果处理

- task: 修复 0-link 空结果链路，并为异常 dense group 增加 tracklet 上限保护
- files_changed: `heliolincrr/run_linear_links_from_tracklets.py`, `heliolincrr/orbit_confirm_links.py`, `heliolincrr/summarize_single_night.py`, `heliolincrr/make_tracklet_linreproj.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/assign_unknown_trksub.py`, `heliolincrr/plot_unknown_links.py`, `WORKLOG.md`, `PLAN.md`, `CHANGELOG.md`
- commands_run:
  - 本地 `python3 -m py_compile ...`, `bash -n heliolincrr/run_single_night.sh`
  - 本地构造 0-link tracklet FITS，运行 `run_linear_links_from_tracklets.py`
  - 服务器同步脚本到 `/pipeline/xiaoyunao/heliolincrr/`
  - 服务器构造 `20990101` 0-link 临时工作区，运行 linear link、orbit confirm、summary、assign、plot
  - 服务器执行 `SKIP_PLOTS=1 ASSIGN_UNKNOWN_TRKSUB=0 ... bash run_single_night.sh 20260128` 和 `20260224`
  - 服务器删除 `20260503` 旧 unknown/analysis/rr/tracklet/plot/review 产物，保留 L1/L2 和 mask_gaia，执行 `SKIP_PLOTS=1 ASSIGN_UNKNOWN_TRKSUB=0 ... bash run_single_night.sh 20260503`
- key_findings:
  - `run_linear_links_from_tracklets.py`、`orbit_confirm_links.py` 和 `summarize_single_night.py` 现在都用显式 schema 写 0 行 FITS，避免 Astropy 空表无列错误
  - `plot_unknown_links.py` 对空 unknown catalog 写 `[]` summary 并以 `n_gifs=0` 正常退出
  - `assign_unknown_trksub.py` 遇到空 catalog 时保留已有 schema-only unknown FITS，不再删除
  - `make_tracklet_linreproj.py` 新增 `--max-tracklets-per-group`，默认 `100000`；`run_single_night.sh` 通过 `MAX_TRACKLETS_PER_GROUP` 传入
  - `20260503` 重跑时 group `073` 在 `275488` 候选 tracklet、group `075` 在 `117802` 候选 tracklet 处被跳过，未写对应 group FITS
  - `20260503` 新结果：`tracklets_ALL=53193`, `links=574`, `unknown_fit_ok_catalog.count=95`；旧异常结果为 `688008` tracklets 和 `1591` unknown
- validation:
  - 本地 py_compile、bash -n 通过
  - 本地 0-link RR 输出 `links_tracklets.fits`, `linkage_members.fits`, `link_edges.fits` 均为 0 行但列完整
  - 服务器 0-link 临时夜 `20990101` 成功生成 empty RR/orbit/summary/unknown FITS/JSON，assign 和 plot 以 0 行正常退出
  - 服务器真实 0-link 夜 `20260128` 和 `20260224` 均 rc=0，已写 summary 和 unknown JSON/FITS，`unknown_fit_ok_catalog.count=0`
  - 服务器 `20260503` 重跑完成，summary 和 unknown FITS/JSON 已重新生成，未生成 GIF，未触碰新 `trkSub` history
- remaining_issues:
  - `20260503` 旧异常运行此前已经向全局 `trksub_history.jsonl` 写入 `1591` 条历史记录，本次测试未清理 history
  - `20260503` 新 unknown catalog 因测试使用 `ASSIGN_UNKNOWN_TRKSUB=0`，当前 `trk_sub` 为空；真实 review/export 前需重新分配或按策略清理旧 history
  - `20251201` 仍属于 no-repeat-field / no tracklet files 场景，尚未改成成功空结果
- next_step:
  - 继续做 backfill 完成后的产物审计和 daily wrapper
  - 单独处理 `20251201` no-repeat-field / no tracklet files 场景

- task: 诊断并跳过 `20260503` 异常高 unknown GIF 生成
- files_changed: `WORKLOG.md`
- commands_run: 服务器暂停并终止 `plot_unknown_links.py 20260503`; 检查 `20260503_single_night_summary.json`, `20260503_unknown_links.json`, `make_tracklet.log`, `tracklets_20260503_ALL.fits`, `links_tracklets.fits`, `orbit_links.fits`
- key_findings:
  - `20260503` 主流程已写出 summary 和 unknown JSON/FITS，但 `unknown_fit_ok_catalog.count=1591`，明显异常
  - 当晚生成 `688008` 条 2 点 tracklet、`2070` 条 links，其中 `1591` 条为 `all_non_asteroid fit_ok`
  - 异常主要来自 group `073` 和 `075`: group `073` 在静止源扣除后仍有单曝光 `11515..107850` 个源，生成 `359926` 条 tracklet；group `075` 有 `9220..62322` 个源，生成 `274889` 条 tracklet
  - `20260503` 的 GIF 进程已生成 `127` 个后被终止，避免继续生成剩余约 `1464` 个异常候选 GIF
  - 外层 backfill 已继续到 `20260504`
- validation:
  - 进程树确认 `plot_unknown_links.py 20260503` 已退出，`run_single_night.sh 20260504` 已开始
- remaining_issues:
  - 需要后续给单夜流程增加异常保护，例如 unknown/link 数量上限、dense-field/group veto、GIF 生成上限或先审计再画图
  - `20260503` 的已写 `trkSub` history 包含这 `1591` 个编号；后续真实提交前必须通过 review/过滤排除
- next_step:
  - 等本轮 backfill 完成后，修 0-link 空表处理，并增加异常夜/异常 group 的保护逻辑

- task: 诊断 backfill 中 `20251201`, `20260128`, `20260224` 三个 `rc=1` 夜次
- files_changed: `WORKLOG.md`
- commands_run: 服务器按夜次截取 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_backfill_continue_20260514_115014.log`; 检查各夜 `mask_gaia.log`, `make_tracklet.log`, `tracklets_*_ALL.fits`, `rr_links/progress.log`; 本地查看 `make_tracklet_linreproj.py`, `run_single_night.sh`, `run_linear_links_from_tracklets.py`
- key_findings:
  - `20251201`: Gaia mask 成功，`39/39` 个 L2 catalog 有输出，但 `make_tracklet` 记录 `n_groups=0`；所有曝光按 `0.5 deg` 中心距分组后没有任何 `len(group) >= 2` 的重复视场，因此没有生成 `tracklets_20251201_g*.fits`，`merge_tracklets_night.py` 报 `No tracklet files matched pattern`
  - `20260128`: 已有 `tracklets_20260128_ALL.fits`，共 `113` 条 2 点 tracklet；linear linking 阶段在 `--require-shared-endpoint`, speed `5 arcsec/hour`, direction `10 deg` 条件下得到 `n_edges=0`, `n_links=0`，随后 `run_linear_links_from_tracklets.py` 空表写出逻辑触发 Astropy `ValueError`
  - `20260224`: 已有 `tracklets_20260224_ALL.fits`，共 `342` 条 2 点 tracklet；linear linking 同样得到 `n_edges=0`, `n_links=0`，触发同一个空表写出 bug
  - `20260128` 和 `20260224` 的直接失败是脚本没有优雅处理 0-link 夜次；物理/数据原因是当前参数下没有可连接成 3 点以上链的 shared-endpoint tracklet 对
- validation:
  - 三个夜次当前均未生成 `/processed1/<night>/L4/<night>_unknown_links.{json,fits}` 和 nightly summary
- remaining_issues:
  - 是否把 0-link 夜次视为“成功但 unknown=0”需要决定；若是，应修复 `run_linear_links_from_tracklets.py` 和后续 summary/orbit confirm 对空 link 表的处理
  - `20251201` 是否需要放宽/重做曝光分组不能直接判断；按当前算法它没有重复视场，可能应记录为 skip 而非失败
- next_step:
  - 先让当前新夜次 backfill 继续跑；之后可单独修复 0-link 空表处理并重跑 `20260128`, `20260224`

- task: 恢复 unknown backfill 后台任务上下文，并从失败的第 3 步后继续补跑
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short --branch`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`, `sed -n '1,220p' WORKLOG.md`, `sed -n '1,220p' PLAN.md`; 服务器检查 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_backfill_20260514_114429.log`、`trksub_history.jsonl`、`review_packages`; 服务器启动 `/tmp/run_unknown_backfill_continue_20260514.sh`
- key_findings:
  - 本地 `main` 与 `origin/main` 对齐，恢复前无未提交改动
  - 原后台任务 `1591907` 已退出；前两步实际完成：已有 summary 夜次完成 `trkSub` history 分配，history 当前为 `7225` 行
  - 已有 GIF 的 `96` 个夜次 review package 已生成
  - 原脚本在第 3 步空 GIF 补跑列表处误以空 night 调用 `plot_unknown_links.py`，报 `Missing L1 dir: /processed1/L1` 后退出，未进入第 4/5 步
  - 已新启动续跑任务 PID `1597630`，日志 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/unknown_backfill_continue_20260514_115014.log`
  - 续跑脚本保持 `EXPORT_UNKNOWN_ADES=0`, `SUBMIT_UNKNOWN_MPC=0`, `VALIDATE_UNKNOWN_MPC=0`
- validation:
  - 续跑日志确认已进入 `20251122` 的 `make_tracklet`
- remaining_issues:
  - 第 4/5 步仍在服务器后台运行，尚未完成
  - 需要后续检查每个夜次的 exit code、summary、unknown catalog、GIF 和 review package
- next_step:
  - 持续跟踪 PID `1597630` 和续跑日志，完成后做产物审计

- task: 审计 `20251115` 之后全部观测夜的 unknown 单夜处理阶段覆盖
- files_changed: `WORKLOG.md`
- commands_run: 服务器 Python 扫描 `/processed1/<night>/L2/L4`、`/pipeline/xiaoyunao/data/heliolincrr/<night>`、`/pipeline/xiaoyunao/heliolincrr/plots/<night>`、`/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl`，输出 `/tmp/heliolincrr_stage_audit_20251115_20260514.csv`
- key_findings:
  - `20251115..20260514` 中有 MP L2 原始数据的夜次共 `122`
  - known matched 已完成 `121` 夜；`20260414` 有 MP L2 但缺 known matched
  - Gaia mask 已完成 `103` 夜；tracklets ALL 完成 `101` 夜；link/orbit/summary/unknown 完成 `99` 夜
  - unknown GIF 已存在 `96` 夜，总量此前统计为 `5053` 个
  - 当前只有 `20260220` 分配了 `trkSub`，并生成 unknown ADES、MPC validate reply、MPC submit reply
  - 有 L2 但还没跑 Gaia mask 的后续夜次主要是 `20260411,20260412,20260414,20260420,20260422,20260423,20260425,20260426,20260427,20260428,20260429,20260430,20260503,20260504,20260506,20260507,20260508,20260509,20260512`
  - 已跑 Gaia mask 但没完成 tracklet/link/summary 的夜次包括 `20251122,20251201,20260128,20260224`
  - 已有 summary 但缺 GIF 的夜次包括 `20251128,20251226,20260111`
- validation:
  - 审计 CSV 已写到服务器 `/tmp/heliolincrr_stage_audit_20251115_20260514.csv`
- remaining_issues:
  - 审计脚本目前是临时 Python；后续应沉淀为正式 stage-audit 工具
  - 批量补处理前应先决定是否跳过异常高假源夜 `20251226`、`20260111`
- next_step:
  - 先对已有 summary 的 `98` 个未分配 `trkSub` 夜次批量分配编号并打包 review package，不做真实 submit
  - 再补跑未完成 summary 的夜次

- task: 确认 unknown GIF 覆盖情况，并新增观测助手复核包生成脚本
- files_changed: `heliolincrr/package_unknown_review.py`, `heliolincrr/README.md`, `OUTPUTS.md`, `PLAN.md`, `WORKLOG.md`
- commands_run: 服务器 `find /pipeline/xiaoyunao/heliolincrr/plots -mindepth 1 -maxdepth 1 -type d ...`, 本地 `python3 -m py_compile heliolincrr/package_unknown_review.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/package_unknown_review.py 20260220 --make-tar`
- key_findings:
  - unknown GIF 不止 `20260220`：服务器 `heliolincrr/plots` 下已有多晚 GIF，总计 `5053` 个
  - `20260220` 有 `34` 个 unknown GIF 和 summary
  - 新增 `package_unknown_review.py`，可把某晚 GIF 按 `<trkSub>_linkXXXX_<night>.gif` 复制到 review package，并生成两列 `tracklet_id,is_real` CSV 模板
- validation:
  - 服务器 `20260220` 真实产物打包成功：`34/34` 个 GIF 复制，`n_gifs_missing=0`
  - 已生成 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260220/20260220_unknown_review.csv`
  - 已生成 `/pipeline/xiaoyunao/heliolincrr/review_packages/20260220_unknown_review.tar.gz`，大小约 `23M`
- remaining_issues:
  - daily wrapper 还未自动调用 review package
  - 观测助手回填后的 review CSV 仍需人工放回服务器指定路径
- next_step:
  - 在服务器用 `20260220` 打包一次，确认 tar 包和 CSV 模板结构

- task: 新增运行产物路径索引文档，固定记录 L4、known/unknown plots 和 survey scheduler 输出位置
- files_changed: `OUTPUTS.md`, `README.md`, `WORKLOG.md`
- commands_run: 本地新增文档并执行 `git diff --check`
- key_findings:
  - 单夜 L4、unknown `trkSub` history、heliolincrr analysis、unknown GIF、known plots、survey plans/history/plots 应分开记录，避免误以为所有产物都在 L4 下
  - `known_asteroid/plots/<night>/survey_coverage_<night>.png` 是 known 可视化脚本生成的 coverage 汇总，`survey/plots/<night>/` 是 scheduler 自己的 nightly cycle 图
- validation:
  - 文档路径来自服务器实查与当前脚本默认参数
- remaining_issues:
  - 后续若 daily unknown wrapper 引入新日志目录，需要同步更新 `OUTPUTS.md`
- next_step:
  - 继续实现 daily unknown wrapper 和人工复核 GIF 打包

- task: 实现全局 `trkSub` 历史分配，并用 `20260220` unknown catalog 完成 MPC 格式验证和正式提交
- files_changed: `heliolincrr/assign_unknown_trksub.py`, `heliolincrr/export_unknown_ades.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/README.md`, `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/assign_unknown_trksub.py heliolincrr/export_unknown_ades.py heliolincrr/summarize_single_night.py`, `bash -n heliolincrr/run_single_night.sh`, `git diff --check`; 服务器 `scp ... /pipeline/xiaoyunao/heliolincrr/`, `assign_unknown_trksub.py 20260220 --history /pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl`, `export_unknown_ades.py 20260220 --validate`, `export_unknown_ades.py 20260220 --submit`
- key_findings:
  - 正式编号规则已实现为 8 位 62 进制：`0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ`，从 `00000001` 开始；例如第 10 个为 `0000000a`
  - 新增全局历史文件 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl`，一行一个 JSON record，包含 `trk_sub`、mode、night、linkage_id、内部 tracklet ids、image/object ids、MJD、RA/Dec、轨道拟合摘要和源 catalog/summary 路径
  - 历史分配使用 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl.lock` 加锁，供后续单夜和 15 夜共用，避免撞号
  - `run_single_night.sh` 现在默认 `ASSIGN_UNKNOWN_TRKSUB=1`，summary 后自动分配全局唯一 `trkSub` 并回写 unknown JSON/FITS
  - `export_unknown_ades.py` 已调整为尽量对齐 known ADES：除 `permID/provID` 替换为 `trkSub` 外，后续列保持 `mode/stn/obsTime/ra/dec/rmsRA/rmsDec/astCat/mag/rmsMag/band/photCat`
- validation:
  - 本地 py_compile、bash -n、git diff --check 均通过
  - 本地临时 catalog 测试确认从 `00000001`、`00000002` 开始，重复运行会复用历史，不新增记录
  - 服务器 `20260220` 已给 `34` 条 unknown rows 分配 `trkSub`，写入 `34` 行历史；重复分配测试返回 `assigned_new=0`, `reused_existing=34`
  - 服务器导出 `/processed1/20260220/L4/20260220_unknown_links_ades.psv`，包含 `102` 行 obsData
  - MPC test endpoint 返回 submission ID `2026-05-14T02:59:37.174_00000ST1`
  - MPC 正式 submit 返回 submission ID `2026-05-14T03:00:19.564_0000Bx4c`
- remaining_issues:
  - `20260220` 已正式提交 unknown ADES；后续需在 MPC/WAMO 侧跟进 ingest 结果
  - 15 夜流程尚未接入同一个 `assign_unknown_trksub.py`
  - 人工复核 GIF 打包和 review CSV 生成器仍未实现，仅导出过滤接口已预留
- next_step:
  - 将 15 夜 unknown catalog 未来接入同一个 history
  - 实现 daily unknown wrapper，并默认先导出/验证，不自动提交

- task: 为单夜 unknown catalog 增加 MPC `trkSub` 编号接口、人工复核过滤接口和 ADES PSV 导出器
- files_changed: `heliolincrr/summarize_single_night.py`, `heliolincrr/export_unknown_ades.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/README.md`, `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 官方 ADES schema 查询；本地 `python3 -m py_compile heliolincrr/summarize_single_night.py heliolincrr/export_unknown_ades.py`, `bash -n heliolincrr/run_single_night.sh`; 服务器临时 `/tmp/summarize_single_night.py 20260220 --trk-sub-map /tmp/unknown_trksub_test.csv ...`, `/tmp/export_unknown_ades.py 20260220 --catalog /tmp/20260220_unknown_links_test.json --out /tmp/20260220_unknown_links_test.psv`, 复核 CSV `--review-csv /tmp/unknown_review_test.csv --require-review`
- key_findings:
  - MPC ADES `trkSub` schema 要求 1-8 字符，字符集为 ASCII 字母、数字、`_`、`-`
  - unknown ADES 与 known ADES 的核心差别是 ID 列改用 `trkSub`，不写 `permID/provID`
  - `summarize_single_night.py` 现支持 `--trk-sub-map`，可按 `linkage_id` 或内部 `tracklet_id` 给 unknown row 写入同一个 `trk_sub`
  - 新增 `export_unknown_ades.py`，从 unknown JSON 展开每个 detection，回查 `/processed1/<night>/L2/*_cat.fits.gz` 获取 `MJD/RA_Win/DEC_Win/RAErr_Win/DECErr_Win/Mag_Aper4/MagErr_Aper4` 并写 ADES PSV
  - 预留人工复核接口：CSV 两列 `tracklet_id,is_real`，其中 `tracklet_id` 对应 `trk_sub`，`is_real=0` 的假源不会导出
- validation:
  - 本地 py_compile 和 bash -n 通过
  - 服务器 `20260220` 临时测试中，前两个 unknown link 映射为 `XA000001/XA000002` 后成功导出 `6` 行 ADES obsData
  - 服务器复核 CSV 将 `XA000002` 标为 `0` 后，`--require-review` 只导出 `XA000001` 的 `3` 行
- remaining_issues:
  - 正式 `trkSub` 编号规则尚未由用户确定，当前只实现映射接口和格式校验
  - 尚未对 MPC test endpoint 做 validate/submit；真实提交默认关闭，需显式设置 `SUBMIT_UNKNOWN_MPC=1`
- next_step:
  - 等用户确定 `trkSub` 编号规则后，把编号生成器接到单夜自动流程

- task: 结束 PPT 绘图后台检查，并恢复 `heliolincrr` 单夜 unknown 主线，统计现有 nightly unknown 产物
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地/服务器 `pgrep -af "[m]ake_yearly_coverage_animation.py .*--start-date 2025-01-01 .*--n-nights 365"`, `tail -n 25 /pipeline/xiaoyunao/ppt_assets_20260414/logs/survey_year_full.log`, 服务器 Python 扫描 `/pipeline/xiaoyunao/data/heliolincrr/20*/analysis/*_single_night_summary.json`
- key_findings:
  - `survey_year_full` 已自行完成，未发现残留绘图进程；输出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/survey_year_full/survey_yearly_coverage.gif` 已存在
  - `heliolincrr` 主批处理区间 `20251116..20260410` 中现有 `98` 个可读单夜 summary，合计 `6334` 条 `unknown_fit_ok_catalog`
  - 平均每个有 summary 夜次 `64.63` 条，median `45` 条；排除已标记异常夜 `20251226/20260111/20260119/20260123` 后平均 `53.17` 条，median `45` 条
  - 这 `98` 个 summary 的 `matched_detections_total` 都大于 0，说明当前 unknown catalog 生成时均有 `matched_asteroids.fits` 参与已知小行星扣除
- validation:
  - 服务器统计脚本成功读取 `98` 个 summary
  - 已确认 no_or_zero_matched=`0`
- remaining_issues:
  - `20251116..20260410` 仍有 `48` 个日历夜没有 summary，包含缺原始数据、失败夜和未跑夜
  - 上报链路暂缓，下一阶段先把单夜 unknown 提取和日报告自动化做稳
- next_step:
  - 设计并实现单夜 unknown 自动入口：自动选择目标夜、运行 `run_single_night.sh`、生成候选清单/summary、记录日志，默认不自动上报

## 2026-04-14

- task: 为 PPT 补充已知小行星“每颗目标探测次数”直方图，并统计 unique 小行星数量
- files_changed: `known_asteroid/make_ppt_known_object_plots.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile known_asteroid/make_ppt_known_object_plots.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/make_ppt_known_object_plots.py --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test --max-sbdb 0`; 服务器 `/home/smtpipeline/Softwares/miniconda3/bin/python - <<'PY' ... import plot_detection_histogram ... PY`; 本地 `scp -P 20093 smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test/known_object_detection_histogram.png /Users/island/Desktop/plot/`
- key_findings:
  - 当前总历史表 `/pipeline/xiaoyunao/known_asteroid/runtime/history/all_matched_asteroids.fits` 共 `476139` 条 detection，对应 `52890` 颗 unique 小行星
  - 已在 `make_ppt_known_object_plots.py` 新增 `plot_detection_histogram()`，按每颗小行星在历史表中的 detection 次数绘制独立直方图
  - 当前分布统计为：中位数 `4` 次、平均值 `9.0` 次、90 分位 `25` 次、最大 `75` 次
  - 新图采用对数 x 轴，适合同时展示“一次性少量检测目标”和“被多次重复探测目标”的长尾分布
- validation:
  - `python3 -m py_compile known_asteroid/make_ppt_known_object_plots.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test/known_object_detection_histogram.png`
  - 本机成功收到 `/Users/island/Desktop/plot/known_object_detection_histogram.png`
- remaining_issues:
  - 当前 `known_object_plot_summary.json` 还没有稳定带上 `detection_histogram` 字段，后续若要把这套统计自动汇总，需要再单独排查一次脚本主入口执行结果
  - 若用户更偏好线性坐标或 cumulative 曲线，可再补一版更偏汇报风格的图
- next_step:
  - 如需配合 PPT 文案，可直接在图注里写 `52,890 unique asteroids from 476,139 detections`
  - 若需要更强调头部长尾结构，可再加 inset 或 cumulative fraction 曲线

- task: 为 PPT 新增 orbit confirm 阶段单页诊断图，组合 `residual-versus-time` 与 sky-plane track
- files_changed: `heliolincrr/plot_orbit_fit_diagnostic.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/plot_orbit_fit_diagnostic.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/plot_orbit_fit_diagnostic.py 20260220 --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/orbit_confirm_diag`; 本地 `scp -P 20093 smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/ppt_assets_20260414/outputs/orbit_confirm_diag/20260220_link234_orbit_fit_diagnostic_v2.png /Users/island/Desktop/plot/`
- key_findings:
  - 与只画单一 `residual-vs-time` 相比，PPT 更适合单页 `orbit-fit diagnostic card`：左侧显示残差随时间变化，右侧显示天空轨迹与核心轨道参数
  - `20260220` 中自动挑选的代表性目标为 `linkage_id=234`，该 link 有 `5` 个观测、`4` 个 tracklet，`rms_arcsec=0.038`
  - 新脚本默认从 `orbit_links.fits` 和 `orbit_obs_residuals.fits` 自动选取 `fit_ok && is_good` 且 `n_obs` 最大的 link，可直接复用到其他夜次
  - 当前图面风格采用暖色浅底、绿色“good fit”区、时间着色 sky-plane points，适合作为汇报页示意图
- validation:
  - `python3 -m py_compile heliolincrr/plot_orbit_fit_diagnostic.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/orbit_confirm_diag/20260220_link234_orbit_fit_diagnostic.png`
  - 服务器成功保留 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/orbit_confirm_diag/20260220_link234_orbit_fit_diagnostic_v2.png`
  - 本机成功收到 `/Users/island/Desktop/plot/20260220_link234_orbit_fit_diagnostic_v2.png`
- remaining_issues:
  - 当前仍是单 link 示意图；若需要更强“诊断感”，后续可加拟合/拒绝两类样本对照页
  - 若用户更偏好极简版 PPT，可继续减少右侧文字，只保留 `RMS / a / e / i`
- next_step:
  - 若用户认可这个方向，可再对其他夜次或其他代表性 link 批量导出同风格诊断图
  - 如需一页对比 “good orbit fit vs rejected candidate”，可在现脚本基础上再加双栏模板

- task: 按用户 `sitian_stats.ipynb` 原代码复现 `known_asteroid` 两张图，并新增 Gaia mask + 静止源剔除流程图
- files_changed: `known_asteroid/make_ppt_known_object_plots.py`, `heliolincrr/plot_masking_static_flow.py`, `resources/sitian_stats_cell_0.py`, `resources/sitian_stats_cell_1.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 - <<'PY' ... read /Volumes/Foundation/Asteroid/sitian_stats.ipynb ... PY`, `python3 /Users/yunaoxiao/Desktop/smt_asteroid/resources/sitian_stats_cell_0.py`, `python3 /Users/yunaoxiao/Desktop/smt_asteroid/resources/sitian_stats_cell_1.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/bin/python - <<'PY' ... build /pipeline/xiaoyunao/ppt_assets_20260414/data/sitian_all_matched_enriched.fits ... PY`, `scp ...:/pipeline/xiaoyunao/ppt_assets_20260414/data/sitian_all_matched_enriched.fits /Users/yunaoxiao/Desktop/sitian.fits`, `PYTHONPATH=/pipeline/xiaoyunao /home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/plot_masking_static_flow.py 20260220 --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/gaia_static_flow`
- key_findings:
  - 用户要求 `known_asteroid` 两张图必须严格按 `/Volumes/Foundation/Asteroid/sitian_stats.ipynb` 复现；因此改为直接生成 notebook 所需的 `/Users/yunaoxiao/Desktop/sitian.fits`，再按 notebook 前两段原代码在本机出图
  - 已生成桌面文件 `/Users/yunaoxiao/Desktop/sitian.fits`，共 `476139` 行，包含 `orbit_elements_a/e/i` 和 `object_orbit_class_name`
  - 服务器拼表结果中 `476138/476139` 行已补齐轨道参数和类型，仅剩 `1` 行未匹配
  - 已按 notebook 原代码写出 `/Users/yunaoxiao/Desktop/asteroid_orbits.png` 与 `/Users/yunaoxiao/Desktop/sitian_ra_dec_healpix_nside64_counts_linear_clim0_200.png`
  - 新增 `heliolincrr/plot_masking_static_flow.py`，将三张原始 catalog、三张 Gaia mask 后 catalog，以及三张曝光叠加后的静止源扣除结果排成流程图
  - 当前流程图自动选中 `20260220` 的 `group 073`：`OBJ_MP_0428_0219/0245/0271_cat.fits.gz`；Gaia mask 后总数 `9079`，静止源剔除后 `4542`，本步移除 `4537`
- validation:
  - 本机成功写出 `/Users/yunaoxiao/Desktop/asteroid_orbits.png`
  - 本机成功写出 `/Users/yunaoxiao/Desktop/sitian_ra_dec_healpix_nside64_counts_linear_clim0_200.png`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/gaia_static_flow/20260220_gaia_static_flow.png`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/gaia_static_flow/20260220_gaia_static_flow.json`
- remaining_issues:
  - 服务器没有 `Times New Roman` 字体，流程图在服务器端只能回退到替代字体；若要绝对一致字形，需要在本机再重画一版
  - `survey_year_full` 仍在后台运行，尚未完成 `365` 晚 GIF
- next_step:
  - 持续跟进 `survey_year_full.log`
  - 若用户仍不满意流程图版式，再把 `gaia_static_flow` 搬到本机按相同数据重画

- task: 为项目汇报准备 PPT 画图工作区，并产出 `survey` / `known_asteroid` / `heliolincrr` 的第一批可用图
- files_changed: `survey/make_yearly_coverage_animation.py`, `known_asteroid/make_ppt_known_object_plots.py`, `heliolincrr/plot_gaia_masking_story.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short --branch`, `git branch --show-current`, `git log --oneline --decorate -n 10`, `python3 -m py_compile survey/make_yearly_coverage_animation.py known_asteroid/make_ppt_known_object_plots.py heliolincrr/plot_gaia_masking_story.py`; 服务器 `mkdir -p /pipeline/xiaoyunao/ppt_assets_20260414/{scripts,data,outputs,logs,tmp}`, `scp ... /pipeline/xiaoyunao/ppt_assets_20260414/scripts/`, `/home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/make_ppt_known_object_plots.py --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test --max-sbdb 20`, `/home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/plot_gaia_masking_story.py 20260220 --filename OBJ_MP_0024_0045_cat.fits.gz --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/gaia_masking_test_fast`, `/home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/make_yearly_coverage_animation.py --start-date 2025-01-01 --n-nights 12 --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/survey_test --history-out /pipeline/xiaoyunao/ppt_assets_20260414/data/survey_test_history.fits`, `nohup /home/smtpipeline/Softwares/miniconda3/bin/python /pipeline/xiaoyunao/ppt_assets_20260414/scripts/make_yearly_coverage_animation.py --start-date 2025-01-01 --n-nights 365 --outdir /pipeline/xiaoyunao/ppt_assets_20260414/outputs/survey_year_full --history-out /pipeline/xiaoyunao/ppt_assets_20260414/data/survey_year_full_history.fits > /pipeline/xiaoyunao/ppt_assets_20260414/logs/survey_year_full.log 2>&1 &`
- key_findings:
  - 已在服务器创建独立汇报素材目录 `/pipeline/xiaoyunao/ppt_assets_20260414`，后续脚本、中间数据和成图都统一放这里，不污染正式 runtime
  - `known_asteroid` 最新总历史表位于 `/pipeline/xiaoyunao/known_asteroid/runtime/history/all_matched_asteroids.fits`，共有 `476139` 行检测、`52890` 个唯一对象
  - 轨道元素补齐不需要大规模在线查 SBDB：服务器 `aleph` 可直接从 `astorb.dat` 读出 `a/e/i`；本轮 `52889/52890` 个对象已补齐，其中 `51040` 来自编号对象本地匹配，`1849` 来自未编号名称匹配，只剩 `1` 个缺失
  - 已产出 `known_object_orbits.png` 和 `known_object_nside64_counts.png`，测试结果在 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test/`
  - `Gaia masking` 第一版故事板已选用 `20260220` 的 `OBJ_MP_0024_0045_cat.fits.gz`，从 `16495` 个检测降到 `587` 个，删除 `15908` 个点，删除比例 `96.44%`
  - `survey` 365 晚动画脚本已独立实现；12 晚测试版 GIF 已成功写出；正式 365 晚版已在服务器后台启动，真实 Python PID 为 `2205124`
- validation:
  - 本地 `python3 -m py_compile survey/make_yearly_coverage_animation.py known_asteroid/make_ppt_known_object_plots.py heliolincrr/plot_gaia_masking_story.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/known_object_test/{known_object_orbits.png,known_object_nside64_counts.png,known_object_orbits_enriched.fits,known_object_plot_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/gaia_masking_test_fast/{20260220_gaia_masking_story.png,20260220_gaia_masking_story.gif,20260220_gaia_masking_story.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/ppt_assets_20260414/outputs/survey_test/survey_yearly_coverage.gif`
  - `pgrep -af "make_yearly_coverage_animation.py --start-date 2025-01-01 --n-nights 365"` 已确认后台正式任务在运行，日志已出现 `001/365`、`002/365`
- remaining_issues:
  - `survey_year_full` 365 晚正式动画仍在后台生成中，尚未完成
  - `known_object_orbits.png` 的图例布局已做一轮调整，但最终是否还要再压缩或拆图，需要结合 PPT 实际版式再看
  - `Gaia masking` 当前只出了单帧故事板和简单 GIF；若汇报时需要更强“翻页感”，可再做 zoom-in 或 before/after 双色闪烁版
- next_step:
  - 等 `survey_year_full.log` 跑完后检查 `survey_year_full/survey_yearly_coverage.gif` 的节奏和尾部效果
  - 视 PPT 版式决定是否继续微调 `known_object_orbits.png`
  - 如需更强视觉效果，再补一版 `Gaia masking` zoom-in 或局部放大图

## 2026-04-11

- task: 完成 `20251116..20260410` 单夜未知小行星批量运行，并将全区间统计图刷新到桌面 `plot`
- files_changed: `heliolincrr/run_single_night.sh`, `heliolincrr/aggregate_nightly_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器主批处理 `/pipeline/xiaoyunao/data/heliolincrr/batch_logs/run_single_night_20251122_20260410_skipplots_20260411_223356.log`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/stats/heliolincrr/aggregate_nightly_stats.py --start 20251116 --end 20260410 --outdir /pipeline/xiaoyunao/stats/heliolincrr`; 本地 `scp smtpipeline@www.xinglong-naoc.cn:'/pipeline/xiaoyunao/stats/heliolincrr/*' /Users/island/Desktop/plot/`
- key_findings:
  - 单夜批处理已完成到 `20260410`，最终 `20260402` 与 `20260408` 失败、`20260409` 缺原始数据，其余尾段夜次已完成
  - `run_single_night.sh` 已支持 `SKIP_PLOTS=1`，批处理后半段在无 GIF 模式下完成了计算与 summary
  - 已新增 `aggregate_nightly_stats.py`，可直接聚合 nightly summary 与 orbit FITS，生成 nightly 统计图和轨道参数图
  - 统计图区间已刷新为 `20251116..20260410`
  - 绘图已 mask 掉 `20251226`、`20260111`、`20260119`、`20260123`
  - `24/25/26` 现为全样本轨道散点图：`a-ecc`、`a-inc`、`ecc-inc`
  - 新图与汇总表已同步到本机桌面目录 `/Users/island/Desktop/plot`
- validation:
  - 批处理日志已确认末尾到 `OK 20260410`
  - 服务器 manifest `nightly_metrics_20251116_20260410_manifest.json` 已写出，覆盖 `98` 个有 summary 夜次
  - 本机桌面 `plot` 目录已收到最新 PNG 与 `nightly_metrics_20251116_20260410.{csv,json,manifest.json}`
- remaining_issues:
  - 失败夜次仍未单独诊断：`20251117`、`20251122`、`20251201`、`20260221`、`20260224`、`20260402`、`20260408`
  - 桌面 `plot` 目录里仍保留旧区间 `20251116..20260116` 的 3 个汇总文件
- next_step:
  - 如需补齐失败夜次，可逐个检查对应 nightly 日志
  - 如需清理桌面目录，可只保留 `20251116..20260410` 这一版汇总文件

- task: 新增 heliolincrr 单夜聚合统计脚本，并在服务器 `/pipeline/xiaoyunao/stats/heliolincrr` 产出 `20251116..20260116` 的统计图和汇总表
- files_changed: `heliolincrr/aggregate_nightly_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,760p' heliolincrr/summarize_single_night.py`, `python3 -m py_compile heliolincrr/aggregate_nightly_stats.py`; 服务器 `ls -la /pipeline/xiaoyunao/stats`, `sed -n '1,260p' /pipeline/xiaoyunao/stats/stats.py`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/stats/heliolincrr/aggregate_nightly_stats.py --start 20251116 --end 20260116 --outdir /pipeline/xiaoyunao/stats/heliolincrr`
- key_findings:
  - `summarize_single_night.py` 的 `requested_metrics` 已覆盖用户要求的 1 到 6 项 nightly 主统计，可直接作为聚合输入
  - “已知小行星轨道拟合精度 / RMS 分布” 通过逐夜读取 `rr_links/orbit_confirm/orbit_links.fits`，并结合 `matched_asteroids.fits + linkage_members.fits + tracklets_ALL.fits` 重新识别 `all_same_asteroid & fit_ok` links 后提取
  - 新脚本已写到服务器 `/pipeline/xiaoyunao/stats/heliolincrr/aggregate_nightly_stats.py`
  - 已产出 `nightly_metrics_20251116_20260116.{csv,json}`、manifest、以及 `01..09` 共 9 张 PNG 图
  - 测试区间 `20251116..20260116` 中共有 `51` 个夜次已有 summary，`11` 个夜次缺 summary；累计已知 `all_same_asteroid & fit_ok` RMS 样本数为 `37342`
- validation:
  - `python3 -m py_compile heliolincrr/aggregate_nightly_stats.py`
  - 服务器实跑成功，输出 manifest 和 9 张 PNG 均已写出
- remaining_issues:
  - 当前图是第一版；若需要中文标题、换成堆叠柱状图或加入 rolling mean，可在现有汇总表基础上继续改
  - 统计覆盖到 `20260116` 为止，后续夜次可等主批处理继续推进后重跑同一脚本刷新
- next_step:
  - 视需要补查失败夜次 `20251117`、`20251122`、`20251201` 等无 summary 的根因
  - 待单夜批处理跑到更晚日期后，复用同一脚本更新更长区间的图表

- task: 按用户要求把聚合图改为“一个参数一张图”，屏蔽异常夜次 `20251226` / `20260111`，并补充轨道参数分布图
- files_changed: `heliolincrr/aggregate_nightly_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/aggregate_nightly_stats.py`; 服务器 `rm -f /pipeline/xiaoyunao/stats/heliolincrr/*.png`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/stats/heliolincrr/aggregate_nightly_stats.py --start 20251116 --end 20260116 --outdir /pipeline/xiaoyunao/stats/heliolincrr`
- key_findings:
  - 已取消多参数叠图，改为单参数单图的 nightly 柱状图
  - `20251226` 与 `20260111` 已通过 `masked_plot_nights` 从绘图序列中剔除，但原始汇总表仍保留这两晚数据
  - 保留 nightly RMS boxplot，并新增 `a_au`、`ecc`、`inc_deg` 的 nightly 中位数图与总体直方图
  - 当前 `orbit_links.fits` 里还可继续扩展的轨道参数包括：`raan_deg`、`argp_deg`、`nu_deg`、`best_v1_kms`
- validation:
  - 服务器已重新写出 `01..31` 全套 PNG
- remaining_issues:
  - 若用户后续需要轨道角元素的趋势图，可在现有脚本上继续追加
- next_step:
  - 根据用户反馈继续微调图形风格或补加额外轨道参数图

- task: 将 `24/25/26` 从 nightly 中位数图改为全样本轨道散点图，并用临时目录验证后替换正式输出
- files_changed: `heliolincrr/aggregate_nightly_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/aggregate_nightly_stats.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/stats/heliolincrr/aggregate_nightly_stats.py --start 20251116 --end 20260116 --outdir /pipeline/xiaoyunao/stats/heliolincrr_test_scatter`, `cp -f /pipeline/xiaoyunao/stats/heliolincrr_test_scatter/* /pipeline/xiaoyunao/stats/heliolincrr/`
- key_findings:
  - `24/25/26` 现已改为全样本散点图：`a vs ecc`、`a vs inc`、`ecc vs inc`
  - 散点图采用单色，并过滤明显不合理值：`a<=0`、`a>=1000`、`ecc<0`、`ecc>=1.5`、`inc<0`、`inc>=180`
  - 为避免正式目录中旧文件残留造成混淆，先在 `heliolincrr_test_scatter` 临时目录完成验证，再整体覆盖正式目录
- validation:
  - 临时目录与正式目录当前都已包含 `24_known_fit_a_vs_ecc_scatter.png`、`25_known_fit_a_vs_inc_scatter.png`、`26_known_fit_ecc_vs_inc_scatter.png`
- remaining_issues:
  - 若后续不再需要 `29/30/31` 三张分布图，可再删掉；当前仍保留
- next_step:
  - 视用户反馈决定是否进一步追加 `raan_deg`、`argp_deg`、`nu_deg`、`best_v1_kms` 的散点或分布图

- task: 为单夜正式脚本增加可选跳过 GIF 的开关，并安排在 `20251121` 后切换到无可视化批处理
- files_changed: `heliolincrr/run_single_night.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `bash -n heliolincrr/run_single_night.sh`; 服务器 `scp heliolincrr/run_single_night.sh smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_single_night.sh`, `ps -p 1837356 -o pid=,stat=,etime=,cmd=`
- key_findings:
  - 当前主批处理已推进到 `START 20251121`
  - GIF 生成明显拖慢单夜总时长，因此需要将计算/统计与可视化解耦
  - 已为 `run_single_night.sh` 增加环境变量开关 `SKIP_PLOTS=1`，打开后会跳过 Step 7，仅保留 linking、orbit confirm、summary、unknown catalog
  - 已把更新后的脚本同步到服务器正式目录
  - 已启动 watcher，等待 `20251121` 出现 `OK` 或 `FAIL` 后，自动停止旧主批处理并从 `20251122` 开始以 `SKIP_PLOTS=1` 继续批跑
  - watcher PID=`1837356`，日志=`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/handoff_skip_plots_after_20251121_20260411_220853.log`
- validation:
  - `bash -n heliolincrr/run_single_night.sh`
  - watcher 进程已在服务器运行
- remaining_issues:
  - 需等待 `20251121` 实际完成，确认 watcher 完成交接并拉起新的 skip-plots 批处理
  - 后续需单独安排补画缺失 night 的 GIF
- next_step:
  - 观察 watcher 日志，确认新批处理 PID 和日志路径
  - 批量计算完成后，再按需要回补 plots

- task: 在主批处理继续前进的同时，单独补画 `20251118` 的 unknown-link GIF
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器 `nohup /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/plot_unknown_links.py 20251118 --processed-root /processed1 --root-out /pipeline/xiaoyunao/data/heliolincrr --plot-root /pipeline/xiaoyunao/heliolincrr/plots`, `ps -p 1829661 -o pid=,stat=,etime=,pcpu=,pmem=,cmd=`, `tail -n 20 /pipeline/xiaoyunao/data/heliolincrr/batch_logs/replot_unknown_links_20251118_20260411_212614.log`
- key_findings:
  - 主批处理仍会按顺序继续跑到 `20260410`
  - `20251118` 的 summary 和 unknown catalog 完整存在，但 `plots/20251118` 被误删
  - `20251118_unknown_links.json` 当前共有 `88` 条，因此补图目标是 `88` 个 GIF
  - 已单独启动补图后台进程，PID=`1829661`，日志=`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/replot_unknown_links_20251118_20260411_212614.log`
- validation:
  - 补图进程已启动并处于运行态
- remaining_issues:
  - 需等待 `20251118` 补图完成并确认 GIF 数量达到 `88`
  - 主批处理仍需继续监控后续夜次
- next_step:
  - 跟踪 `20251118` 补图日志和 GIF 数量
  - 继续监控主批处理的 `OK/FAIL/SKIP`

- task: 初始化新会话并启动未知小行星单夜批处理，按日期顺序覆盖 `20251116` 到 `20260410`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short --branch`, `git branch --show-current`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`, `sed -n '1,220p' WORKLOG.md`, `sed -n '1,220p' PLAN.md`, `sed -n '1,240p' heliolincrr/run_single_night.sh`, `sed -n '1,240p' README.md`, `sed -n '1,260p' heliolincrr/README.md`; 服务器 `hostname`, `ls -ld /pipeline/xiaoyunao/heliolincrr /pipeline/xiaoyunao/data/heliolincrr /processed1`, `sed -n '1,260p' /pipeline/xiaoyunao/heliolincrr/run_single_night.sh`, `/home/smtpipeline/Softwares/miniconda3/bin/python - <<'PY' ... scan nights ... PY`
- key_findings:
  - 仓库当前位于 `main`，工作区干净，且已与 `origin/main` 同步
  - 正式单夜入口仍为服务器 `/pipeline/xiaoyunao/heliolincrr/run_single_night.sh`
  - 目标区间 `20251116..20260410` 共 `146` 夜，其中 `/processed1` 现有原始数据 `112` 夜，已有完整 summary 的只有 `20251118`
  - 当前无其他活跃单夜流程占用服务器
- validation:
  - 已核对服务器脚本与仓库脚本一致
  - 已确认服务器目录 `/processed1`、`/pipeline/xiaoyunao/heliolincrr`、`/pipeline/xiaoyunao/data/heliolincrr` 可访问
  - 已通过 `nohup` 启动服务器后台批处理，PID=`1824895`，日志=`/pipeline/xiaoyunao/data/heliolincrr/batch_logs/run_single_night_20251116_20260410_20260411_211136.log`
  - 启动后即时检查确认首夜 `20251116` 已进入 `mask_gaia`
- remaining_issues:
  - 需持续观察后台批处理日志，确认后续夜次是否存在失败或异常中断
  - 区间内有 `34` 夜缺少 `/processed1/<night>` 原始数据，批处理需自动跳过
- next_step:
  - 按日志继续跟踪 `START/OK/FAIL/SKIP` 进度
  - 若出现失败夜次，再针对单夜日志做定点诊断

- task: 删除 `run_visual_daily.sh`，把单夜可视化彻底收口到 `run_single_night.sh`
- files_changed: `README.md`, `WORKLOG.md`, `heliolincrr/README.md`, `heliolincrr/run_visual_daily.sh`
- commands_run: 本地 `sed -n '1,220p' heliolincrr/run_visual_daily.sh`, `rg -n "run_visual_daily\\.sh|plot_unknown_links\\.py|run_single_night\\.sh" -S .`
- key_findings:
  - `heliolincrr/run_visual_daily.sh` 仅是 `plot_unknown_links.py` 的日期包装壳层
  - 当前正式单夜流程已经在 `run_single_night.sh` 内部直接执行可视化，继续保留 `run_visual_daily.sh` 只会增加重复入口
- validation:
  - 无额外运行时验证；该删除只影响重复壳层，不影响 `run_single_night.sh` 主链路
- remaining_issues:
  - 若服务器目录还保留旧 `run_visual_daily.sh`，后续同步时应一并删除
- next_step:
  - 保持 `run_single_night.sh` 作为单夜唯一正式入口

- task: 为单夜 summary 补齐用户关心的 6 组固定统计字段，并准备清理 `20251116` / `20260220` 服务器产物
- files_changed: `heliolincrr/summarize_single_night.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,520p' heliolincrr/summarize_single_night.py`, `python3 -m py_compile heliolincrr/summarize_single_night.py`; 后续将补跑 `summarize_single_night.py` 到现有夜次并执行服务器删除
- key_findings:
  - 现有 summary 已有大部分核心计数，但还缺少用户明确要求的固定字段封装
  - 这次需要把 `mask_gaia` 误删比例、mask 后已知占比、tracklet/link 四分类、`>=3 detections` 已知对象级 linked 统计、以及 orbit fit 比率统一固化
- validation:
  - `python3 -m py_compile heliolincrr/summarize_single_night.py`
- remaining_issues:
  - 还未用新脚本重写 `20251116` / `20260220` 的 summary
  - 还未删除服务器上这两晚在 `data`、`L4`、`plots` 下的结果
- next_step:
  - 用新 `summarize_single_night.py` 对现有结果补写 summary 并检查字段
  - 提交推送后删除服务器上 `20251116` / `20260220` 相关目录产物

- task: 清理单夜正式链路遗留辅助脚本，收口文档，并确认 `20260220` 新流程已完整产出 summary、unknown catalog 和 GIF
- files_changed: `README.md`, `PLAN.md`, `WORKLOG.md`, `heliolincrr/README.md`, `heliolincrr/dump_link_detections_from_L2.py`, `heliolincrr/known_motion_stats.py`
- commands_run: 本地 `find heliolincrr -maxdepth 1 -type f | sort`, `rg -n "dump_link_detections_from_L2|known_motion_stats|summarize_single_night|plot_unknown_links|run_visual_daily|run_pipeline_15|run_rr_from_tracklets_15|merge_tracklets_15|orbit_confirm_links_15" -S heliolincrr README.md PLAN.md WORKLOG.md`, `sed -n '1,220p' heliolincrr/{dump_link_detections_from_L2.py,known_motion_stats.py}`, `bash -n heliolincrr/run_single_night.sh heliolincrr/run_pipeline_15.sh heliolincrr/run_visual_daily.sh`, `python3 -m py_compile heliolincrr/{summarize_single_night.py,plot_unknown_links.py,merge_tracklets_15.py,run_rr_from_tracklets_15.py,orbit_confirm_links_15.py,orbit_confirm_links.py}`; 服务器 `sed -n '1,220p' /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_single_night_summary.txt`, `find /pipeline/xiaoyunao/heliolincrr/plots/20260220 -maxdepth 1 -name "unknown_link_*_20260220.gif" | wc -l`, `ls -l /pipeline/xiaoyunao/heliolincrr/plots/20260220/20260220_unknown_link_summary.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python -c "import json; from pathlib import Path; rows=json.loads(Path('/pipeline/xiaoyunao/heliolincrr/plots/20260220/20260220_unknown_link_summary.json').read_text()); print(len(rows))"`
- key_findings:
  - `dump_link_detections_from_L2.py` 与 `known_motion_stats.py` 都不再被任何正式入口调用，属于调试/分析遗留脚本
  - 当前正式单夜链路已稳定收口为：`run_single_night.sh -> summarize_single_night.py -> plot_unknown_links.py`
  - 当前正式 15 夜链路已稳定收口为：`run_pipeline_15.sh -> merge_tracklets_15.py -> run_rr_from_tracklets_15.py -> orbit_confirm_links_15.py`
  - `20260220` 新正式单夜流程结果已完整落盘：`582` 条 links，`569/582 fit_ok`，`569/582 is_good`
  - `20260220` summary 显示：`all_same_asteroid=518`、`mixed_with_non_asteroid=17`、`all_non_asteroid=47`，其中 `all_non_asteroid fit_ok=34`
  - `20260220` unknown catalog 已写出 `34` 行，并已生成 `34` 个 GIF 和 `20260220_unknown_link_summary.json`
- validation:
  - `bash -n heliolincrr/run_single_night.sh heliolincrr/run_pipeline_15.sh heliolincrr/run_visual_daily.sh`
  - `python3 -m py_compile heliolincrr/summarize_single_night.py heliolincrr/plot_unknown_links.py heliolincrr/merge_tracklets_15.py heliolincrr/run_rr_from_tracklets_15.py heliolincrr/orbit_confirm_links_15.py heliolincrr/orbit_confirm_links.py`
  - 服务器确认 `heliolincrr/plots/20260220/` 中 GIF 数量与 unknown catalog 行数一致，均为 `34`
- remaining_issues:
  - 文档和日志已收口，但还未形成新的 git 提交
  - 后续若继续调单夜 completeness，仍只建议在当前线性 linking 规则上做小范围扫描
- next_step:
  - 将这次“正式链路标准化 + 20260220 从头重跑”作为一个里程碑提交并推送
  - 后续继续把单夜与 15 夜流程分开维护，不再恢复已删除的旧统计脚本和辅助脚本

- task: 将单夜 orbit confirm 正式默认 `max_v` 从 `30` 提到 `35`，重跑 `20260220` 并确认新增 unknown link
- files_changed: `heliolincrr/orbit_confirm_links.py`, `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "PROFILE_DEFAULTS|max_v_kms" heliolincrr/orbit_confirm_links.py`, `python3 -m py_compile heliolincrr/orbit_confirm_links.py`, `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/orbit_confirm_links.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/`; 服务器 `cp -a /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm_v30`, `cp /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats_v30_backup.json`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --tracklets /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --cores 16 --log-every 500`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --comparison-fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json`, `python - <<'PY' ... compare orbit_confirm_v30 vs current orbit_confirm ... PY`
- key_findings:
  - 单夜 orbit confirm 正式 `PROFILE_DEFAULTS["single-night"]["max_v_kms"]` 已从 `30.0` 提到 `35.0`
  - `20260220` 重跑后，单夜结果从 `fit_ok=565/582, is_good=565/582` 提升到 `fit_ok=569/582, is_good=569/582`
  - 失败 links 从 `17` 条降到 `13` 条，仍全部卡在 `max_v`
  - 已知小行星命中完全不变：`fit_ok_any=1590`、`is_good_any=1590`
  - 新增通过的正是此前贴近阈值的 4 条 unknown links：`240, 330, 478, 480`
  - 这 4 条新增 link 全部 `is_good=True`，其 `best_v1_kms` 分别为 `31.27`, `34.79`, `30.41`, `30.97`
- validation:
  - `python3 -m py_compile heliolincrr/orbit_confirm_links.py`
  - 服务器成功重写 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits}`
  - 服务器成功重写 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_known_asteroid_comparison.fits,20260220_rr_known_asteroid_comparison_summary.json,20260220_orbit_fit_stats.json}`
- remaining_issues:
  - 当前单夜已知 purity 不再是瓶颈，后续主要仍是 unknown completeness 与候选筛选
  - 还没有继续检查 `35` 以上是否还存在少量值得保留的边缘 unknown links
- next_step:
  - 暂时将 `35 km/s` 作为单夜正式 orbit confirm 默认值继续使用
  - 后续优先查看 `fit_ok` 且 `all_non_asteroid` 的 unknown links 可视化结果，再决定是否继续放宽

- task: 清理单夜 linking 历史试验结果，并用正式 `speed=5 / direction=10 / require_shared_endpoint=True` 结果重建 `rr_links` 后重跑 orbit confirm
- files_changed: `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short --branch`, `sed -n '220,320p' heliolincrr/run_single_night.sh`, `shasum -a 256 heliolincrr/run_linear_links_from_tracklets.py heliolincrr/orbit_confirm_links.py heliolincrr/rr_link_stats.py heliolincrr/compare_with_known_asteroids.py heliolincrr/orbit_fit_stats.py`; 服务器 `find /pipeline/xiaoyunao/data/heliolincrr/20260220 -maxdepth 1 -type d \\( -name "rr_links*" -o -name "linear_links*" -o -name "orbit_confirm*" \\) | sort`, `find /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis -maxdepth 1 -type f \\( -name "20260220_rr_*" -o -name "20260220_orbit_fit_stats*" \\) | sort`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/linear_links_sd5_dd5 /pipeline/xiaoyunao/data/heliolincrr/20260220/linear_links_sd10_dd5 /pipeline/xiaoyunao/data/heliolincrr/20260220/linear_links_sd5_dd10_noshare /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_sharedend /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_v100`, `rm -f /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_linear_*.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_linear_*.fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary_linear_*.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats_linear_*.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_sharedend.fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary_sharedend.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_sharedend.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats_sharedend.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_v100.fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary_v100.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats_v100.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/run_linear_links_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --speed-thresh-arcsec-per-hour 5 --direction-thresh-deg 10 --require-shared-endpoint`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/rr_link_stats.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --tracklets /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --cores 16 --log-every 500`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --comparison-fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/linear_links_sd5_dd10`, `rm -f /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_linear_sd5_dd10.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_linear_sd5_dd10.fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary_linear_sd5_dd10.json /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats_linear_sd5_dd10.json`
- key_findings:
  - 服务器 `20260220` 单夜历史试验目录与分析副本已删除，只保留正式 `rr_links` 与三份正式分析文件
  - 正式单夜 `rr_links` 已重新由 `run_linear_links_from_tracklets.py` 用默认参数 `speed=5 arcsec/h`、`direction=10 deg`、`require_shared_endpoint=True` 生成
  - 当前正式单夜 link 统计为：`n_links=582`、`n_member_rows=1166`；其中 `581` 条为 2-tracklet link，`1` 条为 4-tracklet chain
  - 已知检测覆盖为：`in_rr_link=1590/2304`，`rr_given_tracklet=69.01%`
  - orbit confirm 结果为：`fit_ok=565/582`、`is_good=565/582`
  - 失败 link 只有 `17` 条，且主失败原因全部为 `max_v`
  - 对进入 link 的已知检测，`fit_ok_any=1590`、`is_good_any=1590`，说明当前正式单夜线性 links 的动力学 purity 很高
- validation:
  - 本地与服务器正式脚本 SHA 一致：`run_linear_links_from_tracklets.py`, `orbit_confirm_links.py`, `rr_link_stats.py`, `compare_with_known_asteroids.py`, `orbit_fit_stats.py`
  - 服务器当前只保留 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links`
  - 服务器当前只保留正式分析文件：`20260220_rr_link_stats.json`, `20260220_rr_known_asteroid_comparison.fits`, `20260220_rr_known_asteroid_comparison_summary.json`, `20260220_orbit_fit_stats.json`
- remaining_issues:
  - 当前正式单夜链路 purity 很高，但已知检测召回仍只有 `1590/2304`
  - 若要继续提升单夜召回，仍需要在当前线性 linking 路线上继续做小范围边规则扫描
- next_step:
  - 将当前 `rr_links + orbit_confirm` 结果作为单夜正式基线继续使用
  - 后续若要提升单夜 completeness，只围绕 `speed/direction/shared-endpoint` 规则微调，不回到单夜 RR 聚类路线

- task: 将单夜正式流程切换为线性 linking，并把 `run_rr_from_tracklets.py` 收口为 15 夜专用
- files_changed: `heliolincrr/run_linear_links_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/run_rr_from_tracklets.py`, `README.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '240,380p' heliolincrr/run_single_night.sh`, `rg -n "run_rr_from_tracklets|single-night|linear_links|rr_links" -S heliolincrr README.md PLAN.md WORKLOG.md`, `python3 -m py_compile heliolincrr/run_linear_links_from_tracklets.py heliolincrr/run_rr_from_tracklets.py`, `bash -n heliolincrr/run_single_night.sh`
- key_findings:
  - 单夜正式 linking 已确定采用 `run_linear_links_from_tracklets.py`
  - 正式单夜参数固定为：`speed=5 arcsec/h`、`direction=10 deg`、`require_shared_endpoint=True`
  - `run_single_night.sh` 的单夜步骤已改为直接调用线性 linking 脚本，但仍将结果写到既有 `rr_links` 目录，以保持后续 `compare_with_known_asteroids.py` / `orbit_confirm_links.py` 等脚本兼容
  - `run_rr_from_tracklets.py` 已移除 `single-night` profile 和相关单夜参数逻辑，收口为 15 夜 `w15` 专用工具
  - README 和计划文件已同步更新为“单夜线性 linking / 15 夜 RR”新结构
- validation:
  - `python3 -m py_compile heliolincrr/run_linear_links_from_tracklets.py heliolincrr/run_rr_from_tracklets.py`
  - `bash -n heliolincrr/run_single_night.sh`
- remaining_issues:
  - 还未把这次正式切换后的 `run_single_night.sh` 整体重新在服务器全流程跑一遍
  - 服务器正式单夜目录 `rr_links` 仍需要在下次正式夜次重跑时由新线性 linking 重新生成
- next_step:
  - 同步服务器脚本并在后续单夜正式运行中使用线性 linking 取代旧 RR 单夜流程
  - 若需要继续优化单夜召回，只在新线性 linking 路线上做小范围阈值扫描

- task: 新开单夜“直线 linking”脚本，按共享端点 + 速度差 + 方向差直接连 tracklet，并在服务器跑首轮试验
- files_changed: `heliolincrr/run_linear_links_from_tracklets.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/run_linear_links_from_tracklets.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_linear_links_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_linear_links_from_tracklets.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'set -e; base=/pipeline/xiaoyunao/data/heliolincrr/20260220; out=$base/linear_links_sd5_dd5; rm -rf \"$out\"; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/run_linear_links_from_tracklets.py --infile $base/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir \"$out\" --speed-thresh-arcsec-per-hour 5 --direction-thresh-deg 5; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/rr_link_stats.py 20260220 --rr-subdir linear_links_sd5_dd5 --out $base/analysis/20260220_rr_link_stats_linear_sd5_dd5.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir linear_links_sd5_dd5 --out $base/analysis/20260220_rr_known_asteroid_comparison_linear_sd5_dd5.fits --summary-out $base/analysis/20260220_rr_known_asteroid_comparison_summary_linear_sd5_dd5.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir \"$out\" --tracklets $base/tracklets_linreproj/tracklets_20260220_ALL.fits --cores 16 --log-every 500; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir linear_links_sd5_dd5 --out $base/analysis/20260220_rr_known_asteroid_comparison_linear_sd5_dd5.fits --summary-out $base/analysis/20260220_rr_known_asteroid_comparison_summary_linear_sd5_dd5.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir \"$out\" --comparison-fits $base/analysis/20260220_rr_known_asteroid_comparison_linear_sd5_dd5.fits --out $base/analysis/20260220_orbit_fit_stats_linear_sd5_dd5.json'`
- key_findings:
  - 新脚本 `run_linear_links_from_tracklets.py` 不再做轨道传播或 KD 聚类，而是直接在 tracklet 层面做单夜直线 linking
  - linking 规则为：两条 tracklet 只有在共享端点 detection，且 `speed_diff <= 5 arcsec/h`、`direction_diff <= 5 deg` 时，才建立有向边；之后枚举最大链输出 link
  - 在 `20260220` 上，该规则只产生了 `546` 条 links、`1094` 条 member rows、`548` 条 edges；其中 `545/546` 都只是 2-tracklet links，只有 `1` 条是 4-tracklet chain
  - known 覆盖明显下降：`in_rr_link=1555/2304`，`rr_given_tracklet=67.49%`
  - 但 purity 极高：orbit fitting 得到 `fit_ok=539/546`、`is_good=539/546`，只剩 `7` 条失败且全是 `max_v`
  - 对进入 link 的已知检测，`fit_ok_any` 与 `is_good_any` 都是 `1555`，说明这批 links 基本都动力学自洽
  - 因此这条“直线 + 共享端点 + 小阈值”路线不是没用，而是把单夜 linking 直接推到了“极高 purity / 低 recall”的另一端
- validation:
  - `python3 -m py_compile heliolincrr/run_linear_links_from_tracklets.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/linear_links_sd5_dd5/{links_tracklets.fits,linkage_members.fits,link_edges.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_link_stats_linear_sd5_dd5.json,20260220_rr_known_asteroid_comparison_linear_sd5_dd5.fits,20260220_rr_known_asteroid_comparison_summary_linear_sd5_dd5.json,20260220_orbit_fit_stats_linear_sd5_dd5.json}`
- remaining_issues:
  - 当前 `5 arcsec/h + 5 deg` 明显过严，虽然 purity 很好，但丢掉了大量真实已知目标检测
  - 还没有扫描更宽阈值来找 recall/purity 更合理的折中点
- next_step:
  - 继续保留这条线性 linking 路线，但优先扫 `speed/direction` 阈值，而不是再去调 orbit fitting
  - 下一步可优先试更宽的方向/速度阈值，观察 `in_rr_link` 能否回升，同时保持较高 `is_good`

- task: 测试单夜 `rr_links` 只允许“上一条尾点 = 下一条首点”的共享端点强连接，评估是否能显著净化 RR
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,260p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '260,620p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '620,980p' heliolincrr/run_rr_from_tracklets.py`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'set -e; base=/pipeline/xiaoyunao/data/heliolincrr/20260220; out=$base/rr_links_sharedend; rm -rf \"$out\"; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py --infile $base/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir \"$out\" --profile single-night; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/rr_link_stats.py 20260220 --rr-subdir rr_links_sharedend --out $base/analysis/20260220_rr_link_stats_sharedend.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_sharedend --out $base/analysis/20260220_rr_known_asteroid_comparison_sharedend.fits --summary-out $base/analysis/20260220_rr_known_asteroid_comparison_summary_sharedend.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir $base/rr_links_sharedend --tracklets $base/tracklets_linreproj/tracklets_20260220_ALL.fits --cores 16 --log-every 500; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_sharedend --out $base/analysis/20260220_rr_known_asteroid_comparison_sharedend.fits --summary-out $base/analysis/20260220_rr_known_asteroid_comparison_summary_sharedend.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir $base/rr_links_sharedend --comparison-fits $base/analysis/20260220_rr_known_asteroid_comparison_sharedend.fits --out $base/analysis/20260220_orbit_fit_stats_sharedend.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'python -c \"from astropy.table import Table; a=Table.read(\\\"/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/linkage_members.fits\\\"); b=Table.read(\\\"/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_sharedend/linkage_members.fits\\\"); sa=sorted((int(l), str(t)) for l,t in zip(a[\\\"linkage_id\\\"], a[\\\"tracklet_id\\\"])); sb=sorted((int(l), str(t)) for l,t in zip(b[\\\"linkage_id\\\"], b[\\\"tracklet_id\\\"])); print(len(sa), len(sb), sa==sb)\"'`
- key_findings:
  - 在 `single-night` profile 中新增了共享端点强连接规则：只有当两条 tracklet 满足 `tail(A)==head(B)` 或 `tail(B)==head(A)` 时，才允许它们在 KD 邻边阶段进入同一 component
  - detection key 使用 tracklet 文件中的 `file1/file2 + objID1/objID2` 精确构造，不是位置近似
  - 但在 `20260220` 正式单夜数据上，这个新规则没有改变任何 RR 结果：`rr_links_sharedend` 与正式 `rr_links` 的 `links_tracklets.fits`、`linkage_members.fits` 完全一致
  - 结果统计逐项相同：`n_links=7900`、`n_member_rows=21325`、`in_rr_link=2088/2304`、`fit_ok_any=438`、`is_good_any=272`
  - orbit fitting 结果也完全相同：`fit_ok=263/7900`、`is_good=110/7900`
  - 因此当前单夜 RR 图里的实际成团，并不是被“非共享端点的 tracklet 邻边”污染的；你提出的共享端点规则在当前实现和当前数据上已经是隐式满足的，或至少不构成新的活跃约束
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_sharedend/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_link_stats_sharedend.json,20260220_rr_known_asteroid_comparison_sharedend.fits,20260220_rr_known_asteroid_comparison_summary_sharedend.json,20260220_orbit_fit_stats_sharedend.json}`
- remaining_issues:
  - 既然共享端点约束不改变结果，当前 `rr_links` 的污染来源应继续往“共享端点链式桥接”、“同一端点附近的多目标歧义”、或 component 内后续 compact-core 选择不足等方向排查
  - 还需要更细地看失败 link 是通过哪条共享端点链被串起来的，而不是仅仅看是否共享端点
- next_step:
  - 在 `rr_links` 侧继续追桥接结构：定位 `partial_known_single` / `all_known_mixed` links 中具体哪条共享端点链把不同对象或 unknown 污染串成同一个 component
  - 若要继续收紧 RR，下一步应从“共享端点是否唯一/无歧义”入手，而不是只检查是否共享端点

- task: 诊断 `rr_links` 污染模式，并对照 Rubin/LSST 等公开流程判断为什么我们的 link 更脏
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,280p' heliolincrr/compare_with_known_asteroids.py`; 服务器 `python -c 'from astropy.table import Table; print(Table.read(\".../20260220_rr_known_asteroid_comparison.fits\").colnames)'`, `python -c 'from astropy.table import Table; print(Table.read(\".../rr_links/orbit_confirm/orbit_links.fits\").colnames)'`, `python - <<PY ... classify known-hit links by tracklet-level object purity / failure reason / rejected_tracklets ... PY`
- key_findings:
  - 按 tracklet 归属对象重新分类 `known-hit` links 后，`all_known_single` 共有 `95` 条，其中 `94/95` 都能 `fit_ok` 且 `94/95` 都是 `is_good`
  - 一旦 link 在 tracklet 层面发生混杂，成功率会急剧崩掉：`all_known_mixed` 只有 `36/276 fit_ok`、`0 is_good`；`partial_known_single` 只有 `57/1551 fit_ok`、`0 is_good`；`partial_known_mixed` 只有 `35/499 fit_ok`、`0 is_good`
  - 因此当前单夜 orbit fitting 对“本来纯净的 link”基本没问题，主瓶颈确实来自 `rr_links` 端把不属于同一真实目标的 tracklet 聚到了一起
  - 失败 link 的主失败原因仍几乎全是 `max_v`，说明这些混 link 从几何上就不支持正常单体轨道，而不是仅仅被较严阈值误伤
  - 对最大失败群 `partial_known_single` 而言，中位数为 `3` 条 tracklet，其中通常只有 `1` 条 unknown 污染，但当前 orbit fitting 只剔除了极少数 unknown tracklet，说明现有轨道后处理并不能稳定清掉这类上游污染
  - 对照 Rubin/LSST 公开流程，差异非常大：其正式 discovery linkage 要求至少 `3` 个不同夜晚的 tracklets、`14` 天窗口内完成，并在最终阶段用 `link_purify` 做非重叠高纯度筛选
  - Rubin/DP0.3 文档还明确说明在 tracklet/linking 前会先移除 stationary sources、已知高置信已知目标匹配、以及 artifacts；而我们当前单夜 RR 仍是在更脏的候选集合上做单夜聚类
  - Rubin/DP1 还使用更强的 tracklet 端约束，例如 `make_tracklets` 最少 `3` 个 detection、最小位移 `5 arcsec`、并在多夜 `heliolinc` 之后再做 orbit-fit residual 驱动的 `link_purify`
  - Pan-STARRS / LSST 的公开结果也都强调多夜 linking + orbit determination 的 purity 控制：LSST MOPS 模拟得到的 NEO catalog 约 `96%` correct linkages，而这建立在至少 `3` 夜 tracklets 和后续 orbit filtering 基础上
- validation:
  - 服务器读取 `/pipeline/xiaoyunao/data/heliolincrr/20260220/{analysis/20260220_rr_known_asteroid_comparison.fits,rr_links/orbit_confirm/orbit_links.fits,rr_links/linkage_members.fits}` 做交叉统计成功
- remaining_issues:
  - 当前还没有把这些脏 link 的上游形成原因继续拆到 RR 邻接/聚类层面，例如究竟是哪类邻边把不同对象串起来
  - 也还没有对 `partial_known_single` 这类“一个真实对象 + 少量 unknown 污染”的最大失败群做专门拆分策略
- next_step:
  - 直接回到 `rr_links` 侧，优先诊断 `partial_known_single` 和 `all_known_mixed` 两类 links 在邻接图/cluster 形成上的共同模式
  - 不再把 orbit fitting 阈值放宽当作主线，后续只把 orbit fitting 作为辅助诊断和最终 purity 过滤

- task: 隔离测试把单夜 `final_max_v_kms` 从 `30` 直接放宽到 `100` 是否能明显提升 orbit fitting
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器 `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'set -e; base=/pipeline/xiaoyunao/data/heliolincrr/20260220; testdir=$base/rr_links_v100; rm -rf \"$testdir\"; mkdir -p \"$testdir\"; ln -s ../rr_links/links_tracklets.fits \"$testdir/links_tracklets.fits\"; ln -s ../rr_links/linkage_members.fits \"$testdir/linkage_members.fits\"; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir \"$testdir\" --tracklets $base/tracklets_linreproj/tracklets_20260220_ALL.fits --cores 16 --log-every 500 --max-v-kms 100 --seed-max-v-kms 120; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_v100 --out $base/analysis/20260220_rr_known_asteroid_comparison_v100.fits --summary-out $base/analysis/20260220_rr_known_asteroid_comparison_summary_v100.json; /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir \"$testdir\" --comparison-fits $base/analysis/20260220_rr_known_asteroid_comparison_v100.fits --out $base/analysis/20260220_orbit_fit_stats_v100.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python -c \"import json; base=\\\"/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis\\\"; a=json.load(open(base+\\\"/20260220_orbit_fit_stats.json\\\")); b=json.load(open(base+\\\"/20260220_orbit_fit_stats_v100.json\\\")); print(a[\\\"orbit_link_counts\\\"], b[\\\"orbit_link_counts\\\"])\"'`
- key_findings:
  - 在隔离目录 `rr_links_v100` 上测试 `final_max_v_kms=100`、`seed_max_v_kms=120`，未改动正式 `rr_links`
  - 总体 orbit 成功数从正式基线 `fit_ok=263`、`is_good=110` 小幅变成 `fit_ok=269`、`is_good=111`
  - 已知小行星统计只得到极弱增益：`fit_ok_any 438 -> 440`，`is_good_any` 维持 `272`
  - 已知命中 link 级统计也几乎不变：`fit_ok_links 222 -> 223`，`is_good_links` 仍是 `94`
  - `max_v` 主失败数从 `7532` 降到 `7453`，但 `outlier_clip` 失败从 `105` 升到 `178`
  - 放宽最终速度上限后，`fit_ok` 轨道的高速尾部明显变长：`best_v1_kms` 的 `p99` 从 `28.91` 升到 `73.34`
  - `is_good` 样本的 RMS 基本未恶化，但偏心率尾部变长，`ecc_is_good.max` 从 `2.24` 升到 `4.29`
  - 因此 `final_max_v_kms=100` 不是完全没用，但增益很小，且开始放行更高速度、更可疑的解
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_v100/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_known_asteroid_comparison_v100.fits,20260220_rr_known_asteroid_comparison_summary_v100.json,20260220_orbit_fit_stats_v100.json}`
- remaining_issues:
  - 直接把 `final_max_v_kms` 放到 `100` 只带来非常有限的 known-hit 回升，不足以解释当前主要失败模式
  - 更宽的最终速度上限已经开始放进高速尾部明显更差的解，不能直接替代正式基线
- next_step:
  - 若继续试 `final_max_v_kms`，应只做更细粒度的小扫描并同时看 `is_good` 与轨道分布，不建议直接把正式值切到 `100`
  - 主线仍应回到 known-hit 失败 links 的 tracklet 级诊断分析

- task: 测试“seed 阶段放宽 `max_v` + tracklet 级残差筛 inliers + 严格 refit”是否能继续提高单夜 orbit fitting 命中
- files_changed: `heliolincrr/orbit_confirm_links.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '240,580p' heliolincrr/orbit_confirm_links.py`, `sed -n '580,980p' heliolincrr/orbit_confirm_links.py`, `sed -n '980,1235p' heliolincrr/orbit_confirm_links.py`, `python3 -m py_compile heliolincrr/orbit_confirm_links.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/orbit_confirm_links.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm && /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --log-every 500 && /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json && /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --comparison-fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python -c \"from astropy.table import Table; import numpy as np; orbit=Table.read(\\\"/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/orbit_links.fits\\\"); print(orbit.colnames); ok=orbit[np.asarray(orbit[\\\"fit_ok\\\"], dtype=bool)]; print(len(ok))\"'`
- key_findings:
  - 单夜 orbit fitting 现已支持分离 `seed_max_v_kms` 和 `final_max_v_kms`；本轮测试使用 `seed_max_v_kms=120`、`final_max_v_kms=30`
  - inlier 判定已从 detection 级改为 tracklet 级：先按每条 tracklet 的 residual `median/max` 判定，再按保留 tracklets 重 fit
  - `orbit_links.fits` 现已写出新增诊断列：`seed_tracklets`、`inlier_tracklets`、`rejected_tracklets`、`seed_max_v_kms`、`final_max_v_kms`
  - 本轮正式重跑结果为：`fit_ok=263/7900`、`is_good=110/7900`
  - 与上一版单夜 robust fit 相比，`is_good` 不变，`fit_ok` 反而从 `266` 小降到 `263`
  - 已知小行星统计没有改善，仍为：`fit_ok_any=438`、`is_good_any=272`
  - 失败主因仍几乎全部集中在 `max_v`：`7532` 个主失败于 `max_v`，`105` 个主失败于 `outlier_clip`
  - 诊断列显示新逻辑确实被执行了：`263` 个 `fit_ok` rows 都写出了 seed/inlier/rejected tracklet 信息，其中大量解使用了 subset seed，而不只是 `ALL`
  - 因此当前结论不是“新逻辑没跑上”，而是“放宽 seed `max_v` + 现有 tracklet 聚合规则”没有把更多 known-hit links 拉回最终严格 refit
- validation:
  - `python3 -m py_compile heliolincrr/orbit_confirm_links.py`
  - 服务器成功重写 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
  - 服务器成功重写 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_known_asteroid_comparison.fits,20260220_rr_known_asteroid_comparison_summary.json,20260220_orbit_fit_stats.json}`
- remaining_issues:
  - 当前 relaxed-seed 路线没有继续抬高 known-hit orbit 命中，说明主瓶颈不只是“第一次拟合被 `max_v` 卡住”
  - 仍需要更细地区分：哪些 links 是 seed 能出来但 inlier 选错，哪些 links 是即使放宽 seed 后也无法得到能通过严格 refit 的动力学子集
- next_step:
  - 基于新加的 tracklet 诊断列，先按 known-hit links 分析 `seed_tracklets / rejected_tracklets` 模式，再决定是否继续调 tracklet 级评分规则
  - 暂不把“单纯放宽 seed `max_v`”继续作为主线增广方向

- task: 固定 `rr_links_compactcore_softsky` 为正式单夜 RR 基线，并将单夜 orbit fitting 切到 tracklet-subset seed + 全 link inlier 重拟合
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/orbit_confirm_links.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short`, `git branch --show-current`, `git fetch --all --prune`, `git log --oneline --decorate --graph -n 15 --all`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py heliolincrr/orbit_confirm_links.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_rr_from_tracklets.py heliolincrr/orbit_confirm_links.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'cd /pipeline/xiaoyunao/data/heliolincrr/20260220 && rm -rf rr_links && mv rr_links_compactcore_softsky rr_links && rm -rf rr_links_compactcore rr_links_compactcore_relaxed rr_links_compactcore_relaxed2 rr_links_compactcore_motion rr_links_compactcore_motion_bigcomp rr_links_compactcore_softsky_clip2 && rm -f analysis/20260220_rr_link_stats*.json analysis/20260220_rr_known_asteroid_comparison*.fits analysis/20260220_rr_known_asteroid_comparison*_summary.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/rr_link_stats.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm && /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --log-every 500'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --comparison-fits /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json'`
- key_findings:
  - 正式单夜 RR 目录已收口为 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links`，其内容就是原 `rr_links_compactcore_softsky`
  - 其它 RR 测试目录已从服务器移除；当前 `20260220` 下只保留正式 `rr_links`
  - 正式 RR 基线更新为 `n_links=7900`、`n_member_rows=21325`
  - 已知小行星链路统计更新为：`in_rr_link=2088/2304`、`fit_ok_any=438`、`is_good_any=272`
  - 单夜 orbit fitting 已改为两阶段：先按 tracklet 子集找 seed，再将 seed 投到整条 link，按残差筛 inliers 后重 fit
  - 服务器正式脚本 SHA 已与仓库当前版本一致：`run_rr_from_tracklets.py` 与 `orbit_confirm_links.py` 都已同步
  - 在新的正式 `rr_links` 上，`orbit_confirm` 结果为 `fit_ok=266/7900`、`is_good=110/7900`
  - 已知命中 link 级统计为：`known_hit_links=2421`、`fit_ok_links=222`、`is_good_links=94`
  - `fit_ok_any` 相比此前正式基线 `312` 提升到 `438`，`is_good_any` 从 `242` 提升到 `272`
  - 失败主因仍以 `max_v` 为主，但规模已降到 `7530`；其次是 `outlier_clip=104`
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py heliolincrr/orbit_confirm_links.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/{20260220_rr_link_stats.json,20260220_rr_known_asteroid_comparison.fits,20260220_rr_known_asteroid_comparison_summary.json,20260220_orbit_fit_stats.json}`
- remaining_issues:
  - 当前正式 RR purity/recall 折中已固定，但 `in_rr_link` 相比旧高召回基线仍从 `2259` 降到 `2088`
  - orbit fitting 虽有明显提升，但失败主因仍高度集中在 `max_v`，说明带污染 link 的 seed / inlier 选择仍不够稳
- next_step:
  - 在当前 `rr_links` 正式基线上继续改单夜 orbit fitting，优先增强“按 tracklet 粒度”的一致性筛选，而不是放宽 `max_v_kms`
  - 若继续提升 inlier 回收，先记录 tracklet 级 seed / inlier 使用情况，再判断是否引入更强的 tracklet-level RANSAC 或子集打分

- task: 为 orbit fitting 增加失败归因字段，定位已知小行星 link 为何大量停在 `rms_arcsec=inf`
- files_changed: `heliolincrr/orbit_confirm_links.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "rms_arcsec|fit_ok|is_good|inf|np.inf|float\\('inf'\\)|residual" heliolincrr/orbit_confirm_links.py heliolincrr/orbit_fit_stats.py heliolincrr/compare_with_known_asteroids.py`, `sed -n '1,260p' heliolincrr/orbit_confirm_links.py`, `sed -n '260,620p' heliolincrr/orbit_confirm_links.py`, `sed -n '620,760p' heliolincrr/orbit_confirm_links.py`, `sed -n '880,980p' heliolincrr/orbit_confirm_links.py`, `sed -n '1,260p' heliolincrr/compare_with_known_asteroids.py`, `python3 -m py_compile heliolincrr/orbit_confirm_links.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/orbit_confirm_links.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'cd /pipeline/xiaoyunao/heliolincrr && rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm && /home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --log-every 500'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python - <<'"'"'PY'"'"' ... summarize fail_reason/fail_counts for known-hit links ... PY'`
- key_findings:
  - `rms_arcsec=inf` 不是质量门槛筛掉后的结果，而是 `fit_best_hypo_lambert()` 在所有 hypo 上都没有产出可用轨道时写出的失败哨兵值
  - 失败可能发生在：`geod2heliod`、`min_init_earth_au`、`lambert`、`max_v_kms`、`Orbit.from_vectors`、传播、outlier clip 或非有限 RMS
  - 已为每个 link 增加 `fail_reason` 和 `fail_counts` 两列，并在脚本结束时输出整体失败原因汇总，方便直接检查已知小行星相关 link 的失败来源
  - 用带诊断字段的新版脚本重跑 `20260220/rr_links/orbit_confirm` 后，整体失败原因几乎完全集中在 `max_v`：`8435/8560` 个 `fit_ok=False` links 的主失败原因都是 `max_v`，只有 `125` 个主失败于 `outlier_clip`
  - 对命中过已知小行星的 `2828` 个 RR links，只有 `109` 个 `fit_ok=True`；其余 `2719` 个失败 links 中，`2707` 个主失败原因是 `max_v`，仅 `12` 个主失败于 `outlier_clip`
  - 已知小行星失败 links 的累计 `fail_counts` 为 `max_v=21619`、`outlier_clip=133`，平均每个失败 link 约有 `7.95` 次 `max_v` 失败，说明当前单夜 `8` 个 hypo 几乎全都在 Lambert 之后被 `max_v_kms=30` 卡掉
  - 进一步记录 `min_rejected_max_v_kms` 后发现，known-hit 且 `fail_reason=max_v` 的 `2707` 个 links 中，最小被拒速度虽可低到 `30.23 km/s`，但分布主体非常高：`p10=172.31`、`median=567.11`、`p90=94076.05 km/s`
  - 这些 known-hit `max_v` 失败 links 只有 `8` 个落在 `[30,35)`，`4` 个落在 `[35,40)`，`8` 个落在 `[40,50)`；绝大多数 `2616` 个都在 `>=100 km/s`
  - 相比之下，known-hit 且 `fit_ok=True` 的 `109` 个 links，其 `best_v1_kms` 分布合理：`median=19.88`、`p90=27.58`、`max=28.91 km/s`
  - 这说明当前问题不主要是“速度上限 30 设得略严”，而是大多数失败 link 在当前单夜 hypo / distance seed 下只会产生明显不合理的高速 Lambert 解
  - 进一步只看“link 中全部观测都能对应到同一个已知小行星”的纯净样本，发现共有 `76` 个 pure links，且 `76/76` 全部 `fit_ok=True`、`is_good=True`
  - 对照类别统计显示：`all_known_mixed_objects` 只有 `11/244` 能拟合，`partial_known_single_object` 只有 `18/1695` 能拟合，`partial_known_mixed_objects` 只有 `4/813` 能拟合；这些失败主因几乎也都还是 `max_v`
  - 因此当前 orbit fitting 并不缺“把纯净单目标 link 拟合出来”的能力；真正缺的是在带污染的 RR links 中，先找到动力学自洽的子集再做拟合
- validation:
  - `python3 -m py_compile heliolincrr/orbit_confirm_links.py`
  - 服务器成功重写 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
  - 服务器重跑结果保持 `fit_ok=137/8697`、`is_good=96/8697`
- remaining_issues:
  - 当前主阻塞已明确集中在单夜 orbit fitting 的 `max_v_kms=30`，但还未进一步区分这是单夜 seed/hypo 不合理，还是速度上限本身对真实小行星过严
- next_step:
  - 若要提高已知目标在 orbit fitting 阶段的命中，优先尝试“subset / consensus”式轨道拟合：先从 link 内部找出动力学自洽子集，再对全体观测做 inlier 扩展
  - 扩展单夜 distance/hypo seed 仍可作为次级方向，但不应取代对子集鲁棒拟合的尝试

- task: 在 RR `cluster_one()` 中加入 compact-core 拆分和全局紧致性约束，评估能否减少单夜 mixed / partial-known links
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,140p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '140,340p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '340,460p' heliolincrr/run_rr_from_tracklets.py`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '... run_rr_from_tracklets.py --profile single-night --outdir .../rr_links_compactcore ...; rr_link_stats.py ... rr_links_compactcore ...; compare_with_known_asteroids.py ... rr_links_compactcore ...'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'python - <<\"PY\" ... classify rr_links vs rr_links_compactcore into pure_same_object / mixed / partial ... PY'`
- key_findings:
  - `cluster_one()` 现已改为：先做并查集 component，再在 component 内用更严格的邻接图切成 subcomponents，并通过 `component max pairwise distance` 与 `centroid residual` 的迭代裁剪提取 compact core
  - 对 `single-night` 使用更保守的拆分阈值：更小的 `split_edge`，并对 core 施加更紧的 `diameter_limit` 和 `centroid_limit`
  - 新试验目录 `rr_links_compactcore` 的 RR 规模从基线 `8697 / 27204` 降到 `6986 / 17529`
  - known-tracklet 覆盖明显下降：`in_rr_link` 从 `2259/2304` 降到 `1996/2304`，`rr_given_tracklet` 从 `98.05%` 降到 `86.63%`
  - 但 purity 方向有改善：`pure_same_object` 从 `76` 提到 `95`，`partial_known_mixed_objects` 从 `813` 降到 `377`
  - `partial_known_single_object` 也从 `1695` 降到 `1374`，说明新的拆分确实在压缩大而混的 link
  - `all_known_mixed_objects` 基本没变：`244 -> 243`，说明这类“全部是 known 但对象混杂”的问题不是简单 component 链式扩张造成的，还需要更细的对象级拆分策略
  - 将 single-night 的 compact-core 阈值放宽后，生成 `rr_links_compactcore_relaxed`，RR 规模回升到 `7896 / 21600`
  - 放宽版的 known-tracklet 覆盖回升到 `2075/2304`，`rr_given_tracklet=90.06%`，比激进版 `86.63%` 有恢复，但仍低于基线 `98.05%`
  - purity 分类上，放宽版位于基线与激进版之间：`pure_same_object=89`、`all_known_mixed_objects=235`、`partial_known_single_object=1549`、`partial_known_mixed_objects=565`
  - 相比基线，放宽版已经同时实现了：`pure_same_object +13`、`all_known_mixed_objects -9`、`partial_known_mixed_objects -248`，但召回代价仍偏大
  - 第三轮进一步放宽后生成 `rr_links_compactcore_relaxed2`，RR 规模回升到 `8184 / 22812`，known-tracklet 覆盖升到 `2103/2304`，`rr_given_tracklet=91.28%`
  - 但 purity 开始明显回退：`pure_same_object` 从第二轮的 `89` 降到 `82`，`partial_known_mixed_objects` 从 `565` 回升到 `613`，`all_known_mixed_objects` 也从 `235` 回到 `240`
  - 这说明单纯继续放宽几何 compact-core 阈值的收益已经在变差：召回只小幅回升，但 purity 优势快速流失
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_compactcore/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_compactcore.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_compactcore.{fits,summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_compactcore_relaxed/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_compactcore_relaxed.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_compactcore_relaxed.{fits,summary.json}`
- remaining_issues:
  - 当前 compact-core 放宽版仍以明显的 known-tracklet 召回损失换来了 purity 改善，尚未达到可接受折中
  - `all_known_mixed_objects` 只小幅下降，说明还缺少针对“同样是 known 但属于不同目标”的拆分约束
  - 第三轮继续放宽后，几何 compact-core 的纯阈值调节已经接近收益递减，难以单靠这一组参数同时拿回 `93%+` 召回和当前 purity 改善
- task: 在 RR component 后处理里加入“运动一致性”约束，测试是否比纯几何 compact-core 更适合压缩 mixed links
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '... run_rr_from_tracklets.py --profile single-night --outdir .../rr_links_compactcore_motion ...; rr_link_stats.py ... rr_links_compactcore_motion ...; compare_with_known_asteroids.py ... rr_links_compactcore_motion ...'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'python - <<\"PY\" ... classify rr_links_compactcore_relaxed vs rr_links_compactcore_motion ... PY'`
- key_findings:
  - 在 compact-core 的迭代裁剪里新增了“位移向量到中心运动的偏差”约束，要求同一 sublink 在两个参考 epoch 之间的 motion 也要一致
  - 这版 `rr_links_compactcore_motion` 的 purity 继续改善：相对当前最好折中点 `rr_links_compactcore_relaxed`，`pure_same_object` 从 `89` 升到 `94`，`partial_known_mixed_objects` 从 `565` 降到 `337`，`all_known_mixed_objects` 从 `235` 降到 `230`
  - 但召回明显恶化：`in_rr_link` 从 `2075/2304` 降到 `1950/2304`，`rr_given_tracklet` 从 `90.06%` 降到 `84.64%`
  - 说明“运动一致性”方向在物理上是对的，但当前 `motion_limit` 过严；直接套在当前 compact-core 上会比第二轮折中点更激进
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_compactcore_motion/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_compactcore_motion.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_compactcore_motion.{fits,summary.json}`
- remaining_issues:
  - motion-consistency 版当前 purity 更好，但召回比 `rr_links_compactcore_relaxed` 还差，不能直接作为更优折中点
- next_step:
  - 保留 motion-consistency 思路，但下一步不要再和当前几何阈值叠加得这么紧；优先放宽 `motion_limit` 或只在较大 component 上启用
  - 当前最好折中点仍然是 `rr_links_compactcore_relaxed`

- task: 回到 `rr_links_compactcore_relaxed` 基线，引入 soft sky-pointing clip，并确认相同曝光不会在 RR link 中自连接
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "deg|angle|angular|sep|distance|ra1|dec1|ra2|dec2|sky|sphere|cos\\(|arccos|dot" heliolincrr/run_rr_from_tracklets.py`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`; 服务器 `scp -P 20093 -o BatchMode=yes -o StrictHostKeyChecking=no heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn '... run_rr_from_tracklets.py --profile single-night --outdir .../rr_links_compactcore_softsky ...; rr_link_stats.py ... rr_links_compactcore_softsky ...; compare_with_known_asteroids.py ... rr_links_compactcore_softsky ...'`, `ssh -p 20093 -o BatchMode=yes -o StrictHostKeyChecking=no smtpipeline@www.xinglong-naoc.cn 'python - <<\"PY\" ... classify rr_links_compactcore_relaxed vs rr_links_compactcore_softsky ... PY'`
- key_findings:
  - `cluster_one()` 合并 component 时已有 `comp_fnums` 交集检查，因此共享同一曝光编号的 tracklets 不会被 union 进同一个 RR link；`AB` 与另一个同样占用 `A/B` 的 tracklet 不会自连接，`AB` 与 `BC` 这类不共享完整曝光对的仍可继续 link
  - 新版不再把 `10 deg` sky pointing 做成硬门槛，而是只在 component core 提取时作为 soft clip 分数：`>=3` 个 tracklets 时优先剔除偏离 sky centroid / sky pair angle 的成员；只剩 `2` 个时若角距仍离谱则整对丢弃
  - `rr_links_compactcore_softsky` 的 RR 规模为 `7900 / 21325`，known-tracklet 覆盖为 `2088/2304`，`rr_given_tracklet=90.63%`
  - 相比当前最好折中点 `rr_links_compactcore_relaxed`，soft sky 版保持了相同的 `pure_same_object=89`，并把 `partial_known_mixed_objects` 从 `565` 降到 `537`
  - 代价是 `all_known_mixed_objects` 从 `235` 微升到 `238`，`partial_known_single_object` 从 `1549` 微升到 `1557`；整体变化不大，但方向上比 big-component motion 版更稳
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_compactcore_softsky/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_compactcore_softsky.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_compactcore_softsky.{fits,summary.json}`
- remaining_issues:
  - soft sky clip 带来了小幅 purity 改善，但仍未把 `rr_given_tracklet` 拉回 `93%+`
  - `all_known_mixed_objects` 没有继续下降，说明 sky pointing 只能部分缓解混杂
- next_step:
  - 若继续优化 RR，优先从 `rr_links_compactcore_softsky` 往下做更细的对象级拆分或 score-based pruning，而不是回到硬 motion 门槛
- next_step:
  - 暂停继续单纯放宽几何 compact-core 阈值；第二轮 `rr_links_compactcore_relaxed` 可作为当前最好折中点
  - 下一步改成在 component 内加入更贴近轨道一致性的拆分指标，而不仅是几何紧致性

## 2026-04-10

- task: 新增 orbit fitting 最终结果统计脚本，输出分桶占比、残差分布和 known-asteroid 逐阶段统计
- files_changed: `heliolincrr/orbit_fit_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,260p' heliolincrr/compare_with_known_asteroids.py`, `sed -n '1,220p' heliolincrr/dump_link_detections_from_L2.py`, `sed -n '830,920p' heliolincrr/orbit_confirm_links.py`, `python3 -m py_compile heliolincrr/orbit_fit_stats.py`, `nl -ba heliolincrr/orbit_fit_stats.py | sed -n '1,260p'`, `rg -n "comparison_fits =|known_asteroid_comparison" heliolincrr/orbit_fit_stats.py`; 服务器 `scp heliolincrr/orbit_fit_stats.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /pipeline/xiaoyunao/heliolincrr/orbit_fit_stats.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links`, `ls -l /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python - <<'PY' ... read 20260220_orbit_fit_stats.json ... PY`
- key_findings:
  - 新增 `heliolincrr/orbit_fit_stats.py`，只围绕最终 orbit fitting 产物做统计，不再重复 RR link 级统计
  - 脚本会读取 `orbit_links.fits`、`orbit_obs_residuals.fits` 和 `20260220_rr_known_asteroid_comparison.fits`
  - 输出内容包括：整体 `fit_ok/is_good` 占比、按 `n_tracklets/n_obs/n_nights` 分桶的 `fit_ok/is_good` 占比、各类 residual / orbit metric 分布、已知小行星逐阶段命中率、以及“命中过已知小行星的 links”在 orbit fitting 阶段的占比
  - 初版 comparison FITS 默认路径少了 `rr_` 前缀，已修正为 `*_rr_known_asteroid_comparison.fits`
  - 当前单夜基准统计写入后，顶层关键结果为：`fit_ok=137/8697`、`is_good=96/8697`、`fit_ok_any=312`、`is_good_any=242`
  - 当前已知小行星阶段占比为：`fit_ok_given_rr=13.81%`、`is_good_given_rr=10.71%`、`is_good_given_fit_ok=77.56%`
- validation:
  - `python3 -m py_compile heliolincrr/orbit_fit_stats.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_orbit_fit_stats.json`
- remaining_issues:
  - 当前统计脚本只输出 JSON summary，还没有生成更便于人工筛查的分桶表格或 plots
- next_step:
  - 基于 `20260220_orbit_fit_stats.json` 挑选 orbit fitting 的首轮主参数，优先看哪些分桶或 residual 指标最能解释 `fit_ok -> is_good` 的损失

- task: 将 orbit fitting 改成 profile 风格，并把单夜默认 `min-init-earth-au`、`max-v-kms`、`hypos` 统一到 RR 单夜默认后重跑基准
- files_changed: `heliolincrr/orbit_confirm_links.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '1,220p' heliolincrr/orbit_confirm_links.py`, `rg -n "build_hypos_default_single|build_hypos_default_multi|mode == \"night\"|min_init_earth_au|max-v-kms|PROFILE_DEFAULTS|add_argument\\(" heliolincrr/orbit_confirm_links.py`, `python3 -m py_compile heliolincrr/orbit_confirm_links.py`, `nl -ba heliolincrr/orbit_confirm_links.py | sed -n '40,95p'`, `nl -ba heliolincrr/orbit_confirm_links.py | sed -n '705,770p'`; 服务器 `scp heliolincrr/orbit_confirm_links.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --log-every 500`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`
- key_findings:
  - `orbit_confirm_links.py` 现已加入 `PROFILE_DEFAULTS`，并按 `rr_dir` 自动区分 `single-night` / `w15`；单夜与多夜默认值不再混用
  - 单夜 orbit fitting 默认 `min-init-earth-au` 已统一到 `0.02`
  - 单夜 orbit fitting 默认 `max-v-kms` 已统一到 `30`
  - 单夜 orbit fitting 默认 hypo 已统一到 RR 单夜默认，只扫 `r=[1.3, 1.7, 2.1, 2.5, 2.9, 3.3, 3.7, 4.1]`、`rdot=0.0`、`rddot=0.0`
  - 残差与判定阈值本轮未改；只替换了单夜 profile 下的物理假设默认值
  - 用新的单夜默认值重跑 orbit fitting 后，结果变为：`fit_ok=137/8697`、`is_good=96/8697`
  - 刷新最终 known-asteroid 对比后，当前单夜基准命中为：`fit_ok_any=312`、`is_good_any=242`
- validation:
  - `python3 -m py_compile heliolincrr/orbit_confirm_links.py`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.{fits,summary.json}`
- remaining_issues:
  - orbit fitting 的残差阈值、outlier clipping 和单夜 quality gate 还没有开始系统调参
  - 目前还缺少面向 orbit fitting 最终结果的更细统计脚本，例如 `fit_ok/is_good` 分层占比、已知小行星在各筛选阶段的占比等
- next_step:
  - 以当前 `fit_ok=137/8697`、`is_good=96/8697` 的基准为起点，优先补 orbit fitting 结果统计与更细的 known-asteroid 对比，再决定先扫哪组阈值

- task: 清理单夜 RR 测试产物，重建最终 `rr_links` 基线，并跑当前 orbit fitting 基准
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "orbit|fit_ok|is_good|rr_links|orbfit|fit_orbit|orbit fitting|linkage" heliolincrr -g '!*.fits'`, `sed -n '640,760p' heliolincrr/orbit_confirm_links.py`, `sed -n '760,930p' heliolincrr/orbit_confirm_links.py`, `sed -n '140,220p' heliolincrr/orbit_confirm_links.py`, `sed -n '548,608p' heliolincrr/orbit_confirm_links.py`, `python3 -m py_compile heliolincrr/orbit_confirm_links.py`, `shasum -a 256 heliolincrr/run_rr_from_tracklets.py heliolincrr/orbit_confirm_links.py`; 服务器 `shasum -a 256 /pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py /pipeline/xiaoyunao/heliolincrr/orbit_confirm_links.py`, `find /pipeline/xiaoyunao/data/heliolincrr/20260220 -maxdepth 1 \\( -type d -name "rr_links*" -o -type f -path "/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_*" -o -type f -path "/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison*" \\) | sort`, `scp heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links*`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/orbit_confirm*`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_* /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison*`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python run_rr_from_tracklets.py --profile single-night --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python rr_link_stats.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python orbit_confirm_links.py --rr-dir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --log-every 500`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`
- key_findings:
  - 已删除 `20260220` 下所有单夜 RR 测试目录、旧 RR 分析摘要以及旧 orbit fitting 结果，只保留重建后的正式基线
  - 用最终 `single-night` 默认配置重跑后，RR 基线保持为：`n_links=8697`、`n_member_rows=27204`、`in_rr_link=2259/2304`、`rr_given_tracklet=98.05%`、hits-only `median=4`、`p90=8`
  - 新的正式单夜 RR 运行确认只使用 `8` 个 hypo，即 `r` 壳层乘上 `rdot=0`、`rddot=0`
  - orbit fitting 用当前默认阈值跑出基准结果：`fit_ok=146/8697`、`is_good=97/8697`
  - 已知小行星在当前 orbit fitting 基准上的命中统计为：`fit_ok_any=314`、`is_good_any=242`
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.{fits,summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/orbit_confirm/{orbit_links.fits,orbit_obs_residuals.fits,provenance.txt}`
- remaining_issues:
  - orbit fitting 目前仍使用脚本内建的单夜 hypo 默认网格和残差阈值，后续是否需要调这些参数仍未开始
- next_step:
  - 以当前 `rr_links/orbit_confirm` 结果作为单夜 orbit fitting 初始基准，开始整理 orbit fitting 参数的物理意义并决定优先扫描方向

- task: 固化单夜 RR 默认参数与 hypo，并为单夜 / 15 夜分离两组 profile 默认值
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '340,362p' heliolincrr/run_single_night.sh`, `sed -n '586,610p' heliolincrr/run_rr_from_tracklets.py`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`, `bash -n heliolincrr/run_single_night.sh`
- key_findings:
  - 当前 `run_single_night.sh` 的 15 夜流程本来就是显式传 `RR_W15_*` 参数，所以此前把 CLI 默认值调成单夜值并不会直接改坏 15 夜结果
  - 但为了避免后续裸跑或别的调用方式混淆，现已在 `run_rr_from_tracklets.py` 中加入 `profile` 机制：`single-night` 与 `w15` 各自维护独立默认参数
  - 现在若不显式传参，脚本默认走 `single-night` profile；若传 `--profile w15`，则会自动套用 15 夜默认参数
  - 单夜默认 hypo 已简化为只扫 `r=[1.3, 1.7, 2.1, 2.5, 2.9, 3.3, 3.7, 4.1]`、`rdot=[0.0]`、`rddot=[0.0]`
  - `run_single_night.sh` 的单夜与 15 夜调用都已显式加上 `--profile`，避免后续阅读和维护时误解
- validation:
  - `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`
  - `bash -n heliolincrr/run_single_night.sh`
- remaining_issues:
  - 单夜 RR 默认参数和 hypo 已基本定型；后续主线应转向 orbit fitting 衔接或 15 夜参数确认
- next_step:
  - 在保持单夜 profile 不变的前提下，单独确认 `w15` profile 是否还需要继续调参或补充默认 hypo 说明

- task: 固化服务器正式脚本同步约束，并继续测试 `rdot=[-0.01, 0, +0.01]` 的临时 hypo 网格
- files_changed: `PLAN.md`, `WORKLOG.md`
- commands_run: 本地 `cat > /tmp/rr_hypos_rdot0p01.txt`, `scp -P 20093 /tmp/rr_hypos_rdot0p01.txt smtpipeline@www.xinglong-naoc.cn:/tmp/rr_hypos_rdot0p01.txt`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_hypo_rdot0p01 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 300 --max-v-kms 30 --min-init-earth-au 0.02 --hypos /tmp/rr_hypos_rdot0p01.txt`
- key_findings:
  - 明确固定后续服务器工作流：正式路径只放已入仓并提交的版本；试验改动一律走 `/tmp` 副本或 `--hypos` 临时文件，不再直接热改正式脚本
  - 每次正式基线重跑前都要先比 SHA；服务器热修若有效，必须先回写仓库并提交后才能升格为正式脚本
  - `rdot=[-0.01, 0, +0.01]` 在 `max-v-kms=30` 下并未被完全压死；所有 `r` 壳层都还能产生 `n_prvs>0`
  - 但该网格的最终结果仍明显劣于当前正式基准：`n_links=15759`、`n_member_rows=50379`、`in_rr_link=2267/2304`、`rr_given_tracklet=98.39%`
  - 相比正式基准 `8697 / 27204 / 2259/2304 / hits-only median=4 / p90=8`，这轮只多命中 `8` 个 detection，却把 hits-only 歧义度抬到 `median=7`、`p90=16`
  - 相比上一轮 `rdot=[-0.005, 0, +0.005]`，`±0.01` 的规模略小、召回略低，但 hits-only `median/p90` 仍同样停在 `7 / 16`
  - `rdot=[-0.002, 0, +0.002]` 在传播阶段几乎和 `rdot=0` 一样“全活”，最终结果为：`n_links=14295`、`n_member_rows=50353`、`in_rr_link=2269/2304`、`rr_given_tracklet=98.48%`
  - 相比正式基准，`±0.002` 同样只多命中 `10` 个 detection，但 hits-only 歧义度仍升到 `median=7`、`p90=15`
  - 在当前已试的非零 `rdot` 网格里，`±0.002` 的 `n_links` 最低，但 `n_member_rows` 仍接近 `±0.005 / ±0.01`，整体仍明显劣于正式基准
- validation:
  - 临时 hypo 文件 `/tmp/rr_hypos_rdot0p01.txt` 已上传服务器
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_hypo_rdot0p01/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_hypo_rdot0p01.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_hypo_rdot0p01.{fits,json}`
  - 临时 hypo 文件 `/tmp/rr_hypos_rdot0p002.txt` 已上传服务器
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_hypo_rdot0p002/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_hypo_rdot0p002.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_hypo_rdot0p002.{fits,json}`
- remaining_issues:
  - 非零 `rdot` 网格在当前 `max-v-kms=30` 下会明显抬高 linkage 规模和歧义，但召回增益有限；是否继续缩小到更小的 `rdot` 仍待判断
- next_step:
  - 若继续调 `hypo`，优先尝试比 `±0.01` 和 `±0.005` 更小的 `rdot`，否则保持当前正式网格不变

- task: 清空 `20260220` 历史 RR 调参产物，并用固定参数重建唯一单夜基线
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git status --short --branch`, `git branch --show-current`, `git fetch --all --prune`, `git rev-list --left-right --count origin/main...HEAD`, `sed -n '1,220p' WORKLOG.md`, `sed -n '1,220p' PLAN.md`, `shasum -a 256 heliolincrr/run_rr_from_tracklets.py heliolincrr/rr_link_stats.py heliolincrr/compare_with_known_asteroids.py`, `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py heliolincrr/rr_link_stats.py heliolincrr/compare_with_known_asteroids.py`; 服务器 `find /pipeline/xiaoyunao/data/heliolincrr/20260220 -maxdepth 1 \\( -type d -name "rr_links*" -o -type f -path "/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_*" -o -type f -path "/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison*" \\) | sort`, `shasum -a 256 /pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py /pipeline/xiaoyunao/heliolincrr/rr_link_stats.py /pipeline/xiaoyunao/heliolincrr/compare_with_known_asteroids.py`, `scp heliolincrr/run_rr_from_tracklets.py smtpipeline@www.xinglong-naoc.cn:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links*`, `rm -f /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_* /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison*`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 300 --max-v-kms 30 --min-init-earth-au 0.02`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python rr_link_stats.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`, `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`
- key_findings:
  - 服务器上的 `run_rr_from_tracklets.py` 与仓库不一致，重建基线前已先同步到仓库当前版本；`rr_link_stats.py` 和 `compare_with_known_asteroids.py` 原本已一致
  - 已删除 `20260220` 下所有旧 `rr_links*` 目录和对应 RR 分析产物，避免后续比较继续混入旧实验结果
  - 以固定参数 `ref-dt-days=0.05, tol=0.03, k-neighbors-cap=300, max-v-kms=30, min-init-earth-au=0.02` 重跑后，新唯一基线为：`n_links=8697`、`n_member_rows=27204`、`in_rr_link=2259/2304`、`rr_given_tracklet=98.05%`
  - hits-only 歧义度为：`median=4`、`p90=8`、`max=16`
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.{fits,summary.json}`
- remaining_issues:
  - 当前单夜 RR 参数已固定；后续若继续推进，应直接转入轨道拟合衔接或补充更细的诊断，而不是继续扫描这组参数
- next_step:
  - 以新的 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links` 结果作为唯一 RR 单夜基准，继续后续轨道拟合验证

- task: 统一 `min-init-earth-au` 默认值为 `0.01`，并确认 `0.02` 不改变当前单夜 RR 基线
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '584,604p' heliolincrr/run_rr_from_tracklets.py`, `git branch --show-current`, `git status --short`; 服务器 `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_mininit0p02 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 300 --max-v-kms 30 --min-init-earth-au 0.02`, `rr_link_stats.py 20260220 --rr-subdir rr_links_mininit0p02 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_mininit0p02.json`, `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_mininit0p02 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_mininit0p02.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_mininit0p02.json`
- key_findings:
  - 当前单夜正式流程一直使用 `RR_NIGHT_MININIT=0.01`；此前只有 RR 主程序 CLI 默认还停在 `0.02`
  - `min-init-earth-au=0.02` 相比当前 `0.01` 基线，在 `20260220` 上 `n_prvs`、`n_links`、`n_member_rows`、`in_rr_link`、`rr_given_tracklet`、hits-only `median/p90` 全部完全一致
  - 因此目前将 CLI 默认值统一固定为 `0.01`
- validation:
  - `min-init-earth-au=0.02` 结果与当前 `0.01` 默认基线完全一致
- remaining_issues:
  - 还没有找到 `min-init-earth-au` 真正开始产生影响的阈值
- next_step:
  - 若继续扫描 `min-init-earth-au`，直接跳到更大的测试点

- task: 将单夜 RR 默认 `max-v-kms` 固定为 `30`，并把该结果切为新的 `20260220` 默认基线
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `sed -n '560,620p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '40,80p' heliolincrr/run_single_night.sh`, `rg -n "max-v-kms|RR_NIGHT_MAXV|Current objective|Next recommended steps|heliolincrr RR 默认参数更新" CHANGELOG.md PLAN.md WORKLOG.md heliolincrr/run_rr_from_tracklets.py heliolincrr/run_single_night.sh`
- key_findings:
  - 在已固定 `ref-dt-days=0.05, tol=0.03, k-neighbors-cap=300` 后，`max-v-kms=30` 是当前最优候选
  - 相比旧默认 `200`，`30` 将 `n_links` 从 `12274` 压到 `8697`，`n_member_rows` 从 `39806` 压到 `27204`
  - 同时 `in_rr_link` 从 `2247` 提到 `2259`，`rr_given_tracklet` 从 `97.53%` 提到 `98.05%`
  - `35` 虽然也优于 `200`，但不如 `30`；`40` 明显放回过多候选，`20` 则过度损伤召回
- validation:
  - 本步先完成本地代码和文档更新；服务器基线重跑与同步放在下一步执行
- remaining_issues:
  - 服务器默认 `rr_links` 目录还需要改写为 `max-v-kms=30` 基线
  - 下一轮参数扫描尚未开始，`min-init-earth-au` 还没有基于新默认值做任何实验
- next_step:
  - 同步 `run_rr_from_tracklets.py` / `run_single_night.sh` 到服务器，并用 `max-v-kms=30` 重写 `rr_links` 默认基线
  - 然后开始扫描 `min-init-earth-au`

- task: 清理 `20260220` 历史 RR 调参产物并重跑当前默认单夜基线，准备开始扫描 `max-v-kms`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "max-v-kms|RR_NIGHT_MAXV|RR_W15_MAXV|ap.add_argument\\(\\\"--max-v-kms\\\"|propagate_all\\(" heliolincrr/run_rr_from_tracklets.py heliolincrr/run_single_night.sh`, `sed -n '1,140p' heliolincrr/run_single_night.sh`, `sed -n '120,320p' heliolincrr/run_rr_from_tracklets.py`, `shasum -a 256 heliolincrr/run_rr_from_tracklets.py heliolincrr/rr_link_stats.py heliolincrr/compare_with_known_asteroids.py`; 服务器 `find /pipeline/xiaoyunao/data/heliolincrr/20260220 -maxdepth 1 -type d -name "rr_links*"`, `scp heliolincrr/run_rr_from_tracklets.py ...:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`, `rm -rf /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links*`, `rm -f /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_* /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison*`, `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 300 --max-v-kms 200 --min-init-earth-au 0.01`, `rr_link_stats.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`, `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_summary.json`
- key_findings:
  - 当前单夜 RR 默认值已再次确认：`ref-dt-days=0.05`、`tol=0.03`、`k-neighbors-cap=300`、`max-v-kms=200`
  - `max-v-kms` 位于传播阶段，作用是丢弃 Lambert 解末端速度 `>= max_v_kms` 的候选；它会先改传播保留下来的 `n_prvs`，再间接影响后续聚类规模与召回/歧义
  - 服务器 `run_rr_from_tracklets.py` 与仓库版本原先不一致，已先同步仓库现版后再重跑，避免基线混入不同程序版本
  - 已删除 `20260220` 旧的 `rr_links_refdt*`、`rr_links_tol*`、`rr_links_tol0p03_kcap*` 以及对应 `analysis` 摘要文件，只保留新生成的 `rr_links` 基线
  - 新的干净默认基线结果为：`n_links=12274`、`n_member_rows=39806`、`in_rr_link=2247/2304`、`rr_given_tracklet=97.53%`、命中 RR 的 `n_rr_links` 中位数 `4`、`p90=9`
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.{fits,summary.json}`
- remaining_issues:
  - 还未开始 `max-v-kms` 参数扫描，不清楚比 `200` 更紧或更松的速度上限会如何改变召回与歧义
  - 轨道拟合阶段还未接上，当前仍只能用 RR 覆盖率与歧义度做代理指标
- next_step:
  - 以新的 `rr_links` 干净基线为参照，继续扫描 `max-v-kms`

- task: 确认 `known_asteroid` 重复上报问题已定位并将主线切回 `heliolincrr` RR link 调参
- files_changed: `PLAN.md`, `WORKLOG.md`
- commands_run: 本地 `git status --short --branch`, `git fetch --all --prune`, `git rev-list --left-right --count origin/main...HEAD`, `git log --oneline --decorate --graph -n 15 --all`, `sed -n '1,220p' {WORKLOG.md,PLAN.md,README.md,CHANGELOG.md}`, `sed -n '1,220p' heliolincrr/README.md`, `rg -n "tol|k-neighbors-cap|ref-dt|RR_NIGHT|cluster_one|rr_summary|argparse" heliolincrr`, `git log --oneline --decorate -n 10 -- heliolincrr`, `sed -n '300,760p' heliolincrr/run_rr_from_tracklets.py`, `sed -n '1,240p' heliolincrr/rr_link_stats.py`, `sed -n '1,260p' heliolincrr/compare_with_known_asteroids.py`, `sed -n '230,380p' heliolincrr/run_single_night.sh`
- key_findings:
  - `known_asteroid` 重复上报问题已确认找到根因并补上 manifest 源头修复与提交前去重保护，当前可退出主线优先级
  - `heliolincrr` 当前仓库默认 RR 单夜参数仍是 `ref-dt-days=0.05`、`tol=0.03`、`k-neighbors-cap=300`
  - RR 主程序、单夜脚本和统计脚本都已具备继续扫参所需的 summary/coverage 输出
  - 下一轮调参应继续沿用独立输出目录，避免把默认 `rr_links` 基线再次混杂覆盖
- validation:
  - `git fetch --all --prune` 后确认本地 `main` 与 `origin/main` 一致，ahead/behind=`0/0`
  - 本次只做上下文恢复与文档切换，未运行新的 RR 计算
- remaining_issues:
  - 服务器实际运行的 RR 脚本版本仍需在下一轮实验前再次确认
  - 还未开始新的参数扫描，也还未进入 orbit-confirm 阶段验证
- next_step:
  - 先在服务器确认 RR 运行脚本与仓库版本一致，再继续 `20260220` 的 RR 参数扫描

## 2026-04-09

- task: 排查 `known_asteroid` 向 MPC 重复上报的问题，并补提交前历史去重保护
- files_changed: `known_asteroid/build_file_manifest.py`, `known_asteroid/submit_pipeline_slurm.sh`, `known_asteroid/export_ades.py`, `known_asteroid/slurm_merge_submit.sh`, `known_asteroid/audit_duplicate_causes.py`, `known_asteroid/README.md`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "submit|MPC|duplicate|dedup|match|merge|mpc" known_asteroid`, `sed -n '1,220p' known_asteroid/{README.md,merge_night_parts.py,slurm_merge_submit.sh,run_daily.sh,update_all_matched_history.py}`, `sed -n '1,520p' known_asteroid/export_ades.py`, `sed -n '220,380p' known_asteroid/match_single_night.py`, `python3 -m py_compile known_asteroid/export_ades.py`, `bash -n known_asteroid/slurm_merge_submit.sh`; 服务器 `ls -1dt /processed1/20* | head`, `stat -c "%y %n" /processed1/*/L4/*_mpc_reply.txt`, 扫描 `/processed1/20*/L4/*_matched_asteroids_ades.psv` 的跨文件 `(object, obsTime)` 重复键，读取 `20251225/20251226` manifest / matched FITS / L2 FITS header`
- key_findings:
  - 最近提交 `20260331`、`20260401`、`20260403` 到 `20260407` 的单个 ADES 文件内部没有 `(object, obsTime)` 重复，且这些最近提交之间也未发现跨文件重复
  - 历史提交存在明确的跨夜次重复上报：全量扫描 `102` 个 ADES 文件发现 `2082` 个重复键；最典型的是 `20251225` 与 `20251226`
  - 对于重复键，`20251225` 与 `20251226` 的 ADES 行具有相同 `object + obsTime`，但 RA/Dec/mag 有细小差别，形态与 MPC 邮件一致
  - 重复键在两夜的 `matched_asteroids.fits` 中都能追到同名 `source_file`，例如 `OBJ_MP_0169_0250_cat.fits.gz` 与 `OBJ_MP_0042_0245_cat.fits.gz`
  - 这些同名 L2 文件在两夜目录里的 `DATE-OBS` 完全一致，说明同一 UTC 观测被同时落进了相邻夜次目录；问题根源在上游夜目录重叠，而原导出流程没有“已提交历史去重”保护
  - `2025-12-25T17:24:07Z`、`2025-12-25T17:30:31Z`、`2025-12-25T20:56:05Z` 这类重复文件对应本地时间分别是 `2025-12-26 01:24`、`01:30`、`04:56`，按 observing-night 约定都应归到 `20251225`
  - 已新增 `build_file_manifest.py` 并接入 `submit_pipeline_slurm.sh`；新规则按 `Asia/Shanghai` 本地时间与 `12:00` 换夜重建 manifest
  - 在服务器 dry-run 中，`20251225` 新 manifest 仍保留全部 `328` 个文件；`20251226` 则从 `627` 个文件中剔除 `166` 个 `wrong_night` 文件，而且这 `166` 个恰好就是原先与 `20251225` 重叠的全部文件
  - 另外仍保留了 `export_ades.py` 的两层保险：先对当前导出批次按 `(object, obsTime)` 去重，再对照历史 `*_matched_asteroids_ades.psv` 过滤已提交观测；`slurm_merge_submit.sh` 默认启用该保护
- validation:
  - 本地 `python3 -m py_compile known_asteroid/export_ades.py` 通过
  - 本地 `python3 -m py_compile known_asteroid/build_file_manifest.py` 通过
  - 本地 `python3 -m py_compile known_asteroid/audit_duplicate_causes.py` 通过
  - 本地 `bash -n known_asteroid/submit_pipeline_slurm.sh` 通过
  - 本地 `bash -n known_asteroid/slurm_merge_submit.sh` 通过
  - 服务器只读检查确认：`20251225` / `20251226` 存在跨文件重复；`20260331` 到 `20260407` 未发现跨文件重复
  - 服务器 dry-run 确认：`build_file_manifest.py` 对 `20251226` 会剔除 `166` 个不属于该夜次的文件，且剔除集合与 `20251225`/`20251226` 的原 manifest 重叠集合完全一致
- remaining_issues:
  - 服务器已同步 manifest 源头修复，但还未用修复后的正式流程对历史夜次完整 rerun 一遍
  - 上游 `/processed1/YYYYMMDD/L2` 为什么会在相邻夜次保留同一 UTC 观测，仍需进一步追到产出这些目录的流程
- next_step:
  - 用修复后的正式流程对 `20251226` 这类历史夜次做不提交 rerun，确认不会再把前一夜文件匹配进来
  - 继续追查上游夜目录切分规则，避免同一曝光继续同时进入相邻夜次
- task: 将 `k-neighbors-cap` 默认值固定为 `300`
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `CHANGELOG.md`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`, `bash -n heliolincrr/run_single_night.sh`; 服务器 `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_tol0p03_kcap300 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 300 --max-v-kms 200 --min-init-earth-au 0.01`; 服务器 `rr_link_stats.py 20260220 --rr-subdir rr_links_tol0p03_kcap300 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_tol0p03_kcap300.json`; 服务器 `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_tol0p03_kcap300 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_tol0p03_kcap300.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_tol0p03_kcap300.json`
- key_findings:
  - 在 `tol=0.03` 下，`kcap=300` 相对 `kcap=200` 将 `n_links` 从 `12064` 提到 `12274`，`n_member_rows` 从 `35790` 提到 `39806`
  - 已知检测进入 RR 的覆盖率从 `2219/2304=96.31%` 提高到 `2247/2304=97.53%`
  - hits-only 歧义度的 `median` 保持 `4` 不变，但 `p90` 从 `8` 升到 `9`
  - 对当前“优先保召回，把噪声留给下一步轨道拟合”的目标，`kcap=300` 比 `200` 更符合方向，因此将其固定为默认值
- validation:
  - 本地 `py_compile` 通过
  - 本地 `bash -n` 通过
- remaining_issues:
  - 更高的 `kcap` 继续增加候选规模，后续需要在轨道拟合阶段实际验证能否把这些额外候选有效筛掉
- next_step:
  - 以后默认以 `ref-dt-days=0.05, tol=0.03, k-neighbors-cap=300` 继续后续 RR / 轨道拟合调试

- task: 将 `tol` 默认值固定为 `0.03`，并试跑 `k-neighbors-cap=100`
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py`, `bash -n heliolincrr/run_single_night.sh`; `scp heliolincrr/run_rr_from_tracklets.py ...:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`; `scp heliolincrr/run_single_night.sh ...:/pipeline/xiaoyunao/heliolincrr/run_single_night.sh`; 服务器 `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_tol0p03_kcap100 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.03 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 100 --max-v-kms 200 --min-init-earth-au 0.01`; 服务器 `rr_link_stats.py 20260220 --rr-subdir rr_links_tol0p03_kcap100 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_tol0p03_kcap100.json`; 服务器 `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_tol0p03_kcap100 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_tol0p03_kcap100.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_tol0p03_kcap100.json`
- key_findings:
  - 本地 CLI 默认 `tol` 已改为 `0.03`，单夜脚本默认 `RR_NIGHT_TOL` 也已改为 `0.03`，并同步到服务器
  - `k-neighbors-cap` 控制每条 tracklet 在 KDTree 中最多取多少个最近邻进入“距离小于 `tol` 的候选边”检查；减小它主要会砍候选边规模，而不是改几何阈值
  - 以 `tol=0.03, kcap=200` 为基线时，结果为：`n_links=12064`、`n_member_rows=35790`、`in_rr_link=2219`、`rr_given_tracklet=96.31%`、命中 RR 的 `median=4`、`p90=8`
  - 改成 `kcap=100` 后，结果变为：`n_links=10147`、`n_member_rows=27062`、`in_rr_link=1939`、`rr_given_tracklet=84.16%`、命中 RR 的 `median=3`、`p90=7`
  - 相对 `kcap=200`，`kcap=100` 虽然减少了 `1917` 条 linkage 和 `8728` 条 member rows，也把 hits-only 歧义度压低了 `median -1 / p90 -1`，但已知检测命中 RR 少了 `280` 个，召回损失太大
- validation:
  - 本地 `py_compile` 通过
  - 本地 `bash -n` 通过
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_tol0p03_kcap100/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_tol0p03_kcap100.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_tol0p03_kcap100.{fits,json}`
- remaining_issues:
  - `kcap=100` 对当前“优先高召回”目标来说太激进
- next_step:
  - 继续保留 `tol=0.03`
  - 若继续扫 `k-neighbors-cap`，应试比 `100` 更温和的值，例如 `150`

- task: 将服务器 RR 主程序恢复到 `422a2dd`，删除临时脚本，并试跑 `ref-dt-days=0.03`
- files_changed: `WORKLOG.md`
- commands_run: `scp heliolincrr/run_rr_from_tracklets.py ...:/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`; 服务器 `rm -f /tmp/run_rr_from_tracklets_422a2dd.py`; 服务器 `shasum -a 256 /pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`; 服务器 `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p03 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.03 --tol 0.02 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 200 --max-v-kms 200 --min-init-earth-au 0.01`; 服务器 `rr_link_stats.py 20260220 --rr-subdir rr_links_refdt0p03 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p03.json`; 服务器 `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_refdt0p03 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p03.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p03.json`
- key_findings:
  - 服务器正式脚本已恢复为 `422a2dd`，校验和重新回到 `14b376ea624fc7f796146af5fafa2ae6b817b4f4d648c10da3f543667c8dc926`
  - `/tmp/run_rr_from_tracklets_422a2dd.py` 已删除
  - `ref-dt-days=0.03` 与干净 `0.05` 基线相比非常接近，但没有改进：`n_links=8437`、`n_member_rows=22685`、`in_rr_link=2081`、`rr_given_tracklet=2081/2304=90.32%`、命中 RR 的 `n_rr_links` 中位数 `3`、`p90=6`
  - 相对 `0.05` 基线 `8393 / 22436 / 2082 / 90.36% / median=3 / p90=6`，`0.03` 多了 `44` 条 linkage、`249` 条 member rows，但少了 `1` 个已知 detection 命中 RR，歧义度没有改善
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p03/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p03.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p03.{fits,json}`
- remaining_issues:
  - `ref-dt-days` 往 `0.03` 收紧没有带来更低歧义，继续在这个维度细扫的收益看起来不高
- next_step:
  - 保持 `ref-dt-days=0.05` 作为正式基线，优先改扫 `tol` 或 `k-neighbors-cap`

- task: 核对 RR 脚本版本并用确认过的 `422a2dd` 版本重跑 `ref-dt-days=0.05`
- files_changed: `WORKLOG.md`
- commands_run: 本地 `git log --oneline -- heliolincrr/run_rr_from_tracklets.py`, `git diff --stat -- heliolincrr/run_rr_from_tracklets.py`, `shasum -a 256 heliolincrr/run_rr_from_tracklets.py`, `git show 422a2dd:heliolincrr/run_rr_from_tracklets.py | shasum -a 256`; 服务器 `shasum -a 256 /pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py`; `scp heliolincrr/run_rr_from_tracklets.py ...:/tmp/run_rr_from_tracklets_422a2dd.py`; 服务器 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python /tmp/run_rr_from_tracklets_422a2dd.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p05_rerun --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.02 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 200 --max-v-kms 200 --min-init-earth-au 0.01`; 服务器 `rr_link_stats.py 20260220 --rr-subdir rr_links_refdt0p05_rerun --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p05_rerun.json`; 服务器 `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_refdt0p05_rerun --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p05_rerun.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p05_rerun.json`
- key_findings:
  - 本地 `heliolincrr/run_rr_from_tracklets.py` 当前无未提交修改，且 SHA256 与 `422a2dd` 中的文件完全一致
  - 服务器正式脚本 `/pipeline/xiaoyunao/heliolincrr/run_rr_from_tracklets.py` 的 SHA256 与本地不同，证明服务器上的程序后来又被改过
  - 为避免覆盖正式脚本，本轮把本地确认过的 `422a2dd` 版本上传到 `/tmp/run_rr_from_tracklets_422a2dd.py` 后单独重跑
  - 用这个确认版本重跑 `ref-dt-days=0.05` 后，完整复现稳定基线：`n_links=8393`、`n_member_rows=22436`、`in_rr_link=2082`、`rr_given_tracklet=2082/2304=90.36%`、命中 RR 的 `n_rr_links` 中位数 `3`、`p90=6`
  - 因此前面看到的 `8342 / 2057 / p90=6` 确实不是 `422a2dd` 稳定版，而是服务器正式脚本被后续修改后的另一版结果
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p05_rerun/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p05_rerun.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p05_rerun.{fits,json}`
- remaining_issues:
  - 服务器正式脚本与仓库 `422a2dd` 稳定版不一致；后续扫参前需要先决定是否把服务器正式脚本回退/同步到稳定版，避免再混入不同程序版本的结果
- next_step:
  - 后续扫参统一基于这次 `rr_links_refdt0p05_rerun` 的干净 `422a2dd` 基线继续比较

- task: 扫描 `ref-dt-days`，将单夜 RR 参数从 `0.05` 提到 `0.1`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "ref-dt-days|20260220|run_rr_from_tracklets|rr_link_stats|compare_with_known_asteroids" heliolincrr WORKLOG.md PLAN.md`; 服务器 `run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p1 --cores 16 --ref-epoch-mode mid --ref-dt-days 0.1 --tol 0.02 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 200 --max-v-kms 200 --min-init-earth-au 0.01`; 服务器 `rr_link_stats.py 20260220 --rr-subdir rr_links_refdt0p1 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p1.json`; 服务器 `compare_with_known_asteroids.py 20260220 --rr-subdir rr_links_refdt0p1 --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p1.fits --summary-out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p1.json`
- key_findings:
  - `ref-dt-days=0.1` 的传播和聚类阶段很快结束，但 `cluster done` 后仍持续高 CPU 跑了数分钟，说明后处理成本明显上升
  - 新结果为：`n_links=29554`、`n_member_rows=107534`、`rr_given_tracklet=2287/2304=99.26%`、命中 RR 的 `n_rr_links` 中位数 `5`、`p90=48`
  - 这基本回到了早先“高召回但高歧义”的状态，明显差于当前低歧义方向
  - 服务器当前默认 `rr_links` 目录里的 `20260220_rr_link_stats.json` 显示的是 `n_links=8342`、`rr_given_tracklet=2057/2304=89.28%`、`p90=6`，与工作日志里记录的 `422a2dd` 稳定基线 `8393 / 2082 / p90=6` 不一致；说明默认输出目录后来被一次实验结果覆盖了
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links_refdt0p1/{links_tracklets.fits,linkage_members.fits,rr_summary.json}`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats_refdt0p1.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison_refdt0p1.{fits,json}`
- remaining_issues:
  - 需要先确定后续扫参是统一以当前服务器 `rr_links` 的 `8342` 基线为参照，还是先重新生成一次真正的 `422a2dd` 稳定版 `8393` 基线
- next_step:
  - 先保留 `ref-dt-days=0.05`，不要切到 `0.1`
  - 继续扫更可能压歧义的参数，例如 `tol` 或 `k-neighbors-cap`

## 2026-04-08

- task: 试探性优化 RR 聚类策略后决定回退到 `422a2dd` 稳定版并转入参数扫描
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器多轮重跑 `run_rr_from_tracklets.py 20260220 ...`; 尝试 `mutual-neighbor + union-find`; 尝试 `compactness gate + union-find`; 尝试 `candidate generation + scoring/pruning`; 服务器 `rr_link_stats.py 20260220 ...`; 本地/服务器最终 `git checkout 422a2dd -- heliolincrr/run_rr_from_tracklets.py` 与 `scp ...:/pipeline/xiaoyunao/heliolincrr/`
- key_findings:
  - `mutual-neighbor + union-find` 结果为：`n_links=8334`、`rr_given_tracklet=2058/2304=89.32%`、`p90=6`，比 `8393` 基线更差
  - `compactness gate + union-find` 结果为：`n_links=8342`、`rr_given_tracklet=2057/2304=89.28%`、`p90=6`，同样没有把召回拉回去
  - 说明只要维持“强互斥 partition”思路，召回损失问题就很难靠小修补解决
  - 尝试把 pruning 放到 `cluster_all()` 后做全局筛重，思想上不与后续轨道拟合冲突，但当前朴素实现运行时间明显超出可接受范围，不能作为现阶段可用方案
  - 因此本轮算法优化先暂停，回退到已验证的 `422a2dd` 稳定版，即单夜 `20260220` 结果为：`n_links=8393`、`rr_given_tracklet=2082/2304=90.36%`、`p90=6`
- validation:
  - 本地和服务器的 `run_rr_from_tracklets.py` 已恢复到 `422a2dd`
  - 当前仓库工作树干净，服务器 RR 主脚本与仓库一致
- remaining_issues:
  - 若后续还要继续做算法层优化，需要重新设计更高效的 candidate / prune 架构，而不是继续在当前 `cluster_one()` 上打补丁
- next_step:
  - 先基于 `422a2dd` 稳定版进入 RR 参数扫描，优先扫 `tol`、`k-neighbors-cap`、`ref-dt-days`

- task: 用更新后的 `cluster_one()` 逻辑重跑 `20260220` 单夜 RR 基线
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器 `scp run_rr_from_tracklets.py compare_with_known_asteroids.py rr_link_stats.py ...:/pipeline/xiaoyunao/heliolincrr/`, 服务器 `python run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.02 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 200 --max-v-kms 200 --min-init-earth-au 0.01`, 服务器 `python rr_link_stats.py 20260220 ...`, 服务器 `python compare_with_known_asteroids.py 20260220 ...`
- key_findings:
  - 新 `cluster_one()` 逻辑下，单夜 RR linkage 数从 `29643` 降到 `8393`
  - linkage member rows 从 `108288` 降到 `22436`
  - 已知检测进入 RR 的覆盖率从 `2287 / 2304 = 99.26%` 降到 `2082 / 2304 = 90.36%`
  - 但 RR 歧义度显著下降：命中 RR 的 detection 上，`n_rr_links` 的中位数从 `4` 降到 `3`，`p90` 从 `49` 降到 `6`
  - 新增的 `rr_summary.json` 已正常写出
  - 修正后的 `compare_with_known_asteroids.py` 已成功写出 FITS 和 JSON summary；目前只剩 harmless 的 HIERARCH warning
- validation:
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/rr_summary.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_link_stats.json`
  - 服务器成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_rr_known_asteroid_comparison.{fits,json}`
- remaining_issues:
  - 新逻辑明显降低歧义，但召回也有可见下降，后续还需要在“更干净”和“更高覆盖”之间继续找平衡
- next_step:
  - 先围绕 `tol`、`k-neighbors-cap`、`ref-dt-days` 扫参，看能否在保持低歧义的同时把已知覆盖率往回拉

- task: 重构 RR 聚类与统计输出，准备下一轮 `rr link` 调参
- files_changed: `heliolincrr/run_rr_from_tracklets.py`, `heliolincrr/run_single_night.sh`, `heliolincrr/compare_with_known_asteroids.py`, `heliolincrr/rr_link_stats.py`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/run_rr_from_tracklets.py heliolincrr/compare_with_known_asteroids.py heliolincrr/rr_link_stats.py`, `rg -n "cache-prop|RR_CACHE_FLAG|prop_cache" heliolincrr`, 本地合成用例尝试 `python3 - <<PY ... cluster_one() ... PY`
- key_findings:
  - 重新确认后，`min-init-earth-au` 当前逻辑筛的是地距，参数名本身是对的；真正容易误解的是函数名 `geod2heliod()`
  - `cluster_one()` 已从按 KDTree 返回顺序的局部贪心，改为按距离排序后的确定性全局合并
  - RR 参数现在增加了入口校验：`cores`、`tol`、`ref-dt-days`、`k-neighbors-cap`、`min-len-obs`、`min-nights` 等都会先检查
  - `--cache-prop` 与相关代码路径已全部移除
  - RR 主程序现在会额外写 `rr_summary.json`
  - 新增 `rr_link_stats.py`，可直接汇总 RR 输出和已知小行星覆盖率/歧义度
  - `compare_with_known_asteroids.py` 已改为只在 FITS header 放短文件名，并额外输出 JSON summary，避免原先长 metadata 写 FITS 失败
- validation:
  - 本地 `py_compile` 通过
  - `cache-prop` 相关字符串已清空
  - 本地合成用例未实际运行成功，因为本机当前 Python 缺少 `poliastro`
- remaining_issues:
  - 还需要继续通过参数扫描评估新逻辑下的最优折中点
- next_step:
  - 基于新逻辑的 RR 基线开始扫 `tol`、`k-neighbors-cap`、`ref-dt-days`

- task: 基于新的 `20260220` tracklet 基线首次运行单夜 `rr link`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器 `python run_rr_from_tracklets.py --infile /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj/tracklets_20260220_ALL.fits --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links --cores 16 --ref-epoch-mode mid --ref-dt-days 0.05 --tol 0.02 --min-len-obs 3 --min-nights 1 --k-neighbors-cap 200 --max-v-kms 200 --min-init-earth-au 0.01`, 服务器只读统计 `links_tracklets.fits` / `linkage_members.fits`，服务器只读统计已知小行星在 RR 中的覆盖率
- key_findings:
  - 当前单夜 RR 默认参数下，`20260220` 生成 `29643` 条 linkage，成员行数 `108288`
  - `n_tracklets` 分布为：`2:7210`、`3:8553`、`4:6878`、`5:3460`、`6:1958`、`7:1112`、`8:388`、`9:79`、`10:5`
  - linkage 的 `n_tracklets` 中位数为 `3`，最大为 `10`
  - 当前是单夜 RR，因此全部 linkage 的 `n_nights=1`
  - 已知小行星检测中：`3307` 个 L4 matched detections 里，`3030` 个 survives mask，`2304` 个进入 tracklet，`2287` 个进入至少一个 RR linkage
  - 对已经进入 tracklet 的已知检测，进入 RR 的覆盖率约 `99.26%`
  - 但已知检测的 RR 歧义度不低：命中 RR 的 detection 上，`n_rr_links` 中位数 `4`，`p90=49`
  - `compare_with_known_asteroids.py` 当前直接写 FITS 会因 `tracklets_path` metadata 太长而失败，这暴露了一个独立的输出问题，但不影响本次 RR 基线结果
- validation:
  - 服务器 RR 成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/links_tracklets.fits`
  - 服务器 RR 成功写出 `/pipeline/xiaoyunao/data/heliolincrr/20260220/rr_links/linkage_members.fits`
- remaining_issues:
  - 还未开始扫描 `ref-dt`、`tol`、`k-neighbors-cap` 等 RR 参数
  - 需要定义 RR 阶段的评估指标，避免只盯 `n_links`
- next_step:
  - 以这次 RR 基线为起点，先做 `tol` / `k-neighbors-cap` / `ref-dt-days` 的单维扫描

- task: 清空服务器 `20260220` 产物并用当前默认值重跑 `mask_gaia + make_tracklet`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "vmin|vmax|dmag|max|r-static|min-repeat|skip-common-area" heliolincrr/run_single_night.sh heliolincrr/make_tracklet_linreproj.py CHANGELOG.md PLAN.md`; 服务器 `find /pipeline/xiaoyunao/data/heliolincrr/20260220 -mindepth 1 -maxdepth 1 -exec rm -rf {} +`, `python mask_gaia.py 20260220 ...`, `python make_tracklet_linreproj.py 20260220 ... --vmin 3.0 --vmax 63.0 --dmag-max 1.0 --r-static 2.0 --min-repeat 2 --skip-common-area`, `python merge_tracklets_night.py 20260220 ...`, `python tracklet_completeness_purity.py 20260220 ...`
- key_findings:
  - 当前正式默认参数已落在代码和单夜脚本中：`vmin=3.0`、`vmax=63.0`、`dmag-max=1.0`、`r-static=2.0`、`min-repeat=2`、默认 `--skip-common-area`
  - 服务器 `/pipeline/xiaoyunao/data/heliolincrr/20260220` 已清空并从零重跑 `mask_gaia`
  - `mask_gaia` 重跑后产出 `462` 个 masked L2 catalog
  - `make_tracklet` 重跑并 merge 后得到 `139` 个 group 文件、`10555` 条 nightly tracklet
  - 以新默认值重跑得到的统计与此前调参记录一致：`purity_both_known_same_object_fraction=0.13254`，`completeness_object_fraction=0.87391`
- validation:
  - 服务器重跑成功，统计文件已写入 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_tracklet_only_edgeiso_vmax63_vmin3p0_summary.json`
- remaining_issues:
  - 下一步还未开始新的 `rr link` 参数优化
- next_step:
  - 以这次 clean rerun 的 `mask_gaia` / `tracklets_linreproj` / summary 作为 `rr link` 调参输入基线

- task: 将 `survey` 和 `known_asteroid` 的自动任务统一调整到上午 `09:00`
- files_changed: `survey/README.md`, `survey/cron.example`, `known_asteroid/README.md`, `known_asteroid/cron.example`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `rg -n "16:00|0 16|09:00|0 9|cron" README.md known_asteroid survey WORKLOG.md PLAN.md`; 服务器待执行 `crontab -l`, `crontab <newfile>`
- key_findings:
  - 当前仓库内 `survey` 和 `known_asteroid` 的 cron 文档默认仍写成 `16:00`
  - 需要同步修改服务器真实 `crontab`，否则仓库文档和服务器行为会再次分叉
- validation:
  - 本地文档与 cron 示例已更新为 `09:00`
- remaining_issues:
  - 还需要把服务器真实 `crontab` 改到 `09:00` 并推送 git
- next_step:
  - 更新服务器 `survey` / `known_asteroid` crontab
  - 提交并推送本地修改

- task: 恢复 `known_asteroid` finalize 后自动出图链路并补跑 `20260407`
- files_changed: `known_asteroid/slurm_merge_submit.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `git show 119b94b5afb0037839ffa1a1e326b49d58c5aaa5:known_asteroid_server/slurm_{match_one_file,merge_submit}.sh`, `git show --patch 3bd9bef -- known_asteroid/slurm_match_one_file.sh known_asteroid/slurm_merge_submit.sh`, `bash -n known_asteroid/slurm_merge_submit.sh known_asteroid/slurm_match_one_file.sh known_asteroid/run_visual_daily.sh`; 服务器 `crontab -l`, `tail /pipeline/xiaoyunao/known_asteroid/runtime/logs/cron.log`, `stat /pipeline/xiaoyunao/known_asteroid/slurm_merge_submit.sh /pipeline/xiaoyunao/known_asteroid/run_visual_daily.sh`, `scp known_asteroid/slurm_merge_submit.sh ...:/pipeline/xiaoyunao/known_asteroid/slurm_merge_submit.sh`, `TARGET_NIGHT=20260407 /pipeline/xiaoyunao/known_asteroid/run_visual_daily.sh`
- key_findings:
  - 服务器真实 `crontab` 只有 `run_daily.sh`，没有单独的出图 cron；自动出图本来依赖 finalize 阶段内部 hook
  - `2026-04-08 13:28` 服务器上的 `slurm_merge_submit.sh` 和 `slurm_match_one_file.sh` 被用仓库版覆盖；这次提交本意只是把 Slurm stdout/stderr 改到 `/dev/null`
  - `slurm_match_one_file.sh` 本次只有日志输出位置变化，没有逻辑变化
  - `slurm_merge_submit.sh` 本次显式 diff 也只有日志输出位置变化，但服务器之前已有“finalize 结束后调用 run_visual_daily.sh”的热修，仓库当时未包含该 hook，因此被覆盖后导致当天下午只上报不出图
  - 当前还顺手修正了另一个行为问题：`matched_asteroids.fits` 缺失时，finalize 不应 `exit 2` 误报失败，而应安静跳过 submit/visualization
- validation:
  - 本地 shell 语法检查通过
  - 服务器 `20260407` 已手动补跑历史更新和出图，生成 `plots/20260407/` 下 5 张 PNG 和 5 个 GIF
  - 服务器当前 `slurm_merge_submit.sh` 末尾已恢复 `run_visual_after_finalize`
- remaining_issues:
  - 这次恢复的是仓库版 hook；后续若服务器再热修，需先同步回仓库再覆盖服务器，避免再次丢失链路
- next_step:
  - 观察明天 `20260408` 夜次在 09:00 提交后的自动出图是否恢复正常
  - 若还需要更稳的可追踪性，可给 visualize hook 增加独立日志输出
- task: 固定 `make tracklet` 默认参数为 `vmin=3.0, vmax=63` 并清理本轮调参产物
- files_changed: `heliolincrr/make_tracklet_linreproj.py`, `heliolincrr/run_single_night.sh`, `PLAN.md`, `WORKLOG.md`, `CHANGELOG.md`
- commands_run: 服务器 `make_tracklet_linreproj.py` 多轮试跑 `vmax=60/63/65` 与 `vmin=0/1/2/3/5`，`merge_tracklets_night.py`，`tracklet_completeness_purity.py`； 服务器删除参数扫描输出目录和 summary 文件
- key_findings:
  - `vmax=63` 相比旧默认 `80`，将 purity 从 `0.08184` 提升到 `0.09893`，同时 completeness_object_fraction 仅从 `0.8772` 降到 `0.87391`
  - 在固定 `vmax=63` 时，`vmin=0.0/0.5/1.0/2.0/3.0` 的 completeness_object_fraction 都保持 `0.87391`
  - `vmin=3.0` 时结果为：tracklets=`10555`，purity=`0.13264`，completeness_object_fraction=`0.87391`
  - `vmin=5.0` 时 purity 升到 `0.14078`，但 completeness_object_fraction 降到 `0.86957`
  - 因此把 `vmin=3.0, vmax=63` 作为新的默认参数组合
- validation:
  - 本地 `python3 -m py_compile heliolincrr/make_tracklet_linreproj.py heliolincrr/known_motion_stats.py` 通过
  - 本地 `bash -n heliolincrr/run_single_night.sh` 通过
  - 服务器调参结果已核对完成
- remaining_issues:
  - 若后续还要继续提纯，需要接受 completeness 开始下降的代价
- next_step:
  - 以后以 `vmin=3.0, vmax=63` 为正式默认参数继续评估其他维度

- task: 固定 `vmin=0.5`，将 `vmax` 从 `80` 缩到 `63` 做单夜试跑
- files_changed: `WORKLOG.md`
- commands_run: 服务器 `make_tracklet_linreproj.py 20260220 --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only_edgeiso_vmax63 --vmin 0.5 --vmax 63.0 --dmag-max 1.0 --r-static 2.0 --min-repeat 2 --skip-common-area`, `merge_tracklets_night.py`, `tracklet_completeness_purity.py --tracklets .../tracklets_20260220_ALL.fits --out /pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_tracklet_only_edgeiso_vmax63_summary.json`
- key_findings:
  - 在当前 edge-shell 基线下，仅将 `vmax` 从 `80` 缩到 `63` 后，两点 tracklet 总数从 `17205` 下降到 `14151`
  - purity 提升为 `0.09893`，高于当前基线 `0.08184`
  - completeness_object_fraction 为 `0.87391`，略低于当前基线 `0.8772`
  - completeness_detection_fraction 为 `0.89582`
- validation:
  - 服务器已生成 `/pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only_edgeiso_vmax63/tracklets_20260220_ALL.fits`
  - 服务器已生成 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_tracklet_only_edgeiso_vmax63_summary.json`
- remaining_issues:
  - 还需要继续判断 `vmax=63` 的提升是否值得对应的 tracklet 数下降
- next_step:
  - 继续比较 `vmax=50`、`60`、`63`、`80`

- task: 统计已知小行星速度分布并清理 `known_asteroid` Slurm 垃圾日志
- files_changed: `heliolincrr/known_motion_stats.py`, `known_asteroid/slurm_match_one_file.sh`, `known_asteroid/slurm_merge_submit.sh`, `WORKLOG.md`, `PLAN.md`
- commands_run: 本地 `python3 -m py_compile heliolincrr/known_motion_stats.py`, `bash -n known_asteroid/slurm_match_one_file.sh known_asteroid/slurm_merge_submit.sh`; 服务器 `known_motion_stats.py 20260220`, `find /pipeline/xiaoyunao -maxdepth 1 \\( -name "ka_match*.out" -o -name "ka_match*.err" -o -name "ka_merge*.out" -o -name "ka_merge*.err" \\) -delete`
- key_findings:
  - `known_asteroid` 每夜可直接使用 `/processed1/YYYYMMDD/L4/YYYYMMDD_matched_asteroids.fits` 作为已知小行星速度统计输入
  - `20260220` 已知小行星相邻探测对的速度分布为：`p50=29.66`、`p90=37.02`、`p95=40.13`、`p99=62.91` arcsec/hr，最大值 `106.24`
  - 当前 `vmax=80` 会保留 `1699 / 1710` 个已知小行星相邻探测对，约覆盖 `99.36%`
  - 极低速端很少：`<=0.5` 只有 `1` 对，`<=1.0` 也只有 `1` 对，`<=2.0` 只有 `2` 对
  - `ka_match*.out/.err` 和 `ka_merge*.out/.err` 来自 Slurm 默认 stdout/stderr，现已改为输出到 `/dev/null`
- validation:
  - 本地语法检查和 shell 语法检查通过
  - 服务器已生成 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_known_motion_summary.{json,csv,png}`
  - 服务器 `/pipeline/xiaoyunao` 目录下现存 `ka_match*.out/.err`、`ka_merge*.out/.err` 已清空为 `0`
- remaining_issues:
  - 还未开始基于该分布的 `vmin` / `vmax` 系统扫描
- next_step:
  - 以 `20260220` 为样本，优先扫描 `vmax`，再细扫 `vmin`

- task: 重构仓库为单一服务器版本布局
- files_changed: `README.md`, `AGENTS.md`, `CHANGELOG.md`, `PLAN.md`, `WORKLOG.md`, `.gitignore`, `survey/`, `known_asteroid/`, `heliolincrr/`, `resources/known_asteroid/README.md`
- commands_run: `mv survey_server survey`, `mv known_asteroid_server known_asteroid`, `mv heliolincrr_server heliolincrr`, `rm -rf survey_local known_asteroid_local heliolincrr_local`, `python3 -m py_compile survey/*.py known_asteroid/*.py heliolincrr/*.py`, `bash -n survey/run_daily.sh known_asteroid/run_daily.sh known_asteroid/run_visual_daily.sh known_asteroid/submit_pipeline_slurm.sh known_asteroid/slurm_match_one_file.sh known_asteroid/slurm_merge_submit.sh heliolincrr/run_single_night.sh heliolincrr/run_15days_via_single_night.sh`
- key_findings:
  - 仓库已从 `*_local` / `*_server` 双目录切换为只保留服务器对齐版本
  - `survey` 的 Python 包名和 `run_daily.sh` 已天然兼容目录重命名
  - `.gitignore` 原先仍按本地资源路径忽略 `known_asteroid` 大文件，已改为按服务器布局忽略
  - `heliolincrr/run_local_single_night.sh` 属于本地调试脚本，应随本地版本一起移除
- validation:
  - 目录重命名完成，根目录 git 状态可正常识别
  - 语法检查和 shell 语法检查通过
- remaining_issues:
  - 代码行为层面尚未开始新的参数扫描
- next_step:
  - 在新目录结构下继续 `heliolincrr` 的 `20260220` 单夜调参

## 2026-04-07

- task: 初始化项目整理，建立本地/服务器双目录结构
- files_changed: `README.md`, `AGENTS.md`, `WORKLOG.md`, `PLAN.md`, `.gitignore`, `survey_local/*`, `known_asteroid_local/*`, `known_asteroid_server/*`, `heliolincrr_local/*`
- commands_run: `find`, `du -sh`, `sha256sum`, SSH 到服务器读取 `/pipeline/xiaoyunao/{survey,known_asteroid,heliolincrr}`，本地目录复制与整理
- key_findings:
  - `survey_v2_server` 的关键脚本与服务器哈希一致
  - `heliolincrr_v2` 的关键脚本与服务器哈希一致
  - `known_asteroid/pipeline_v2` 与服务器现版存在差异，已按服务器入口重建关键备份脚本
  - 服务器默认 Python 为 `Python 3.13.5`
  - `heliolinc` 环境 Python 为 `Python 3.10.20`
- validation:
  - 已完成服务器路径、脚本、解释器核对
  - `python3 -m py_compile survey_local/*.py heliolincrr_local/*.py known_asteroid_local/*.py known_asteroid_server/*.py survey_server/*.py heliolincrr_server/*.py` 通过
- remaining_issues:
  - 仍需初始化 git 并确认 GitHub 远端目标
  - `known_asteroid_server` 仍缺少部分服务器辅助脚本的完整回收
- next_step:
  - 本地提交第一次整理提交
  - 确认 GitHub 远端仓库
  - 后续调试时继续同步 `*_server` / `*_local`

- task: 调整 `heliolincrr` tracklet 构建逻辑并建立 20260220 单夜基准
- files_changed: `heliolincrr_local/make_tracklet_linreproj.py`, `heliolincrr_server/make_tracklet_linreproj.py`, `heliolincrr_local/merge_tracklets_night.py`, `heliolincrr_server/merge_tracklets_night.py`, `heliolincrr_local/run_single_night.sh`, `heliolincrr_server/run_single_night.sh`, `heliolincrr_local/tracklet_completeness_purity.py`, `heliolincrr_server/tracklet_completeness_purity.py`, `known_asteroid_server/README.md`, `known_asteroid_server/{cron_visual.example,plot_known_asteroids.py,run_visual_daily.sh,update_all_matched_history.py}`
- commands_run: 本地 `python3 -m py_compile ...`, `bash -n ...`; 服务器 `bash run_single_night.sh 20260220`, `merge_tracklets_night.py`, `run_rr_from_tracklets.py`, `tracklet_completeness_purity.py`
- key_findings:
  - `pair_two_exposures()` 已从最近邻匹配改为基于 `EXPSTA + 15s` 曝光间隔的全候选配对
  - 曝光分组中心已改为优先使用 `CEN_RA/CEN_DEC`
  - 已增加 `--skip-common-area/--no-skip-common-area`，默认跳过 common-area reproject/fallback
  - `r-static` 默认值已固定为 `2.0`，`dmag-max` 维持 `1.0`
  - `merge_tracklets_night.py` 原有临时文件扩展名问题会导致 `astropy` 写失败，已修复
  - 服务器当前 `known_asteroid` 实际没有 `run_pipeline.sh` / `run_backfill.sh`，但已补回缺失的可视化相关脚本到 `known_asteroid_server`
- validation:
  - 本地语法检查通过
  - 服务器 `20260220` 单夜重跑完成：nightly tracklets=`31925`，single-night RR links=`77965`
  - 基准统计已写入 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_tracklet_completeness_purity.json`
- remaining_issues:
  - 当前 purity 仍偏低，`zero-known` tracklets 占比很高
  - 后续还需要继续调 `vmin` / `vmax` / `min-repeat` 等参数
- next_step:
  - 用 `20260220` 固定样本继续调其他参数
  - 对比 completeness、purity、tracklet 总数的变化趋势

- task: 清理 `20260220` 旧测试目录并重跑纯 `make tracklet`
- files_changed: `WORKLOG.md`, `PLAN.md`
- commands_run: 服务器 `find ... ! -name mask_gaia -exec rm -rf {} +`, `make_tracklet_linreproj.py 20260220 --outdir /pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only`, `merge_tracklets_night.py`, `tracklet_completeness_purity.py --tracklets .../tracklets_20260220_ALL.fits`
- key_findings:
  - `/pipeline/xiaoyunao/data/heliolincrr/20260220` 已清理为只保留 `mask_gaia`、新的 `analysis/` 和新的 `tracklets_linreproj_tracklet_only/`
  - 本轮未再运行 RR 或轨道分析
  - 新的纯 tracklet 输出目录为 `/pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only`
- validation:
  - 分组合并文件数 `139`
  - 两点 tracklet 总数 `31925`
  - 统计结果已写入 `/pipeline/xiaoyunao/data/heliolincrr/20260220/analysis/20260220_tracklet_only_summary.json`
- remaining_issues:
  - 当前纯度仍偏低，需要继续围绕 `vmin` / `vmax` 等参数扫描
- next_step:
  - 后续调参都以 `tracklets_linreproj_tracklet_only` 这套纯 tracklet 流程继续

- task: 在 `make tracklet` 中加入边缘壳层伪源过滤并做版本化记录
- files_changed: `CHANGELOG.md`, `README.md`, `WORKLOG.md`, `PLAN.md`, `heliolincrr_local/make_tracklet_linreproj.py`, `heliolincrr_server/make_tracklet_linreproj.py`
- commands_run: 本地 `python3 -m py_compile heliolincrr_local/make_tracklet_linreproj.py heliolincrr_server/make_tracklet_linreproj.py`; 服务器 `make_tracklet_linreproj.py 20260220 --outdir .../tracklets_linreproj_tracklet_only_edgeiso`, `merge_tracklets_night.py`, `tracklet_completeness_purity.py`
- key_findings:
  - `300 到 500` 像素边缘壳层内且 `Flag_ISO_Num > 0` 的 detection 会显著制造假 tracklet
  - 新过滤加在静止源扣除之前，避免脏 detection 进入后续配对
  - 这一步不是单纯参数调节，而是 `make tracklet` 流程层面的行为更新，已写入 `CHANGELOG.md`
- validation:
  - 新目录 `/pipeline/xiaoyunao/data/heliolincrr/20260220/tracklets_linreproj_tracklet_only_edgeiso` 重跑成功
  - 两点 tracklet 总数 `31925 -> 17205`
  - “两端点都是已知小行星”的纯度 `0.04448 -> 0.08184`
  - 完备度仅小幅下降：按小行星个数 `0.8804 -> 0.8772`
- remaining_issues:
  - 下一步仍需继续调 `vmin` / `vmax` / `min-repeat`
- next_step:
  - 以 `tracklets_linreproj_tracklet_only_edgeiso` 为新基线继续调参
