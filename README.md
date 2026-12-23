# smt_asteroid

正式未知审核包在 `heliolincrr/review_packages/<night>/<night>_pointing_check.csv` 和 manifest 的 `pointing_check` 提供反向位移诊断。`likely` 表示指向模型在其他曝光和留出的原轨迹上均明显优于匀速模型，建议复核鬼像。`possible` 仅提示反向相关，可能是真天体。`no_signature` 表示未发现这种特征，其余状态表示无法可靠判断。诊断不改变候选、GIF、两列投票表或上报。测试命令为 `python3 -m pytest -q heliolincrr/tests/test_pointing_check.py heliolincrr/tests/test_unknown_morphology.py`。

本仓库的 `survey/`、`known_asteroid/`、`heliolincrr/` 保持服务器实际运行版本。
另有用户于2026-11-03授权的独立本地研发模式 `targeted_observing/`，用于晨昏搜寻与木星特洛伊监测；服务器v2见下方更新。

2026-11-18更新：新模式已进入用户授权的服务器v2部署，主入口为`targeted_observing.server_service`，scheduler每日12点运行，网站后随JSON触发重排；2026-11-19起，小行星单夜处理由每分钟L2监测独立触发，不再等12点。v1归档/停止、保留的原路径、网站协议、TJN实拍历史与单夜处理见 [服务器v2运行说明](targeted_observing/docs/SERVER_V2_20261118.md)。下文未更新的历史运行片段以该说明为准；MPC继续暂停。

2026-11-19补充：同步目录仅留7日普通/带时间说明TXT和current；异常夜以`ASTEROID_DATA_INVALID.json`排除处理与统计。ASTORB/IERS每周更新并校验后切换，服务器失败可本地下载中转；入口和恢复方法见上述运行说明。

## 已知天体筛选与日常检查

- 正式流程先匹配 Lowell ASTORB，再对同一清单的曝光中点计算 MPC 彗星及 JPL Horizons 兴隆站 327 的 65 颗天然卫星位置。两类补充目标写入同夜 L4 的 `<night>_extra_ephemeris.fits`。结果包含 2.2° 圆锥内的预报，圆锥内不保证在方形视场内。只有 `mask=True` 的测量参与未知排除，保留类别、目标名、测量编号及天测残差，不并入小行星 MPC 导出。
- 彗星用 MPC Soft00Cmt 的近历元二体轨道和 DE432s 站心改正，历元相距超过 14 天或无历元不自动遮罩。卫星按 30 分钟网格插值单位向量，禁止向覆盖区间外推。卫星清单见 `targeted_observing/satellite_cache.py`，不覆盖全部微弱卫星。至少三次唯一匹配且各小于 1.5″ 才自动排除。彗星另允许 5″ 范围内的唯一源，要求至少三帧、残差向量距中位数小于 1″、跨度至少 10 分钟、预报运动超过 5″。
- Aleph 查询实例使用 Astropy 弧度角距，回归检查覆盖 RA 零点、极区和 32309 场边。各进程显式读取当前 IERS 表。在 30 天预报龄上限前，超过 10 天即尝试独立刷新。绘图子进程有 90 秒上限，失败时保留通过验证的控制列表，12–23 时每 5 分钟按发布版本补画，不重排。
- 北京时间周一 10:20 更新 ASTORB/IERS，每日 10:40 检查补充星历、最近三夜状态、绘图和场边回归。彗星主历元超过 3 天即请求更新，卫星余量不足 21 天即重建。服务器在 `/pipeline/xiaoyunao` 跑 `python -m targeted_observing.reference_guard --check`。检查 `v2/runtime/extra_references/health.json` 和 `guard.log`。若单夜 `extra_ephemeris.status` 为 `degraded`，该夜未知候选须补核，禁止当作完整排除结果。
- 本机周一 11:10 兜底，手动入口为 `python3 -m targeted_observing.reference_update --local-relay`。启用固定主机指纹连接 100.100.1.94，已更新部分不重复下载。回放旧夜应先备齐当时的彗星轨道和卫星网格，使用独立输出，保留人工复核记录。

## 当前约定

- 仓库内目录默认对应服务器路径：
  - `survey/` 对应 `/pipeline/xiaoyunao/survey`
  - `known_asteroid/` 对应 `/pipeline/xiaoyunao/known_asteroid`
  - `heliolincrr/` 对应 `/pipeline/xiaoyunao/heliolincrr`
- 后续修改以服务器行为为准，不再为了本地便捷运行改写路径假设。
- Python 环境：
  - `survey` 和 `known_asteroid` 使用服务器默认 Python
    - 当前为 `/home/smtpipeline/Softwares/miniconda3/bin/python`
  - `heliolincrr` 使用 `heliolinc` 环境
    - 当前为 `/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python`

## 从本机连接兴隆服务器

### 临时连接 smtgpu

自 2026-12-19 起，暂通过 EasyTier 登录 `smtgpu`，地址 `100.100.1.94:22`，山上内网地址 `192.168.160.94`，账号 `smtpipeline`。已在本机验证密钥登录成功。ED25519 主机指纹为 `SHA256:Ss8fRvsvTqOQnAOVr+4THX30ISENMELNuMm/JEG/x/s`。

在本机终端运行以下命令。连接前会比对指纹，SSH 严格校验使用本次创建的临时 `known_hosts`，退出时清理该文件。

```bash
sharp_smtgpu_ssh() (
  sharp_gpu_keys=$(mktemp -t sharp-smtgpu-hosts) || exit 1
  trap 'unlink "$sharp_gpu_keys"' EXIT
  ssh-keyscan -T 5 -p 22 -t ed25519 100.100.1.94 >"$sharp_gpu_keys" 2>/dev/null || exit 1
  sharp_gpu_fingerprint=$(ssh-keygen -lf "$sharp_gpu_keys" | awk 'NF {print $2}')
  if [ "$sharp_gpu_fingerprint" != 'SHA256:Ss8fRvsvTqOQnAOVr+4THX30ISENMELNuMm/JEG/x/s' ]; then
    printf '%s\n' 'smtgpu SSH 主机指纹校验失败。' >&2
    exit 1
  fi
  ssh -o StrictHostKeyChecking=yes -o UpdateHostKeys=no -o ConnectTimeout=8 \
    -o HostKeyAlgorithms=ssh-ed25519 -o HostKeyAlias=100.100.1.94 \
    -o "UserKnownHostsFile=$sharp_gpu_keys" -o GlobalKnownHostsFile=/dev/null \
    -p 22 smtpipeline@100.100.1.94 "$@"
)
sharp_smtgpu_ssh
```

### 原 smtdata 连接记录

以下为迁移前的连接方式，使用本机保存的 `smtdata` 主机密钥。

```bash
ssh -o StrictHostKeyChecking=yes -o 'HostKeyAlias=[www.xinglong-naoc.cn]:20093' \
  -p 22 smtpipeline@100.100.1.93
sftp -o StrictHostKeyChecking=yes -o 'HostKeyAlias=[www.xinglong-naoc.cn]:20093' \
  -P 22 smtpipeline@100.100.1.93
```

SCP 使用同样的校验选项和 `-P 22`，远端路径写作 `smtpipeline@100.100.1.93:/服务器路径`。本机已验证 8 MiB 文件的 SCP 双向传输，原件、服务器副本和下载件的 SHA-256 一致。

已验证 ClashX Pro 系统代理和 EasyTier SSH 可同时使用。若切换到 Clash 增强模式后 SSH 失败，用 `route -n get 100.100.1.93` 检查目标是否仍走 EasyTier 接口。若被 Clash 的 TUN 接管，在客户端支持时将 `100.100.1.0/24` 加入其 TUN 路由排除列表。参见 [Mihomo TUN 路由说明](https://wiki.metacubex.one/en/config/inbound/tun/#route-exclude-address)。

## 四类观测共用天区

小行星巡天、TJN（木星特洛伊）监测和超新星监测的后续计划共用
[兴隆 18° 赤道平行天区表](targeted_observing/data/shared_fields_20261116/equatorial_footprints_xinglong18.fits)。
2026-11-18 更新：**YSO 除外**，保留 `YSO_ORI` / `YSO_CYG` 独立固定场。
该表含 **4,397 场**，以兴隆纬度 +40.393° 计算，保留指向中心最高仰角至少 18° 的场。
共用场任务按各自目标选择场子集，共用 `center_ra`、`center_dec`（ICRS，单位为度）和
四字符 `field_id`（FITS `4A`，`0001`–`4397`，无前缀及旧编号列）。
迁移既有场时，按目标坐标和所需覆盖范围重新匹配新表。原计划和历史观测中的编号由当时的天区表解释。

执行名使用 `MP_0010`、`TJNL4_0010`、`TJNL5_0010` 等：相同四位后缀对应相同中心；模板场身份使用网格版本和后缀，不使用任务前缀。上述 FITS 已作为冻结科学输入纳入 Git；原 `outputs/` 副本和校验值保持不变。
首阶段实现、每日列表生成链路及服务器 v2 后续边界见 [v2 天区与日调度说明](targeted_observing/docs/V2_FIELDS_AND_DAILY_LISTS_20261118.md)。

若本地没有产物，从仓库根目录生成并核对 SHA256。

```bash
python3 -m targeted_observing.build_equatorial_allsky \
  survey/footprints/equatorial_footprints.fits \
  outputs/equatorial_allsky_20261116
shasum -a 256 outputs/equatorial_allsky_20261116/equatorial_footprints_xinglong18.fits
```

本次基准文件 SHA256 为 `c6a8894c6981028529910c73b46a901cd5b0e2d980c844b3ef0b6a344d2eb213`。
复现会同时导出 5,808 场的全天表，供几何对比和审计；`survey/footprints/equatorial_footprints.fits`
是生成器用来比对的黄纬 ±20° 历史表。

共享表中的角点沿用赤经–赤纬矩形模型。实拍 WCS 标定的约 2.961° × 2.956° TAN 视场在北极附近
仍有约 1.29 平方度的窄缝，位置见 [TAN 缝隙图](outputs/equatorial_allsky_20261116/equatorial_tan_gaps.png)。
各任务的实际观测时段仍由对应调度配置决定。

## 新观测模式（本地）

[详细目标与验收](targeted_observing/docs/GOAL.md)、[运行说明](targeted_observing/README.md)、[本地验收结果](targeted_observing/docs/RESULTS.md)。
新模式提供离线晨昏列表、TJN固定场查询、整夜试观测重放和逐曝光几何验收。
v2共用网格的晨昏接入已验证，通用整夜调度尚待接入；不接生产发布与MPC上报。

## 目录结构

- `targeted_observing/`：独立本地模式；数据缓存/运行产物不入Git。

- `survey/`
- `known_asteroid/`
- `heliolincrr/`
- `resources/known_asteroid/`
  - 放补充参考文件，例如 `submit.xsd`
- `paper_analysis_20260803/`
  - PASP 论文的冻结数据分析、5 张表、12 张图、审计报告和可复现验证；不修改论文工程或生产代码

运行产物路径汇总见 `OUTPUTS.md`。

## 服务器运行

### MPC 提交暂停

存在 `/pipeline/xiaoyunao/data/MPC_SUBMISSION_HOLD` 时，known/unknown 正式提交
都会在网络请求前阻断。daily 继续本地提取、评分和复核包生成，不启动提交 watcher；
望远镜观测计划仍正常生成。隔离测试可用 `MPC_SUBMISSION_HOLD_FILE` 指定临时标志路径。
恢复提交前需核对事件记录、历史账本及获准恢复的范围，再由负责人解除标志；
不能将重新生成复核包或本地校验成功视作恢复上报的条件。

daily 的历史恢复按夜隔离错误：失败夜停止后续步骤，其余夜继续；任何一夜失败，
整轮最终返回非零。诊断入口为 `data/heliolincrr/daily_logs/<运行日>_daily_pipeline.log`。

计划生成与科学处理也分别记录状态：survey 失败后继续 known/unknown，最后仍返回非零。
单独补昨晚数据时，在服务器执行以下命令（运行日期为观测夜次日）：

```bash
ENABLE_SURVEY_PLAN=0 ENABLE_RECOVERY_PROCESSING=0 bash /pipeline/xiaoyunao/heliolincrr/run_daily_pipeline.sh 2026-10-27
```

此模式跳过计划生成，仅处理 20261026；MPC hold 仍由现有文件控制。
IERS 离线下载及导入方式见 `survey/README.md`。

### survey

```bash
cd /pipeline/xiaoyunao/survey
/home/smtpipeline/Softwares/miniconda3/bin/python -m survey.run_daily --date 2026-04-07
```

或者：

```bash
cd /pipeline/xiaoyunao/survey
bash run_daily.sh 2026-04-07
```

### known_asteroid

```bash
cd /pipeline/xiaoyunao/known_asteroid
./submit_pipeline_slurm.sh --batch false --submit-mpc false 20260406
```

### heliolincrr

```bash
cd /pipeline/xiaoyunao/heliolincrr
PYTHON_BIN=/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python bash run_single_night.sh 20260406
```

当前单夜流程已改为：

- `mask_gaia -> make_tracklet -> merge_tracklets_night`
- `mask_gaia.py` 默认整帧拒绝 Gaia 去除后残留数 `>3000` 的 L2 星表，不把坏帧传入 tracklet；可用 `MAX_GAIA_RESIDUAL_ROWS` 覆盖阈值（`<=0` 禁用）
- 历史夜完整重建时设置 `FORCE_MASK_GAIA=1`，会先清理该夜可再生的 `mask_gaia` 和 `tracklets_linreproj` 目录，避免复用旧坏帧
- `run_linear_links_from_tracklets.py` 生成 `/pipeline/xiaoyunao/data/heliolincrr/<night>/rr_links`
- `orbit_confirm_links.py` 对 `rr_links` 做后验轨道确认并写入 `rr_links/orbit_confirm/`
- `summarize_single_night.py` 统一写出 `/pipeline/xiaoyunao/data/heliolincrr/<night>/analysis/*single_night_summary*`
- `summarize_single_night.py` 同时写出 `/processed1/<night>/L4/<night>_unknown_links.{fits,json}`
- `summarize_single_night.py` 可通过 `--trk-sub-map` 给 unknown link 写入 MPC `trkSub`
- `assign_unknown_trksub.py` 默认用 `/pipeline/xiaoyunao/data/heliolincrr/trksub_history.jsonl` 分配全局唯一 7 位 62 进制 `trkSub`
- `export_unknown_ades.py` 可将带 `trkSub` 的 unknown catalog 导出为 ADES PSV，并可用人工复核 CSV 过滤假源
- `run_single_night.sh` 末尾直接调用 `plot_unknown_links.py`，基于该 unknown catalog 输出 `heliolincrr/plots/<night>/`
- `run_single_night.sh` 可通过 `EXPORT_UNKNOWN_ADES=1` 打开 unknown ADES 导出；真实提交需额外显式设置 `SUBMIT_UNKNOWN_MPC=1`
- 默认单夜参数固定为 `speed=5 arcsec/h`、`direction=10 deg`、`require_shared_endpoint=True`
- 当前单夜 `orbit_confirm_links.py` 默认 `max_v_kms=35`

当前 15 夜流程入口为 `run_pipeline_15.sh`，内部依次调用：

- `merge_tracklets_15.py`
- `run_rr_from_tracklets_15.py`
- `orbit_confirm_links_15.py`

## 依赖与路径

- 正式 v2 从 `/data/processed/<night>/L2` 读取 `*_cat.fits.gz`，同夜 `L1` 的正式图像为 `.fits.fz`。派生结果写入 `/data/processed/<night>/L4`，网站仍可通过 `/processed1/<night>/L4` 读取。既有 `/processed1` 归档继续用于历史和异常夜标记。详见 [v2 服务器运行说明](targeted_observing/docs/SERVER_V2_20261118.md)。
- `known_asteroid` 的大依赖文件按服务器布局放在 `known_asteroid/` 下：
  - `astorb.dat`
  - `de432s.bsp`
- 这两个大文件默认不提交到 git

## 当前状态

- `survey` 的关键脚本已与服务器哈希核对一致
- `heliolincrr` 的关键脚本已与服务器哈希核对一致
- `known_asteroid` 已按 2026-04-07 服务器现版重建关键入口脚本
- 2026-04-08 起，仓库已移除全部 `*_local` 目录
- `20260220` 单夜正式目录已清理为只保留 `rr_links` 与正式分析文件
- `20260220` 当前单夜正式结果为：`582` 条 links，`1590/2304` 个已知检测进入 link，`orbit_confirm` 得到 `569/582 fit_ok` 且 `569/582 is_good`
- `20260220` 当前 remask 后 unknown fit_ok catalog 为 `29` 条、ADES obsData 为 `87` 行；早期已正式 submit 的版本为 `34` 条 unknown、`102` 行 obsData，submission ID `2026-05-14T03:00:19.564_0000Bx4c`

## 版本记录

- 仓库级更新说明见 `CHANGELOG.md`
