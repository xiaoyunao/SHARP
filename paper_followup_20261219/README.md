# SHARP 首年站端复算 · 2026-12-19

先读 [PAPER_RESULTS.md](PAPER_RESULTS.md) 和 [英文补充稿](SHARP_results.pdf)。专题说明见 [站址与时间](site_time_assessment.md)、[候选身份](candidate_history.md) 和 [观测设计与测量质量](tiling_scheduler.md)。所有计算只读访问科学归档，输出在隔离工作区。没有运行生产整夜入口、改参数、改人工结论、发送观测或修改 MPC 状态。原稿和光变资料未改动。

## 版本与数据

- 论文基线 [c75eb3c6b09801fa7fe48d269e38d8f50e59e3ef](https://github.com/xiaoyunao/SHARP/tree/c75eb3c6b09801fa7fe48d269e38d8f50e59e3ef/paper_revision_20261115)。此次没有收到两份 GPT Pro ZIP，从版本库独立重建配对、审核表和图 1。相对路径均从本目录执行。
- 年度方法 [d2f0057b](../paper_revision_20261115/frozen_methods/source_manifest.json)。运行日志中 166 个目录夜记录 2″、3–63″/h、至少两次、跳过公共区域和 100,000 对上限，线性差 5″/h、10°。另两夜见逐夜表。只读检查 [原 shell](https://github.com/xiaoyunao/SHARP/blob/d2f0057bd4cdd4c7a3c6c2431f6449a72c327284/heliolincrr/run_single_night.sh)，未执行。Gaia 1.5″ 前有 Flag=0、PSF 星等 ≤21 预筛。
- [新闻分支 c8dbfbbf](https://github.com/xiaoyunao/SHARP/tree/c8dbfbbfa34e6144965975afb0a732fc4182f3be/outputs/news_release_20261124) 只取交叉表和形态模块。原始身份查询日期保留。新查询使用公开 [MPC WAMO](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/wamo/) 和 [Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)，时间戳随表记录。公开服务会更新，后续复查需另存新快照。
- [本地输入 SHA-256](inputs.sha256)。站端从只读归档 production_trees.tar 的 known_asteroid/astorb.dat 成员取回固定轨道表，1,520,325 条，SHA-256 为 ea22c7062e7349d9add34fb64835916d66705ad60a717cc7c86a0c47f5aa3040。较晚站端表 1,600,142 条，1783e76bec742ed9eedf85f6589f622f9e4b4e2e89fc77a386eae3f73cdb966a。两者均不保证就是每夜最初版本。图 1 的 L1 为 /data/processed/2025/20251121/L1/OBJ_MP_0940_0273.fits.gz，SHA-256 96da25874d57a4ca67580303af16d165b965565f15e12e8a3ab2114af6c874b6。
- 本地 Python 3.12.2，numpy 1.26.4，scipy 1.16.2，astropy 6.1.3，pandas 2.2.2，pyarrow 16.1.0，matplotlib 3.9.2，shapely 2.1.2，Pillow 10.4.0，pypdf 6.10.2，requests 2.32.3，Poppler 26.11.0，Tectonic 0.16.9。站端默认 Python 3.13.5，numpy 2.3.3，astropy 7.1.0，scipy 1.16.2，pandas 2.3.3，pyarrow 26.0.1 和本机 ALEPH。短弧与 Gaia 对照使用 heliolinc 的 Python 3.10.20，astropy 5.3.4，poliastro 0.17.0，healpy 1.19.0。

## 本地可独立复查

```bash
cd paper_followup_20261219
export MPLBACKEND=Agg
python -m compileall -q scripts
python scripts/verify.py
python scripts/prepare.py
python scripts/annual.py
python scripts/pairs.py
python scripts/timecheck.py
tectonic SHARP_results.tex
```

verify.py 直接验证随库交付的表、输入、PDF 和分母，先运行再做复算。prepare.py 需要本地已有新闻分支的提交。annual.py 共享年度身份格式函数，独立连接原始成员表，逐个目标夜断言与冻结判定相符。配对采用 [10,21) 的三次 W 中位、慢速 [3,10)、对照 [10,40)，曝光文件名和物理夜准确相同。每个慢目标夜的全部合格对照先等权平均。重抽单位为夜或慢目标身份，随机种子 327。不会对重复的配对行当作独立观测。sid 是按物理夜和身份排序后生成的三帧样本行号。

## 站端重现

在授权站端另建空的私有临时目录。以下清单明确每一组的依赖和回传文件。私有中间物只在受控环境保存，本地回传统一放在被忽略的 private/，仅 later_group.csv 和 controls.csv 分别按下文移动。工作根 /pipeline/xiaoyunao，历史 Gaia 过滤星表为 data/heliolincrr/<night>/mask_gaia，原始帧为 /data/raw。/data/processed/2025/<night> 可读，2026 年 1–11 月旧 /processed1 本次未挂载。没有修改挂载状态。

1. 复制 scripts 下的站端程序、年度 frozen_methods 下的 make_tracklet_linreproj.py、run_linear_links_from_tracklets.py、orbit_confirm_links.py，另放入年度 inputs/paper_iers.all、tables/retained_linkages.csv、上一版 inputs/fig01_sources.csv。复制 private 下的 nights.txt、photo_fields.csv、cross.csv、late.csv、unknown_morphology.py 以及 catalog_names.py，最后一个放在临时目录的 targeted_observing/ 中。只取指定 ASTORB 文件到临时目录并核验哈希。
2. 在隔离目录用默认 Python 执行 station.py、rawcheck.py、sky.py、stars.py、morph.py。用 heliolinc 执行 gaia_check.py。回传 headers.csv.gz、params.csv、plans.csv.gz、raw_sample.csv、sky.png、channel_geometry.csv、channel_photometry.csv、centers.csv、seams.csv、stars.parquet、depth_validation.csv、morph.csv、gaia.parquet。将服务器程序输出与论文图分开。单任务限制为 6 GiB，BLAS 每任务 1 线程，头扫描 4 个读线程。实际读回 memory.max 为 6442450944。
3. 本地执行 python scripts/select_fields.py 和 python scripts/prepare_controls.py。回传 draw.csv、truth.csv、lookup.csv.gz、control_input.csv 到站端私有目录。按下列顺序重放。这里使用脚本名作为独立命令参数。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/home/smtpipeline/Softwares/miniconda3/bin/python
orbit=/home/smtpipeline/Softwares/miniconda3/envs/heliolinc/bin/python
systemd-run --user --scope -p MemoryMax=6G "$base" replay.py 10000
systemd-run --user --scope -p MemoryMax=6G "$orbit" orbits.py
systemd-run --user --scope -p MemoryMax=6G "$base" morph_controls.py
systemd-run --user --scope -p MemoryMax=6G "$base" propagate.py
systemd-run --user --scope -p MemoryMax=6G "$base" context282917.py
```

4. 取回 stages.csv.gz、costs.csv、missing.csv、orbit_extra.csv、hist.csv.gz、controls.csv、pinned.csv、current.csv。later_group.csv 直接放在 tables/。ephem.py 以已存 327 标识符只读查状态，向 Horizons 只查询已命名天体与历元。若要保留本次结果，后续查询在独立工作树执行。

```bash
export MPLBACKEND=Agg
for name in diagnostics sidereal clock_transfer geometry figure1 ablation ephem identity cones merge_review verify; do
    python "scripts/$name.py" || exit 1
done
```

## 试验范围和审核记录

全量普查可恢复的三访组，入选概率为 1，其余组为 0，按季统计见 field_coverage.csv。按站端 0.5° 首帧锚点重新分组，以原始同组访问数恰为三、三帧都在同组为条件。边缘、静止源、球面配对、共用端点及最大路径均直接调用冻结函数。每个半径先建 1″/h 以上的完整对表，再按 3″/h 筛分。已知标识仅用于事后评价。额外短弧拟合只对本次新增的 315 个不同合格三点链执行。原成功者用归档拟合判定。完整天区的总链数是线性阶段统计。时间列为单核过滤、配对和线性联接计时，排除读表、错位对照和轨道确认。共享建对时间在每个阈值下分别计入，不宜相加求墙钟时间。

错位对照把静止源筛选后中间星表的赤纬加 120″。ablation_cost.csv 中区间按夜重抽 10,000 次，单位为每场夜的错位链数。面积分母约 18,613 平方度场夜，按首帧 WCS 对边平均长度相乘，未合并重叠。该试验不能估计相干静止源残留的完整误报率。未对所有新增链做人工盲审。

已验证源文件可解析、2 组冒烟试验、378 个完整组的先导重放、2,131 组完整普查、4 页补充稿和 9 幅独立 PDF 的渲染。最初以字段名选组时有 20 个额外成功，定位为跨组和访问数混淆。最终使用恢复的实际分组，原参数 22,458 个判定与年度基准逐一一致。缺失阶段、公开查询边界和未完成的复核均在各专题说明保留。
