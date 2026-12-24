# 复现与保管

本次计算在兴隆 smtgpu 的独立目录完成。版本由输入 e2969d6b1782 与有序保留键 79370222e83e 标识。[输入摘要](tables/inputs.sha256)、[唯一选择及审计摘要](tables/parent.sha256)、[原稿及任务文件](SOURCE.sha256)、[环境](tables/exposure_checks.json)。最新分支只增加本文目录和根目录日志。旧源代码从基线 22743ba4d1ecbf634c37dcf003280d634daf5d7d 读取。

## 查阅与编译

从本目录运行。第一条只使用 Python 标准库。第二条使用捆绑的类、参考文献和已经生成的图件。

```bash
python verify_release.py
(cd manuscript && tectonic manuscript.tex)
```

## 站端

受限证据目录位于 smtgpu 的 `$HOME/SHARP_paper/v9/e2969d6b1782-79370222e83e/`，权限 0700。private/audit.parquet 是全年度逐行记录，含原行号、文件、测量值、O−C、整数 Gaia ID、距离、传播、去留和原因。private/clean.parquet 为唯一清洗样本。private/before_cuts.parquet 和 after_cuts.parquet 按原行号记录门槛，另存测光点、平移、逐场、轨迹和相邻对。lineage.sha256 覆盖站端证据。不要把这些文件或 Gaia 分块提交到仓库。

完整重算需基线依赖、只读 /processed1、/pipeline/ref/healpix、历史盲搜输出、年度缓存、私有排除列表和原始 v9 文件。先检查 MemAvailable、Slurm 预留和正在运行的任务，留出至少 120 GiB 暂存空间。以下在服务器运行，设置 SHARP_REPO 指向包含本提交和基线数据的完整检出。脚本使用新的工作目录，依次通过 Slurm 和 systemd 内存上限运行，单项最多 14 个 CPU、30 GiB。执行时的独立阶段曾并行，脚本给出低峰值的等价顺序。年度逐帧提取和各计算入口已实际运行，整段串行封装未重新从空目录跑一遍。

```bash
set -eu
evidence="$HOME/SHARP_paper/v9/e2969d6b1782-79370222e83e"
(cd "$evidence" && sha256sum -c lineage.sha256)
work=$(mktemp -d /var/tmp/sharp-replay.XXXXXXXX)
cd "$work"
bash "${SHARP_REPO:?}/paper_v9_gaia/replay.sh" "$SHARP_REPO" "$evidence"
```

parent.load() 校验 parquet 指纹和唯一性。预筛选对照独立执行，不能把原始行号当成压缩后的偏移。原始标志取自每夜 L4。Gaia 计算索引只存于工作目录，首次计算结束后清理了 94.7 GiB 可重建索引。重放时服务端文件序列、压缩头或浮点末位可能改变，优先对照有序键、inventory.csv、逐编号和逐图输入。

## 图件与源码

本机仅做排版、图形渲染与交付核验。样式输入放在 private/original，新稿单列 manuscript。图 3 需要 Matplotlib 3.9.2，图 5–7 与 B1 使用 3.10.1、Times New Roman、STIX 和 DejaVu Sans。PY39 指向带 healpy / Astropy 的 3.9.2 环境的 Python，MPL310 指向 3.10.1 的 site-packages，需 numpy、pandas、scipy、PyMuPDF 和 Pillow。重画图 8 还需站端保存的 private/triplet.npz，不包含整帧。默认编译无需原包和临时像素。

```bash
bash render.sh
python revise.py
(cd manuscript && tectonic --keep-logs -k manuscript.tex)
PYTHONPATH="$MPL310" python review.py
```

核验后使用 `python revise.py --verified`，重复编译和 `review.py --verified`。review.py 的并排检查要求先在 private/original 中编译原稿。check_style.py 比较原始 PDF 和放在 private/baseline/figures/annual 的历史输入重绘结果。原始绘图脚本仅在隔离副本中用于样式对比。绘图数据在 plot/，表 4 的点、谱、曲线和误差在 plot/data/。文稿的数字从 tables/inventory.csv 通过原始生成器写入。重编译 PDF 会产生新的文件摘要，交付校验应在重编译前执行。
