# SHARP 第一年度光变周期候选

[全年总表](periods.csv) 按拟合质量排序，每个目标一行。前 100 行的 png 列指向 [GOTTA 风格单目标图](png/)。全部结果均为候选。使用本目录的 Python 脚本和 [逐点输入](points.parquet) 可以重建结果。

## 观测范围和筛选

曝光中点在 UTC 2025-11-15 04:00 至 2026-11-15 04:00，左闭右开。取论文台账 53,398 次标准 30 s 白光 MP 曝光，168 个正午换夜的物理夜。服务器 smtgpu 上 2025 年的 L4 在 /processed1/2025/YYYYMMDD/L4，2026 年在 /processed1/YYYYMMDD/L4。12 月新生产目录不参与本样本。172 个目录夜共 825,431 行，以目录夜、星表文件名和 objID 对照本地冻结输入，核查 Flag 和 Aper4 星等。论文质量曝光内共 797,887 条关联。

排除多重匹配、同一身份同一时刻重复、Flag 非零、SNR 小于 10、星等不在 9.5–22、星等误差不在 (0,0.15] 或帧零点散布不在 [0.001,0.1] 的行。再要求 Flag_ISO 和 Flag_ISO_Num 都为零，347,767 点中保留 342,117 点。每夜至少 3 点，每目标至少 4 夜和 40 点。全年达标的 855 个目标共 52,271 点，均为编号天体。所有合格夜共同拟合，基线最长 356.3 天。input_row 为年度 known_matched.parquet 的零起始行号。

## 读表和看图

- P_h 为二阶傅里叶模型在 1–120 h 范围内的最优光变重复周期。double_P_h 是两倍周期假设，alternative_h 是另一候选峰。小数位用于复现相位，未估计周期置信区间。850 个目标的倍周期检验未分辨出两个半周的差异，另 5 个有不对称迹象。
- 用冻结 ASTORB 根数和 Astropy 内置地球星历迭代近似地心光行时，emit 为 TDB MJD。每个试频联合拟合每夜亮度常数，吸收跨夜慢变，误差加 0.03 mag 底噪。未做比较星差分测光或原图逐点检查。夜常数会削弱长周期约束，跨季光变形态也可能变化。
- cv_ratio 为留一夜条件 RMS 除以该夜常数模型 RMS。用全数据选峰后，在训练夜局部重新拟合频率，测试夜只拟合常数。4 个目标无可用留出夜，相关字段留空。delta_bic_next 为另一峰与首选峰的 BIC 差，delta_bic_null 为夜常数模型相对首选峰的 BIC 差。
- 本次自行选用的优先复核条件为非边界解，留出夜比例至少 80%，cv_ratio 小于 0.8，delta_bic_null 大于 25，最大相位空隙小于 0.2，峰峰振幅与 RMS 比大于 3，Aper3 和 Aper5 相对 Aper4 的谐波系数偏差均小于 35%。339 个通过，516 个保留弱信号或多解标记。组内 score 综合留出误差改善、检验夜占比、相位覆盖、候选峰差距和孔径一致性，公式见 render.py。排名反映拟合表现，不代表自转周期唯一的概率。前 100 个中有 29 个的竞争峰 BIC 差小于 10。
- 图按 GOTTA bf7b2ff 的 plot_paper_lightcurves.py 单面板适配，横轴为一个周期，颜色按物理夜循环，误差棒用原测量误差，纵轴扣除拟合夜常数，黑线为拟合曲线。只输出 400 dpi PNG。
- 排名固定后查 [JPL SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html) 的 rot_per。389 个已有记录，466 个未列，查询无失败。339 个优先目标里有 91 个满足 delta_bic_next ≥ 10，其中 30 个未列。可按 priority、delta_bic_next 和 sbdb_lookup 筛选。仍需查 LCDB、原论文、图像及独立测光才能确认新周期。

## 复现

使用年度 Python 环境，从本目录运行。服务器上搜索使用 4 个进程，BLAS 各用单线程，systemd MemoryMax 为 6 GiB。可直接用已提供的 points.parquet 开始。

```sh
python search.py --check
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python search.py
python render.py fits.csv
python references.py
```

最后一步联网查询，目录可能随时间更新。重建输入时，先将年度 known_matched.parquet 中唯一的 night 按空白分隔写入服务器工作目录的 nights。服务器运行 python extract.py 工作目录，取回生成的 flags.parquet，在本地运行 python prepare.py /path/to/flags.parquet。搜索脚本依赖上一级的 period_core.py。
