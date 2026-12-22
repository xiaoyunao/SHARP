# SHARP 首年周期表 · 2026-12-22

[论文版](periods.pdf)含方法、5 个待补测目标和 86 个稳定信号。[完整表](full.pdf)另列其余 769 个诊断峰。[机器表](all855.csv)按 A/B/C 及永久编号排序。年度范围、检测与误差筛选见[上级说明](../README.md)。本轮从 52,271 点重新搜索，未改首年测光。

| 子表 | 用途 |
|---|---|
| [稳定信号](stable.csv) | 86 个达到内部标准，72 个逐夜剔除始终回到同一峰 |
| [复测样本](repeat65.csv) | 79 个直接或倍频吻合中，65 个未见其他参考数值相差超过 1%，其中 54 个每次去夜仍选中原峰 |
| [补测清单](followup5.csv) | 五个稳定且未查到参考值的目标，2000 EZ90 有一次去夜未复现，其余四个每次都复现 |
| [未检出周期记录](no_reference.csv) | 313 个，含低质量信号 |
| [首选参考不符](discrepant.csv) | 292 个，含 38 个可能日混叠，5 个有其他来源可匹配 |

P_h 为全盲光度周期，sigma_h 仅描述这个峰的局部误差。double_P_h 是严格两倍，double_h 为四阶局部重新优化。supported_h 按首选参考值选取谐波分支，不能用于独立验证。asymmetry 标记显著且去夜稳定的奇偶差异。other_ref_disagrees 包括历史低质量解，源间并非独立。1% 为工作容差，另列 3% 敏感性。没有做注入恢复、图像级复查或比较星差分。全年时钟不改，另见 [时间扰动](timing.csv)。

## 参考数据

编号匹配。2026-12-18 [SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html) 855 条返回、389 个数值。[LCDB](https://www.minorplanet.info/PHP/lcdb.php) 2023-10-01 公开版四表，主表有 389 个数值，entry 仅表示列名下有记录。[DAMIT](https://damit.cuni.cz/projects/damit/exports) 403 个编号逐页查模型，402 个有数值。[Ďurech & Hanuš 2026](https://arxiv.org/abs/2610.06082) 的[数据](https://zenodo.org/records/22812438)有 355 个完整和 60 个部分解。[TESS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/693/A66) 109 个。[ZTF + TESS](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/168/181) 高置信表 28 个。ProtS、ProtT 是该表 ZTF 与 TESS 分量，仅供对照。覆盖范围限这些已发表表格，未检索所有原始时序。不同来源有重合。

[MP3C](https://mp3c.oca.eu/) 本轮本地与台站超时。保留 12 月 18 日优先样本 51 次[查询记录](../review339/mp3c.csv)，50 个无值，1 个未核实，其余 804 个没有可用查询。五个稳定候选全在已核对的 50 个内。mp.py 供服务恢复后重试，结果另存 mp.csv，需核对身份、单位后才能更新版本。未查到记录不支持首测声明。

## 复现

在 annual_20261218 内运行，沿用年度环境，另需 pypdf 和 Tectonic。全样本搜索约需数分钟。已提供中间表，单独重编译只需最后两条 tectonic 命令，在 census 内执行。要刷新外部表可先运行 python3 census/fetch.py /tmp/sh18，再运行 python3 census/catalogs.py /tmp/sh18 "$CACHE/lcdb.zip"。CACHE 指向含公开 LCDB 压缩包的目录。哈希见 sources.sha256。

```sh
export OPENBLAS_NUM_THREADS=1
(cd census && ln -s ../points.parquet points.parquet && python3 ../search.py --check && python3 ../search.py && unlink points.parquet)
python3 census/refit.py
python3 census/build.py "$CACHE" /tmp/sh18
python3 census/timing.py
python3 census/paper.py
(cd census && tectonic periods.tex && tectonic full.tex)
python3 census/verify.py
```
