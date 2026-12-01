# 兴隆已知小行星拖尾搜寻

搜寻按 Schmidt 观测目录日期归属。正式输出在 `/pipeline/xiaoyunao/fastmove/annual/products/`。日期范围为 2025-11-15 至 2026-11-15，首尾均含。输入限已有可用的标定科学 L1，使用其 IMG 和 FLG 扩展及同曝光已有 L2。只有原图的曝光列入覆盖账本。MP、EP 等科学场采用相同判据。

## 观测几何与轨道

- 清点实际文件，并核对曝光起止 UTC。以曝光起止之差计算曝光时间和中点。若时钟头把进位秒写成 `:60`，只有与同一曝光的 MJD 和请求时长都吻合才恢复。
- 冻结 Lowell ASTORB 和 JPL SBDB NEO 轨道。两体解用于宽松预选。JPL CAD 的近掠补搜用 DE432s 太阳系状态和独立数值积分，包含地球与月球。预选目录保留全部逐夜结果。
- 最终星历使用 JPL Horizons 的 MPC 327 兴隆站心、ICRF 天测坐标和正式 3σ 天球误差椭圆。已验证部分兴隆图像写有遗留的异站坐标。搜索采用当前解对历史实拍回溯，保留解编号、轨道历元和拟合弧长。
- 将曝光起止和中点通过原图完整 TPV WCS 投影。极高速轨迹额外加两个历元。逐帧最低角速度由实际曝光时长、恒星 FWHM 与路径上的有效像元尺度计算。像素中心线总长须严格大于两倍 FWHM。大于 20″ 的形式 3σ 长半轴和无协方差对象退出像素测量。表中速度上界误差列以起止位置区间作保守估计，轨道协方差在短曝光内通常高度相关。

## 光度与切图

- `FWHM` 头的单位为像素，`SEEING` 为角秒。SMT 的 `CCDZP` 已对应一次曝光中积分 ADU，换算星等时直接使用总 ADU。曝光表包含 `SKY`、`SKYMAG`、`SKYRMS`、实际像元尺度、时间、滤镜、文件和原始头中的台址字段。
- 逐帧头给出初始点源及拖尾深度。最终局部深度来自背景扣除后的实测 MAD 像素噪声和空位移模板的相关噪声。拖尾模板将沿曝光轨迹的光通量按时间积分，并与逐帧 PSF 卷积。两个深度以 5σ 给出，另有实际入表阈值对应的深度。预报 V 的筛选在本地带通星等上留余量，适应颜色、转动和预报不确定性。
- 入表需要像素匹配 S/N 至少 6.5（实际阈值随允许位移数上调）、拖尾相对最佳同路径点源的 Δχ² ≥12、两半分别至少 1.75σ，以及超过 93% 的模板平方权重落在有效像素内。配套 FLG 不为零和饱和像素均排除。混叠或掩膜可能降低恢复率。
- FITS 主表保留独立 L1 拟合和能可靠关联的完整 L2 行。附近其他 L2 行在 `L2_NEARBY`，保留所有原始测光和质量标记。L2 的 `PA` 保留 SExtractor `THETA_WORLD` 的原始约定。L1 坐标用 0 起点，L2 原值用 FITS/SExtractor 1 起点。
- `cutouts/YYYYMMDD/` 保存 1000×1264 PNG，像素区域按 GOTTA 做背景扣除和 MAD 灰度显示。统一把每个切片的外围背景中位置零，所有 PNG 固定为 −2.5σ 至 +5.5σ 的同一灰度拉伸。图头单行使用标准的 `(编号) 完整名称`。已编号但未命名时显示 `(编号)`，未编号时只显示完整临时编号。另列夜次、拖尾长度和信噪比。图脚写全曝光文件名，并显示滤镜和起曝时间。科学 FITS 通常为原生 100×100，长拖尾为保住两端可增大。白亮处系同一已校准原图，边界或屏蔽区域保留为 NaN。切片保留局部 WCS 和背景信息。

## 复跑

运行在兴隆 `/home/smtpipeline/Softwares/miniconda3/bin/python`。使用既有 NumPy、SciPy、Numba、Astropy、jplephem、Pillow、requests。总表和图像产物放在独立目录，避免覆盖其他活动批次。星历缓存可续跑。服务端连不上 Horizons 时，本机串行调用文件接口并回传逐夜 JSON。Slurm 图像阶段还使用已验证的 systemd cgroup 上限。

```bash
cd /pipeline/xiaoyunao/fastmove
export PATH=/home/smtpipeline/Softwares/miniconda3/bin:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python inventory.py annual/inventory
python orbit_screen.py prepare inputs/astorb.dat inputs --jpl inputs/jpl-neo.json
python orbit_screen.py screen annual/inventory annual/screen inputs inputs/de432s.bsp --iers inputs/iers.all
python encounters.py inputs annual/inventory annual/cad.json --workers 8
python horizons.py manifest annual/inventory annual/screen annual/manifest.json --near-events annual/cad.json
python horizons.py fetch annual/manifest.json annual/horizons.sqlite annual/exact
python mpc_identity.py annual/manifest.json annual/mpc_identifiers.json
python dispatch_images.py annual --parallel 12
python finalize.py annual/inventory annual/products
```

全年实际使用 `batch.sh screen` 的 Slurm 数组。验收要求覆盖每个目录日期，每个预测都有处理状态，图件和目录名与主表逐项一致，FITS 数据与 PNG 可重读。

- [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html)
- [MPC Designation Identifier](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/query-identifier/)
- [JPL Horizons 文件接口](https://ssd-api.jpl.nasa.gov/doc/horizons_file.html)
- [Lowell ASTORB](https://asteroid.lowell.edu/astorb/)
- [Nir、Zackay 和 Ofek 的拖尾匹配方法](https://doi.org/10.3847/1538-3881/aaddff)
