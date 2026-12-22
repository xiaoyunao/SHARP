# SHARP 五颗候选的半周检验

[五行对照图](P_vs_2P.png) · [周期和误差](comparison.csv) · [54 次去夜结果](night_tests.csv) · [孔径及权重](sensitivity.csv) · [104179 的大孔径去夜结果](104179_aperture5.csv)

五颗都有稳定光度重复信号，现有数据不能区分单峰自转和半周近似对称的双峰自转。建议正文报 P 和长周期候选，均不计入已确定的新自转周期。

|编号|P / h|长周期 / h|BIC(P) − BIC(长)|留出夜 RMS，短 / 长，mag|去掉一夜后长周期 BIC 占优次数|
|---|---:|---:|---:|---:|---:|
|80605|2.50726|5.01444|−9.82|0.06434 / 0.06428|0/10|
|104179|3.04715|6.09495|−6.53|0.09348 / 0.09254|0/10|
|159781|4.74818|9.49777|−4.11|0.09471 / 0.09500|1/7|
|190434|2.55248|5.10497|−8.56|0.08898 / 0.08772|0/14|
|194592|2.85096|5.70161|−9.39|0.07928 / 0.08073|0/13|

- 80605 两个谷底的拟合深度稍有不同，对留出夜的预测改善不足 0.0001 mag。
- 104179 是优先补测对象。Aper5 的长周期优势在重新估计噪声尺度后降为 +6.66，等权为 +3.61，去掉 9 月 2 日后为 −1.27。Aper3 和主孔径均偏短。应在原图检查邻源和背景，现有依据不能归因于污染。
- 159781 只有 7 夜。仅去掉 10 月 30 日后长周期 BIC 占优，对被留出的该夜预测反而变差。
- 190434 有 97 点和 14 夜，长周期最大相位空隙 0.047。等权时半周差异较显眼，主权重下整夜符号检验尾部比例为 0.144。留夜预测仅改善 0.00125 mag。
- 194592 的长周期相位覆盖最好，最大空隙 0.038。允许交替峰值不同后，留夜预测略差。

## 拟合与解释

使用相同的 339 个入选点，以各目标最早发射时刻为相位零点。每夜单独拟合零点，图上两列分别扣除对应夜常数，同一行共享纵轴范围。P 下二阶傅里叶等价于严格 2P 下只保留二、四次谐波。长模型加入一、三次谐波来检验交替半周差异。另在短峰的 ±0.30/T 和长峰的 ±0.15/T 范围内分别优化频率，T 为数据跨度。图中右列为后者，表内 exact_double_h 给出严格两倍。ΔBIC 为短减长，负数偏好简单重复模型。即使完全对称的天体自转一周需要 2P，光度也可以每 P 重复。因此 BIC 不能单独决定物理自转周期。

去夜检验在同一局部频率区间重拟合，留出夜只估计常数，RMS 由所有被留出点的平方残差汇总。相邻孔径缺专用误差，分别用主孔径误差和等权作敏感性诊断。estimated_scale_bic 对各模型分别估计整体误差尺度。整夜符号检验线性化短模型的频率，将同夜标准化残差共同变号，枚举去除全局反号后的所有组合，比较正交化奇次项解释的残差平方和。仅作诊断，未校正多重检验。局部 F 近似和 σ 均未包含跨峰不确定性。

## Figure caption

Phase-folded SHARP light curves for five candidates. Left panels show the photometric period P. Right panels show the locally optimized period near twice P. The same measurements appear in both panels of each row. Colors distinguish observing nights within the ten-color cycle. Bars show individual measurement errors and black curves show the Fourier fits. Each panel reports a formal local uncertainty. The two columns use the same inverted relative magnitude scale within each row.

在 annual_20261218 运行以下命令。程序核验并直接加载作者桌面最终包中的 plot_paper_lightcurves.py 和 presentation_format.py。仅适配周期标签、相对星等和共享范围。无需上传 GOTTA 源包。

```sh
python3 census/halves5/compare.py ~/Desktop/GOTTA_RAA_20261127_final_source.zip
python3 census/halves5/sensitivity.py
```

## 图件和测光数据

[全频段和主峰放大](power.png) · [连续 UTC 时间轴](time.png) · [339 点](photometry.csv) · [谱数据](spectra.csv.gz)

逐夜图按 UTC 月日排列，横轴显示各夜实际曝光中点，纵轴在同一目标内固定。夜内时间轴单独放大，跨夜间隔看连续图。时间图保留原始白光孔径星等，折叠图减去拟合的每夜常数。误差棒为目录测光误差，未加拟合用底噪。色序按日期循环。

[80605](utc_80605.png) · [104179](utc_104179.png) · [159781](utc_159781.png) · [190434](utc_190434.png) · [194592](utc_194592.png)

在光行时改正的发射时刻重算全频段二阶傅里叶谱。频率范围 0.2 至 24 次/日，步长不超过 1/(32T)。纵轴为相对仅拟合夜常数时的加权卡方下降比例。红色标记短周期，青色标记长周期，两处使用相同阶数的谱。右图虚线标记主频两侧相差 1 次/日的位置。峰高不能直接判定物理自转周期。

重建当前全部 400 dpi PNG 时，在年度目录完成原始计算后最后运行以下命令。程序直接加载最终 ZIP 的 panel，调大标记、加粗误差棒并添加端帽，保持测光值和周期不变。

```sh
python3 census/halves5/figures.py ~/Desktop/GOTTA_RAA_20261127_final_source.zip
```
