# SHARP 首年稳定光度信号

[双页论文表](stable86.pdf) · [机器表](stable86.csv) · [81 颗有参考周期](reference81.png) · [5 颗待补测](candidates5.png)

表与图按相同顺序，position 从 1 开始，每张图从上到下每行四颗，末行单颗居中。86 颗通过内部检验，81 颗有参考值，其中 79 颗在 1% 容差内直接或按二倍周期吻合，65 颗同时满足其余参考值与首选值无明显冲突。另两颗疑似日混叠。来源及 MP3C 覆盖限制见[年度统计说明](../README.md)。

Light curves are folded at the periods in Table 1. Colors identify observing nights within each panel, cycling after ten nights. Vertical bars give individual magnitude errors. The black curves show Fourier fits to relative magnitudes after subtraction of nightly offsets. The magnitude axis is inverted. Each panel gives a local period uncertainty. The rotation labels use a reference-assisted choice of harmonic. Photometric periods leave the rotation ambiguity open.

现有 PNG 的最终样式请在下述计算之后按[新版绘图说明](../halves5/README.md)调用 figures.py。

在 annual_20261218 目录运行，使用 [GOTTA bf7b2ff 的绘图程序](https://github.com/xiaoyunao/gotta-asteroid-known/blob/bf7b2ff/lightcurve_revision_20261127/scripts/plot_paper_lightcurves.py) 的 panel 函数。review339/draw.py 校验其 Git 对象并适配 SHARP 的相对星等、误差和标题。用原始入选点，未添加被剔除的测量。

```sh
python3 census/stable86/plot.py "$GOTTA/lightcurve_revision_20261127/scripts"
cd census/stable86
python3 table.py
tectonic stable86.tex
```
