# SHARP 单夜巡天中的指向相关伪像筛选

本说明对应 SHARP 的 `reverse-shift-1` 算法和[正式接入版本 e5e01cc4](https://github.com/xiaoyunao/SHARP/commit/e5e01cc40480888cd51b7a774be17e161b60c5ce)。[英文 LaTeX 段落](POINTING_METHOD.tex)可用 `amsmath` 加载后直接引入。文末的回放结果单独列出，便于区分论文样本实际采用的处理流程与事后验证。

## 方法概述

望远镜指向改变时，同一颗恒星在探测器上的像素位置随之改变。部分疑似反射鬼像相对探测器朝相反方向移动。如果指向在短时间内近似匀速漂移，这些像换算到天球上后也可能呈现近似匀速运动，因而通过单夜短弧拟合。指向发生转折或跳变时，两种解释的预报通常更容易区分。

SHARP 在 Gaia 与质量标志检查、星表形态和点扩散函数（PSF）检验之后，对仍可送审的轨迹进行检验。先量化目标与星场在探测器上的反向位移，再用同夜同场的其他曝光分别拟合指向相关模型和天球匀速模型，预测原轨迹各点。只有反向特征明确、指向模型同时满足绝对精度和相对优势要求时，才在生成 GIF 前剔除该轨迹。原始检测和拒绝原因保留供复核。判据识别的是与指向相关的运动特征，不能单独确定反射光路。

## 1. 星场位移与天球坐标

设原轨迹点集为 $O$，包含至少 3 个不同曝光的检测。参考点 $r$ 取输入顺序第 $\lfloor |O|/2\rfloor+1$ 个点，从 1 计数。记其天球坐标为 $(\alpha_r,\delta_r)$。每帧都投影这一个固定天球位置，以得到局部静止星场的预期位移。

设第 $i$ 帧 WCS 的参考天球坐标为 $(\alpha_{0i},\delta_{0i})$，参考像素为 $\mathbf c_i$，CD 矩阵为 $C_i$，单位为度每像素。令 $h_i=\alpha_r-\alpha_{0i}$，三角函数使用弧度。切平面投影与像素位置为

$$
\begin{aligned}
g_i &= \sin\delta_{0i}\sin\delta_r+\cos\delta_{0i}\cos\delta_r\cos h_i,\\
\xi_i &= \cos\delta_r\sin h_i/g_i,\\
\eta_i &= (\cos\delta_{0i}\sin\delta_r-\sin\delta_{0i}\cos\delta_r\cos h_i)/g_i,\\
\mathbf f_i &= \mathbf c_i+C_i^{-1}\frac{180}{\pi}(\xi_i,\eta_i)^{\mathsf{T}}.
\end{aligned}
$$

令 $\mathbf x_i$ 为目标的实测窗函数质心（`X_Win`、`Y_Win`），定义

$$
\mathbf D_i=\mathbf f_i-\mathbf f_r,\qquad
\mathbf S_i=\mathbf x_i-\mathbf x_r.
$$

静止星近似满足 $\mathbf S_i\simeq\mathbf D_i$。反向移动且位移尺度接近 1 的像近似满足 $\mathbf S_i\simeq-\mathbf D_i$。后者相对星场的位移约为 $-2\mathbf D_i$，因此会在天球坐标中表现出视运动。

## 2. 补点和坐标一致性

从同夜同场的 `mask_gaia` 星表中排除原曝光，以参考质心为固定圆心，在 CCD 上分别用 45 和 55 像素半径检索。保留 `Flag = 0`、PSF 星等与原轨迹中位数相差严格小于 0.9 mag 的检测。每个半径只使用恰好一个合格源的曝光。选可用曝光较多的半径，平局选 55 像素。这个步骤不按任何模型的预测残差挑点。同场由曝光文件名识别，不要求同一滤光片。

以度表示实测赤经、赤纬，将赤经差折回 $[-180^\circ,180^\circ)$，得到以角秒为单位的局部天球偏移

$$
\mathbf p_i=3600\left(\operatorname{wrap}(\alpha_i-\alpha_r)\cos\delta_r,\ \delta_i-\delta_r\right)^{\mathsf{T}}.
$$

由于星场位移计算仅使用切平面投影和线性 CD 项，另作一致性检验

$$
\left\|\mathbf p_i-3600 C_i(\mathbf S_i-\mathbf D_i)\right\|\le 2\ \mathrm{arcsec}.
$$

原轨迹任一点超限或计算结果不可靠时，不据此剔除。额外点的有限残差超限时，去掉该点。记剩余额外点为 $E$。

## 3. 反向位移初筛

在 $O\cup E$ 上分别去均值，令 $\mathbf a_i=\mathbf D_i-\bar{\mathbf D}$、$\mathbf b_i=\mathbf S_i-\bar{\mathbf S}$。定义二维相关系数和反向残差

$$
\rho=\frac{\sum_i\mathbf a_i\cdot\mathbf b_i}
{\sqrt{\sum_i\|\mathbf a_i\|^2\sum_i\|\mathbf b_i\|^2}},
\qquad
R_{\rm rev}=\sqrt{\left\langle\|\mathbf a_i+\mathbf b_i\|^2\right\rangle}.
$$

程序对分母设置 $10^{-12}$ 的数值下限。以两个轴上极差的平方和开根号定义星场位移跨度 $L$。同时满足以下条件的轨迹至少标为弱疑似（`possible`）。

$$
L\ge5\ \mathrm{px},\quad \rho\le-0.92,\quad
R_{\rm rev}\le\max\left(T,0.28\sqrt{\langle\|\mathbf a_i\|^2\rangle}\right).
$$

经验下限 $T$ 默认为 2.5 像素。若 $|E|\ge5$ 且 $\rho<-0.96$，则取 4 像素，以允许反向位移尺度偏离 1。仅凭反向相关性不会剔除候选。

## 4. 双模型拟合和留出判别

仅当 $E$ 至少有 5 个点且 MJD 极差至少为 5 分钟时，用 $E$ 做无权最小二乘拟合。分别拟合指向模型 P 和匀速模型 L

$$
\widehat{\mathbf p}_{\rm P,i}=\mathbf c+A\mathbf a_i,\qquad
\widehat{\mathbf p}_{\rm L,i}=\mathbf p_0+\mathbf v(t_i-t_0).
$$

$A$ 是自由的 $2\times2$ 矩阵。时间取星表头 MJD 相对原轨迹第一帧的分钟差。两个模型分别有 6 和 4 个标量参数。两者设计矩阵都须满列秩。对每个模型 $m$ 和点集 $B$ 计算二维位置 RMS，每个检测取一个二维距离，单位为角秒。

$$
e_{m,B}=\sqrt{\frac{1}{|B|}\sum_{i\in B}
\|\mathbf p_i-\widehat{\mathbf p}_{m,i}\|^2}.
$$

下列条件须对 $B=E$ 和 $B=O$ **分别成立**，且还须满足 $e_{\rm L,E}>4$ 角秒。

$$
e_{\rm P,B}\le2.5\ \mathrm{arcsec},\qquad
e_{\rm L,B}>2e_{\rm P,B}.
$$

满足全部条件才标为强疑似（`likely`），记录 `reason=pointing_reverse_motion` 并从正常送审流程排除。其余轨迹保留形态与 PSF 的原决定。模型系数只由 $E$ 估计，但原轨迹参与参考点选择、补点和初筛，故该比较属于同夜内部留出检验。模型复杂度不同，误差比是工程判据，不是显著性水平。

## 5. 归档回放及论文表述边界

2025-11-15 至 2026-11-15（含首尾）共有 155 个夜晚存在非空送审轨迹。对 6,999 条归档送审轨迹回放，6,896 条仅有三个原始点。227 条具有至少五个额外点且星场位移跨度达到 5 像素，其中 29 条得到两模型的有效误差。最终 22 条为强疑似（占全部送审量 0.31%），均曾被人工判假。2,339 条仅为弱疑似，其中 35 条曾被人工标真。

作为漏配对照，选同夜同场至少八次测量的已知小行星，按时间滑动选取连续三点作原轨迹，将该目标实际检测补回检出池。41,600 个窗口中，24,747 个具备至少五个额外点和 5 像素位移跨度，涉及 2,129 个目标，未出现强疑似。窗口有重叠，且阈值开发使用了回放样本。不能据此推断真实误删率为零，也不能把人工判假数当作已确认鬼像总数。

**论文时间口径**　该步骤于 2026-12-23 接入正式流程。若论文基于上述历史样本，应写成归档回放或事后质量检查。只有实际使用新筛选结果重新生成的样本，才能描述为经过此步骤筛选。

## 源码与复现

- [投影、补点、误差和判据](../../heliolincrr/pointing_check.py)中的 `fixed_star_pixels`、`Night.evaluate` 和 `check` 实现上述计算。
- [形态筛选集成](../../heliolincrr/unknown_morphology.py)中的 `screen_pointing` 保存等级与原始状态。[调度顺序](../server_pipeline.py)、[绘图](../../heliolincrr/plot_unknown_links.py)和[审核包](../../heliolincrr/package_unknown_review.py)共用筛选结果。参数名和输出位置见[数据接口](POINTING_CHECK.md)。
- [数值测试](../../heliolincrr/tests/test_pointing_check.py)与[流程测试](../../heliolincrr/tests/test_pointing_routing.py)覆盖赤经跨零、拥挤场、退化运动、异常保留和零幸存候选。以下命令在仓库根目录执行，使用项目的 heliolinc 环境，验证算法和流程。重做年度回放另需归档星表、已知测量与人工审核记录。

```bash
python -m pytest -q heliolincrr/tests/test_pointing_check.py heliolincrr/tests/test_pointing_routing.py heliolincrr/tests/test_unknown_morphology.py
```
