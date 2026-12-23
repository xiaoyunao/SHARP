# SHARP 反向位移筛选与审核数据

[论文方法说明与公式](POINTING_METHOD.md) · [英文 LaTeX 源文](POINTING_METHOD.tex)

## 读取位置

正式流程按 Gaia 和质量标志、星表形态、PSF、反向位移、送审数量检查、GIF、审核包的顺序处理。检验只对前面仍为 `pass` 或 `review` 的记录执行一次。GIF 不加任何标识。

**审核全部候选，包括已排除的强疑似**，读取 `/data/processed/<night>/L4/<night>_unknown_morphology.json` 的 `candidates[]`。新夜也可走 `/processed1/<night>/L4/`。建议用 `night + linkage_id` 关联原始 `<night>_unknown_links.json`，保留 `trk_sub` 的前导零和大小写。原始表保存全部检测，不能直接作为送审名单。隔离表还包含待审记录，不能将其全部视为拒绝。

**仅查实际送审对象**，读取 `/pipeline/xiaoyunao/heliolincrr/review_packages/<night>/<night>_unknown_review_manifest.json` 中的 `rows[].pointing_check`，或同目录 `<night>_pointing_check.csv`。这里的 `tracklet_id` 对应 L4 的 `trk_sub`。CSV 的 `status` 是反向检验等级。原两列投票 CSV 保持不变。超过送审上限时可能仅有 L4。

## 状态和参数

新流程顶层 `pointing_check.mode = pre_gif`，`version = reverse-shift-1`。顶层 `eligible` 和 `counts` 是筛选前参与检验的总数和分级统计，包含已排除目标。旧包可能没有这些字段或使用 `advisory`，不要据此追溯改票。以 L4 每条记录的最终 `status` 和 `reason` 为准。

| `candidates[].pointing_check.status` | 含义与处理 |
|---|---|
| `likely` | 强疑似。最终 `status=reject`、`reason=pointing_reverse_motion`。保存 `pre_pointing_status`、`pre_pointing_reason`，无 GIF，不进审核包 |
| `possible` | 弱疑似。保留原筛选状态并送审 |
| `no_signature` | 未发现反向特征，保留。不能据此确认是真天体 |
| `insufficient`、`mixed_fields`、`missing_frames`、`unreliable_wcs`、`unavailable` | 分别为证据不足、跨场、缺帧、WCS 不一致、计算不可用。均不增加拒绝，故障详情可查 `error` |
| 无此对象 | 此前已被其他条件拒绝，或旧数据未执行此项 |

| 逐条参数 | 含义 |
|---|---|
| `extra`、`extra_span_min` | 额外有效检测点数及其时间跨度，分钟 |
| `radius_px` | CCD 补点半径，45 或 55 像素 |
| `correlation` | 去中心化后的星场位移与目标像素位移的二维相关系数，越接近 −1 反向越明显 |
| `span_px` | 星场 X、Y 位移极差的平方和开根号，像素 |
| `reverse_rms_px`、`reverse_limit_px` | 反向位移残差 RMS 和本条采用的阈值，像素 |
| `pointing_arcsec`、`linear_arcsec` | 只用额外点拟合后，对原轨迹的指向模型、匀速模型二维预测 RMS，角秒 |
| `pointing_train`、`linear_train` | 两模型在额外点上的二维训练 RMS，角秒 |

缺失或空值代表未算出，不填零。以程序输出等级为准，保留小数后的数值不用于重新判定。

## 判据

在同场额外曝光中选择星等差小于 0.9、Flag 为零、每帧唯一的源，两个搜索半径中选无歧义曝光更多者。用 WCS 在固定天球位置估计星场位移，校验天球与像素位移的一致性。位移跨度至少 5 像素、相关系数不高于 −0.92、反向残差不超过本条阈值，才进入弱疑似。阈值取星场去中心化位移 RMS 的 28% 与 2.5 像素中的较大者。额外点至少 5 且相关系数小于 −0.96 时，后者改为 4 像素。

升级到强疑似还要求额外点至少 5 个、跨度至少 5 分钟、两模型均可拟合。指向模型训练和留出 RMS 均不超过 2.5″，匀速模型对应误差均严格超过其两倍，且匀速训练 RMS 大于 4″。判为强疑似只说明符合指向相关伪像的筛选条件。

例如 20261222 隔离回放的 Link 15（000036I）有 13 个额外点，相关系数 −0.9922，指向与匀速预测 RMS 为 1.738″、12.654″，强疑似。Link 24（000036L）相关系数 −0.9777，但只有 4 个额外点，保留为弱疑似。历史正式包不变。
