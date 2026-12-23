# §5.3 选图 · 10 条历史形态通过的未证认轨迹

[共同天区总览](fields.png) · [逐帧居中放大](centers.png) · [30 次观测核验](frames.csv)

先在共同天区图中比较位移和背景，再看局部图判断亮斑、混叠和坏列。两张图的编号及时间顺序完全相同。每行从左向右按 UTC 排列，十字指向各帧的实测位置。共同天区图为 181 × 181 像素，以第二次实测位置为共同天球中心。放大图分别取每次目标周围的 49 × 49 原生像素，不能据此读跨帧位移。所有图均采用整幅 181 像素切片的中位数下 1.65 到上 3.9 倍稳健噪声线性显示，未修坏列、删星、平滑或填补目标。十字不是独立的身份确认。

| 样本编号 | 观测夜 | 轨迹 | 三帧原图 |
|---|---|---|---|
| Case 61 | 20260830 | 00001mo | [PDF](case61.pdf) |
| Case 69 | 20260902 | 00001nF | [PDF](case69.pdf) |
| Case 73 | 20260910 | 00001vy | [PDF](case73.pdf) |
| Case 90 | 20261005 | 00001F5 | [PDF](case90.pdf) |
| Case 91 | 20261006 | 00001FB | [PDF](case91.pdf) |
| Case 92 | 20261006 | 00001Ga | [PDF](case92.pdf) |
| Case 94 | 20261007 | 00001HD | [PDF](case94.pdf) |
| Case 96 | 20261013 | 00001L5 | [PDF](case96.pdf) |
| Case 104 | 20261018 | 00001Tj | [PDF](case104.pdf) |
| Case 109 | 20261029 | 000023X | [PDF](case109.pdf) |

### 范围和复现

沿用 5c360a4d 的身份复核范围，在排除近邻 93、98、110、114 后的 32 条未证认轨迹中取历史 auto_screen 为 pass 的 10 条。Case 2 仅在后续复算中通过。保留 73 和 96 用于对照。未更改论文选图或历史判定。

在可读归档的授权环境中，从仓库根目录运行。需要 NumPy、Astropy、Matplotlib。中间产物留在权限受限的临时目录内。脚本默认从 frames.csv 读取已核对的白光星等，初次生成时用 collect.py --refresh 按 image 和 objID 从受控年度记录读取。单帧质心检查采用半径 4 像素、背景环 6–12 像素。peak_over_sky_rms 仅为峰值与背景噪声之比。extended_columns 统计至少 20 个像素偏离背景超过 10 倍稳健噪声的列数，亮星也可能触发。

```sh
set -eo pipefail
D="$PWD/paper_v3_cutout/gallery"
TEMP_DIR=$(mktemp -d)
python3 "$D/collect.py" | (cd "$TEMP_DIR" && python3 "$D/collect.py" --collect)
(cd "$TEMP_DIR" && python3 "$D/sheets.py")
```
