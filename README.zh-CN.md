# Two Slices 古卷纸层追踪

在同一张纸的前后两个 CT 切面上各画一条线，程序会补出中间的三维曲面。遇到模糊或挤压的地方，程序会参考左右相邻位置的多个候选路线。若同时标记多张纸，还会约束它们的先后顺序，降低误跳到邻层的概率。

[English](README.md) · [实测与失败案例](evidence/README.md) · [操作手册](GUIDE.md) · [算法](METHOD.md) · [复现步骤](bench/README.md)

![同一纸层跨两个扫描块的对照，依次显示表面 CT 纹理、同一横截面和每个采样点的归属](evidence/example/joined.png)

上图是开发区的跨块样例。中间一行的青色边界是人工标注的纸层，橙色线是计算曲面和该切面的交线。最下面一行中，绿色表示目标纸层，红色表示另一纸层，浅色表示背景或未标记区域，深紫色表示离开数据范围。

## 先试一个不用下载古卷的例子

在项目目录里用 Python 3.11 或更高版本运行。首次使用需要安装依赖，第一次追踪还要编译几个 CPU 计算函数。

```sh
python -m pip install .
python -m twoslices demo outputs/demo
```

1. 用浏览器打开 `outputs/demo/review.html`。点击右侧纹理，在另两个切面中查看同一位置。绿色实线表示补出的曲面，橙色虚线表示独立寻路的结果。
2. 点击 **Inspect largest disagreement** 跳到算法分歧最大的点。高亮表示不同步骤的结果相差至少 4 个体素。没有高亮的地方也可能错。
3. 打开 `outputs/demo/mark.html`，在左、右两幅图上沿同一纸层各选至少两个点，弯曲处多选几个点。用 **Preview the local input file** 核对后保存为 `anchors.json`。重新载入页面会清空未保存的点。
4. 把自己的标记存为 `outputs/my-anchors.json`，然后执行下面的命令。每次都要使用新的输出目录。

```sh
python -m twoslices trace outputs/demo/scan.npy outputs/my-anchors.json outputs/mine
```

`sheet_001.tifxyz` 目录包含全局坐标的 X、Y、Z 三张浮点 TIFF 和元数据。`review.html` 可以离线打开，其中嵌入了本次扫描块的数据。请按数据许可保管，避免转发受限内容。

## 换用自己的 CT

以 `[Z, Y, X]` 顺序保存三维 `.npy` 数组，也支持附带数据的 8 位或 16 位 NRRD。只处理小范围裁剪，建议先从几百个体素见方的小块开始。对于本次 Scroll 1 实例标签数据的 NRRD，标记和追踪命令都要加 `--scroll1`。

```sh
python -m twoslices pick outputs/demo/scan.npy outputs/place.html --z 8 144 --axis x --origin 1000 2000 3000
```

- `--z` 后面是裁剪块内的两个切面序号，从 0 开始。`--origin` 是裁剪块起点的全局 Z、Y、X 坐标。
- 在 XY 切面上近似竖直的纸层选 `--axis x`，横向延伸的选 `--axis y`。每个横向位置需要有唯一的深度。出现折回时，请分段或换方向。
- 工具需要已知两端是同一张纸。它追踪的是纸张内部材料。精确找到书写面、展开整卷和辨认文字还需要其他步骤。

## 实测效果

预留 31 个来自同一卷的真实 CT 数据块，28 块能在两端找到合格标记，共 181 处曲面。每块内部先按曲面平均，然后对数据块平均。命中率和误跳率的分母是该方向确实能找到目标纸层的射线。连续误跳按列计算，指连续至少 6 个可评分位置落在同一张错误纸层。

| 方法 | 命中目标 | 误入其他层 | 连续误跳 |
| --- | ---: | ---: | ---: |
| 独立寻路 | 93.452% | 0.893% | 4.606% |
| 保留拟合与分层，关闭相邻路径信息传递 | 94.079% | 0.400% | 2.472% |
| Two Slices | 95.192% | 0.245% | 1.584% |

另一个共同采样网格统计了全部点，包括不含目标的射线和越界点。Two Slices 命中率为 92.182%，RectoBridge trace 为 87.188%。后者的误入率更低，为 0.212%，Two Slices 为 0.331%。这里测的是只有两端轮廓的条带，不能推断封闭孔洞的修复效果。使用 `python bench/check.py` 即可通过 Python 标准库从公开计数表重算这些指标。

[全部测试块](evidence/test/cubes.png) · [退步最大的一例](evidence/test/largest-increase.png) · [原始计数](evidence/test.csv)

## 署名与许可

项目所有者授权开展本项独立研究并公开成果。OpenAI Codex 完成算法研发、代码、实验和文档。尚未由独立研究者验证，也未在 VC3D 桌面端实测。原创代码和合成示例采用 [MIT](LICENSE) 许可。真实数据来自 [EduceLab-Scrolls](https://doi.org/10.48550/arXiv.2304.02084) 和 Vesuvius Challenge 实例标注，衍生图表遵守 [CC BY-NC 4.0 与署名要求](DATA.md)。
