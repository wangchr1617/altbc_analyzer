# 分析单个结构与整条轨迹

## 获取输入

以下命令使用仓库中的[示例文件](https://github.com/wangchr1617/altbc_analyzer/tree/main/examples)。请从新目录开始。已有源码时直接进入仓库根目录安装。

```bash
git clone https://github.com/wangchr1617/altbc_analyzer.git
cd altbc_analyzer
python -m pip install .
```

## 命令行

先在 POSCAR 中选择 Ge 中心，再累加扩展 XYZ 文件的每一帧。命令行默认遵循输入文件的周期边界设置。

```bash
altbc examples/POSCAR --center Ge --bin-width 0.02 -o outputs/poscar_ge.png
altbc examples/trajectory.xyz --trajectory --stride 1 --center Ge \
  --bin-width 0.02 -o outputs/trajectory_ge.png
```

每条命令生成同名的 PNG、原始直方图 `.npz` 和报告 `.json`。检查 `frames`（上述输入分别为 1 和 200）以及 `in_range_triplets`。若图为空，请核对晶胞、周期标记、元素名、角度和距离范围。

若只看 Te–Ge–Te，加上 `--neighbor Te`。增大 `--stride` 会减少采样帧数。增大 `--dpi` 只改变图片分辨率。

## Python

显式指定周期处理、帧间隔和分箱宽度，使其与命令行一致。在同一个解释器中依次运行两段代码。

```python
from altbc_analyzer import ALTBCAnalyzer

single = ALTBCAnalyzer(
    "examples/POSCAR",
    center_element="Ge",
    apply_mic=True,
    grid_size=0.02,
)
counts = single.compute_grid()
print(single.stats)
single.save_grid("outputs/single.npz")
fig, ax = single.plot_grid("outputs/single.png", dpi=600)
```

分析轨迹时，`compute_grid()` 逐帧读取数据。在 `counts` 模式下，网格计数之和等于显示范围内的有序三元组数。

```python
trajectory = ALTBCAnalyzer(
    "examples/trajectory.xyz",
    filetype="MultiSystem",
    frame_interval=1,
    center_element="Ge",
    apply_mic=True,
    grid_size=0.02,
)
grid = trajectory.compute_grid()
assert grid.sum() == trajectory.stats["in_range_triplets"]
trajectory.save_grid("outputs/trajectory.npz")
fig, ax = trajectory.plot_grid("outputs/trajectory.png", dpi=600)
```

交互分析见[示例笔记本](https://github.com/wangchr1617/altbc_analyzer/blob/main/examples/quickstart.ipynb)，矢量图导出见[绘图脚本](https://github.com/wangchr1617/altbc_analyzer/blob/main/examples/make_figures.py)。比较不同图之前请先阅读[归一化选项](api.md#normalization)。

还可用同一组输入[比较每个 Ge 中心的键长分布](bond_lengths.md)。
