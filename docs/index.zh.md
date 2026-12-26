# ALTBC Analyzer

中心原子两侧常出现怎样的长短键组合？角度限制三体关联（ALTBC）以 B 为中心，筛选夹角落在指定范围内的 A–B–C 三元组，再对两条键的长度做联合统计。

[快速上手](quickstart.md)  [命令行与 Python 接口](api.md)  [计数与占据率](frame_hits.md)
{ .paths }

## 单结构和 200 帧轨迹的键长分布

[![单结构和 200 帧轨迹的键长分布](examples/bond_lengths.png){ .plot }](bond_lengths.md)

曲线下的面积表示每个 Ge 中心对应的有序三元组数。 [计算两条曲线](bond_lengths.md)
{ .caption }

## 如何读图

横轴表示 A–B 距离，纵轴表示 B–C 距离。对角线上的两条键等长，偏离对角线的强度反映同一三元组内的长短键组合。程序对每对近邻按两种顺序计数，因此镜像区域表达相同的信息。

两例都以 Ge 为中心，角度范围为 155° 至 180°，分箱宽度为 0.02 Å。两图均未经平滑，各自除以本图的最大计数。点击图片可查看 600 dpi 的 PNG 原图。

| 单个结构 | 轨迹全部 200 帧 |
| :---: | :---: |
| [![单结构的 Ge 中心键长分布](assets/poscar_ge.png)](assets/poscar_ge.png) | [![轨迹的 Ge 中心键长分布](assets/trajectory_ge.png)](assets/trajectory_ge.png) |

可比较峰位和形状。由于两图分别归一化，无法凭颜色比较绝对丰度，也无法仅凭几何分布判断电子机制。该直方图未做三体体积归一化。

## 安装（Python 3.9 及以上）

使用 Git 和 pip 从 GitHub 安装 0.2.0 源码版。

```{ .bash .install }
python -m pip install "git+https://github.com/wangchr1617/altbc_analyzer.git@main"
```

已有源码时，在仓库根目录运行 `python -m pip install .` 即可。目前 `pip install altbc-analyzer` 从 PyPI 安装的是 0.1.0，不包含本手册使用的 0.2.0 命令行和示例。

按[快速上手](quickstart.md)获取输入并复现两张图。比较不同采样或归一化方式前，先查阅[命令行与 Python 接口](api.md)。
