# 命令行与 Python 接口参考

## `altbc`

```bash
altbc --help
```

| 参数 | 默认值 | 含义 |
| --- | --- | --- |
| `input` | 必填 | ASE 可读取的结构或轨迹。 |
| `-o`、`--output` | `altbc.png` | PNG 路径。命令行同时写出 NPZ 和 JSON 文件。 |
| `--trajectory` | 关闭 | 从第 0 帧起逐帧读取。关闭时调用 ASE 的单结构 `read`。 |
| `--stride` | `1` | 正整数帧间隔。取值不为 1 时必须开启 `--trajectory`。 |
| `--center`、`--neighbor` | 全部 | 按元素分别筛选中心 B 和两侧的 A、C。 |
| `--no-pbc` | 关闭 | 将结构视为有限团簇，忽略周期标记。 |
| `--cutoff` | `4.0` | 每个近邻到中心的距离必须严格小于该值（Å）。 |
| `--theta-min`、`--theta-max` | `155`、`180` | 夹角上下限，含端点，单位为度，取值在 0 至 180 之间。 |
| `--xmin`、`--xmax` | `2.5`、`3.8` | 两轴共用的距离范围（Å）。最后一格包含上边界。 |
| `--bin-width` | `0.02` | 分箱宽度（Å），须为正，每轴最多 4096 格。 |
| `--mode` | `counts` | 统计每个有序三元组。选择 `occupancy` 时每帧每格最多记一次。 |
| `--normalization` | `max` | 绘图可选 `max`、`density`、`per_center` 或 `none`。 |
| `--log` | 关闭 | 对正值使用对数色标，屏蔽零值。 |
| `--dpi` | `600` | 图像分辨率，至少为 72。 |

## `altbc_analyzer.ALTBCAnalyzer`

`ALTBCAnalyzer` 是 `ALTBC_Analyzer` 的别名。包还导出 `NeighborList` 和 `__version__`。构造函数保留 Python 接口的历史默认值。处理周期结构时应设 `apply_mic=True`，读取轨迹全部帧需设 `frame_interval=1`。

```text
ALTBCAnalyzer(filename, filetype="SingleSystem", frame_interval=10,
              center_element=None, xmin=2.5, xmax=3.8, grid_size=0.001,
              cutoff=4.0, theta_min=155, theta_max=180, apply_mic=False,
              apply_half=False, savegrid=False, *, neighbor_element=None,
              histogram_mode="counts", pair_block_size=256)
```

轨迹使用 `filetype="MultiSystem"`。`grid_size` 指定分箱宽度。分析需要完整近邻列表，须保持 `apply_half=False`。`pair_block_size` 限制比较键对时每批处理的行数。`savegrid=True` 将原始整数网格以逗号分隔写入 `grid.txt`，也可传入其他路径。

### 数据与绘图

- `read_structures()` 将所选帧读入列表。`generate_neighbor_list(atoms)` 返回中心索引、近邻索引和距离。
- `compute_altbc()` 返回经角度筛选的三元组 pandas DataFrame，包括绘图距离范围外的记录。列包括 `A`、`B`、`C`、`AB`、`BC`、`angle_ABC`、六个镜像平移分量和从零开始的源帧号 `frame`。
- `compute_grid()` 清空计数后逐帧累加，返回原始整数网格，行对应 BC、列对应 AB。`stats` 记录帧数、中心观测数和三元组数。`save_grid(filename)` 将 `grid`、`bin_edges` 和 JSON 格式的 `metadata` 压缩保存为 NPZ。
- `plot_grid(output=None, *, dpi=400, normalization="max", cmap="Blues", ax=None, title=None, log_scale=False, recompute=False)` 复用网格，返回 Matplotlib 图与坐标轴。更改输入数据后用 `recompute=True` 重新计算。
- `plot_scatter(output=None, *, dpi=400, ax=None, title=None)` 将选中三元组全部载入内存，返回图与坐标轴。长轨迹宜使用网格图。

### 归一化 {#normalization}

`normalized_grid(normalization="max")` 在浮点副本上做变换，保留原始直方图。

- `max` 除以峰值，`none` 保留原值。
- `density` 除以窗口内的计数总和与各格面积。非空分布在窗口内积分为 1。
- `per_center` 除以所有帧的选中中心总数和各格面积，仅适用于 `counts` 模式。

## `altbc_analyzer.neighbor_list`

`NeighborList(cutoff, apply_mic=False, apply_half=False)` 提供 `geometry(atoms)`，返回包含 `i`、`j`、`distance`、`vector` 和 `shift` 的 `NeighborData`。启用周期处理后，周期方向上截断距离以内的所有镜像都参与近邻筛选。`find_neighbors(atoms)` 仅返回两组索引和距离。

给定晶胞矩阵，`get_determinant(box)` 和 `get_thickness(box)` 分别返回行列式和三组对面间距。`get_area(a, b)` 返回平行四边形面积。`apply_minimum_image_convention(box, x12, y12, z12)` 返回三斜晶胞中的最小镜像矢量。`apply_minimum_image_convention_one(value)` 将单个分数坐标分量折回 `[-0.5, 0.5)`。
