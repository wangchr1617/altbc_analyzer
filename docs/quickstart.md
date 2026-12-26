# Analyze a structure and a trajectory

## Get the inputs

The commands below use the repository's [examples](https://github.com/wangchr1617/altbc_analyzer/tree/main/examples). Start in a new directory. If you already have a checkout, go to its root and install it.

```bash
git clone https://github.com/wangchr1617/altbc_analyzer.git
cd altbc_analyzer
python -m pip install .
```

## Command line

Select Ge centers in one POSCAR, then accumulate every frame of the extended XYZ file. The CLI respects the input periodicity by default.

```bash
altbc examples/POSCAR --center Ge --bin-width 0.02 -o outputs/poscar_ge.png
altbc examples/trajectory.xyz --trajectory --stride 1 --center Ge \
  --bin-width 0.02 -o outputs/trajectory_ge.png
```

Each command writes a PNG, a raw `.npz` histogram and a `.json` report with the same stem. Check `frames` (1 and 200 for these inputs) and `in_range_triplets`. If the map is empty, check the cell, PBC flags, element names and both the angle and distance windows.

To isolate Te–Ge–Te, add `--neighbor Te`. Increasing `--stride` reduces the number of sampled frames. Increasing `--dpi` only changes image resolution.

## Python

Set periodic handling, stride and bin width explicitly to match the CLI. Run the two blocks in the same interpreter.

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

For the trajectory, `compute_grid()` streams frames. The grid sum in `counts` mode equals the number of ordered triplets in the displayed window.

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

See the [notebook](https://github.com/wangchr1617/altbc_analyzer/blob/main/examples/quickstart.ipynb) for interactive use and the [figure script](https://github.com/wangchr1617/altbc_analyzer/blob/main/examples/make_figures.py) for vector exports. Review [normalization options](api.md#normalization) before comparing maps.

[Compare profiles per Ge center](bond_lengths.md) using the same inputs.
