# CLI and Python reference

## `altbc`

```bash
altbc --help
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `input` | Required | Structure or trajectory readable by ASE. |
| `-o`, `--output` | `altbc.png` | PNG path. The CLI also writes NPZ and JSON companions. |
| `--trajectory` | Off | Stream frames from index 0. Otherwise use ASE's single `read` call. |
| `--stride` | `1` | Positive integer frame interval. A non-unit stride requires `--trajectory`. |
| `--center`, `--neighbor` | All | Select B and both outer atoms respectively, by element. |
| `--no-pbc` | Off | Treat the structure as a finite cluster, ignoring periodic flags. |
| `--cutoff` | `4.0` | Each neighbor must be strictly closer than this distance (Å). |
| `--theta-min`, `--theta-max` | `155`, `180` | Inclusive angle limits in degrees, between 0 and 180. |
| `--xmin`, `--xmax` | `2.5`, `3.8` | Shared distance window for both axes (Å). The final bin includes the upper edge. |
| `--bin-width` | `0.02` | Positive bin width in Å. At most 4096 bins per axis. |
| `--mode` | `counts` | Count every ordered triplet, or use `occupancy` for at most one hit per bin per frame. |
| `--normalization` | `max` | Choose `max`, `density`, `per_center` or `none` for plotting. |
| `--log` | Off | Use logarithmic colors for positive bins and mask zeros. |
| `--dpi` | `600` | Image resolution, at least 72. |

## `altbc_analyzer.ALTBCAnalyzer`

`ALTBCAnalyzer` aliases `ALTBC_Analyzer`. The package also exports `NeighborList` and `__version__`. The constructor retains historical Python defaults. In particular, set `apply_mic=True` for a periodic input and `frame_interval=1` to include every trajectory frame.

```text
ALTBCAnalyzer(filename, filetype="SingleSystem", frame_interval=10,
              center_element=None, xmin=2.5, xmax=3.8, grid_size=0.001,
              cutoff=4.0, theta_min=155, theta_max=180, apply_mic=False,
              apply_half=False, savegrid=False, *, neighbor_element=None,
              histogram_mode="counts", pair_block_size=256)
```

Use `filetype="MultiSystem"` for trajectories. `grid_size` is the bin width. Keep `apply_half=False` because both neighbors are needed. `pair_block_size` bounds the rows processed together when comparing bonds. `savegrid=True` writes comma-separated raw integers to `grid.txt`, or pass a path to choose a different file.

### Data and figures

- `read_structures()` loads the selected frames into a list. `generate_neighbor_list(atoms)` returns center indices, neighbor indices and distances.
- `compute_altbc()` returns a pandas DataFrame of angle-selected triplets, including those outside the plot window. Columns include `A`, `B`, `C`, `AB`, `BC`, `angle_ABC`, six image shifts and the zero-based source `frame`.
- `compute_grid()` streams frames, resets counts and returns a raw integer grid indexed by row (BC) and column (AB). `stats` records frame, center and triplet counts. `save_grid(filename)` writes compressed `grid`, `bin_edges` and JSON `metadata` to NPZ.
- `plot_grid(output=None, *, dpi=400, normalization="max", cmap="Blues", ax=None, title=None, log_scale=False, recompute=False)` reuses the grid and returns a Matplotlib figure and axes. Set `recompute=True` after changing input data.
- `plot_scatter(output=None, *, dpi=400, ax=None, title=None)` materializes all selected triplets and returns a figure and axes. Prefer the grid for long trajectories.

### Normalization {#normalization}

`normalized_grid(normalization="max")` transforms a floating-point copy. The raw histogram is preserved.

- `max` divides by the peak. `none` leaves the values unchanged.
- `density` divides by the window total and each bin's area. A nonempty map integrates to one.
- `per_center` divides by the sum of selected center counts across frames and the bin area. It requires `counts` mode.

## `altbc_analyzer.neighbor_list`

`NeighborList(cutoff, apply_mic=False, apply_half=False)` exposes `geometry(atoms)`, which returns `NeighborData` with `i`, `j`, `distance`, `vector` and `shift`. With periodic handling enabled, all images within the cutoff along periodic directions are eligible. `find_neighbors(atoms)` returns only the two indices and distances.

For a cell matrix, `get_determinant(box)` and `get_thickness(box)` return the determinant and three face-to-face heights. `get_area(a, b)` returns the parallelogram area. `apply_minimum_image_convention(box, x12, y12, z12)` returns a minimum-image vector for a triclinic cell. `apply_minimum_image_convention_one(value)` wraps one fractional component into `[-0.5, 0.5)`.
