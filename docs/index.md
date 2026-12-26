# ALTBC Analyzer

Which bond lengths occur together on opposite sides of a central atom? Angular-limited three-body correlation (ALTBC) collects A–B–C triplets in a chosen angle window around B and bins the two bond lengths together.

[Quickstart](quickstart.md)  [CLI and Python API](api.md)  [Counts and occupancy](frame_hits.md)
{ .paths }

## Compare a single structure with 200 frames

[![Compare a single structure with 200 frames](examples/bond_lengths.png){ .plot }](bond_lengths.md)

The area under each curve counts ordered triplets per Ge center. [Calculate both profiles](bond_lengths.md)
{ .caption }

## Read the map

The horizontal axis is the A–B distance and the vertical axis is the B–C distance. The diagonal represents equal lengths. Off-diagonal intensity shows unequal lengths within the same triplet. Each neighbor pair contributes both orders, so the two mirrored regions carry the same information.

Both examples select Ge centers, accept angles from 155° to 180° and use 0.02 Å bins. Each unsmoothed map is divided by its own maximum. Select an image for the original 600 dpi PNG.

| Single structure | Trajectory, all 200 frames |
| :---: | :---: |
| [![Ge-centered POSCAR map](assets/poscar_ge.png)](assets/poscar_ge.png) | [![Ge-centered trajectory map](assets/trajectory_ge.png)](assets/trajectory_ge.png) |

Compare peak positions and shape. Independent color scales cannot establish absolute abundance, and the geometry alone cannot identify an electronic mechanism. The histogram has no three-body volume correction.

## Install with Python 3.9 or newer

Use Git and pip to install version 0.2.0 from GitHub.

```{ .bash .install }
python -m pip install "git+https://github.com/wangchr1617/altbc_analyzer.git@main"
```

If you already have a checkout, run `python -m pip install .` from its root instead. The PyPI command `pip install altbc-analyzer` currently installs 0.1.0, which lacks the 0.2.0 CLI and examples used in this manual.

Follow the [quickstart](quickstart.md) to obtain the inputs and recreate both maps. See the [CLI and Python reference](api.md) before comparing different sampling or normalization settings.
