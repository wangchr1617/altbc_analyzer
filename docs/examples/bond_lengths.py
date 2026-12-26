# --8<-- [start:imports]
import matplotlib.pyplot as plt
import numpy as np

from altbc_analyzer import ALTBCAnalyzer

# --8<-- [end:imports]


# --8<-- [start:compute]
def marginal(path, kind):
    analysis = ALTBCAnalyzer(
        path,
        filetype=kind,
        frame_interval=1,
        apply_mic=True,
        center_element="Ge",
        grid_size=0.02,
        theta_min=155,
    )
    counts = analysis.compute_grid()
    edges = analysis.bin_edges
    widths = np.diff(edges)
    density = analysis.normalized_grid("per_center")
    profile = widths @ density
    total = counts.sum() / analysis.stats["center_observations"]
    assert np.isclose(profile @ widths, total)
    print(analysis.stats["frames"], round(total, 4))
    return profile, edges


single = marginal("examples/POSCAR", "SingleSystem")
trajectory = marginal("examples/trajectory.xyz", "MultiSystem")
# --8<-- [end:compute]

# --8<-- [start:plot]
fig, ax = plt.subplots(figsize=(7, 3.4), layout="constrained")
for data, color, label in [
    (single, "#ac4826", "POSCAR"),
    (trajectory, "#12608a", "Trajectory (200 frames)"),
]:
    ax.stairs(*data, color=color, lw=2, label=label)
    ax.stairs(*data, color=color, fill=True, alpha=0.09)
ax.set(
    xlabel="A–Ge distance (Å)",
    ylabel="Ordered triplets / Ge / Å",
    xlim=(2.5, 3.8),
    ylim=(0, None),
)
ax.spines[["right", "top"]].set_visible(False)
ax.legend(frameon=False)
fig.savefig("bond_lengths.png", dpi=200)
# --8<-- [end:plot]
