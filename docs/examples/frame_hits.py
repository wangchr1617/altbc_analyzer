# --8<-- [start:imports]
import matplotlib.pyplot as plt
import numpy as np

from altbc_analyzer import ALTBCAnalyzer

# --8<-- [end:imports]


# --8<-- [start:compute]
def histogram(mode):
    analyzer = ALTBCAnalyzer(
        "examples/trajectory.xyz",
        filetype="MultiSystem",
        center_element="Ge",
        apply_mic=True,
        frame_interval=5,
        grid_size=0.05,
        histogram_mode=mode,
    )
    grid = analyzer.compute_grid()
    return grid, analyzer.stats["frames"], analyzer.bin_edges


counts, n, edges = histogram("counts")
hits, m, other = histogram("occupancy")
assert n == m == 40 and np.array_equal(edges, other)
assert np.all(hits <= counts) and hits.max() <= n
print(counts.sum(), hits.sum(), n)
# --8<-- [end:compute]

# --8<-- [start:plot]
fig, axes = plt.subplots(1, 2, figsize=(7, 3.7), layout="constrained")
titles = ["Triplets per frame", "Fraction of frames"]
for ax, grid, title in zip(axes, [counts, hits], titles):
    mesh = ax.pcolormesh(edges, edges, grid / n, cmap="magma", vmin=0)
    ax.set(aspect="equal", xlabel="A–Ge (Å)", title=title)
    fig.colorbar(mesh, ax=ax, orientation="horizontal", shrink=0.85)
axes[0].set_ylabel("Ge–C (Å)")
fig.savefig("frame_hits.png", dpi=200)
# --8<-- [end:plot]
