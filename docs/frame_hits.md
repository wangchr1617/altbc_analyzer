# How often does a bond pair appear?

One frame may contain many triplets in the same distance bin. Compare the number of occurrences with the fraction of frames that contain at least one.

[Download Python script](examples/frame_hits.py){ .md-button download }

## Set up

Use the [example trajectory](quickstart.md) from the root of the ALTBC Analyzer 0.2.0 checkout. Sampling every fifth frame selects indices 0 through 195.

```{ .python }
--8<-- "frame_hits.py:imports"
```

## Count repeated hits

Use identical edges and Ge centers for both estimators. Each cell in the occupancy grid can gain at most one hit per sampled frame.

```{ .python }
--8<-- "frame_hits.py:compute"
```

## Plot the two estimators

```{ .python }
--8<-- "frame_hits.py:plot"
```

![Ordered counts per frame and fraction of occupied frames with separate color scales](examples/frame_hits.png){ .plot }

## Read the result

Across 40 frames the grids sum to **67,774 ordered triplets** and **11,483 occupied bin–frame combinations**. Read the two color bars separately. The right-hand quantity cannot exceed one in any bin.

Change the stride to 1 and the expected count to 200. Compare the same bin across runs. Sampled frames may be correlated. See the [normalization rules](api.md#normalization).
