# Compare bond lengths per Ge center

Compare one structure with a 200-frame trajectory on a common scale. Integrating over the second bond turns the ALTBC map into a one-dimensional profile.

[Download Python script](examples/bond_lengths.py){ .md-button download }

## Set up

[Get the example inputs](quickstart.md) and run from the repository root with ALTBC Analyzer 0.2.0. Both calculations use periodic images and the same 155°–180° angle window.

```{ .python }
--8<-- "bond_lengths.py:imports"
```

## Integrate over the second bond

Rows represent Ge–C. Multiplying each row by its bin width and summing removes that axis. The area under the remaining curve should equal the number of in-window ordered triplets divided by all Ge center observations.

```{ .python }
--8<-- "bond_lengths.py:compute"
```

## Compare the profiles

```{ .python }
--8<-- "bond_lengths.py:plot"
```

![Ge-centered profiles from the POSCAR and the trajectory](examples/bond_lengths.png){ .plot }

## Read the result

The areas are **6.0000** for the POSCAR and **5.8579** for the trajectory. A neighbor pair contributes twice, once in each order. These areas count ordered triplets per center, not coordination numbers.

Try a bin width of 0.04 Å. Peak heights may shift, but the integral should hold for an unchanged window. For the joint distribution, compare [counts with occupancy](frame_hits.md).
