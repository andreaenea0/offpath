# Prospective test of the one-stencil explanation

This protocol fixes the point, entries and comparison before the new four-cell force evaluations. The calibration data are [already public](https://github.com/andreaenea0/offpath/tree/91ae109f0e44ee9f0be9e60428d9e17a061f8dc6/data/cp2k).

## Question

The [path null space](locality.md#how-large-a-change-matters) leaves one scalar wavevector dependence per Cartesian component of a same-site block. With $(x,y,z)=2\pi q$ it is

$$
g(q)=\sin x+\sin y+2\sin z-\sin(x+z)-\sin(y+z).
$$

Suppose the *entire* observed imaginary zy response is proportional to this stencil. This is a strong, falsifiable assumption. The null-space theorem itself places no such requirement on a new electronic calculation.

## Prediction

Keep site 8 and the archived geometry of mp-2951. Go from $q_3=(1,1,1)/3$ to $q_4=(2,2,1)/4$. The new point is dictated by the [two-plane calculation](four.md). The ratio must be $4/(3\sqrt{3})$. At 600 Ry with 0.010 Å shifts, the three-cell estimates of $\mathrm{Im}\,D_{zy}$ and $-\mathrm{Im}\,D_{yz}$ are 0.323860 and 0.322890 THz². The corresponding four-cell predictions are **0.24931 and 0.24856 THz²**, respectively.

Run four independent CP2K single points with opposite y and z displacements at 600 Ry, retaining the [earlier electronic settings](probe.md#calculation-and-replay) including Γ sampling in the new supercell. Project all four images with phases $1,-i,-1,i$. Report both responses separately, relative deviations from their predictions, the difference between the two estimates and the summed force derivative for each column. No fitting to the four-cell calculation. No discretionary change of site, component or sign.

A discrepancy tests the model **at these settings**. The two supercells also change electronic sampling and grid shape. This experiment cannot isolate those effects, establish a range cutoff or prove that a phonon frequency is wrong. Agreement at two points would leave many possible stencils.
