# Can NMR tell which atomic planes carry the interfaces?

[OffPath](../README.md) · [Layer model](layer-nmr.md) · [Angular combinations](layer-control.md) · [Calculation](../research/interface_nmr.py) · [Tests](../tests/test_interface_nmr.py)

Successive pairs of [100] planes in diamond have their nearest bonds along opposite projected diagonals. Shifting the concentration profile by one atomic plane can reverse an NMR contrast. **Four line variances estimate a signed sum of squared concentration jumps. Two more reduce the worst-case contribution of other separations to below 0.47% of the total squared jumps.** The result allows irregular layer thicknesses.

![Projected bonds, registry-dependent contrast and cancellation between opposite registries](figures/registry.png)

Use the [high-field dipolar model](layer-nmr.md#the-lattice-sum). Plane zero belongs to the A sublattice. Let $p_i$ be the ¹³C concentration in plane $i$, $u_i=p_i-p_{i-1}$ and $m=\sum_i p_i>0$. Sum over an even number of planes spanning a full period, doubling an odd period. For a finite stack extend $p$ by zero and include both surfaces. Define

$$
T=\frac{\sum_i(-1)^i u_i^2}{m},\qquad V=\frac{\sum_i u_i^2}{m}.
$$

$T$ contrasts jumps **into even planes** with jumps into odd planes. $V$ sets the error scale. A vanishing $T$ is compatible with many interfaces. Swapping the labels of the two plane classes reverses the convention. Absolute assignment needs a crystallographic reference.

## A readout with a worst-case error

Use the [four body diagonals](layer-control.md#the-measurements) to form $B$. Two additional in-plane measurements along $[011]$ and $[01\bar 1]$ give $Q_{yz}=3(M^+_{yz}-M^-_{yz})/7+27B/28$. Divide the indicated combination by its response per unit $T$. The script uses the unrounded denominators.

| Combination | kHz² per unit $T$ | Geometric error in $T$ | Extra error per kHz² of individual variance error |
| --- | ---: | ---: | ---: |
| $B$ | +4.212055 | $\le0.032\,V$ | 0.238 |
| $B-Q_{yz}/0.3138$ | −8.479421 | $\le0.0047\,V$ | 0.567 |

Units assume $a=3.567$ Å and $|\gamma|/(2\pi)=10.705$ MHz/T. The last column is an upper bound from the sum of absolute weights. The six-direction choice suppresses the third lag, the largest contaminant. It amplifies measurement errors more. Both combinations require alignment. A tilted cubic contribution cancels in $Q_{yz}$ alone, and can survive in $B$. Uniform additive variance cancels in both. The bounds exclude experimental and model errors except where explicitly added.

The six-direction row equals twice the [adjacent-pair estimator](layer-control.md#an-adjacent-plane-measurement-from-six-directions) because $T=2\eta$. The absolute error in $T$ is therefore also below **0.000039**, independently of $V$. Use the smaller of the two bounds. The $V$ bound is especially useful for thick layers and weak gradients.

### A decision with unknown registry populations

Consider large regions of the same sharp 12-plane stack on opposite registries. Ignore lateral boundaries in the limit of vanishing interface area per unit volume. Let $w$ be the fraction on the positive registry. For equal composition and detection per spin, $V=0.1649950$ at the nominal concentrations and $T=(2w-1)V$. For a film without substrate and an **assumed** per-direction error of at most 0.01 kHz², the six-direction estimate differs from $T$ by at most 0.00571 using the absolute bound. Its sign must be positive for $w>0.518$ and negative for $w<0.482$. Four directions suffice outside 0.476 to 0.524. For actual data, infer the sign only if the **observed** estimate clears the corresponding error bound.

A mixture in equal proportions cancels $B$ exactly even at perfect local registry. In-plane roughness on atomic scales does not obey this macroscopic mixture calculation. Apply the result to a measured profile only with evidence for the assumed in-plane independence. If only $0\le p_i\le1$ is known, the loose $V\le 2$ follows by bounding each squared jump by the sum of its two concentrations.

## Why the estimate works for arbitrary profiles

For odd $j$, let $A_j=\sum_i(-1)^i p_i p_{i+j}$. The [bond calculation](layer-control.md#why-the-four-diagonals-distinguish-odd-and-even-widths) gives a response $U\sum_{j\text{ odd}} b_j A_j/m$, where $U$ is the dipolar variance unit. For the six directions use the same linear combination of the two kernels. In both cases $2A_1=mT$. For every odd $j$,

$$
2 A_j=-\sum_i(-1)^i(p_{i+j}-p_i)^2,\qquad
|2 A_j|\le j m V.
$$

The square terms cancel under an odd translation. Expand the difference as a sum of $j$ jumps. Each cross product at separation $h$ occurs $j-h$ times with alternating signs, so odd $h$ cancels and even $h$ contributes just one copy before the factor of two. Cauchy–Schwarz bounds each staggered product sum by $m V$. The diagonal term and the $(j-1)/2$ surviving separations give the factor $j$. The linear growth is important for controlling faraway planes.

Take the computed coefficients $\tilde b_j$ through radius 128 and bound $\sum j|b_j-\tilde b_j|$ by $E_1$ using the [radial tail](layer-nmr.md#bounding-the-infinite-crystal) and absolute filter weights. The envelope holds for both kernels since the signed odd-step sum doubles the positive half of a symmetric radial bound. Division by $U\tilde b_1/2$ gives the geometric error bound

$$
\frac{V}{|\tilde b_1|}\left(E_1+\sum_{j\ge3} j|\tilde b_j|\right).
$$

It includes error in the first coefficient itself. Run `python research/interface_nmr.py`. [The tests](../tests/test_interface_nmr.py) compare with six directly computed three-dimensional angular sums on an asymmetric profile, reverse the second sublattice displacements and exhaust binary profiles through length eight.

## Use six measured variances

From the repository root, run `cd research` and start Python. The example uses **simulated** periodic 12-plane moments in kHz², rounded after a direct radius-128 calculation. Replace them by full central variances in the indicated order. The absolute error budget here is illustrative.

```python
from interface_nmr import interface_interval

body = [14.2054, 14.2054, 12.8289, 12.8289]
faces = [10.6845, 10.7048]
print(interface_interval(body, faces, error=0.001))
# (0.16437859276209557, 0.1655897109196721)
```

Body order is $(1,1,1),(1,-1,-1),(1,1,-1),(1,-1,1)$. Face order is $(0,1,1),(0,1,-1)$. The interval contains the actual $T=0.1649950$ to the precision shown. The routine intersects the two bounds and the physical range. An empty intersection raises an error. This checks consistency of these statistics only. Agreement does not validate the full model. With just four measurements omit `faces`. An independently known upper bound on $V$ can be supplied as `jump_bound`. The [example test](../tests/test_interface_nmr.py) recomputes all six inputs from the bonds. [Figure source](../research/layer_figure.py).
