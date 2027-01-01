# Can changing the isotope probabilities save the response model?

[OffPath](../README.md) · [Frozen test](window.md) · [Profile statistics](../data/carbon/profile.csv) · [Calculation](../research/profile_bounds.py)

**Changing the count distribution alone is insufficient in the first 50% scan.** A seven-bin test excludes every distribution of the three-neighbour count with mean 1.5 at response ratio $R\le1.70$ in the model below. It does not exclude every physically plausible response. In particular, changing the baseline or the spin populations is a different relaxation.

These tests are **exploratory**. We examined the [primary results](window.md) before choosing the wing threshold, bins and scores. The shapes were selected on Fig. 2(b) by searching symmetric partitions and linear combinations with a positive separation margin, then rounding the coefficients. The replay verifies the displayed inequalities directly, without running a fitting algorithm. No sampling uncertainty or significance is inferred.

Use the same clipped scan, peak and signed integrals as the frozen test. Include the [324 tensor scenarios](joint-harmonics.md#what-changes-when-the-tensor-varies) at each field, one tensor at a time. This is a finite sensitivity grid. Values between grid points, covariance of tensor estimates, spin polarization and sector-specific kernels remain outside the check. The spin spectra and comparisons use double precision. Only the **frequency shifts** are exhausted by an event enumeration. The grid raises the binomial 50% central ceiling to 0.40285, still below both observed intervals.

## Central area versus wings

Write $C,W$ for the central fraction within $A/6$ of the peak and the fraction at distances at least $3A/4$, with $A=131.14$ MHz. Use $r$ equal to the smallest signed $C/W$ over the four baseline choices. For shift $s$, write $C_k,W_k$ for the corresponding masses in sector $k$ before dividing by observed area.

For a fixed count law $P$, put $a_k=P_k(C_k-rW_k)$. Gains $1\le d_k\le R$ can give nonnegative contrast at that shift only if

$$
R\sum_k (a_k)_+\ \ge\ \sum_k(-a_k)_+ .
$$

Equality at a shift with no signal in either band conveys no information. Such terms cannot offset a strict deficit elsewhere. Minimize the required ratio over all shift events. This is a necessary test for any shared broadening, by integration. A successful shift need only pass this one inequality. It need not match other measurements.

| Trace | Minimum $C/W$ | Necessary $R$ for binomial occupancy | Necessary $d_0/d_2$ at 50% |
| --- | ---: | ---: | ---: |
| 50%, Fig. 2(b) | 6.44555 | ≥8.168 | ≥8.068 |
| 50%, Fig. 3 | 3.22691 | ≥3.340 | ≥3.298 |
| 25%, Fig. 2(b) | 4.04702 | ≥1 | |
| 25%, Fig. 3 | 5.68337 | ≥1 | |

Here $d_k$ includes sampling and integrated optical area per centre. The wing test is particularly sensitive to baseline restoration. Fig. 3 uses the more permissive endpoint. The 25% results set no extra lower bound.

**Why compare zero and two neighbours?** The script checks, at every shift in all 50% scenarios,

$$
C_k\le1.001W_k\quad(k=1,2,3),\qquad W_2\ge0.494C_0.
$$

Weight by $P_kd_k$ and integrate to obtain

$$
r\le1.001+\frac{P_0d_0}{0.494P_2d_2}.
$$

Thus increasing only the zero-neighbour sector relative to two can evade this particular constraint when the probabilities are fixed. The last column also applies to three distinct fixed independent site probabilities $u_i$ with sum $1.5$. Indeed $P_2-3P_0=1.5-2\sum_{i<j}u_i u_j\ge0$. This proof does not cover local concentration varying across the sampled volume. A separate [single-centre dataset](unden.md) illustrates that possibility.


## Beyond independent substitution

Fold the spectrum about the peak. Split the absolute distance in MHz at the radii below, from innermost to outermost. The last bin extends to each scan endpoint. Take the dot product of the fractional areas and the weights.

| Score | Radii in MHz | Weights |
| --- | --- | --- |
| Shape | 7, 9, 29, 55, 95, 157 | (4, 29, 62, 25, −9, −135, −1000) / 1000 |
| Pair | 22, 50, 90, 120, 160 | (20, 17, −17, −35, −85, −205) / 20 |

The first score gives little reward to a very narrow central spike. For some tensors, shifts that put such a spike at the centre clip both outer satellites. Concentration in the shoulders between 9 and 29 MHz costs more area in the wings. This is information that a single central integral loses.

For each shift, compute the unnormalized weighted mass $S_k$ and total displayed mass $T_k$. To test a score threshold $y$, replace $C_k-rW_k$ above with $S_k-yT_k$. At the fixed mean it is sufficient to check all two-count laws by the [finite-window argument](window.md#why-a-continuous-unknown-broadening-reduces-to-a-finite-check). For the maximum at fixed $R$, check gain corners. Empty scans are omitted.

The signed score in Fig. 2(b) at 50% is **0.00570 to 0.00674**. To guard against negative signal, set the negative parts of the trace to zero and renormalize. The change in any score is at most the range of its weights times the negative area divided by signed area. Indeed the signed distribution equals $(1+n)$ times the normalized positive part minus $n$ times the normalized negative part. Apply this correction separately on each baseline.

| Trace | Conservative lower bound after removing negatives | Mean only, $R\le1.70$ maximum | Required $R$, at least |
| --- | ---: | ---: | ---: |
| 50%, Fig. 2(b) | +0.00463 | +0.000194 | 1.903 |
| 50%, Fig. 3 | −0.01806 | +0.04027 | 1 |
| 25%, Fig. 2(b) | −0.00583 | +0.03650 | 1 |
| 25%, Fig. 3 | −0.00179 | +0.04631 | 1 |

Only the first curve fails this more permissive test. The gap is small on the scale of total area. A redistribution of about 0.42% of the mass between extreme bins would be comparable to the gap. A pedestal is a different perturbation from removing negatives. The experiment would have to constrain both.

## A separate test for future calibrated scans

At 50%, the mean pair correlation in a retained triple of isotope signs is $\rho=(4(P_0+P_3)-1)/3$. Add the restriction $\rho\le0.6$ to the fixed-mean laws. The vertices of the cut polytope are among the original vertices and intersections of their connecting segments with the cutting plane. Repeat the score calculation on this finite list.

In the geometry of the first 50% scan, the **pair score** is below 0.002 for all these laws at $R\le1.70$. The plotted reductions all exceed 0.050 after the conservative negative-area allowance. If a calibrated experiment in this geometry satisfied the response model and crossed this threshold, it would require $\rho>0.6$. With uniform sampling of both sublattices and all nitrogen directions, the [bulk dipolar prediction](pair-nmr.md) would then exceed its independent reference by more than 12.30% for the specified seven-direction combination.

**The stronger shape test already rejects this model on the first plotted scan.** Applying the pair implication to that scan as evidence of clustering would be inconsistent. Also, the published axial optical measurement does not establish representative orientation sampling. The comparison suggests testing model adequacy before attempting a local-to-bulk prediction.
