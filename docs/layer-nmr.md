# A sign reversal in isotopically layered diamond

[OffPath](../README.md) · [Global extrema](layer-optima.md) · [Angular controls](layer-control.md) · [Interfaces](interface-nmr.md) · [Calculation](../research/layer_nmr.py) · [Tests](../tests/test_layer_nmr.py)

Grow alternating ¹²C-rich and ¹³C-rich layers along [100]. Let $n$ count the atomic planes of **one** layer, so a period contains $2n$ planes. Compare the variance of the ¹³C NMR line with the field normal to the layers to its mean variance for two in-plane axes,

$$
D=M_{[100]}-\tfrac12(M_{[010]}+M_{[001]}).
$$

For the rigid dipolar crystal, **$D=0$ at one plane, $D>0$ at two and three, and $D<0$ at every greater thickness**. The result survives any convolution of the plane probabilities whose power transmission decreases with spatial frequency and preserves a nonzero fundamental. A symmetric one-plane blur actually makes the negative response larger.

![The axial kernel has one interior zero. The order of the normal and in-plane variances reverses between three and four planes.](figures/layers.png)

**What an experiment can test.** A repeatable negative signal for thicker layers, a [nine-direction check](layer-control.md) that removes a cubic background, and an [odd–even test of interface registration](interface-nmr.md) are accessible targets for a measurement study. The positive branch needs a concentration change within about 0.27 nm. Existing growth reports do not establish that capability. The stack in this calculation is an imposed isotope profile. There is no assumption of equilibrium ordering.

## An experiment at larger thickness

[Weng et al., Sec. II and Table III](https://ir.library.osaka-u.ac.jp/repo/ouka/all/84175/PhysRevB_104_5.pdf) report [100] CVD superlattices with nominal slabs of 1, 30 and 100 nm. The measurements were of acoustic propagation and thermal properties. We use the geometry for predictions. No NMR data from those specimens enter the calculation.

Use high and low ¹³C fractions of 0.99 and 0.00001 as nominal inputs from the quoted purities. A plane is $a/4=0.089175$ nm at $a=3.567$ Å. Table III maps SL1 to 12 planes per layer in a transport calculation. Nominal 1 nm is also close to 11 planes. We include both. SL30 is about 336 planes and for SL100 we use 1,122 planes, separate from the paper's shared thick-layer approximation. Build as many complete periods as fit nearest to 3 µm, starting high. The mounted model includes 0.5 mm of 1.1% material beneath the film, rounded to the nearest plane. It includes pairs spanning the interface and assumes uniform detection of **all** spins.

| Planes per layer | Periodic sharp $D$ | Free film $D$ | On substrate $D$ | On substrate $D_2$ | On substrate $B$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | −0.05415 | −0.05415 | −0.01151 | −0.03978 | ≈0 |
| 12 | −0.05034 | −0.05034 | −0.01070 | −0.03661 | +0.14634 |
| 336 | −0.00193 | −0.00193 | −0.00041 | −0.00133 | +0.00522 |
| 1,122 | −0.00058 | −0.00058 | −0.00012 | −0.00040 | +0.00156 |

Values in kHz², with the first high plane on A. Lattice and printing errors are below 0.00011 in the first two predictions and 0.00003 in the mounted ones. **They exclude experimental uncertainty.** Only about 21% of the spins in the nominal mounted geometry belong to the film. The near-zero entry has no resolved sign. $D_2$ and $B$ are defined in the [control calculation](layer-control.md#the-measurements).

A first experiment could use the near-1 nm geometry and a matching uniform film and bare substrate. Obtain an independent depth profile, strain and thickness uncertainty before comparing line moments. [Watanabe and Shikata](references.md#Watanabe2009) used SIMS on diamond superlattices. [Schätzle et al.](references.md#Schaetzle2023) illustrate the distinction between gas switching, incorporated concentration and profile resolution in a different reactor. A nominal thickness cannot determine the odd–even signal.

Measure the four body diagonals and the two in-plane face diagonals, then the remaining axial and face directions for the [cubic null and strain controls](layer-control.md#experimental-controls-and-failure-modes). Publish time-domain data, receiver dead time, spin recovery checks, integration windows, saturation and background subtraction. A common convolution with finite variance cancels in $D$. A shift between film and substrate that varies with orientation need not cancel. The [historical diamond residual](nmr-feasibility.md#an-external-check-in-diamond) exceeds these targets in a different angular comparison. The table sets scales for an experiment, without claiming detection.

## The lattice sum

Assume a [high-field secular dipolar model](dipolar.md#what-the-second-moment-counts) with uniform spin weights and conditional independence at distinct sites. Let $p_i$ denote the ¹³C fraction in plane $i$. Use cubic quarter-cell units, $t=x^2+y^2+z^2$ and omit the origin. From an A site the allowed displacements are all even with sum 0 modulo 4 or all odd with sum 3 modulo 4. Set

$$
a_j=\sum_{|x|=j}\frac{512}{t^5}\left[(t-3x^2)^2-(t-3y^2)^2\right].
$$

The in-plane axes are equivalent by interchange. For each fixed $x$, reflection of a transverse coordinate maps the odd displacement class from A to the one from B without changing the weight. The sum is also even in $x$. These facts allow averaging across *all* origins even for an odd number of planes in a period. They fail for some oblique fields, the origin of the [registry effect](layer-control.md#why-the-four-diagonals-distinguish-odd-and-even-widths).

For $p_i=p_0^\ast+\delta f_i$ with zero-mean $f$, a spatial or stationary average gives

$$
D=U\frac{\delta^2}{p_0^\ast}\sum_{j\ge0}a_j\,\mathbb E[f_i f_{i+j}],
\qquad U=\left[\frac{3}{4}\frac{\mu_0\hbar\gamma^2}{4\pi\,2\pi(a/\sqrt2)^3}\right]^2.
$$

Here $U\approx0.125966$ kHz² at $|\gamma|/(2\pi)=10.705$ MHz/T. The constant term cancels since the even and odd displacement sums separately vanish by cubic symmetry. At $j=0$ the two sites are distinct, so the probability is still $p_i^2$. The full model depends on the **pair law**. A profile alone cannot describe arbitrary correlations within planes.

## Why the sign switches only once

For equal high and low slabs take $f_i=\pm1$ and define $d_n(j)$ as the distance to $2n\mathbb Z$. The dimensionless response is

$$
H_n=\sum_{j\ge0}a_j[1-2d_n(j)/n]=-\frac2n\sum_{j\ge0}a_j d_n(j).
$$

The first coefficients are approximately $2.239,-2.567,-3.340,2.128,0.868$. Width one selects the two sublattices and cancels. Widths two and three give $6.3354$ and $0.3108$ within 0.0016. For **all** $n\ge4$, $d_n(j)=j$ through $j=4$ and $0\le d_n(j)\le j$ thereafter. Keep only the negative terms beyond four to bound the last sum below. Even after the entire omitted first moment, its lower bound exceeds **0.46**. This proves strict negativity. Dominated convergence gives $nH_n\to -2\sum j a_j$.

The same negative sign holds for irregular binary stacks in which every constant run lasts at least four planes and the density of interfaces is positive. If an adjacent pair changes sign with probability $\lambda$, then a $j$-step pair differs with probability $j\lambda$ through four steps and with probability at most $j\lambda$ thereafter. The same inequality applies, regardless of duty cycle.

### Why smoothing preserves the sign

Define the axial Fourier kernel $K(q)=\sum_{j\ge0}a_j\cos(jq)$ on $[0,\pi]$. Its endpoints vanish and it has **one** interior zero, in

$$
662\pi/2048 < q_\ast < 663\pi/2048.
$$

It is negative below that value and positive above. The response is the sum of $K$ against the nonnegative Fourier powers of the profile. For widths two and three all nonzero powers away from the endpoints lie above the crossing. At larger widths the lowest frequency $\pi/n$ lies below it. A nonincreasing power transmission multiplies the negative terms by at least its value at the crossing and the positive terms by at most that value. If this value vanishes, the remaining fundamental still gives a strict negative sign. This proves the claim for nonzero fundamental transmission. A convolution with strong secondary peaks need not qualify.

For symmetric weights $(\alpha,1-2\alpha,\alpha)$ with $0<\alpha\le1/4$, there is a stronger statement. The response becomes **more negative** at every $n\ge4$. To see this, write $\eta_j=1$ at $j=0\bmod 2n$, $-1$ at $j=n\bmod 2n$ and zero otherwise. The second difference of $d_n$ is $2\eta$. Applying the filter twice to the distance in the correlation formula changes the weighted sum by

$$
4\alpha(1-\alpha)\sum_j a_j\eta_j+
2\alpha^2\sum_j a_j(\eta_{j-1}+\eta_{j+1}).
$$

The first sum exceeds 1.22 using $a_0$, the largest absolute coefficient from 4 to 7, and all absolute coefficients from 8 on. The second has magnitude below 6.24 using $|a_1|$ and absolute coefficients from 3 on. Thus the change is positive throughout. This enhancement has a [global optimization counterpart](layer-optima.md).

## Bounding the infinite crystal

The pair weight has magnitude at most $2048/r^6$. In each FCC sublattice separately, balls of radius $d=7/5$ about the sites are disjoint. For sites beyond radius $R$, a point at radius $\rho$ inside such a ball satisfies $\rho>R-d$ and $\rho\le(1+d/R)r$. Integrating over the exterior in each of the two sublattices bounds the absolute coefficient error of order $p=0,1,2$ by

$$
E_p=\frac{4096(1+d/R)^{6-p}}{d^3(R-d)^{3-p}}
\begin{cases}
1 & p=0,\\
3/2 & p=1,\\
1 & p=2
\end{cases}
+\frac{N R^p}{10^{18}}.
$$

For the second derivative, the radial majorant gives $\sum x^2/r^6=\sum r^{-4}/3$ by cubic symmetry, eliminating a factor of three. $N$ counts retained displacements, each rounded down once. At $R=128$, $N=1,098,724$ and the three errors are below 0.000786, 0.148 and 12.316.

**Continuous frequency check.** The proof encloses cosines on the grid $i\pi/2048$ using [integer half angles](../research/pair_nmr.py). It adds table errors, floors and radial tails. Write $h=22/(7\cdot2048)$ and $L=\sum_{j\le R}j^2|\tilde a_j|+E_2$. Interpolation adds at most $h^2 L/8$ for values and $h L/2$ for the derivative by nearest-point comparison. The following strict bounds use outward errors.

| Grid coordinates, including the intervals between nodes | Bound |
| --- | --- |
| 0 to 14 | $K''<-39$ |
| 14 to 640 | $K<-0.012$ |
| 640 to 704 | $K'>10$ |
| 704 to 2034 | $K>0.0039$ |
| 2034 to 2048 | $K''>3$ |

In the endpoint intervals, bound each change in cosine by $\min(2,(14jh)^2/2)$ and include the curvature tail once. Both endpoint slopes vanish. One further sign evaluation on each side inside the increasing interval isolates the crossing. No finite sampling assumption about the omitted frequencies is needed.

### Finite films

With zero extension of the profile and $m=\sum p_i$, cubic cancellation gives $D/U=-\sum_j a_j\sum_i(p_{i+j}-p_i)^2/(2m)$. Evaluate the inner sum by expanding each difference as $j$ successive jumps. A pair of jumps $h$ planes apart occurs $\max(0,j-h)$ times in one order. The script correlates the sparse jumps, including both surfaces. A valid error on $D/U$ is the smaller of $E_0\sum p_i^2/m$ and $E_1\sum|p_i-p_{i-1}|/(2m)$, by the correlation inequality and telescoping respectively.

Run `python research/layer_nmr.py`. The [independent checks](../tests/test_layer_nmr.py) generate the conventional eight-site cell and compute both in-plane directions directly. [Figure source](../research/layer_figure.py).
