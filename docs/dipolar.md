# Can an NMR rotation curve hide the sign of isotope order?

[OffPath](../README.md) · [Local counts](nv-parity.md) · [Pair bound](pair-nmr.md) · [Lattice sums](../research/dipolar.py) · [Sign reversal](../research/dipolar_mimic.py) · [Tests](../tests/test_dipolar.py)

Consider diamond with equal numbers of ¹²C and ¹³C. Does every atom have exactly two neighbours of each isotope? Call the four neighbours a tetrahedron. Its six edges join second neighbours in diamond, the nearest pairs within each fcc sublattice.

**Every perfect two-and-two texture has a counterpart with the same cubic average of the dipolar second moment at every field angle. In the counterpart every tetrahedron violates the rule.** Even the sign of the edge correlation reverses.

| Bulk ensemble | Violating tetrahedra | Same-isotope edges | Mean sign product $\rho$ |
| --- | ---: | ---: | ---: |
| Any perfect texture | 0% | $1/3$ | $-1/3$ |
| Matching mixture of three periodic textures | 100% | > 68.92% | > 0.3784 |

The matching fractions depend on the target. Each texture has 50% ¹³C on each sublattice. The result holds for stationary bulk statistics, including periodically repeated patterns sampled at a uniform origin. It concerns a high-field, high-temperature spin model. It gives no evidence that these textures occur in a grown crystal.

**Cubic averaging is essential.** For a field direction $\mathbf n$, average $M_2(g\mathbf n)$ over the 24 proper cubic rotations $g$. Equivalently, measure an equal mixture of the corresponding domains with registered cubic axes and a common line centre. Both ensembles undergo this average. Their curves then agree pointwise. For a single oriented texture the proof matches two direction-family averages. It leaves open whether additional angles resolve the individual texture. Line shapes, higher moments and local counts can still carry information.

## A test with seven field directions

Measure the second central moment in Hz² of the complete, area-normalized line at each field direction. Average the three cubic axes to get $A$ and the four unoriented body diagonals to get $B$. Average the moments of separately centered lines. A single representative of each family can give a biased answer in a textured crystal.

Compare $D_c=B+cA$ with $D_c^0$ for independent half occupation on the same ideal lattice. For **every** stationary texture satisfying the rule on both sublattices, the fractional change lies within the following open intervals.

| $c$ | Lower bound on $(D_c-D_c^0)/D_c^0$ | Upper bound | Calibration |
| ---: | ---: | ---: | --- |
| −1 | −3.34% | −2.24% | Cancels a common additive variance |
| +0.41114 | −3.498% | −3.497% | Requires absolute moments |

With the nominal carbon constants below, $D_{-1}^0\simeq6.583$ kHz². The smallest guaranteed separation from the independent expectation exceeds $0.147$ kHz². The first row survives convolution with an orientation-independent kernel of finite variance. The second row suppresses sensitivity to the unknown stacking sequence. A common extra variance $v$ shifts it by $1.41114v$.

An uncertainty interval disjoint from a row rejects the perfect rule **under these assumptions**. An interval missing zero rejects the independent expectation, subject also to finite-sample fluctuations. A value inside both rows can still arise from a sample in which every tetrahedron violates the rule. The bounds describe model predictions. Experimental confidence intervals must be estimated separately.

## What the second moment counts

Use [Van Vleck's moment method](https://doi.org/10.1103/PhysRev.74.1168) for identical spin-½ nuclei, with uniform excitation and detection. In the rotating frame take the secular Hamiltonian in Hz,

$$
H/h_{\rm P}=\sum_{i<j} d_{ij}
\left[I_{iz}I_{jz}-\tfrac12(I_{ix}I_{jx}+I_{iy}I_{jy})\right],
\qquad
d_{ij}=\frac{\mu_0\hbar\gamma^2}{4\pi\,2\pi r_{ij}^3}
[1-3(\mathbf n\cdot\hat{\mathbf r}_{ij})^2].
$$

Here $\gamma$ is angular, $\mathbf n$ is the field direction and $r_{ij}$ is a physical distance. With $X=\sum_i I_{ix}$ and normalized Hilbert–Schmidt norm $\|O\|^2=\mathrm{Tr}(O^\dagger O)/\mathrm{Tr}(1)$, the line has zero mean and $M_2=\|[H/h_{\rm P},X]\|^2/\|X\|^2$. The commutator for one pair is $3i d_{ij}(I_{iy}I_{jz}+I_{iz}I_{jy})/2$. Distinct pair operators are orthogonal. Their squared norms are $9d_{ij}^2/32$, while $\|X\|^2=N/4$ for $N$ spins. Hence $M_2=9\sum_{i\ne j}d_{ij}^2/(16N)$. Isotropic scalar exchange commutes with $X$.

Use integer coordinates in units of $a/4$. Sublattice A consists of even triples of sum zero modulo four, B is its translate by $\tau=(1,1,1)$. For displacement $r=(x,y,z)$ write $t=x^2+y^2+z^2$ and $q=x^2y^2+y^2z^2+z^2x^2$. Averaging the squared angular factor gives the pair of weights

$$
w(r)=\left(\frac8t\right)^3\left(2-\frac{6q}{t^2},\,\frac{4q}{t^2}\right),
\qquad
C=\left[\frac34\frac{\mu_0}{4\pi}
\frac{\hbar\gamma^2}{2\pi(a/\sqrt2)^3}\right]^2.
$$

Put $s=+1$ for ¹³C and $-1$ for ¹²C. At half filling on each sublattice, the probability of a spin at the other end of a displacement conditional on a spin at the origin is $(1+\langle s_0 s_r\rangle)/2$. Average the two same-sublattice correlations for even displacements. Use A to B for odd displacements, since B to A gives the same sum by reversing the pair. Thus

$$
(A,B)=\tfrac C2(S+F),\qquad
S=\sum_{r\ne0}w(r),\qquad
F=\sum_{r\ne0}w(r)\langle s_0s_r\rangle ,
$$

where the displacements run from an A origin through the infinite diamond lattice. Independent occupation gives $F=0$. A fully spinful lattice gives $(A,B)=CS$.

## Why no stacking sequence can escape the intervals

The [tetrahedron constraint](nv-parity.md) sums the signs at $R$ and its translates by the three permutations $u_i$ of $(0,2,2)$ on A. The translations change sign on B. In wavevector units $2\pi/a$, every occupied Fourier mode must satisfy

$$
1+e^{i\pi(k_y+k_z)}+e^{i\pi(k_z+k_x)}+e^{i\pi(k_x+k_y)}=0 .
$$

Four unit phasors summing to zero occur in opposite pairs. Indeed the endpoints of two chords with opposite midpoints are negatives of one another unless both chords are diameters, which already gives opposite pairs. Pairing the first two terms makes $k_y+k_z$ and $k_y-k_z$ odd integers. Thus two coordinates are integers of opposite parity. Up to permutation and shifts by even integers the mode is $(1,u,0)$. These are the familiar lines of the [frustrated fcc antiferromagnet](https://doi.org/10.1103/PhysRevResearch.2.043278).

**The entire A–B correction vanishes.** For odd $r$, the vector $(-x,y,-z)$ is another A to B displacement with equal weight and opposite phase at $(1,u,0)$. Referencing B modes to their cell origins multiplies the sum by a common phase and leaves the cancellation intact. The pure lattice term $S$ still includes these neighbours.

The remaining autocorrelations are sums of Fourier characters weighted by squared amplitudes, with total weight one by Parseval. Hence $F$ is a convex combination of

$$
F(u)=\sum_{r\in{\rm A}\setminus\{0\}}w(r)(-1)^{x/2}\cos(\pi u y/2)
     =\sum_{m\ge0} f_m\cos(\pi m u).
$$

Group by $m=|y|/2$. For odd $m$ the terms cancel by swapping $x$ and $z$. For the linear combination $g_m=f_{m,111}+c f_{m,100}$, the whole range lies in $g_0\pm\sum_{m>0}|g_m|$. This covers continuous $u$ without interpolation or a mesh error. Choosing $c=0.41114$ nearly cancels $g_2$. The bound retains its residual and every higher layer. No optimality assumption enters the calculation.

### Beyond periodic repeats

Suppose the joint sign field is stationary under primitive translations and satisfies the rule almost surely. Taking the mean of each tetrahedron sum gives zero mean sign on each sublattice. Cut out an $L\times L\times L$ primitive box and wrap it periodically. Only a fraction $O(1/L)$ of its tetrahedra can violate the rule. By Parseval the spectral weight outside $|T(k)|<\delta$ is $O(1/(L\delta^2))$, where $T$ is the four-term Fourier symbol above. Indeed the squared norm of the wrapped tetrahedron sums is the integral of $|T|^2$ against that weight.

Both components of the pair kernel are absolutely summable. Their Fourier matrices in the primitive cell basis are continuous on a compact torus. On $T=0$ each is a scalar matrix by the A–B cancellation. Consequently each unit-vector quadratic form near this set approaches the stated intervals uniformly as $\delta\to0$. For fixed $\delta$, the contribution from outside the neighbourhood vanishes as $L\to\infty$. Each fixed-displacement correlation of the wrapped signs converges in expectation to the original correlation since the boundary fraction vanishes. Absolute summability permits the same limit for $F$. This proves the bounds without assuming an exact finite repeat.

## A sign reversal for every perfect texture

The Fourier argument gives a single rectangle containing **every** permitted correction $P=(F_{100},F_{111})$. Apply the absolute-coefficient bound to each component separately, including the tail and rounding errors below.

$$
-1.4461<F_{100}<-0.6463,\qquad
-4.1261<F_{111}<-3.7968 .
$$

Write $R=i u_1+j u_2+k u_3$, taking the zero coordinates of $u_1,u_2,u_3$ in $x,y,z$ order. Use the three [stripe patterns](pair-nmr.md) defined by $s_A(R)=g_n(i)$ and $s_B(R+\tau)=\epsilon g_n(i)$, where $g_n$ alternates a block of $n/2$ plus signs with a block of $n/2$ minus signs. Three vertices of each tetrahedron share the same $i$, so every tetrahedron violates the rule. Six of the twelve nearest fcc displacements change $i$ by one in absolute value. A unit shift flips a fraction $2/n$ of signs, giving $\rho=1-2/n$.

| $(n,\epsilon)$ | $F_{100}$ | $F_{111}$ | $\rho$ |
| --- | ---: | ---: | ---: |
| $(1024,-1)$ | 2.32209 | −92.29332 | 511/512 |
| $(2,+1)$ | −3.81663 | 49.70678 | 0 |
| $(4,+1)$ | 3.86214 | 82.71039 | 1/2 |

The entries are rounded finite sums. Let $P_j$ be the exact infinite-lattice points in these rows. For each corner $P$ of the rectangle, solve $\sum_j w_j(P_j-P)=0$ and $\sum_j w_j=1$. The [calculation](../research/dipolar_mimic.py) encloses the determinants in rational intervals. It checks every weight exceeds 0.0039, even allowing the full numerical errors.

| Corner $F_{100}$ | Corner $F_{111}$ | Lower bound on the smallest weight | Lower bound on $\sum_j w_j\rho_j$ |
| ---: | ---: | ---: | ---: |
| −1.4461 | −4.1261 | 0.0039 | 0.3796 |
| −1.4461 | −3.7968 | 0.0054 | 0.3784 |
| −0.6463 | −4.1261 | 0.0915 | 0.4437 |
| −0.6463 | −3.7968 | 0.0930 | 0.4425 |

All four corners lie strictly inside the same triangle. Barycentric weights are affine functions of the target, so the **whole rectangle** admits a positive mixture and the resulting $\rho$ exceeds 0.3784 throughout. For comparison, a two-and-two tetrahedron has two equal and four unequal edges. Each fcc edge occurs once among the tetrahedra centred on the other sublattice. Thus every perfect texture has $\rho=-1/3$.

**A local test separates the ensembles.** Erase one uniformly chosen vertex of a uniformly sampled tetrahedron. At half filling the [probability that all three remaining sites agree](pair-nmr.md) is $(1+3\rho)/4$. It is zero for every perfect texture and exceeds **53.38%** for its matching mixture. This prediction concerns actual isotope counts. Converting optical intensities to counts requires a separate [response model](nv-parity.md).

### Why the entire averaged curve agrees

The dipolar second moment is an even polynomial in the field components of degree at most four. The cubic average is invariant under permutations and changes of sign of the axes. Restricted to the unit sphere it is a linear combination of $1$ and $n_x^4+n_y^4+n_z^4$. Its values on an axis and a body diagonal determine the function. In particular, if $z=n_x^4+n_y^4+n_z^4$,

$$
\overline M_2(\mathbf n)=\frac{3z-1}{2} A + \frac{3(1-z)}2 B.
$$

The exact mixture reproduces both $A$ and $B$, hence this entire function. To realize the average by rotating textures, a cubic operation that sends $\tau$ to $-\tau$ modulo fcc translations is followed by translation by $\tau$, exchanging the sublattices. Weights refer to fractions of integrated spin signal in a mixture of bulk lines with a common centre. The calculation neglects interface terms. It makes no claim that a single finite periodic cell reproduces the mixture exactly.

### How close is the construction to maximal clustering?

For fixed $P$ let $\rho_*(P)$ be the supremum of the fcc correlation over stationary half-filled ensembles matching that cubic-average curve. The [independent Fourier bound](pair-nmr.md) gives the upper limit $U(P)=(F_{100}-0.04065F_{111}+5.96)/12$ with uniform positive slack. For the mixture just constructed, $U(P)-\sum_j w_j\rho_j$ is affine in $P$. The four corner checks bound it by 0.0132. Thus for **each** perfect target,

$$
U(P)-0.0132 < \rho_*(P) < U(P) < 0.457 .
$$

The gap bounds the possible improvement over this mixture in units of correlation. For the same-isotope pair fraction the gap is less than 0.66 percentage points.

## A smaller periodic example

The universal construction uses a long period. A specific target also admits a match using periods of at most four in the primitive directions. Define $\ell=(-1)^{i+j+k}$ and the period-four sequence $f=(+1,+1,-1,-1)$. Each pattern has zero mean sign on both sublattices.

| Pattern | $s_A(R)$ | $s_B(R+\tau)$ | Fraction violating | $F_{100}$ | $F_{111}$ |
| --- | --- | --- | ---: | ---: | ---: |
| X | $(-1)^{j+k}$ | $(-1)^{j+k}$ | 0 | −0.64659 | −4.12581 |
| L+ | $\ell$ | $\ell$ | 1 | +1.01596 | −49.43582 |
| L− | $\ell$ | $-\ell$ | 1 | −3.81663 | +49.70678 |
| Q | $f(i)$ | $f(j)$ | 1 | +2.81861 | +5.97839 |

Entries are rounded finite sums. In X, two primitive shifts flip the sign. In L±, all three do. In Q, at least three vertices agree. The cross correlation of Q vanishes by averaging independent primitive coordinates, and its same-sublattice correlations are cosines of the corresponding shift times $\pi/2$. Permuting the axes makes their weighted sums equal.

Let $P$ denote the pair of infinite corrections for a pattern. Solve

$$
P_X-P_Q=\alpha(P_{L+}-P_Q)+\beta(P_{L-}-P_Q).
$$

The determinant calculation with error bounds below gives $\alpha=0.48951\pm0.00021$, $\beta=0.38925\pm0.00019$, $1-\alpha-\beta=0.12124\pm0.00038$. All three are strictly positive. Use the **exact** solution for the spin-area fractions of three ensembles of spectra with a common line centre. The mixture matches both moments of X.

Cubic averaging on both sides again matches the full second-moment curve. The sign of $\rho$ also reverses here. Both L patterns have three-to-one splits everywhere, hence $\rho=0$. Q has $\rho=1/2$, so the matching mixture has $\rho\simeq0.06062$.

## Numerical certificate

Run `python research/dipolar_mimic.py` for the universal result, `python research/dipolar.py` for the small example and physical units, and `python -m pytest -q tests/test_dipolar.py` for independent checks. The tests include an oblique-angle comparison before and after averaging over 24 rotations.

The perfect-texture and small-example calculations keep all vectors with $|r|\le R=128$. Each component of $w$ is at most $1024/|r|^6$. Enclose omitted sites in disjoint balls of radius $d=6/7$ for diamond and $d=7/5$ for the fcc sublattice. These diameters are below the respective minimum separations $\sqrt3$ and $\sqrt8$. Inside a ball about an omitted site, $|X|\le(1+d/R)|r|$. Integrating $|X|^{-6}$ over $|X|>R-d$ and dividing by one ball volume gives the bound

$$
E(d)=\frac{1024(1+d/R)^6}{d^3(R-d)^3}.
$$

Each weight is rounded down in units of $10^{-20}$. Add the total vector count times this unit to the tail bound for each component, including all Fourier layers together. Component errors are below 0.000824 for diamond and 0.000197 for fcc. Linear combinations, determinants and division propagate rational radii. Denominators must exclude zero. The assertions use exact fractions before decimal display. The [stripe calculation](pair-nmr.md) uses its own cutoff of 64, downward rounding in units of $10^{-9}$ and the same tail bound. Floating-point output gives the illustrative conversions to SI below.

## Scale check and experimental limits

For a fully spinful diamond lattice the [110] family mean is $(A+3B)/4$ by cubic symmetry. The table compares squared frequencies in $(100\,\mathrm{Hz})^2$ with [Verhulst et al., Table I](https://www.appi.keio.ac.jp/Itoh_group/publications/pdf/Anne29Si.pdf#page=4).

| ²⁹Si | [100] | [110] | [111] |
| --- | ---: | ---: | ---: |
| This calculation, 100% | 5.895 | 36.884 | 47.214 |
| Published dipolar calculation, 100%, 1,963 atoms | 5.86 | 36.9 | 47.3 |
| Published experiment, 97% enriched | 16 | 52 | 63 |

The theoretical values agree within 0.7%. [Verhulst et al.](https://doi.org/10.1103/PhysRevB.68.054105) already showed that side peaks in natural silicon carry information about isotope distributions. The experimental discrepancy is larger than the entire predicted order effect. The authors discuss field inhomogeneity and a 10° orientation error. Nominal inputs $(a\,\text{in Å},|\gamma|/(2\pi)\,\text{in MHz/T})$ are $(5.431,8.465)$ for silicon and $(3.567,10.705)$ for diamond, with $\mu_0/(4\pi)\simeq10^{-7}$ in SI and $\hbar\simeq1.054571817\times10^{-34}$ J s. The corresponding pure ¹³C rms widths are 1.371, 3.428 and 3.879 kHz.

Peak splitting in [pure ¹³C diamond](https://doi.org/10.1103/PhysRevB.50.15623), full width at half maximum and rms width are different observables. Quantitative use requires control of spectral tails and baseline, orientation, isotopic composition, site-dependent shifts, polarization, defect couplings and lattice geometry. An ideal Lorentzian has divergent variance. A finite acquisition window can then produce a deceptively precise finite value. The comparison above checks conventions and illustrates the experimental challenge. It provides no evidence of two-and-two order in either material.
