# When does isotope clustering force a bulk NMR signal?

[OffPath](../README.md) · [Moment derivation](dipolar.md) · [Local inference](profile.md) · [Calculation](../research/pair_nmr.py) · [Tests](../tests/test_pair_nmr.py)

A local probe can report substantial clustering while the **entire angular dependence** of the bulk ¹³C NMR second moment agrees with independent occupation. How much clustering can it hide?

At half occupation let $\rho$ be the average sign correlation over the twelve nearest neighbours **within each FCC sublattice**, with the two sublattices weighted equally. These are second neighbours in diamond. The same-isotope pair fraction is $(1+\rho)/2$.

Let $\rho_*$ be the supremum of $\rho$ among stationary half-filled ensembles that reproduce the independent second moment at every angle in the [ideal dipolar model](dipolar.md). The two constructions below give

$$
\boxed{0.48099 < \rho_* < 0.49667.}
$$

Thus more than 74% of these pairs can be of the same isotope and still escape detection. At 75%, a discrepancy is compulsory. The endpoints bound a mathematical identification problem. They do not estimate the correlation in any measured crystal.

## From three local neighbours to a bulk pair statistic

Write $n_i=1$ for ¹³C and zero for ¹²C. For any global fraction $0<p<1$ define

$$
s_i=\frac{n_i-p}{\sqrt{p(1-p)}},\qquad
\rho=\langle s_i s_j\rangle_{\rm FCC}.
$$

The average includes both sublattices. They may have different means. The global second moment $\langle s_i^2\rangle=1$. At $p=1/2$ these variables are signs.

Suppose a vacancy site is sampled uniformly, the nitrogen direction is chosen uniformly among its four bonds and the three remaining carbon sites retain their bulk statistics. Each nearest FCC edge belongs to one tetrahedron of four neighbours. It occurs in two of the four possible retained triples. With $K$ the ¹³C count in the triple, a mixed triple has two unlike edges out of three. Therefore

$$
2p(1-p)(1-\rho)=\Pr(n_i\ne n_j)=\frac23\Pr(K\in\{1,2\}),
\qquad
\boxed{\rho=1-\frac{\Pr(K\in\{1,2\})}{3p(1-p)}}.
$$

A [bound on the mixed fraction](profile.md) can enter this equation only after accounting for selection and detection. The sample must represent the two sublattices and four nitrogen directions with the stated weights. A preferred orientation, defect-induced isotope enrichment or distinct local and bulk specimens can break the inference. The seven field directions used below serve a separate purpose.

## A test using seven field directions

Use the second central moment of each complete, area-normalized line. Average the three cubic axes to obtain $A$ and the four body diagonals to obtain $B$. Set

$$
D=A-0.04065 B,\qquad D^0=A^0-0.04065 B^0,
$$

where superscript zero refers to independent occupation at the same $p$. With $C$ the positive frequency-squared scale [defined here](dipolar.md), every allowed texture obeys

$$
\boxed{\frac{D-D^0}{(1-p)C}>12\rho-5.96},\qquad
10.04<\frac{D^0}{p C}<10.07.
$$

| Lower bound on bulk $\rho$ | Same-isotope pairs at $p=1/2$ | Mandatory increase of $D$ relative to $D^0$ at $p=1/2$ |
| ---: | ---: | ---: |
| 0.50 | ≥ 75% | > 0.39% |
| 0.55 | ≥ 77.5% | > 6.35% |
| 0.60 | ≥ 80% | > 12.30% |

For other $p$, multiply the last column by $(1-p)/p$ at the same normalized $\rho$. The exact-match construction below concerns half filling only.

**How the prediction can fail.** If the upper experimental limit on the contrast falls below the prediction, the local inference, its transfer to the bulk and the NMR model cannot all hold. Propagate uncertainty in composition, field alignment, spectral tails and absolute calibration. An orientation-independent convolution with finite variance $v$ adds $0.95935v$ to $D$. This preserves a lower bound against an ideal reference and can mimic a positive signal. Orientation-dependent broadening requires a separate error budget. The result concerns second moments alone.

## A Fourier lower bound for all textures

Use integer displacements $r=(x,y,z)$ in units of $a/4$, measured from sublattice A. Set $t=|r|^2$ and $q=x^2y^2+y^2z^2+z^2x^2$. The [Van Vleck second moment](https://doi.org/10.1103/PhysRev.74.1168) gives the two weights

$$
(a_r,b_r)=\left(\frac8t\right)^3
\left(2-\frac{6q}{t^2},\frac{4q}{t^2}\right).
$$

For each even displacement average the products over both sublattices. For odd displacements average an A-to-B pair and its reverse. In either case the two endpoint means add to $2p$ after this averaging. The per-spin factor in the moment is

$$
\frac{\langle n_i n_j\rangle}{p}=p+(1-p)\langle s_i s_j\rangle.
$$

Write $F_A=(A-A^0)/[(1-p)C]$ and $F_B=(B-B^0)/[(1-p)C]$. They equal the sums of $a_r,b_r$ against the normalized correlations. The twelve displacements with $t=8$ contribute $12\rho$ to the sum of the unweighted correlations. Form the signed kernel

$$
w_r=a_r-\frac{813}{20000} b_r-\mathbf 1_{t=8}.
$$

Its correlation sum is $F_A-0.04065 F_B-12\rho$. The coefficients were selected by exploring lower bounds on a finite mesh. The proof uses those fixed rational coefficients and makes no optimality claim.

Apply the [Luttinger–Tisza quadratic bound](https://doi.org/10.1103/PhysRev.70.954) to this auxiliary kernel. With $k$ in radians per coordinate unit, put

$$
P(k)=\sum_{r\ \mathrm{even}} w_r \cos(k\cdot r),\qquad
H(k)=\sum_{r\ \mathrm{odd}} w_r e^{i k\cdot r}.
$$

Here even and odd refer to all three coordinates. Even displacements stay on one sublattice. Odd displacements run from A to B and reverse sign from B to A. In Fourier space the quadratic form has equal diagonals $P$ and off-diagonals $H,\bar H$ up to a change of basis phase. The smaller eigenvalue is $P-|H|$. Parseval gives unit total spectral weight per site on average because $\langle s_i^2\rangle=1$. Hence its global minimum bounds the correlation sum below for every periodic texture. For a stationary ensemble, periodize a growing box with the same global normalization. Each fixed displacement has a vanishing fraction of boundary pairs and $\sum_r |w_r|$ converges. Taking expectations gives the same inequality in the limit.

### Checking every wavevector

The [integer calculation](../research/pair_nmr.py) truncates at $|r|\le64$ and takes a grid of spacing $h=\pi/128$. A shift of $\pi$ in one coordinate preserves $P$ and negates $H$. Flipping one coordinate of $k$ conjugates $H$ because the odd displacement set is invariant under two sign flips. Permutations preserve both sums. Thus it suffices to check sorted grid triples in $[0,\pi/2]^3$.

Interpolate $P+\mathrm{Re}(e^{i\phi}H)$ **at fixed phase** and then take the infimum over $\phi$. This avoids differentiating the modulus at zeros. Linear interpolation along axis $j$ has error at most $h^2\sum_r |w_r|r_j^2/8$. The interpolation operators average their inputs, so the three error bounds add. The calculation uses rounded weights in this step and $\pi<22/7$.

| Bound | Magnitude |
| --- | ---: |
| Lower estimate on the grid before rounding allowance | −5.931919870 |
| Fixed-point and trigonometric error | < 0.000155 |
| Interpolation over the full cube | < 0.020462 |
| Omitted lattice sum | < 0.006996 |

Subtracting the three errors gives a lower bound above $-5.96$. In particular, if both moments match their independent values, $\rho<5.96/12$. The tail uses $|a_r-0.04065b_r|\le2(8/t)^3$ and the [disjoint-ball estimate](dipolar.md). The same estimate encloses the independent reference.

### Numerical enclosure

The even terms are invariant under all sign flips. For odd terms only flips of two coordinates preserve the set. Expanding the exponential under these symmetries leaves a product of three cosines and, only in the odd sum, an imaginary term $-i\,\mathrm{sgn}(xyz)\prod_j\sin(|r_j|k_j)$. This reduces each field to three one-dimensional transforms.

The code floors each kernel weight to units of $1/W=10^{-9}$. It encloses the grid cosines by repeated half-angle identities and integer square roots, with sine obtained by a quarter-period shift. The tabulated values have magnitude at most one. Let $\delta$ be the maximum interval width after rescaling. A product of three has error at most $3\delta$. Each displacement enters at most two products. For $N$ displacements, rounded weights $\tilde w$ and $m=33$ possible absolute coordinates per parity, the combined allowance is

$$
\frac{N+3(m^2+m+1)}{W}+6\delta\sum_r |\tilde w_r|.
$$

Each transform floors its output once per entry. Up to $m^2$, $m$ and one such errors reach a final entry from the respective stages. An explicit integer bound checks that even the unscaled dot products fit in signed 64-bit arithmetic. The square root for $|H|$ is rounded up in Python integers.

## A clustered ensemble invisible at every angle

Set $p=1/2$. In primitive coordinates write $R=i(0,2,2)+j(2,0,2)+k(2,2,0)$. For even period $n$, set $f_n(i)=+1$ on the first half of each period and $-1$ on the second. Assign $f_n(i)$ to A and $\sigma f_n(i)$ to B in the same primitive cell. Randomize the translation of each pattern. Both sublattices are balanced.

Six of the twelve nearest FCC steps preserve $i$ and six change it by one, giving $\rho=1-2/n$. For $o=x\bmod 2$ and $u=(-x+y+z-o)/4$, the correlation at displacement $r$ is

$$
\sigma^o\left[1-\frac4n\min(u\bmod n,(-u)\bmod n)\right].
$$

| $(n,\sigma)$ | $F_A$ | $F_B$ | Approximate mixture weight |
| --- | ---: | ---: | ---: |
| $(1024,-1)$ | 2.322 | −92.293 | 0.39262 |
| $(2,+1)$ | −3.817 | 49.707 | 0.42422 |
| $(4,+1)$ | 3.862 | 82.710 | 0.18316 |

Each entry in the two moment columns is within 0.008 of the infinite sum. To obtain an **exact** match, denote the infinite moment vectors by $u,v,w$. Normalize the three signed areas $\det(v,w),\det(w,u),\det(u,v)$ by their sum. The resulting convex combination vanishes identically. Rational interval arithmetic encloses all three weights in $(0.18,0.43)$ and the resulting $\rho$ in $(0.48099,0.48588)$. Mixing further with independent occupation covers every smaller nonnegative correlation down to zero.

Finally average over cubic orientations. The angular second moment is an even polynomial of degree at most four in the unit field direction. Under cubic averaging it reduces to a constant plus a multiple of $n_x^4+n_y^4+n_z^4$. Agreement along an axis and a body diagonal therefore gives agreement everywhere. This is an ensemble statement with equal line centers. A finite crystal with domain walls or inequivalent resonance shifts need not realize the exact match.

## Reproduce

Run `python research/pair_nmr.py` and `python -m pytest -q tests/test_pair_nmr.py`. The tests independently construct the real-space geometry from primitive translations, evaluate all seven angular factors, compare complex Fourier phases and count pairs in explicit periodic sequences.
