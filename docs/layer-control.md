# How to distinguish a layered crystal from a tilted cubic one

[OffPath](../README.md) · [Spin model and axial contrast](layer-nmr.md) · [Optimal stacks](layer-optima.md) · [Calculation](../research/layer_control.py) · [Independent checks](../tests/test_layer_control.py)

Two angular combinations answer different questions about a [100] isotope stack.

* **Nine directions test for modulation beyond two planes.** The rank-two contrast $D_2$ is strictly negative for every periodic concentration profile except those repeating after two planes. A cubic background cancels even if the crystal is mounted at the wrong angle.
* **Four body diagonals test the alignment of the isotope pattern with the atomic planes.** For sharp periodic slabs of $n$ high and $n$ low planes, the contrast $B$ vanishes for every odd $n$. For every even $n$ it reverses sign when the pattern moves by one plane. At 12 planes the predicted magnitude is about four times that of $D_2$.

Combining the four diagonals with two in-plane measurements gives an [estimate of adjacent-plane asymmetry](#an-adjacent-plane-measurement-from-six-directions) with a uniform model error below 0.0000195, even without periodicity or a known layer thickness.

These statements concern the high-field secular dipolar second moment of ¹³C on an ideal diamond lattice. Sites are occupied independently conditional on their plane probabilities. Every measured spin carries the same weight. The first result also applies to a finite stack with empty space outside it, in which case even the outer surfaces generate a signal.

## A test near 1 nm

[Weng et al.](references.md#Weng2021) grew [100] isotope superlattices with nominal layer thicknesses of 1, 30 and 100 nm for ultrasound measurements. One nanometre is about 11.2 atomic planes. Consider two *hypothetical* nearby integer widths with the same width for each isotope. Treat the first high plane as a plane of the A sublattice. These are predictions in kHz² for the [specimen model](layer-nmr.md#an-experiment-at-larger-thickness), with high and low ¹³C fractions 0.99 and 0.00001. The mounted specimens have approximately 3 µm of film on 0.5 mm of 1.1% material, with no depth selection. We include the film–substrate pairs.

| Planes per isotope | Periodic $D_2$ | Free film $D_2$ | Mounted $D_2$ | Mounted $B$ | Mounted $Q_{yz}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | −0.375254 | −0.375260 | −0.079777 | −0.000001 | −0.000001 |
| 11 | −0.187111 | −0.187112 | −0.039776 | −0.000001 | −0.000001 |
| 12 | −0.172161 | −0.172162 | −0.036607 | +0.146339 | +0.139270 |
| 336 | −0.006268 | −0.006268 | −0.001331 | +0.005219 | +0.004967 |
| 1122 | −0.001877 | −0.001877 | −0.000399 | +0.001564 | +0.001489 |

Absolute numerical errors including displayed rounding are below 0.000099 in columns 2–3, 0.000023 in column 4 and 0.000005 in the last two columns. The last two signs for 5 and 11 planes are unresolved. The bounds cover truncation and arithmetic, excluding uncertainties in composition, structure, field or detection.

In the **infinite periodic** 11-plane case both $B$ and $Q_{yz}$ vanish exactly. At 12 planes they are $+0.688233$ and $+0.654987$, respectively, each within 0.000009. Starting on the opposite sublattice reverses both signs while preserving $D_2$. Nominal growth time cannot specify that phase. No assignment of this phase, or even a fixed integer width over the sample, is made for the published specimens.

## The measurements

Let $M(b)$ denote the full central second moment in direction $b$, normalized by integrated intensity. Use identical acquisition and baseline procedures at each orientation. A peak width or a doublet splitting does not generally determine $M$. Write $x,y,z$ for [100], [010], [001] and $M_{ij}^{\pm}=M((i\pm j)/\sqrt2)$. Form

$$
\begin{aligned}
D &= M(x)-[M(y)+M(z)]/2,\\
F &= [M_{xy}^++M_{xy}^-+M_{xz}^++M_{xz}^-]/4
       -[M_{yz}^++M_{yz}^-]/2,\\
D_2 &= (5D+4F)/7.
\end{aligned}
$$

The four additional orientations can also be measured separately. Let $M_{st}=M((1,s,t)/\sqrt3)$ for $s,t=\pm1$ in the same frame. Define

$$
B=\frac14\sum_{s,t=\pm1} st\, M_{st},
\qquad Q_{yz}=\frac37(M_{yz}^+-M_{yz}^-)+\frac{27}{28}B .
$$

The combined $Q_{yz}$ rejects a rigidly rotated cubic background. $B$ alone requires crystal alignment. In particular **the difference of the two in-plane face diagonals loses the nearest-neighbour term**. For a single pair at displacement $(x,y,z)$ in units of $a/4$, write $r^2=x^2+y^2+z^2$. Substitution of $(1-3(b\cdot\hat r)^2)^2$ gives the following identities before the common $512/r^6$ factor.

| Combination | Pair kernel |
| --- | --- |
| $D_2$ | $6(3x^2-r^2)/(7r^2)$ |
| $B$ | $8x^2yz/r^4$ |
| $M_{yz}^+-M_{yz}^-$ | $6yz(r^2-3x^2)/r^4$ |
| $Q_{yz}$ | $18yz/(7r^2)$ |

Thus $D_2$ and $Q_{yz}$ are components of the traceless tensor with pair contribution $(18/7)(\hat r\hat r^\mathsf T-I/3)$. Equivalently $D_2=(15/2)\langle M(b)P_2(b_x)\rangle$ for a uniform angular average and $P_2(u)=(3u^2-1)/2$. The [26-node degree-seven sphere rule](references.md#Heo2001) suffices for this degree-six integrand. The weights per directed axis, face diagonal and body diagonal are $1/21,4/105,9/280$. The body diagonal factors $P_2$ vanish and opposite directions coincide, leaving nine settings. The pair identities can also be checked without any quadrature result.

### What misalignment cancels

A cubic contribution has a traceless second-rank tensor invariant under the cubic group, hence zero in **every** frame. For the layered crystal, simultaneous reversal of $y,z$ and exchange of $y,z$ give

$$
Q=\begin{pmatrix}
D_2&0&0\\
0&-D_2/2&Q_{yz}\\
0&Q_{yz}&-D_2/2
\end{pmatrix}.
$$

Treating this tensor as axially symmetric would erase the registry signal. If the nominal normal has true coordinates $b$, a common rigid rotation gives $D_2^{\rm read}=D_2P_2(b_x)+2Q_{yz}b_yb_z$. The change is bounded by $(1.5|D_2|+|Q_{yz}|)\sin^2\theta$, where $\theta$ is the tilt from the growth axis. This costs under 0.000060 kHz² at 1° for the mounted 12-plane example.

A common rotation is crucial. Independent setting errors, rotation-dependent receiver gain and noncubic substrate strain can leak into the combination. If each measured moment has absolute error at most $e$, the worst additive error in $D_2$ is $18e/7$ and in $B$ it is $e$. Even before other systematics, the mounted 12-plane $D_2$ requires $e$ below about 0.0142 kHz² for a worst-case sign determination.

## Why the sign holds for arbitrary profiles

Use the [lattice units and spin normalization](layer-nmr.md#the-lattice-sum). Let $c_j$ sum the $D_2$ kernel including $512/r^6$ over displacements with $|x|=j$. Define $K(q)=\sum_{j\ge0}c_j\cos(jq)$. The following bounds hold for every $q$.

$$
0.10\sin^2 q\ \le -K(q)\ \le 40\sin^2 q.
$$

For a periodic profile $0\le p_i\le1$ of positive mass, or a finite nonzero profile extended by zeros, put

$$
T=\frac{\sum_i(p_{i+2}-p_i)^2}{4\sum_i p_i}.
$$

The lattice contrast is $\sum_j c_j\sum_i p_i p_{i+j}/\sum_i p_i$. Parseval gives $0.10T\le-D_2\le40T$ **in lattice units**, since the squared multiplier of the two-step difference is $4\sin^2 q$. In particular the only periodic null profiles have $p_{i+2}=p_i$. A nonzero finite film cannot satisfy that recurrence. For a stationary probability sequence the same argument applies to its positive correlation measure with ensemble averages replacing the sums. Convolution of the probabilities with any nonnegative normalized blur can only decrease $|D_2|$, because each frequency's squared amplitude is multiplied by at most one.

### A finite certificate without a frequency grid

The even and odd coefficient sums vanish separately by permutation symmetry of the two sublattices. Subtract 1 from even cosines and $\cos q$ from odd ones. With $U_{m-1}=\sin(mq)/\sin q$, the Chebyshev polynomials of the second kind evaluated at $\cos q$, this gives

$$
\frac{-K(q)}{2\sin^2 q}=\sum_{m\ge1}
\left(c_{2m}U_{m-1}^2+c_{2m+1}U_{m-1}U_m\right).
$$

The endpoint limits exist since $|U_{m-1}|\le m$ and $\sum j^2|c_j|<\infty$. Enumerate the 1,098,724 sites with $0<r\le128$ using eight translates of $4\mathbb Z^3$. Round each summand down at scale $10^{18}$, giving coefficients $\tilde c_j$. Keep the tridiagonal form through lag 126. Complete squares backwards with

$$
h_{126}=\tilde c_{126},\qquad
h_j=\tilde c_j-\tilde c_{j+1}^2/(4h_{j+2}),\quad j=124,122,\dots,2.
$$

All 63 pivots are positive by rational arithmetic. The remainder is at least $h_2 U_0^2=h_2$. For the full quotient $-K/\sin^2q$ charge lags 127 and 128 at $(j^2-(j\bmod 2))|\tilde c_j|/2$. Apply this bound to every lag for the upper estimate.

**Infinite tail.** A site's contribution to the quotient is bounded by $(512\cdot3/7)r^{-4}|3z-1|z$ with $z=x^2/r^2$. Use $|3z-1|z\le 2z^2+1/20$. Surround each point in each translated grid by its cube of volume 64 and covering radius at most $d=7/2$. For $r>R=128$, put $u=d/R$. At a point in the cube with polar angle $\alpha$ to $x$ and radius $\rho$, one has $\rho\le(1+u)r$ and $\sqrt z\le|\cos\alpha|+u$. The latter follows by projecting the lattice vector perpendicular to the point direction. The angular mean of $(|\cos\alpha|+u)^4$ is $m_4=((1+u)^5-u^5)/5$.

Integrating over $\rho>R-d$ for eight grids, with $8(4\pi)/64<11/7$, bounds the tail plus all floor errors by

$$
\frac{512\cdot3}{7}\frac{11}{7}
\frac{(1+u)^4}{R-d}\left(2m_4+\frac1{20}\right)
+\frac{1{,}098{,}724\,R^2}{2\cdot10^{18}}<1.567.
$$

After this deduction the lower bound exceeds 0.10503. The upper bound is below 39.763. No sign decision depends on floating point.

## Why the four diagonals distinguish odd and even widths

Take plane $i=0$ through a lattice site of A, with neighbours $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$. A positive odd step from B instead of A reverses the sign of the sum of $yz$ at fixed $x$, since flipping one transverse coordinate exchanges the two allowed displacement classes. Even steps have both signs equally. For $B$ or $Q_{yz}$ let $g_j$ sum the corresponding pair kernel with $x=j>0$ from A, doubled for pair reversal and including $512/r^6$. Then the signal in lattice units is

$$
\frac{1}{\sum_i p_i}\sum_{j>0,\ j\ {\rm odd}}g_j A_j,\qquad
A_j=\sum_i(-1)^i p_i p_{i+j}.
$$

Here an even period is used, doubling the period if necessary. The ordinary autocorrelation loses this alternating weight. The periodic $n+n$ profile is high on $0,\ldots,n-1$ and low on $n,\ldots,2n-1$. Write $\Delta=p_{\rm high}-p_{\rm low}$. For odd lags the constant and linear terms cancel. The alternating sum over the high–high overlap is zero for odd $n$ and $(-1)^{\lfloor j/n\rfloor}$ for even $n$. Hence the latter gives $A_j=\Delta^2(-1)^{\lfloor j/n\rfloor}$. At lag one the coefficients are about 66.876 for $B$ and 63.233 for $Q_{yz}$. The sums of absolute higher coefficients are below 0.660 and 0.207 respectively, including the [infinite tail](layer-nmr.md#bounding-the-infinite-crystal). No longer-range cancellation can reverse the even-width sign.

For finite slabs with jumps $\delta_i=p_i-p_{i-1}$, summation by parts gives $2A_j=\sum_i(-1)^i\delta_i(p_{i+j}-p_{i-j-1})$. Thus $|A_j|\le\sum_i|\delta_i|/2$. This gives the open-film tail bound without repeating the substrate or expanding millions of planes.

**Two ways to lose the signal.** Equal contributions from regions shifted by one plane cancel the alternating contrast if domain boundaries can be neglected. Even in one perfectly flat periodic stack, replacing $p_i$ by $(p_i+p_{i-1})/2$ kills both alternating signals for even $n$. The cross terms involve only even lags of the original alternating sum, which vanish for this input. The rank-two diagonal remains strictly negative. A null $B$ alone cannot assign an odd thickness.

## An adjacent-plane measurement from six directions

The alternating sum $A_1$ compares heavy-pair densities across successive interfaces between atomic planes. Is it possible to measure it without first knowing the profile? For any finite stack or periodic profile, define

$$
\eta=\frac{\sum_i(-1)^i p_i p_{i+1}}{\sum_i p_i}.
$$

Measure the two in-plane face diagonals and four body diagonals. In lattice units take

$$
\widehat\eta=\frac{Q_{yz}-0.3138 B}{G},\qquad
G\simeq42.247062,\qquad
|\widehat\eta-\eta|<1.95\times10^{-5}.
$$

The coefficient suppresses the leading unwanted lag $j=3$. The code takes $G$ to be the finite rounded lag-one coefficient of this combination. The absolute sums of all remaining finite coefficients plus both infinite tails and floor errors total less than 0.001647. For every odd $j$, the positive part of $A_j$ sums products from even to odd planes, hence is bounded by the smaller of the two parity masses. The same holds for the negative part. Therefore $|A_j|\le\sum_i p_i/2$. Dividing the coefficient bound by $2G$ proves the stated error. This measures a difference of two kinds of adjacent pairs. It cannot count the interfaces separately.

The bound assumes perfect moments and exact alignment. In kHz² the divisor becomes about 5.32168. If absolute errors per direction are at most $e$ kHz², add $0.284e$ to the error bound by summing the absolute measurement weights. Thus even $e=0.001$ kHz² would dominate the model error.

For a second error bound in terms of squared concentration jumps, a domain-mixture calculation and a [worked inversion using six variances](interface-nmr.md#use-six-measured-variances), see the [interface analysis](interface-nmr.md).

## Experimental controls and failure modes

1. **Acquire the full line.** [Lefmann et al.](references.md#Lefmann1994) measured the orientation dependence of enriched single crystals. [Pruski et al.](references.md#Pruski1994) measured NMR of thin diamond films. [Unden et al.](references.md#Unden2018) addressed a nanometre layer through nearby NV centres, with linewidths sensitive to the NV state. These are distinct precedents. A local sensor weights the spins differently from the present sum. Check the early free-induction signal, receiver dead time, acquisition bandwidth, tails and repetition-time dependence on a matched homogeneous specimen and a blank substrate. Report the two in-plane axes separately.
2. **Separate chemical shifts.** In a uniformly detected high-temperature trace, one-spin frequency offsets contribute their variance to the central second moment. Their cross term with a two-spin dipolar commutator vanishes by trace orthogonality. A common shift drops out. Film and substrate with different mean frequencies add $f(1-f)(\nu_f-\nu_s)^2$ for film signal fraction $f$. An orientation-dependent shift distribution can mimic anisotropy. If all offsets scale linearly with field, fit each contrast to $c_0+c_2 B_0^2$ in frequency-squared units and test a third field. The intercept still includes field-independent broadening.
3. **Check indirect coupling.** Scalar $J_{ij}\mathbf I_i\cdot\mathbf I_j$ commutes with total transverse magnetization for any coefficients. Its contribution to this full second moment is zero. Anisotropic coupling can survive. [Nizovtsev et al., Table 2](references.md#Nizovtsev2024) report calculated $J_{xx}=J_{yy}=34.59$ and $J_{zz}=23.01$ Hz for one bond of a hydrogen-terminated cluster in their second basis. For a bond-axial tensor, the traceless term changes the dipolar coefficient by $-(J_{zz}-J_{xx})/3$, about 3.86 Hz on a nearest-bond scale near 2,061 Hz. The nearest-bond $D_2$ kernel vanishes in the ideal lattice. $B$ and $Q_{yz}$ retain it. This cluster estimate cannot bound interface or further-neighbour tensors.
4. **Measure strain independently.** [Yamanaka et al.](references.md#Yamanaka1994) give a relative bulk lattice difference near $1.5\times10^{-4}$. Uniform isotropic rescaling preserves a cubic null. As a stress test, compress only $x$ by that fraction in a fully occupied homogeneous lattice. The result is $D_2=-0.001452\pm0.000002$ kHz², comparable to the free 1,122-plane prediction. This deformation is illustrative. For $u=(1+\epsilon)^2-1$ replace $3z-1$ in the radial kernel by $(3z-1+2uz)/(1+uz)^4$. Its derivative in $u$ has magnitude below 11 for $|u|\le0.001$. The code subtracts the unstrained sum and applies that derivative bound to the tail beyond radius 48. A tetragonal deformation alone still preserves the transverse mirrors in a homogeneous crystal, so the registered four-diagonal contrast remains zero there.

## Reproduction

```sh
python research/layer_control.py
python -m pytest -q tests/test_layer_control.py
```

`project`, `body` and `off_diagonal` accept moments in the order of `DIRECTIONS`, `BODY` and their concatenation. `lag_one` accepts `DIRECTIONS[7:] + BODY` and the undiluted dipolar unit in the chosen moment units. `registry(n, phase=0)` gives the periodic body contrast before multiplication by `layer_nmr.scale()`. Set `yz=True` for the tensor entry. For `film_registry` the phase refers to the first plane of the entire stack. To put the first high plane on A when a substrate is present, pass minus the substrate thickness in planes. Open-film outputs use the undiluted dipolar unit.
