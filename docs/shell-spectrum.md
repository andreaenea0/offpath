# Can an unresolved spectrum test a local isotope rule?

[OffPath](../README.md) · [Real-space theorem](nv-parity.md) · [Filters and replay](../research/shell_spectrum.py) · [Independent tests](../tests/test_shell_spectrum.py) · [Empirical limit](odmr.md)

A local probe can report a distribution of frequencies even when it cannot identify each centre's isotope environment. Does averaging destroy the ability to test the rule? In a two-shell model, **three Fourier samples of one spectrum suffice to decide whether $L=2K$ throughout the sampled population**. The mechanism is strict convexity. A more complete spin calculation breaks this three-sample test. We quantify what replacing it costs.

Here $K=0,\ldots,3$ and $L=0,\ldots,6$ are heavy-carbon counts around the same vacancy, in the [three-site and six-site orbits](nv-parity.md#the-geometry). Their joint distribution is arbitrary. No independence of isotope labels is needed. A claim about every site requires positive sampling weight at every site. A quantitative claim about the fraction of sites requires uniform sampling and equal detected area per centre, or independently corrected weights. With nonzero error, sufficiently rare violations may be undetectable.

**Scope of the 14 MHz calculation.** This is a synthetic example. For the six sites counted by $L$, the [revised assignment](nv-parity.md#the-geometry) indicates a much smaller coupling. Applying the same filter to that scale fails even on a perfect parent. The strong groups around 13 MHz have [different geometry](strong-shells.md).

## Matching three arguments

Use the centred, area-normalized real Fourier transform $S(t)$ of the transition measure, with frequency in MHz and time in microseconds. A calibrated, nonzero common transfer factor can first be divided out of the *complex* transform. This increases the required precision if the factor is small.

Suppose each occupied site contributes an independent symmetric shift $\pm A/2$ in the first shell or $\pm B/2$ in the outer shell. Then

$$
S(t)=\mathbb E[x(t)^K y(t)^L],\qquad
x(t)=\cos(\pi A t),\quad y(t)=\cos(\pi B t).
$$

The independence here concerns **nuclear spin states**. Choose three times at which $x_i y_i^2=c>0$ with $y_1>y_2>y_3>0$. Set $u_i=\log y_i$ and $\lambda=(u_2-u_3)/(u_1-u_3)$. For $G=L-2K$,

$$
\Delta=\lambda S(t_1)+(1-\lambda)S(t_3)-S(t_2)
=\mathbb E\left[c^K\left(\lambda e^{G u_1}+(1-\lambda)e^{G u_3}-e^{G u_2}\right)\right].
$$

For each environment the bracket is nonnegative. It is zero exactly when $G=0$, since $u\mapsto e^{Gu}$ is strictly convex for $G\ne0$. All multipliers $c^K$ are positive. Thus even a mixture of defects with opposite signs of $G$ cannot cancel. The same proof applies to other known real single-site kernels whenever three such arguments exist.

For $A=131.14$ MHz, $B=14$ MHz and $c=0.4$, the product is above the target at $t=0,2/A$ and zero at $0.5/A,1.5/A,2.5/A$. Throughout the required interval $y$ is positive and decreasing. Bisection gives times in ns of **2.797638, 12.886830, 17.022265**, with $\lambda=0.46487151$. Rounded values are for display. In this example the smallest positive response among the 28 pairs is about 0.000865. The [single exchange](nv-parity.md#a-single-exchanged-pair) yields $\Delta_A=0.0001553$ and $\Delta_B=0.0000846$. A per-sample error bounded by $\epsilon$ contributes at most $2\epsilon$.

A complete, uniformly sampled half-filled periodic sublattice obeys $L=2K$ everywhere exactly when every tetrahedron has two heavy carbons. The [fixed-direction counterexample](nv-parity.md#how-many-tetrahedra-can-violate-the-rule) explains why small $\Delta$ alone does not bound the density of violating tetrahedra independently of system size.

## Breaking the test

Keep the six independent outer spins and replace the inner cosines by the [first-shell Hamiltonian](nv-parity.md#a-detuning-resistant-statistic) with tensor 1 and equal initial populations. In a clean half-filled sample the two environments $(1,2)$ and $(2,4)$ have equal weight. The same combination now gives **−0.03778** even before Gaussian broadening. This error is hundreds of times larger than the response to a single exchange. Matching a nominal splitting alone is insufficient.

## A filter that also detects extreme shell counts

Let $r_k(t)$ be the real transform of the centred, unbroadened first-shell spectrum from the spin calculation, with equal weights **after normalizing each initial state’s transition strengths**. This assumption concerns the detected mixture. We compute each response

$$
R_{k\ell}(t)=r_k(t)\cos^\ell(\pi B t)\exp(-2\pi^2\sigma^2t^2)
$$

for a Gaussian standard deviation $\sigma$. We test $13.98\le B\le14.02$ MHz and $4.9\le\sigma\le5.1$ MHz. These are **assumed calibration intervals**, chosen to study sensitivity. They are not measurements. In particular this model treats the six outer nuclei as equivalent and omits the other orbits.

Weight a set of real samples by $w_j$ and write $Q=\sum_j w_j S(t_j)$. Use the [stronger local flag](nv-parity.md#how-many-tetrahedra-can-violate-the-rule) that accepts only $(1,2)$ and $(2,4)$. Bound the absolute score of either accepted pair by $d$ and require each of the 26 flagged pairs to score at least $m>0$. A mixture with flagged probability $p$ satisfies

$$
Q\ge p m-(1-p)d,\qquad
p\le \frac{Q+d}{m+d}.
$$

With uniform probes this gives an upper bound $4p$ on the fraction of tetrahedra violating the rule. For measurement error $\epsilon$ per sample replace $Q$ by $Q_{\rm obs}+\epsilon\sum|w_j|$ on the right. A negative upper bound indicates inconsistency.

| Allowed inner tensors | Samples | $d$ | $m$ | Conservative separation at $p=9/512$ |
| --- | ---: | ---: | ---: | ---: |
| Assignment 1 | 12 | $2.50\times10^{-6}$ | 0.00146 | $2.06\times10^{-5}$ |
| Any of the four tabulated assignments | 28 | $8.30\times10^{-7}$ | 0.000105 | $1.85\times10^{-7}$ |

Separation uses $pm-2d$, rounded down. The sum of absolute weights is below 1.00000001. Separating two noisy cases costs twice the per-case error budget. The second row therefore asks for errors below about $9\times10^{-8}$ per normalized real Fourier sample in this worst-case comparison. It covers the four discrete parameter sets, excluding uncertainty within each fit. Both rows assume the specified drive, field and initial populations.

**How the weights were obtained.** A linear program on integer times 1–100 ns maximized $9m/512-2d$ with unit absolute weight budget, splitting positive and negative weights. It sampled both endpoints and the midpoint of each calibration range. We tried other windows, widths and constraints during development. The archived decimals can be checked independently of the optimizer. We make no minimality claim.

**Between calibration points.** The replay evaluates the rounded filter at 81 points along each calibration axis. For $a=2\pi t$ and $z=\exp[-(4.9a)^2/2]$, the magnitudes of the second derivatives of $R$ with respect to $\sigma$ and $B$ are at most $z(a^2+5.1^2 a^4)$ and $9za^2$. The latter follows by writing the cosine power as the transform of a sum of at most six signs. Sum the bounds with absolute weights and use the linear interpolation remainder $h^2/8$ times each derivative bound. Bilinear interpolation is a succession of convex combinations, so the two errors add. This covers the rectangle analytically, conditional on the computed grid values. The eigensolves, grid evaluations and rounding checks are floating-point calculations.

**Carrier control.** The filter assumes exact centring at the calculated carrier. For tensor 3, $B=14$ MHz and $\sigma=5$ MHz, a common shift of just +50 kHz relative to this reference takes the 28-sample score of a clean half-filled parent to $1.88\times10^{-6}$, outside its allowed range. This affects real samples even though the [harmonic magnitudes](joint-harmonics.md) are insensitive to a common shift.

**Outer coupling control.** With tensor 1, $\sigma=5$ MHz and $B=13.7$ MHz, the 28-sample filter scores a perfect half-filled parent at $9.71\times10^{-6}$, above its nominal null budget. The 13.7 MHz scale appears in [earlier multi-shell modelling](references.md#Jarmola2016). Using 4.2 MHz as a scalar proxy for the E/F scale raises the perfect-parent score to **0.02345**, above the minimum score of **0.00925** among flagged environments. The filter can reverse the ordering. This stress test changes only one parameter. It does not model the full [hyperfine tensors](nv-feasibility.md), optical response or unknown spin populations. [Existing ensemble data](odmr.md) already fail a simpler intensity check. We do not apply these filters to infer order from those spectra.

## Reproduce

```sh
python research/shell_spectrum.py
python -m pytest -q tests/test_shell_spectrum.py
python research/shell_spectrum.py --design
```

The last command optionally re-solves the two design problems using SciPy. Equivalent optima and small changes in support can occur across solver versions. The first command checks the deposited filters using NumPy alone.
