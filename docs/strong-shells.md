# One parity bit closes a two-thirds ambiguity

[OffPath](../README.md) · [Probe geometry](nv-parity.md) · [Recovering the full fraction](shell-access.md) · [Calculation](../research/strong_shells.py) · [Independent checks](../tests/test_strong_shells.py)

Consider nitrogen–vacancy probes with **one fixed, directed orientation**. Count the heavy carbons among three first neighbours and among nine outer sites. Even exact agreement with a perfect two-heavy, two-light texture can hide a crystal in which **two thirds of the tetrahedra violate the rule**. This fraction is sharp. One further bit, the parity of the heavy count on six of the nine outer sites, gives an exact test of perfect order.

This is a test of the boundary $\theta=0$. Recovering the numerical violation fraction $\theta$ for arbitrary fields is a [different measurement problem](shell-access.md).

## Which sites and which assumptions?

Use quarter-cell units, nitrogen at the origin and the vacancy at $(1,1,1)$. Write $u_i$ for the three permutations of $(0,2,2)$. The measured counts $K_a,K_b,K_c$ give sign sums $a,b,c$, with ¹³C assigned $+1$ and ¹²C assigned $-1$.

| Sites relative to nitrogen | Multiplicity | Squared distance from vacancy | Sign sum |
| --- | ---: | ---: | --- |
| $u_i$ | 3 | 3 | $a=2K_a-3$ |
| $2u_i$ | 3 | 19 | $b=2K_b-3$ |
| $2u_i-u_j$ for $i\ne j$ | 6 | 19 | $c=2K_c-6$ |

The two outer groups correspond to the strong three- and six-site families near 12.78 and 13.72 MHz in the low-field measurements of [Smeltzer, Childress and Gali](https://doi.org/10.1088/1367-2630/13/2/025021). [Takács and Ivády](https://doi.org/10.1038/s42005-024-01668-9) provide calculated hyperfine tensors. The nine outer sites exclude the three permutations of $(-2,-2,0)$ at the same ideal distance. The six-site group here differs from the [six sites at squared distance 11](nv-parity.md#the-geometry).

Work on the nitrogen FCC sublattice before substitution. Assume stationarity under its translations, representative probe positions and undisturbed surviving isotope labels. The fraction $\theta$ refers to tetrahedra with vertices on this sublattice. A bulk average requires both polarities or equivalence of the two sublattices. No rotational symmetry is required. If the omitted vertex is uniform over the four possibilities, or the isotope law has the corresponding symmetry, the [first count already suffices](nv-parity.md#when-four-directions-replace-the-outer-shell) to test perfect order. The sharp example below is anisotropic.

## A test with three binary events

Put $g=a+b+c$. Flag any of the following.

1. The first count is 0 or 3.
2. The total heavy count over all twelve sites differs from six, so $g\ne0$.
3. The six-site count $K_c$ is odd.

Let $p_a,p_g,p_c$ be the respective probabilities. They can come from three separate representative samples. When all three are recorded jointly let $p$ be the probability of at least one flag. Then

$$
\boxed{\theta=0\quad\Longleftrightarrow\quad p_a=p_g=p_c=0},
\qquad
\theta\le 34p_a+30p_g+\tfrac85p_c,\qquad \theta\le64p.
$$

These coefficients are sufficient bounds. The sharp statement concerns **merged** observations. If $|a|=1$ and $g=0$ almost surely, then

$$
\boxed{\theta\le\min\{2/3,\ p_c\}.}
$$

The bit in event 3 concerns the **number of nuclei**. It is independent of the spin projections in which those nuclei were prepared.

### The sharp pair of textures

Write $R=i u_1+j u_2+k u_3$ and $n=i-j$. Repeat either binary row in $n$, with 1 denoting ¹³C, and take a uniform translation.

| Periodic row | Joint law of $(K_a,K_b+K_c)$ | $p_c$ | $\theta$ |
| --- | --- | ---: | ---: |
| 01 | Equal mass at $(1,5)$ and $(2,4)$ | 0 | 0 |
| 101001 | Equal mass at $(1,5)$ and $(2,4)$ | 2/3 | 2/3 |

A primitive step changes $n$ by $+1,-1,0$ respectively. On the period-six row, the four-site sums including the erased site are $(2,0,0,-2,-2,2)$. Thus even a census of the **joint** merged counts cannot distinguish the two rows. Stationary mixtures realize every intermediate value with $\theta=p_c$ and the same merged histogram.

## Why the bounds hold

Let $U_i$ translate a sign field $s$ by $u_i$ and put

$$
S=\sum_i U_i,\qquad T=I+S,\qquad Q=\sum_i U_i^2,\qquad R=QS^\dagger-S.
$$

Then $a=Ss$, $b=Qs$, $c=Rs$, $g=QT^\dagger s$. The missing four-site sum is $m=Ts$. A nonzero sum has magnitude at least two, so $\theta\le M=\mathbb E m^2/4$.

The translations are commuting unitary operators on stationary square-integrable observables. Equivalently, on a periodic cell use its Fourier modes. Write $z_i$ for the three unit phases, $k=\sum_i z_i$, $q=\sum_i z_i^2$ and $r=|k|$. All mode inequalities below integrate against the same positive spectral measure of $s$.

If $m=0$ then $k=-1$ on the support. Since $q-k^2=-2z_1z_2z_3\bar k$, this implies $a=-s$, $b=s+2U_1U_2U_3s$ and $c=-2U_1U_2U_3s$. Thus no event can flag.

**The two-thirds ceiling.** The fields $Qm$ and $g$ have equal squared norm since their symbols have identical modulus. If $g=0$, three translates of $m$ therefore add to zero. When $|a|=1$, each $m$ lies in $\{-2,0,2\}$. At most two of the three translates can be nonzero. Taking expectations gives the ceiling. Even away from this boundary, if all three are nonzero, either $Qm\ne0$ or some translate has magnitude four. This gives $3\theta\le2+\mathbb E g^2/4+3p_a$.

**A positive average from observable sums.** Set

$$
u=1+4a^2-b^2+2ac,\qquad V=\mathbb E u/4,\qquad G=\mathbb E g^2/4.
$$

Expanding the average, the symbol for $\mathbb E u$ is

$$
1+2r^2-|q|^2+2\operatorname{Re}(q\bar k^2)
=1+2r^2+r^4-|q-k^2|^2=(r^2-1)^2 .
$$

Thus $4V=\|(S^\dagger S-I)s\|^2$, even though individual values of $u$ can be negative. Write $x=(r-1)^2$. The reverse triangle inequality gives $|q|\ge r|r-2|=|1-x|$, and $(r^2-1)^2\ge x|1+k|^2$.

When $g=0$, either $1+k=0$ or $q=0$, and the latter forces $x=1$. Hence $M\le V$. With $|a|=1$ as well, $u=4-c^2$ and $|c|\le4$. We obtain

$$
\theta\le V=\Pr(c=0)-3\Pr(|c|=4)\le p_c.
$$

For a general texture, the polynomial identity $16(1-x)^2+24x-15=(4x-1)^2$ gives $M\le(16G+24V)/15$. The simpler inequality $(1-x)^2+2x\ge1$ gives $M\le G+2V$. A further data-dependent bound is

$$
M\le V+\tfrac12\left(G+\sqrt{G^2+4GV}\right).
$$

Indeed if $M>V$, integrate $1-x$ against $|1+k|^2/4$ times the spectral measure. The result is at least $M-V$ and by Cauchy–Schwarz at most $\sqrt{MG}$.

The contribution to $(16G+24V)/15$ is $w=4g^2/15+2u/5$. The [script](../research/strong_shells.py) checks all $4\cdot4\cdot7=112$ possible count triples. With neither of the first two flags, $w\le(8/5)\mathbf1_{K_c\ \mathrm{odd}}$. With only the first, only the second or both of the first two flags, the respective maxima are $56/5,448/15,64$. These bounds prove the separate and joint flag inequalities. Equivalently a joint flag means $|a|\ne1$, $|c|\ne2$ or $g\ne0$. The score $w$ ranges from $-16/3$ to $64$. The simpler score $(g^2+2u)/4$ ranges from $-7$ to $68$.

## What would the measurement require?

**An idealized parity readout.** Suppose the first group and all other couplings have been removed from the signal. In an additive secular model write the remaining frequency offset in MHz as $(12.78 m_b+13.72 m_c)/2$, where each $m$ is a sum of the corresponding nuclear projection signs. Then $m_c$ has the same parity as $K_c$. At delay $t=15/13.72\simeq1.0933$ µs the six-site phase is exactly $15\pi m_c$, while $12.78t$ is close to 14. Since $|m_b|\le3$, every cosine contribution has sign $(-1)^{K_c}$ and magnitude at least

$$
d=\cos(3\pi|12.78t-14|)>0.966.
$$

With equal weight per probe, the real Fourier coefficient lies between $d-(1+d)p_c$ and $1-(1+d)p_c$ for any populations of the projection states. It exceeds 0.966 for the perfect example and is below $-0.31$ for the period-six example. A common centred Gaussian broadening preserves the sign but multiplies the signal by $\exp(-2\pi^2\sigma^2t^2)$, about 0.389 at $\sigma=0.2$ MHz and 0.00274 at 0.5 MHz.

This is conditional on the nominal splittings, the scalar model and isolation of the outer groups. It is not a prediction for an untreated ODMR spectrum. Tensor corrections, coupling variation, an uncertain frequency origin and unequal optical response need independent checks. The parity coefficient alone does not establish the merged-count conditions.

**A false sign.** If each line retains three equal-area ¹⁴N copies at [2.158 MHz spacing](https://doi.org/10.1103/PhysRevApplied.21.014003), the multiplier $(1+2\cos(2\pi\,2.158t))/3\simeq-0.08945$ gives a negative sign even for perfect order. A frequency-origin error of $1/(2t)\simeq0.4573$ MHz also reverses the sign. Repeat on one resolved nitrogen component with an independently calibrated origin. Suppose the [Table 1 uncertainties](https://doi.org/10.1088/1367-2630/13/2/025021) of 0.01 and 0.03 MHz were per-site bounds, an illustrative assumption only. With residual origin error $\Delta$ in MHz, the phase error in units of $\pi$ is at most $3|12.78t-14|+t(0.21+2|\Delta|)$. Keeping $|\Delta|<9.44$ kHz makes this less than $1/3$, so the reduced cosine margin still exceeds $1/2$ and guarantees opposite signs for the two examples.

**Independent sample cost.** With perfect classification and zero joint flags in $N$ independent locations, a one-sided 95% upper limit is $\min\{1,64(1-0.05^{1/N})\}$. This falls below 1% at 19,172 locations. If the merged conditions are already known exactly, 299 zero-hit parity readings suffice. Failure to see merged violations in a finite sample does not establish that premise.

With three separate independent samples take at least 10,186 first-count readings, 8,988 total-count readings and 480 parity readings. For weights $w_i=(34,30,8/5)$ these sizes satisfy $N_i\ge w_i\log(20)/0.01$. The probability of no flags is at most $\exp(-\sum_i N_i p_i)\le0.05$ whenever $\theta\ge0.01$. Repeated shots on a single probe do not supply independent locations.

**Label noise.** A single mistaken isotope changes the total, so a valid probe with independent label-flip probability $e$ flags with probability at least $12e(1-e)^{11}$. At $e=0.001$ the exact perfect-probe rate is already about 1.19%. For fully resolved counts the expected score can instead be corrected. The expansion of $w$ has constant term $36/5$ and otherwise contains only products of two distinct signs. The score

$$
\frac{36}{5}+\frac{w_{\rm observed}-36/5}{(1-2e)^2}
$$

has the correct conditional mean for known symmetric independent errors with $e<1/2$. This gives an unbiased estimate of the **upper-bound score**. A finite-sample confidence statement needs its own uncertainty allowance. Whole-group assignment errors need a different response model.

## Reproduce

Run `python research/strong_shells.py` and `python -m pytest -q tests/test_strong_shells.py`. Tests use real-space translations, direct count histograms, all 112 count triples, independent error transitions and all projection assignments in the isolated two-group model. The geometric statements are exact. The readout and sample calculations are conditional illustrations.
