# When the fourth reflection changes the answer

[OffPath](../README.md) · [Ionic observable](recoil.md) · [Projected motion](two-orders.md) · [Targets](../data/carbon/two-orders.csv) · [Orbit centres](../data/carbon/tetrahedral.csv) · [Verifier](../research/tetrahedral.py)

Displace an atom along a bond in diamond. Its projection on each of the other three bond directions is minus one third of the original displacement. This geometric constraint survives averaging over the tetrahedral site group. It allows asymmetric motion along a bond while excluding some one-dimensional displacement laws.

**How many light atoms are on sublattice A?** Both 1,200 K simulations put 257 there. With 111, 333 and 555, either also admits 255. Adding 444 singles out 257 for one field and leaves three possibilities for the other. This statement assumes tetrahedral symmetry on each sublattice and known conditional projected variances. We tested the symmetry assumption after seeing the [one-dimensional ambiguities](two-orders.md#is-444-sufficient).

| Test on the 1,024-site targets | `gp8` | `mp-66` |
|---|---:|---:|
| Feasible A counts, exact four coefficients | **257** | **256, 257, 258** |
| Assigned light-fraction difference $\eta$ | $+1/256$ | $+1/256$ |
| Exact 111, 333, 555 | $-1/256$ possible | $-1/256$ possible |
| Add exact 444 | $0.385 < 4096\inf\eta \le 0.390$ | $0$ and $-1/4096$ possible |
| Distance to a nonpositive order, four coefficients | $(2.60,2.62]\times10^{-7}$ | $0$ |
| One common observation with error $8.4\times10^{-6}$ per coefficient | $\pm1/256$ possible | $\pm1/256$ possible |

The first row fixes an equiatomic repeat of 1,024 sites. The remaining rows allow continuous fractions. The distance is measured **from the reference signal**. The last row places the observation at the midpoint of two signals. The distinction matters when putting an error budget on an experiment.

## The inverse problem

Use the [positive-phase convention](two-orders.md#what-is-actually-measured-in-the-model) and the [archived inputs](../data/carbon/two-orders.csv). Normalize the two inverse-mass measures jointly. At equal overall isotope fractions, $m_A+m_B=1$ and $b=m_A-m_B=\gamma\eta$ with $\gamma=(13.00335483507-12)/(13.00335483507+12)$. Here $\eta$ is the difference of light-isotope fractions, A minus B. For sublattice $s=0,1$ (A, B), let $\nu_s$ be the phase measure of mass $m_s$ and $v_s$ its conditional variance. The phase $x=2\pi(u_x+u_y+u_z)/a$ is unwrapped. The four complex coefficients are

$$
F_n=\sum_{s=0}^1\int e^{in(x-s\pi/2)}\,d\nu_s(x), \qquad n\in N=\{1,3,4,5\}.
$$

We range over all pairs induced by tetrahedrally invariant three-dimensional laws with those two variances. Define

$$
d=\inf_{\eta'\le 0}\max_{n\in N}|F'_n-F_n|.
$$

The reference is feasible in this class. Each centred one-dimensional Gaussian with phase variance $v$ is the projection of an isotropic Gaussian with Cartesian covariance $(a/2\pi)^2(v/3)I$. Apply this separately to every term in the reference mixture. This establishes compatibility of the observed projections. A particular isotope pattern can break tetrahedral symmetry, and the lift need not reproduce its transverse displacements.

### Counting atoms

With 512 sites on each sublattice and 512 light atoms overall, $k=256\eta=N_{12,A}-256$ is integral. Under the assumed laws, any solution at integral $k$ can be assigned to such a pattern by giving every site on one sublattice its common conditional law. The [dual argument](#proving-a-sign-for-every-admissible-law) gives

$$
0.024<k<1.98\quad(\text{gp8}),\qquad
-0.09<k<2.09\quad(\text{mp-66}).
$$

For `gp8` a witness realizes $k=1$. For `mp-66` witnesses realize both $k=0$ and $k=2$. Their equal mixture realizes $k=1$ because the conditional second moments are the same in both and the means vanish. These lists exhaust the possible counts. A negative continuous order of $-1/4096$ cannot occur at this repeat size.

The distance from `gp8` to **any different integer count** lies in the same interval $(2.60,2.62]\times10^{-7}$ as $d$. The lower bound excludes both $k\le0$ and $k\ge2$. The upper witness has $k=0$. For `mp-66` this distance is zero.

## Which projected laws can come from three dimensions?

Write $d_j$ for the four sign vectors $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$. Their sum vanishes. Under the site group $T_d$, the four random projections $X_j=(2\pi/a)d_j\cdot u$ have identical marginals and sum to zero. Conversely, given such a coupling, uniformly permute the quartet and put

$$
u=\frac{a}{8\pi}\sum_{j=1}^4 d_j X_j.
$$

Since $d_i\cdot d_j=4\delta_{ij}-1$, this recovers each projection. Every tetrahedral operation permutes the four vectors, giving the required invariance. Thus the admissible conditional laws are exactly the **zero-centred 4-completely mixable laws** in the terminology of [Wang and Wang](https://doi.org/10.1016/j.jmva.2011.05.002). Each has mean zero. For example, $P(X<-3t)\le3P(X>t)$ for $t>0$, since at least one of the other three coordinates must exceed $t$.

This equivalence reduces the problem to mixtures of zero-sum quartets. The four entries of a quartet have equal conditional weight. There is no bound on their magnitudes.

## Constructing alternatives

The [support table](../data/carbon/tetrahedral.csv) gives every quartet in milliradians. Randomly permute the quartet and add an independent isotropic Gaussian as above, with projected standard deviation $\sigma$. Each orbit contributes a phase second moment and complex coefficient per unit mass

$$
V=\sigma^2+\tfrac14\sum_j x_j^2,\qquad
C_n=e^{-n^2\sigma^2/2}\tfrac14\sum_j e^{in(x_j-s\pi/2)}.
$$

For a fixed $\eta'$ solve for the **joint** weights. The rows impose each mass, each second moment $m_sv_s$, then the real and imaginary parts of the target coefficients. The verifier encloses the inverse of each square matrix and checks every weight exceeds $2\times10^{-5}$. Hence the solutions are smooth positive densities with exact moments, even when the prescribed displacement of a coefficient is zero.

| Case | $4096\eta'$ | $\sigma$ (rad) | Change in target |
|---|---:|---:|---|
| `odd` | $-16$ | 0.02 | None, 444 omitted |
| `midpoint` | $-16$ | 0.01 | $1.15\times10^{-6}(9-11i,14+4i,-11+9i,-14i)$ |
| `negative`, `zero` | $-1$, $0$ | 0.01 | None |
| `one`, `double` | $16$, $32$ | 0.01 | None |
| `upper` | $0.39$ | 0.0002 | None |
| `radius` | $0$ | 0.0002 | $-2.62\times10^{-7} w_n/\lvert w_n\rvert$ |

The last row uses the complex multipliers below. The small widths make the smooth laws approximate discrete orbit mixtures. They have no fitted thermodynamic interpretation.

## Proving a sign for every admissible law

The verifier specifies rational multipliers $D,q_A,q_B,w_n$ in `DUAL`, stored as $D,-q_A,-q_B$, then real and imaginary parts of $w$ in order $1,3,4,5$. For each sublattice form

$$
g_s(x)=(-1)^s-D+q_s(x^2-v_s)
-\sum_{n\in N}\operatorname{Re}\bigl(\overline{w_n}e^{in(x-s\pi/2)}\bigr).
$$

Suppose every zero-sum quartet satisfies $\tfrac14\sum_j g_s(x_j)\ge L_s$. Set $S(F)=D+\sum_n\operatorname{Re}(\overline{w_n}F_n)$. Integration against both measures cancels the variance terms and yields, for any candidate within radius $r$ of $F$,

$$
\left(1-\frac{L_A-L_B}{2}\right)b'
\ge S(F)+\frac{L_A+L_B}{2}-r\sum_{n\in N}|w_n|.
$$

The factor on the left is positive. At $r=0$ this proves the lower bounds on $\eta$. For `gp8` the right side stays strictly positive at $r=2.60\times10^{-7}$, with a certified positive margin.

For upper bounds, exchange the sublattices and reflect each displacement through the origin. This preserves tetrahedral invariance, swaps the variances and sends $(b,F_n)$ to $(-b,(-i)^n\overline{F_n})$. Apply the same inequality to the transformed data. At $r=2.60\times10^{-7}$ the resulting bound for `gp8` still gives $k<2$.

### From a finite table to the full continuum

The grid computation uses $G_s=g_s+q_sv_s$, independent of the two variances. Subtracting $q_sv_s$ from its lower bound gives $L_s$ for each target.

1. **Tails.** If any $|x_j|>5$, the average of $x_j^2$ exceeds $25/4$. The verifier checks $q_s>0$ and $(-1)^s-D+q_s(25/4)-\sum_n |w_n|>1$.
2. **Interpolation.** On $[-5,5]$, use $h=1/4096$ and $M=\sum_n n^3|w_n|\ge\sup |G_s'''|$. At each grid point $t$ subtract $h^2\max(0,G_s''(t)+hM)/8$ from $G_s(t)$ and round down to a multiple of $10^{-11}$. On an adjacent interval each endpoint pays at least the maximum possible excess of the linear interpolant over the function, by the second derivative interpolation remainder. The adjusted chord is therefore a lower bound throughout.
3. **Preserving zero sum.** Express the quartet in grid units as integer floors plus fractions. The fractions sum to an integer. They are a convex combination of binary vectors with that same sum. Indeed, move two fractional coordinates by opposite increments until one reaches 0 or 1, and split between the two extremal directions to preserve the starting point. Repeat until all coordinates are integral. This is a fixed-size [splitting argument](https://doi.org/10.1093/biomet/85.1.89). Thus the sum of the four adjusted interpolants is a convex combination of grid sums over **zero-sum** quartets.
4. **Exact minimum.** For integer grid indices centred at zero let $p_i$ be the scaled, rounded-down values. Compute $P_k=\min_{i+j=k}(p_i+p_j)$. The grid minimum of the quartet sum is exactly $\min_k(P_k+P_{-k})$. Divide by $4\times10^{11}$ and take the smaller of this value and one to include the tails. The computation checks integer ranges before using signed 64-bit arithmetic.

The pair calculation takes quadratic time and linear storage in the number of grid points. The signs follow from verified inequalities, independently of how the trial supports and multipliers were found.

## Reproduction and limits

From a checkout with the proof dependencies installed, run

```bash
python research/tetrahedral.py
```

The check uses 160-bit Arb arithmetic and encloses each archived variance and real or imaginary component within $\pm10^{-11}$ of its decimal value, taking zero as the centre for $\operatorname{Im}F_4$. This small box covers input rounding. The distance $d$ is defined separately for each fixed target and pair of variances. [Rebuilding the harmonic inputs](two-orders.md) requires the force fields and a numerical eigensolve. The proof starts at the moment data.

This is a post hoc test of identifiability. The exploratory search minimized $b$ over trial quartets by linear programming. Local minimization of the dual residuals over zero-sum quartets suggested additional columns. To target the sign boundary we moved each coefficient against its normalized complex multiplier and refitted the dual. For the constructive checks we fixed the contrast, allowed Gaussian smoothing and retained positive bases on rational support grids. Reproduction requires only the final certificates. Only the count statements impose a fixed repeat size. The model enforces neither an interatomic potential shared by the competing laws nor a joint many-body equilibrium. Actual measurements would additionally require phase-sensitive ionic coefficients, an origin and error control, as well as independent constraints on the variances. The distinction between the two fields quantifies sensitivity to the target data.
