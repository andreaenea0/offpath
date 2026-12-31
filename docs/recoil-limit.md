# The extra reflection needed for an error bar

[OffPath](../README.md) · [Physical observable](recoil.md) · [Polynomial proof](recoil-aperture.md) · [Verifier](../research/recoil_limit.py) · [Code](../src/offpath/recoil.py)

A contrast estimate and an error bar can need different Fourier data. For a particular partition of the diamond lattice and a specified accuracy, the two smallest squared radii are **43 and 48**. Both lower bounds allow nonlinear inference. The difference is visible even with perfect data.

## Exactly what is being estimated?

On the three-dimensional torus let $t=2\pi r/a$, with $a$ the conventional cubic lattice constant. Define

$$
C=\prod_i\cos t_i,\quad S=\prod_i\sin t_i,\quad
s=\operatorname{sgn}(C-S),\qquad E=\frac43(1-C^2-S^2).
$$

Take the sign at a tie to be zero. The surface separating the two basins is the leading diamond nodal approximation in [Gandy et al., equation 3b](https://doi.org/10.1016/S0009-2614(00)01418-4). The site at the origin has sign $+1$, its neighbour at $(\pi/2,\pi/2,\pi/2)$ has sign $-1$. The partition is a modelling choice. We make no minimal-area or nearest-neighbour claim about it.

Let $\mu$ be **any Borel probability measure** on this torus. Observe the complex numbers $F_g=\int e^{ig\cdot t}d\mu$ for integer triples with $\lVert g\rVert^2\le R$. The normalization $F_0=1$ is known. Write $b=\int s\,d\mu$ and $L=\int E^3\,d\mu$. The latter measures how concentrated the distribution is around the ideal sites. Near a site $E$ vanishes quadratically, so a displacement of scale $\epsilon$ has local cost of order $\epsilon^6$. There are **sixteen** zeros per conventional cell, including eight unoccupied positions. The [eight physical sites](recoil-local.md) give different thresholds. The cubic power is fixed throughout this theorem. Changing the loss, data or class of measures defines a different problem.

| Required for every $\mu$, with a uniform finite constant $K$ | Smallest $R$ | Achieved guarantee |
| --- | ---: | --- |
| A number $T(F)$ satisfying $\lvert T-b\rvert\le K L$ | 43 | $K=1$, optimal |
| An interval $I(F)$ containing $b$ with length at most $K L$ | 48 | $K=2$, optimal |
| A sign decision that may abstain, never errs and decides when $\lvert b\rvert>K L$ | 48 | $K=2$, optimal |

Neither $L$ nor a bound on it is supplied to the algorithm. The lower bounds even grant all integer frequencies inside the ball. The upper bounds use only allowed diamond reflections. No claim is made about the fewest individual measurements or the optimal design on a restricted family of harmonic distributions.

## Why nonlinear point estimates also need 43

The [six-orbit polynomial $Q$](recoil-aperture.md) has squared radius 43 and $|s-Q|\le E^3$ pointwise. It gives the first row by integration. That proof rules out smaller polynomials. To extend necessity to arbitrary estimators, use the following finite-dimensional reduction, related to [optimal affine recovery](https://doi.org/10.1016/0885-064X(86)90009-9).

Assume an estimator satisfies the first row. If a finitely supported signed measure $\lambda$ annihilates all measured modes, its positive and negative parts have equal total mass. Normalising them gives identical data. Apply the error inequality to both and subtract. This gives

$$
\left|\int s\,d\lambda\right|\le K\int E^3\,d|\lambda|.
$$

On any finite set of points, the real evaluation vectors of polynomials in the measured modes form a linear subspace. This subspace meets the closed box of values $s\pm K E^3$. Otherwise a separating functional vanishing on the subspace gives exactly a signed measure violating the inequality. Here we use ordinary finite-dimensional separation of a subspace and a compact convex box.

Include a fixed finite set on which evaluation is injective, for example a fine enough uniform grid. The box on this set bounds all polynomial coefficients. The remaining closed pointwise constraints have the finite intersection property on this compact coefficient set. Hence a single polynomial works everywhere, even though $s$ is discontinuous. The [exact obstruction below 43](recoil-aperture.md#why-no-shorter-contrast-works) and the limiting error at a basin boundary now apply to every estimator. In particular $K\ge1$.

## The price of a confidence guarantee

A deterministic interval and a sound sign test each imply, for every pair of laws with exactly the same data,

$$
b(\nu)-b(\mu)\le K L(\mu).
$$

For an interval this follows from its length. For a sign test suppose the inequality fails and choose a threshold $z$ strictly between $b(\mu)+K L(\mu)$ and $b(\nu)$. Add to each law a common mass $|z|$ at a site with sign $-\operatorname{sgn} z$, then divide by $1+|z|$. This shifts both numerators by $-z$ without adding any cost. The first law forces a negative decision, the second forbids it.

Repeat the finite-set argument above using the **one-sided** box $[s,s+KE^3]$. A separating signed measure would obey $\int s\,d\lambda>K\int E^3\,d\lambda_-$, where $\lambda_-$ is its negative part. This contradicts the pair inequality. There must therefore be a polynomial $P$ with

$$
s\le P\le s+KE^3.
$$

At the common midpoint $(\pi/4,\pi/4,\pi/4)$ the one-sided limits require $1\le P\le -1+K$. Thus **$K\ge2$** for either task at every finite radius. The same separation applies on smaller support sets with zero-cost sites of both signs, although those sets may omit this jump. We use that fact in the [eight-site proof](recoil-local.md).

## A sharp upper bound ending at 444

Let $R_g$ be the average of $\cos(g'\cdot t)$ over the orbit of $g$ under coordinate permutations and even sign flips. With the [six-orbit contrast](recoil-aperture.md) use

$$
8 W=8-15 R_{220}+R_{400}+8 R_{422}-R_{620}-R_{444}.
$$

The crucial pointwise inequality is

$$
|s-Q|\le W\le E^3.
$$

Integration gives the interval $\langle Q\rangle\pm\langle W\rangle$ of length at most $2L$. Report a sign if it excludes zero. When $|b|>2L$ the sign is determined. This achieves **both optimal constants** and uses 56 conjugate pairs for the centre and 37 for the radius, plus the known normalization. It averages measured coefficients over orbits without assuming that a particular sample is symmetric. The direct expansion of $E^3$ reaches $(6,6,0)$.

### Certificate for the upper inequality

Let $s_1,s_2,s_3$ be the elementary symmetric polynomials in $u_i=\cos(2t_i)$. The orbit expansion gives

$$
W=1-\frac{s_1^2s_2}{12}-\frac{s_1^2}{6}-\frac{s_1s_3}{4}
 +\frac{2s_2^2}{3}-\frac{s_2}{2}-s_3^2,\qquad E=1-s_2/3.
$$

After ordering by absolute value and optionally exchanging sites, write $u=(X,\sigma XY,\tau XYZ)$ for $X,Y,Z\in[0,1]$ and both independent signs. The [exact verifier](../research/recoil_sharp.py) checks this expansion and the 784 nonnegative Bernstein coefficients of $864(E^3-W)$ at degrees $(6,6,3)$ over the four cubes.

### Certificate for the lower inequality

For $\sigma=+1$ use the two half-angle regions of the [contrast proof](recoil-aperture.md#equal-signs-on-the-two-largest-absolute-coordinates). Replacing $E^3$ by $W$ in both inequalities gives 50,024 nonnegative coefficients in $\mathbb Z[\sqrt2]$. At a tie in this region $Q=0$ and $W$ equals 1 or $4/3$.

For $\sigma=-1$, the verifier checks another 560 integer Bernstein coefficients at degrees $(6,4,3)$ for the two claims

$$
W\ge 3/4,\qquad W\ge 1+3|s_3|/32-(s_1+s_3)^2/4.
$$

Here $s_2\le-|s_3|$, $|s_1|\le1$ and $|s_1+s_3|=4|p(C+S)|\le 1+s_2\le1$, with $p=C-S$. Write $Q=pA+(C+S)B$ with $A,B$ the even and odd polynomials called $E,O$ in the [orbit expansion](recoil-aperture.md#opposite-signs-on-the-two-largest-absolute-coordinates). Their formulas give $1\le A\le270/128$ and $|B|\le125/256$. As $p^2+(C+S)^2=(1+s_2)/2\le1/2$, Cauchy–Schwarz gives $|Q|<7/4\le1+W$.

In $B$ the term proportional to $s_1+s_3$ contributes nonnegatively to $sQ$. The other term has magnitude at most $3|s_3|/32$. For $p\ne0$ this gives

$$
sQ\ge |p|-3|s_3|/32
\ge (s_1+s_3)^2/4-3|s_3|/32\ge1-W,
$$

since $|C+S|\le1$. At $p=0$ the same formulas give $|Q|\le3|s_3|/32\le W-1$. This completes the proof.

## A counterexample to every narrower error bar

Restrict the unknown distribution to the body diagonal $(t,t,t)$. On this line

$$
s=\operatorname{sgn}\cos(t+\pi/4),\qquad E=\sin^2(2t)=X .
$$

For $R<48$, every measured exponential restricts to order $|n|=|g_1+g_2+g_3|<12$ by Cauchy–Schwarz. For $R=48$ the only additional orders here are $\pm12$, supplied solely by the pair $\pm(4,4,4)$.

Let $B_x$ denote the equal mixture of the reflections and quarter turns of any angle with $X=x$. Its mean sign vanishes. Its Fourier coefficients below order 12 vanish except for the constant and orders $\pm4,\pm8$, which equal $1-2x$ and $1-8x+8x^2$. Let $H_\pm$ be probability distributions with densities $1\pm\cos(13(t+\pi/4))$ relative to uniform angular measure. Both are nonnegative and agree with the uniform distribution at orders 1 through 12. Their mean signs are $\pm 2/(13\pi)$ by direct integration.

For any $0<u\le1/2$ set

$$
w=\frac{u^2}{2},\qquad m=\frac{(2-u)^2}{5},\qquad c=\frac{5u}{4(2-u)}.
$$

Consider three probability laws

$$
\mu_u=\tfrac12(B_0+B_u),\qquad
\nu_\pm=(1-m-w)B_0+m B_c+w H_\pm.
$$

They have identical Fourier data below 48. In fact $mc+w/2=u/2$ and $mc^2+3w/8=u^2/2$, so both relevant moments of $X$ agree. However,

$$
L(\mu_u)=u^3/2,\qquad b(\nu_\pm)=\pm h,\qquad h=u^2/(13\pi).
$$

Any always-valid interval for the common data has length at least $2h$. Dividing by $L(\mu_u)$ gives $4/(13\pi u)$, which diverges. The width requirement applies even to the **low-cost compatible distribution** $\mu_u$, while the two adversaries force the endpoints apart. This is exactly where the extra information is needed.

For the sign decision, mix every law with a common point mass of fraction $h/2$ at the origin. The modified $\mu_u$ now has positive contrast $h/2$ with diverging contrast-to-cost ratio. The modified $\nu_-$ has negative contrast. No always-sound sign decision can resolve these common data at any fixed margin multiple. In contrast, a point estimate with a guarantee involving the **unknown** $L$ need not indicate when it can be trusted.

The argument persists for smooth strictly positive densities. For each fixed $u$, convolve all the laws with the same sufficiently narrow periodic heat kernel. The matched Fourier data remain equal. The costs converge by continuity and the signs converge since none of these laws charges the boundary. The argument also persists if only the pair $\pm(4,4,4)$ is removed from the closed ball at 48. Reflecting an even number of coordinates shows that **each of the four body-diagonal 444 pairs is indispensable** at this cutoff.

These adversaries are positive position laws. We do not claim that they arise from the two fixed carbon Hamiltonians. The [thermal calculation](recoil.md) is a separate application of the upper bound.

## Reproduction and scope

```sh
python research/recoil_aperture.py
python research/recoil_sharp.py
python research/recoil_limit.py
```

The first two scripts certify the global pointwise inequalities. The third checks mixture identities, support and the diagonal geometry. The limiting argument is analytic. Positivity and integration of polynomial majorants are classical tools in the [generalised moment problem](https://doi.org/10.1137/S1052623401399903). The specific claim here concerns the paired radii, loss and measurement model above.
