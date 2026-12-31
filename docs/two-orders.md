# Can two diffraction orders identify the lighter sublattice?

[OffPath](../README.md) · [Ionic observable](recoil.md) · [Fixed test](https://github.com/andreaenea0/offpath/blob/4c121efde94dd5561222491347d91e1faaa53c29/docs/two-orders-protocol.md) · [Data](../data/carbon/two-orders.csv) · [Inference](../src/offpath/orders.py) · [Verifier](../research/two_orders.py)

For the simulated 1,024-site diamond samples at 1,200 K, two complex coefficients suffice if each site's projected motion is a centred Gaussian. With only reflection symmetry of the displacement law we can still determine the sign by adding a third order. If we drop reflection symmetry, **the same three complex numbers and the same two projected variances permit the opposite isotope order**. A fourth measurement rules out one explanation. [Other alternatives survive all four orders](#is-444-sufficient).

![Intervals at 1,200 K under Gaussian and symmetry assumptions, the projected displacement densities for opposite orders, and the difference in their real 444 coefficients.](figures/two-orders.png)

**a** PBE `gp8` at 1,200 K. The dashed line marks the assigned light-fraction difference. Even means symmetric about zero on each sublattice. **b** Two candidate displacement densities on sublattice A, each normalized separately. The curves are cropped to show the central peaks. The asymmetric alternative has small additional peaks near −1 rad. The complete A and B pairs yield identical 111, 333 and 555 coefficients at the central data. **c** The red marks predict the change in $\operatorname{Re}F_{444}$ from the harmonic value for each field. Bars propagate a componentwise $10^{-5}$ box through the alternative model with the projected variances fixed. [Plot code](../research/two_orders_figure.py)

## What is actually measured in the model?

Use [normalized ionic coefficients](recoil.md#from-interference-to-ionic-fourier-data) with positive Fourier phase. An index $n$ here denotes the oriented triple $(n,n,n)$. Set $\xi=2\pi(u_x+u_y+u_z)/a$ for a displacement $u$ from an assigned site. Let $\nu_A,\nu_B$ be the two distributions of $\xi$ weighted by inverse mass and normalized **jointly**. Their masses $m_A+m_B=1$ give the contrast $b=m_A-m_B$. At equal bulk isotope fractions, $b=\gamma\eta$, with $\gamma=(1-\rho)/(1+\rho)$, $\rho=12/13.00335483507$.

$$
F_n=\int e^{in\xi}\,d\nu_A+(-i)^n\int e^{in\xi}\,d\nu_B .
$$

For separately even laws the sine contributions vanish. Thus the cosine integrals $(C_1,C_3,C_5)$ are the three real parts on A and the signed imaginary parts $(-,+,-)$ on B. A zero mean alone does not remove a sine contribution. All results assume calibrated complex coefficients with a known phase origin. A single diffraction intensity does not supply these data.

Higher diffraction orders in diamond are standard in [standing-wave Fourier imaging](https://doi.org/10.7567/1347-4065/ab4dec), and [Tanemura and Kato](https://doi.org/10.1107/S0567739472000154) measured absolute structure factors in silicon. The tools below include classical [log convexity](https://doi.org/10.1214/14-ss107), [moment inequalities](https://doi.org/10.1137/S1052623401399903) and extrapolation of positive exponential mixtures. [Brown and Grabovsky](https://doi.org/10.1137/24m1652325) study a different data and error model for the latter problem. Our claim concerns the bounds for these particular phase channels, their sharpness and the explicit failure under asymmetric motion. We have no demonstration of a probe meeting the [ionic response requirements](recoil.md#attempts-to-break-the-measurement-model).

## Two orders with heterogeneous Gaussian motion

A Gaussian of phase variance $v$ contributes $z=\exp(-v/2)$ at 111 and $z^9$ at 333. The variance may vary between every pair of sites. For either channel let $x=C_1$, $y=C_3$ and $m$ be its total weight. Jensen's inequality for $z^9$ gives

$$
m\ge L(x,y)=(x^9/y)^{1/8},\qquad 2L_A-1\le b\le1-2L_B .
$$

For $0<y<x$ the interval is exact over arbitrary positive mixtures, subject to the known total and any independent restrictions on $b$. At $m=L$ take a single attenuation $x/m$. For $m>L$ mix attenuations $t$ and 1 while maintaining mean $x/m$. As $t$ moves from zero to $x/m$, the ninth moment per unit mass varies continuously from $x/m$ to $(x/m)^9$. The required intermediate value occurs at $t>0$. If only finite variances are allowed and $x=y$, all mass must have $z=1$. At this boundary the implementation returns a conservative enclosure.

For absolute error $\epsilon$ in each normalized coefficient, use $(x-\epsilon)_+$ and $y+\epsilon$ in the bound, also retaining $m\ge x-\epsilon$. This treats the two components of a complex coefficient separately. It is conservative for a disk of errors. The class of centred Gaussian mixtures includes the harmonic calculations used here. It permits many distributions which are not solutions of a common force model.

### A sharp limit from the range of variances

Suppose $z\in[\ell,1]$ for $0<\ell<1$. If both ends of a smaller range are known, divide $z$ by the upper end and rescale each moment by the corresponding power. Define

$$
c=\sum_{j=0}^8\ell^j,\quad d=c-1,\qquad
\kappa=\frac{9d}{8c}\left(\frac9c\right)^{1/8}.
$$

In exact data the **smallest uniform margin** above which the sign is always determined is $1-\kappa$ in units of $b$. Here both sublattice weights may range over the full probability simplex. The statement concerns the continuous mixture model, before imposing finite isotope counts.

The secant $z^9\le cz-d$ supplies $m\le(cx-y)/d$. Together with Jensen and $\ell^8 x\le y\le x$ this describes the exact feasible masses, since one can mix the constant and endpoint laws with the same mean. For two masses giving identical moments, normalize the larger to one. The smallest possible smaller mass is obtained by minimizing $L(x,cx-d)$ over $[\ell,1]$. Differentiation gives $x_\ast=9d/(8c)$ and $y_\ast=d/8$. The derivative changes from negative to positive there, since the slope $c$ of the secant lies between the endpoint derivatives. The minimum equals $\kappa$. Equality pairs an endpoint mixture with a single attenuation $(c/9)^{1/8}$.

If $m_A>1/2$ can be confused with $m_A'\le1/2$, then $m_B\ge\kappa m_B'\ge\kappa/2$ and $b\le1-\kappa$. The bound is attained against a balanced alternative by taking $m_B' = 1/2$, $m_B = \kappa/2$ and the complementary A weights. The ratio on A is $1/(2-\kappa)\ge\kappa$. Every ratio in $[\kappa,1]$ occurs by continuously varying the endpoint mixture. A small perturbation of the balanced alternative gives strictly opposite signs arbitrarily close to this threshold.

With 111 alone the analogous ratio is $\ell$. If $\ell=e^{-\sigma^2/2}$, the worst ambiguous sign margin therefore falls from $\sigma^2/2+O(\sigma^4)$ to $9\sigma^4/32+O(\sigma^6)$. No nontrivial uniform margin survives unbounded variances.

## What survives without Gaussian motion?

Keep just evenness in each sublattice. Write $z=\cos\xi\in[-1,1]$ and $x,u,v$ for its first, third and fifth unnormalized power moments. Multiple-angle identities give

$$
x=C_1,\qquad u=(3C_1+C_3)/4,\qquad v=(10C_1+5C_3+C_5)/16.
$$

For $r\in[1/2,1]$ the cubic $P_3$ given by $1-P_3(z)=(z-r)^2(z+2r)/(2r^3)$ is bounded above by one. Its integral is a lower bound for $m$. If $x>0$ and $r=\sqrt{u/x}$ lies in that interval, the bound is $x/r$, attained by mass $x/r$ at $r$.

A third order provides another polynomial. For $1/2\le t\le1$ let

$$
1-P_5(z)=
\frac{(1-z)(z-t)^2\big[(2t+1)z^2+(2t+1)^2 z+2t(t+1)^2\big]}{2t^3(t+1)^2}.
$$

The bracket is increasing on $[-1,1]$ and equals $2t^3$ at $-1$. The polynomial $P_5$ has only odd powers. It is at most one, with equality at $t$ and 1. When $x>u$, take

$$
t=\sqrt{\frac{u-v}{x-u}},\qquad
w=\frac{x-u}{t(1-t^2)},\qquad a=x-tw .
$$

If $1/2\le t<1$ and $a,w\ge0$, the law $w\delta_t+a\delta_1$ matches all three moments and attains the lower bound $w+a$. For either degree any extra mass can be placed at $z=0$, invisible to all the odd orders. Taking the two phase signs equally realizes each atom as an even distribution. Thus the resulting noiseless interval is sharp on the stated branches for this class.

The [implementation](../src/offpath/orders.py) clips the design parameters to the proved range. It subtracts $\epsilon$ times the sum of absolute cosine coefficients from each candidate lower bound and keeps the best. This remains valid with parameters chosen from the noisy data because the polynomial inequalities hold for every admissible parameter. The noisy bounds carry no claim of optimality.

## Prediction and follow-up checks

The [timestamped protocol](https://github.com/andreaenea0/offpath/blob/4c121efde94dd5561222491347d91e1faaa53c29/docs/two-orders-protocol.md) fixes two additional fields, a 432-site sample with known $\eta=1/108$, and $\epsilon=10^{-5}$. In all four cases 111 alone admitted both signs. With 333 added, all four Gaussian intervals contained the truth, cleared the lower threshold 0.006 and had widths below 0.003. Inversion and mixture controls passed.

| Field | Temperature | Gaussian interval for $\eta$ | Even, two orders, lower endpoint | Even, three orders, lower endpoint |
| --- | ---: | ---: | ---: | ---: |
| PBE `gp6` | 300 K | [0.008625, 0.009893] | +0.003948 | +0.008376 |
| PBE `gp6` | 1,200 K | [0.008615, 0.009903] | −0.014193 | +0.006575 |
| LDA `gl` | 300 K | [0.008626, 0.009893] | +0.004117 | +0.008386 |
| LDA `gl` | 1,200 K | [0.008616, 0.009902] | −0.012201 | +0.006828 |

Only the Gaussian and single-order tests and their controls were specified in advance. The even-law bounds, the reused 1,024-site samples with $\eta=1/256$ and the following construction are exploratory. [Full precision results for all eight cases](../data/carbon/two-orders.csv)

## A counterexample with the same means and variances

At 1,200 K the three-order even bound gives $\eta>0.001300$ for `gp8` and $\eta>0.001054$ for `mp-66`, rounding down both endpoints. Yet opposite order $\eta=-1/256$ is compatible with the **same three complex coefficients**, if each displacement law may be asymmetric. The counterexample preserves zero conditional means and both inverse-mass-weighted conditional phase variances.

Use six Gaussian components of standard deviation $1/20$ rad on each sublattice. Their centres in hundredths of a radian are

| A | B |
| --- | --- |
| −120, −95, −15, −10, 20, 25 | −110, −65, −25, −15, 10, 20 |

The unknowns are twelve **joint** weights. For each sublattice constrain the three integrals of $1,\xi,\xi^2$ to its reversed mass, zero and that mass times the original conditional variance. For each of $n=1,3,5$ match both parts of $F_n$. The column at centre $h$ on site type $j=0,1$ contributes

$$
\exp[-n^2/800+in(h-j\pi/2)]
$$

to this complex row. These twelve real equations form a square system. The centres came from numerical searches over discrete supports. The proof uses the fixed centres and no optimizer.

At 192-bit precision the [Arb check](../research/two_orders.py) encloses the inverse matrix and propagates independent radii $10^{-5}$ for each real and imaginary component and $10^{-9}$ rad² for each conditional variance. Every weight stays above $1.3\times10^{-4}$ in both boxes. A second calculation verifies that the positive-order Gaussian laws specified by the computed binary variances and nominal isotope masses lie inside the respective boxes. The intervals certify the inverse construction conditional on those inputs. The underlying electronic structure and eigensolver are outside the interval proof.

**A discriminating prediction.** At 444 the B phase returns to one. The harmonic values of $\operatorname{Re}F_{444}$ are 0.756462 and 0.747628 respectively, rounded. Multiplying the fourth-order row by the enclosed inverse **before** propagating the box proves that its real part in each constructed alternative falls more than $7\times10^{-4}$ below the corresponding reference. This separates these particular alternatives. The next test searches for alternatives that also reproduce 444.

## Is 444 sufficient?

**No.** The previous calculation distinguishes a specified pair of hypotheses. A change of support produces alternatives that survive the fourth measurement as well. This second search was performed after seeing the separation above.

Keep the same 1,200 K references, conditional means and both conditional variances. Use eight components on A and six on B, with standard deviation $1/50$ rad. Add the real and imaginary parts of 444 to the system. The [six lists of centres](../research/two_orders.py) are frozen in `FOUR_NODES`. Numerical linear programming supplied candidate locations. Only positivity of the weights at these fixed locations enters the proof. In both force fields the fourteen-equation solve gives the following results.

| Reference $\eta$ | Alternative $\eta$ | Agreement at 111, 333, 444 and 555 | Smallest joint weight, rounded down across both fields |
| ---: | ---: | --- | ---: |
| $+1/256$ | $0$ | Exact | 0.000044 |
| $+1/256$ | $-1/4096$ | Exact | 0.000026 |
| $+1/256$ | $-1/256$ | One common observation with error below $10^{-5}$ per complex coefficient | 0.000033 |

For the first two rows the right-hand side is the enclosed **forward Gaussian sum**, without rounding it to a printed decimal. In the last row the alternative differs from that sum by

$$
\Delta F=10^{-6}(9-11i,\ 14+4i,\ -11+9i,\ -14i)
$$

in increasing order. The midpoint between the reference and alternative is a possible observation of either, since $\max_n|\Delta F_n|/2=\sqrt{212}\,10^{-6}/2<7.3\times10^{-6}$. The last row is a worst-case ambiguity under bounded errors. It does not assert that the alternative fits an observation centred exactly on the harmonic prediction to $10^{-5}$.

The balanced and full-reversal alternatives respect the integer isotope counts possible in the 1,024-site sample. The smaller opposite contrast is a result for continuous weights or a larger population, for example 16,384 sites. A single exchange in 1,024 sites cannot produce $-1/4096$. The constructions match the conditional variance in the measured direction on each sublattice. They do not match every site covariance or impose a shared interaction potential.

## Why this obstruction can persist at arbitrarily small contrast

A local argument explains the role of the distribution class. Start with balanced, smooth displacement densities on A and B, positive on some open sets. Fix finitely many nonzero Fourier vectors and any finite collection of conditional polynomial moments. There is a nonzero range of **continuous** mass changes that leaves all these data invariant. This is a finite moment argument. The explicit calculations above determine much more about the size of the ambiguity in the chosen examples.

For each sublattice take a nonnegative smooth bump $w$ supported where its density is bounded away from zero. In the weighted inner product with weight $w$, project 1 onto the span of the measured cosines and sines and the polynomials $p_j-\langle p_j\rangle$ centred under that sublattice's conditional law. The residual $r$ cannot vanish. An identity on the open set would hold everywhere by analyticity. Boundedness would force the polynomial combination to be constant, hence zero by centring. Distinct nonconstant Fourier modes cannot then sum to 1.

The signed density $h=wr/\int wr$ integrates to one, since $\int wr=\int wr^2>0$. It changes none of the measured nonconstant modes, and its $p_j$ moments equal the original conditional values. Add $\delta h_A$ on A and subtract $\delta h_B$ on B. Both signs of sufficiently small $\delta$ preserve positivity. The total stays one, conditional moments stay fixed, and the imbalance changes by $2\delta$. This explains why sign guarantees require a margin or further assumptions. It gives no lower bound on the ambiguity for a particular finite sample.

The adversaries are smooth probability densities in the projected coordinate. We have not shown that any specific anharmonic diamond Hamiltonian realizes them. They identify a missing assumption in the inference. The [general Fourier result](recoil-limit.md) addresses a wider class of distributions with a different target and different guarantees.

## Reproduce

With the [research dependencies](recoil.md#reproduction) installed, run

```sh
python research/two_orders.py
python research/two_orders_figure.py
python -m pytest -q tests/test_orders.py
```

The replay regenerates the data from the four archived fields, checks the table and checks the initial 444 separation and verifies all six four-order constructions. Use `--csv data/carbon/two-orders.csv` on the first command to rewrite the table.
