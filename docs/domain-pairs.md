# Random local triples and the angular curve of perfect order

[OffPath](../README.md) · [Domain construction](domains.md) · [Spin model](dipolar.md) · [Prior work](moment-literature.md) · [Proof calculation](../research/domain_pairs.py) · [Tests](../tests/test_domains.py)

Suppose two measurements are available without noise. One gives the complete probability distribution of the three labelled carbon neighbours retained after deleting any one vertex of a tetrahedron. The other gives the bulk dipolar NMR second moment at **every field angle**. How accurately do they determine the fraction $\theta$ of tetrahedra violating the two-and-two isotope rule?

At half occupation on diamond, a single pair of observations is compatible with every value in

$$
\boxed{\frac{1000}{2329}\le\theta\le\frac{40}{43}}
\qquad (42.94\%\ \text{to}\ 93.02\%\ \text{approximately}).
$$

* Every one of the eight labelled triples has probability $1/8$, for each choice of omitted vertex and either sublattice.
* The entire angular second moment equals the cubic average of [X](dipolar.md#a-smaller-periodic-example), a pattern in which **every** tetrahedron is balanced.

This ambiguity spans more than 50 percentage points. At $\theta=5/8$ even the **sixteen labelled configurations of all four neighbours** have probability $1/16$ each. The long-range weighted pair sum still gives the curve of X.

Each example is a stationary, cubic-symmetric, finitely dependent binary field. Spatial frequencies and moments hold almost surely in a single realization in the thermodynamic limit. The theorem concerns the ideal [secular dipolar second moment](dipolar.md). The triple laws describe sites sampled without isotope selection. Turning them into an optical prediction would require a model of defect formation and detection. Observations across overlapping tetrahedra, higher NMR moments and the full line shape can carry additional information.

## Two quantities that can be chosen together

Write $s_i=+1$ for ¹³C and $-1$ for ¹²C. Let $\rho$ be the average product on a tetrahedral edge, equivalently a [nearest pair on an FCC sublattice](pair-nmr.md). A balanced tetrahedron has average edge product $-1/3$. A three-to-one split gives zero and a monochrome tetrahedron gives one.

**Theorem.** Fix the cubic average of the angular curve of any stationary perfectly balanced texture. For every $0<\theta<1$ there are fields of the kind above with that exact curve and

$$
\rho=-\frac{1-\theta}{3}+\theta b
$$

for every $b$ in the applicable interval. These are sufficient ranges. The proof does not establish optimal endpoints.

| Target curve | Certified $b$ | Attainable $\theta$ with $\rho=0$ |
| --- | ---: | ---: |
| Any perfect target | $[0.309,0.378]$ | $[500/1067,1000/1927]$ |
| X | $[0.025,0.443]$ | $[1000/2329,40/43]$ |

For example, fix $\theta=1/2$. For **every** perfect target one may choose any $\rho$ from $-0.012$ to $+0.022$, including zero, while keeping both the defect fraction and the entire angular curve fixed. Thus even the sign of this pair correlation can remain undetermined.

### What three neighbours miss

Global sign reversal preserves the law and kills all odd moments. Tetrahedral rotations act transitively on the six edges, and the space group exchanges the two sublattices. Every edge therefore has the same mean product $\rho$. For any three specified vertices and signs $a_i=\pm1$, expand the product of the three indicators $(1+a_i s_i)/2$ to get

$$
\Pr(s_1=a_1,s_2=a_2,s_3=a_3)
=\frac{1+\rho(a_1a_2+a_1a_3+a_2a_3)}8 .
$$

At zero correlation the three sites are independent. Substituting $b=(1-\theta)/(3\theta)$ gives the intervals in the last column. A four-site measurement would also see

$$
\kappa=\mathbb E[s_1s_2s_3s_4]=\frac{5+6\rho-8\theta}{3},
$$

by the [violation identity](domains.md#4-set-the-actual-defect-fraction). With $\rho=0$ the four-site law is $(1+\kappa a_1a_2a_3a_4)/16$. At $\theta=1/2$ the fourth product is $1/3$. At $5/8$ it vanishes. Independence within a tetrahedron leaves correlations at other displacements unconstrained by this calculation.

**An estimation limit.** Even with exact triple laws and the whole angular curve, the worst-case absolute error in $\theta$ exceeds 25 percentage points for the random-triple example. The two endpoints give the same data, so at least one error is at least half the interval length. Holding $\rho=0.025$ instead gives the same triple laws across $1075/2329\le\theta<1$ for X. Taking the supremum gives the stronger lower bound $627/2329$, about 26.92 percentage points. The triangle inequality also applies to expected absolute loss for randomized estimators.

## Proof by controlling three coordinates

Use the [finite domain construction](domains.md). A mark supplies a stationary, cubic-averaged sign field, multiplied by an independent fair sign. Each site reads its value in the mark with highest priority in a cube of odd side $L$. In the notation there, $T$ is the perfect pair of dimensionless moment corrections $(F_{100},F_{111})$, and $T_L$ includes attenuation by the exact overlap probability. The other marks violate the rule everywhere. Denote their attenuated moment vectors by $V_{i,L}$ and **unattenuated** edge correlations by $r_i$.

| Mark | Edge correlation $r_i$ | Reason |
| --- | ---: | --- |
| [Stripe](pair-nmr.md#a-clustered-ensemble-invisible-at-every-angle) with period $n=1024,2,4$ and sign $-,+,+$ respectively | $1-2/n$ | Six FCC steps change the layer index |
| [L+ and L−](dipolar.md#a-smaller-periodic-example) | 0 | Three-to-one splits |
| Constant sign, chosen fairly per mark | 1 | Every tetrahedron is monochrome |

For the last mark every sign product is one, so its unattenuated correction is the pure-lattice sum $S$. An individual constant copy is monochrome. The fair choice at each independent seed and finite dependence give half occupation on each sublattice in the final field.

### 1. Invert the interface correction

Choose any odd $L\ge10^6/\min(\theta,1-\theta)$. Let $h$ be the probability that a pair of vertices shares its mark. Let $p_4$ be the probability that all four share a mark and $p_{22}$ that they form two pairs of winners. Their [exact formulas](domains.md#4-set-the-actual-defect-fraction) give the required unattenuated edge correlation $r$ and unconditional probability $\lambda$ of a violating mark directly.

$$
r=\rho/h,\qquad
\lambda=\frac{\theta-5(1-p_4)/8-3(h-p_4)r/4+3p_{22}r^2/8}{p_4}.
$$

Conditional on a violating mark, the required moment vector and edge correlation are

$$
Y=T+\frac{1-\lambda}{\lambda}(T-T_L),\qquad
z=\frac{r+(1-\lambda)/3}{\lambda}.
$$

It remains to express $(Y,z)$ as a convex combination of $(V_{i,L},r_i)$. Multiplying those weights by $\lambda$ gives the unconditional probabilities $p_i$. This will enforce the target curve, $\theta$ and $\rho$ simultaneously.

### 2. Bound the changes without assuming a solution

Put $M=10^6$. Since $1-p_4<12/L$, $h\ge p_4$ and $|\rho|<1/2$, we have $|r|<1$ and $|r-\rho|<13/L$. Both $h-p_4$ and $p_{22}$ are bounded by $1-p_4$. Subtract $\theta$ in the expression for $\lambda$ and use $|\theta-5/8|\le5/8$ to get

$$
|\lambda-\theta|\le\frac{(5/8+3/4+3/8)(1-p_4)}{p_4}<22/L .
$$

In particular $\theta/2<\lambda<1$. Then

$$
z-b=\frac{r-\rho+(\theta-\lambda)(b+1/3)}{\lambda},\qquad
|z-b|<\frac{2(13+22)}{L\theta}\le0.00007 .
$$

The [first-moment estimate](domains.md#5-a-finite-size-bound-and-a-second-example) applies to any sign field, including the additional marks here. With $k=(160,800)$ the componentwise changes satisfy

$$
|V_{i,L}-V_i|\le k/M,\qquad |Y-T|\le 2k/M.
$$

### 3. Enclose two mixtures on opposite sides of the required correlation

Use planar coordinates $x=F_{100}$ and $y=F_{111}+0.41114 F_{100}$. The second coordinate has very small variation over the [perfect Fourier family](dipolar.md#why-no-stacking-sequence-can-escape-the-intervals). The interval sums enclose every perfect target in

$$
-1.4461\le x\le-0.6463,\qquad -4.3924\le y\le-4.3912.
$$

For X the left edge can be replaced by $-0.647$. Enlarge either rectangle by $2(160,800+0.41114\cdot160)/M$ in both signs to cover $Y$. Enlarge each vertex interval in the original coordinates by $k/M$ to cover $V_{i,L}$.

At each corner of the enlarged rectangle, solve for two mixtures giving precisely that planar point.

* The higher correlation uses the three stripes.
* The lower correlation uses L+, L− and the fair constant mark. At the two left corners of the wider rectangle only, replace the constant mark by the period-1024 stripe.

For a corner $P$ in the original coordinates, subtract $P$ from each triangle vertex and call the results $u,v,w$. Divide the three areas $\det(v,w),\det(w,u),\det(u,v)$ by their sum to get the weights. Average the $r_i$ with the same weights. The [rational calculation](../research/domain_pairs.py) checks all eight corners, including the vertex uncertainties. Every weight exceeds 0.005. The two averages bracket the required $z$ strictly.

| Target | Lower mixture | Required $z$ lies within | Higher mixture |
| --- | ---: | ---: | ---: |
| Any perfect target | < 0.30890 | $[0.30893,0.37807]$ | > 0.37830 |
| X | < 0.02490 | $[0.02493,0.44307]$ | > 0.44330 |

Write $Y$ as a convex combination of the four corners. Combine their lower mixtures with those coefficients and do the same for the higher mixtures. This permits **different triangles at different corners**. Both resulting mixtures have planar coordinate $Y$. Their edge correlations $z_-<z<z_+$ remain on opposite sides of $z$. Taking fraction $(z-z_-)/(z_+-z_-)$ of the higher mixture completes the construction.

The intervals certify existence using exact weights. Rounded weights would in general give different moments. The large sufficient $L$ bounds the dependence range in quarter-cell units. It gives no prediction of domain size in a grown sample.

## Reproduce

Run `python research/domain_pairs.py` and `python -m pytest -q tests/test_domains.py`. The tests independently count the fifteen partitions of four winners, evaluate the sixteen local sign outcomes, and solve the planar systems at all 64 endpoint perturbations of each triangle. The proof uses the interval bounds for the entire uncertainty boxes.
