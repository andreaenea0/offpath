# One angular curve, every defect fraction

[OffPath](../README.md) · [Spin model](dipolar.md) · [Pair bounds](pair-nmr.md) · [Prior work](moment-literature.md) · [Calculation](../research/domains.py) · [Tests](../tests/test_domains.py)

Consider ideal diamond at half ¹³C occupation. A tetrahedron is **balanced** if two of its four neighbours are ¹³C. Its centre may be either isotope. A defect means a violation of this counting rule. The crystal has no vacancies.

**Theorem.** Take the cubic average of the angular dipolar NMR second moment of any stationary perfectly balanced isotope pattern, including a uniformly translated periodic pattern. Fix any number $0<\theta<1$. There is a stationary, cubic-symmetric, **finitely dependent** binary isotope field on the same lattice with all three properties below, almost surely in the thermodynamic limit.

1. Each sublattice is half ¹³C.
2. Exactly the fraction $\theta$ of tetrahedra violates the rule.
3. Its second moment agrees with the chosen curve for **every** field direction simultaneously.

A single realized texture supplies the entire angular scan. Finite dependence means that sufficiently distant sets of isotope labels are independent. In particular the texture is ergodic. This rules out explaining the ambiguity solely by a random choice between macroscopic specimens.

The target is a **cubic average** over symmetry-related orientations with registered crystal axes. An individual anisotropic target can have extra angular information. The observable is the second central moment in the [high-field dipolar model](dipolar.md#what-the-second-moment-counts). Higher moments, the full line shape, pair-resolved measurements and interactions omitted by the model are outside the theorem.

![Local counts, the angular second moment and the remaining uncertainty in defect fraction.](figures/domains.png)

The plot uses the [ordered X reference](dipolar.md#a-smaller-periodic-example) in cubic average. The field rotates from [001] through [111] to [110] in the plane with equal first and second components. Panel c gives a [certified attainable band](domain-pairs.md) for this same curve. The red segment has independent fair three-site marginals. The construction applies at interior fractions. [Figure code](../research/domain_figure.py)

## What is measurable?

Even the noiseless continuum of second moments cannot reduce the worst-case absolute error in defect fraction $v$ below **one half** over this class. For each small $\epsilon>0$, one common observation occurs at both $\epsilon$ and $1-\epsilon$. At least one error is at least $1/2-\epsilon$. The constant estimate $1/2$ attains the limiting risk. The same lower bound holds for randomized estimators under expected absolute loss by the triangle inequality.

A measured curve outside the [narrow interval for perfect order](dipolar.md#a-test-with-seven-field-directions) can reject the rule. Even a curve inside it leaves constraints on [pair correlations](pair-nmr.md). An extra observable can change the problem completely. At a uniformly sampled site erase one uniformly chosen neighbour. Let $q$ be the probability that the three retained neighbours are identical. A balanced tetrahedron gives zero, a three-to-one split gives $1/4$ and a monochrome tetrahedron gives one. Hence

$$
q\le v\le\min(4q,1).
$$

For the 1% and 99% examples this means $q\le0.01$ and $q\ge0.2475$, respectively, despite exactly equal angular curves. These are probabilities of true local counts. The [optical test](window.md) shows why a measured line area needs its own calibration.


## 1. Two coordinates suffice, and the target has room to move

Use the notation of the [lattice calculation](dipolar.md). For a cubic law let $A,B$ be second moments along a cubic axis and body diagonal. The whole function is

$$
M_2(\mathbf n)=B+\frac{3\sum_i n_i^4-1}{2}(A-B),\qquad
(A,B)=\frac{C}{2}(S+F).
$$

Here $S$ is the pure-lattice sum, $C$ carries the units and $F$ is the weighted sum of isotope sign correlations. The first equation follows from cubic invariance and degree four. The second follows from the equal-site dipolar commutator sum. It is linear in pair correlations.

Let $T$ denote the target $F$. The [strict containment calculation](dipolar.md#a-sign-reversal-for-every-perfect-texture) places **every** such $T$ inside the triangle spanned by the three stripe corrections $V_i$ of periods $1024,2,4$ and signs $-,+,+$. Every stripe violates the rule everywhere. This strict interior is essential. Without it small domain boundaries might spoil an exact equality. The endpoint fractions zero and one are available as stationary **ensembles**. The finite-dependence theorem concerns the open interval.

## 2. Make domains with a local random choice

Coordinates are integers in units $a/4$. Choose an odd integer $L\ge3$. At every point of the auxiliary grid $\mathbb Z^3$ independently place a continuous uniform random priority and a **mark**, independent of that priority. A mark is a labelled copy of the diamond lattice drawn as follows.

* Choose the perfect law with probability $1-\lambda$ or stripe $i$ with probability $p_i$, where $\sum_i p_i=\lambda$.
* Use a stationary copy of that law. For a periodic pattern take a uniform translation in its period cell. Average over the proper cubic point group using diamond space-group representatives, including a sublattice exchange when required.
* Multiply all signs of the copy by one independent fair sign. This preserves tetrahedron balance and pair products. It makes the mean at every site zero.

At each diamond site $x$ take the sign **at $x$** in the mark of largest priority in the centred $L\times L\times L$ grid cube about $x$. Two sites may read different parts of a single copy. Only a finite patch of each mark is ever used. Priority ties have probability zero.

Stationarity and cubic symmetry follow because the priority grid, cubes and distribution of copies have the required symmetries. Sites in sets at sup-norm separation at least $L$ use disjoint independent inputs. This gives finite dependence. For each finite pattern, spatial frequencies converge to probabilities by the strong law on finitely many spaced subgrids. Apply this simultaneously to the countably many pair offsets. Absolute summability of the dipolar weights bounds the tails uniformly in direction, giving the asserted almost-sure angular curve.


## 3. Count all pairs crossing interfaces

For a displacement $r$, let $U=\prod_j(L-|r_j|)_+$. The winner over the union of the two cubes is uniform. Both sites choose it precisely when it lies in the intersection. This is the random-rank [overlap identity](moment-literature.md). Thus

$$
h_L(r)=\frac{U}{2L^3-U},\qquad
\langle s_xs_{x+r}\rangle_L=h_L(r)\langle s_xs_{x+r}\rangle_{\rm mark}.
$$

Different winners give zero expected product by independent fair signs. This formula includes interfaces of every size and orientation. It leaves the constant $S$ unchanged. Let $T_L,V_{i,L}$ denote the corrections with the weight $w(r)$ replaced by $w(r)h_L(r)$.

For fixed displacement $h_L(r)\to1$. Absolute summability gives $T_L\to T$ and $V_{i,L}\to V_i$. For $\theta/2\le\lambda\le1$ define the compensation point

$$
Y(\lambda)=T+\frac{1-\lambda}{\lambda}(T-T_L).
$$

Uniformly over this interval, $Y(\lambda)$ tends to $T$. For sufficiently large finite $L$, it lies strictly inside the triangle of the $V_{i,L}$. Take $p_i$ equal to $\lambda$ times its barycentric coordinates. Then

$$
(1-\lambda)T_L+\sum_i p_i V_{i,L}=T
$$

**exactly**. The unconditional probabilities $p_i$ are affine in $\lambda$ because the right hand side of the three-equation system for them is $(T-(1-\lambda)T_L,\lambda)$. No angular fit or finite angular mesh is involved.

## 4. Set the actual defect fraction

If all four neighbours use one mark, the violation probability is $\lambda$. The four cubes have a common intersection of size $(L-2)^3$, and their union fits inside a cube of side $L+2$. Thus the chance of more than one winner is at most $1-((L-2)/(L+2))^3<12/L$. The actual violation probability $v$ differs from $\lambda$ by at most this amount. At large enough $L$, the endpoints $\lambda=\theta/2$ and $\lambda=1$ bracket $\theta$ strictly. The probability is continuous because, for every partition of the four winners, it is polynomial in the mark probabilities. This proves existence.

There is also a direct calculation. Write $h=h_L(0,2,2)$, $N=L^3$, $I=L(L-2)^2$, $J=(L-2)^3$ and $D=4N-6I+3J$. Any two tetrahedral windows overlap in $I$ points, any three or four in $J$, so $D$ counts the union. The probabilities of a single winner and of two winners each shared by two sites are

$$
p_4=J/D,\qquad p_{22}=6(I-J)h/D.
$$

For the latter, the overall maximum must lie in exactly two windows. Conditional on its location, the remaining two windows still have uniform relative ranks.

Let $r$ be the mean sign product on a tetrahedral edge in a mark. It equals $-(1-\lambda)/3+\sum_i p_i(1-2/n_i)$ for stripe periods $n_i$. In the final field the correlation is $\rho=hr$. On four signs the violation indicator equals

$$
\frac58+\frac18\sum_{i<j}s_i s_j-\frac38\prod_i s_i .
$$

In a mark its mean is $\lambda$. With more than one winner, the four-sign product has zero expectation whenever a winner is single. The two-pair case gives $r^2$ by independence and symmetry. Consequently

$$
v(\lambda)=\frac58(1-p_4)+p_4\lambda+\frac34(h-p_4)r-\frac38p_{22}r^2 .
$$

This concave quadratic or affine function has a unique crossing of $\theta$ between the stated endpoints. A [further construction](domain-pairs.md) allows both $v$ and a range of $\rho$ to be prescribed while keeping the curve fixed.


## 5. A finite size bound and a second example

A sufficient side length for the first theorem is **any odd** $L\ge20000/\min(\theta,1-\theta)$. This conservative proof bound gives no growth mechanism. It limits the range of dependence, not the size of a finite sample that would resolve the limiting moments.

Indeed $1-h_L(r)\le 2\|r\|_1/L$. The two components of $2\sum_{r\ne0}\|r\|_1 w(r)$ are below 160 and 800. The [calculation](../research/domains.py) sums through radius $R=64$ with outward rounding. To check the tail of each component **before** the factor two, use $w_i(r)\|r\|_1\le2048/|r|^5$ and the disjoint-ball argument in [the lattice certificate](dipolar.md#numerical-certificate) with $d=6/7$. Integrating the radial bound gives at most

$$
2048(1+d/R)^5\frac{3}{2d^3(R-d)^2}.
$$

With $k=(160,800)$, each $V_{i,L}$ moves componentwise by at most $k/40000$, and $Y$ differs from $T$ by at most $2k/20000$. Enlarge the [perfect rectangle](../research/dipolar_mimic.py) by the latter amounts and the three vertex intervals by the former. For each fixed triangle the barycentric weights are affine in the target. Rational interval evaluation at the four enlarged corners gives **every weight greater than 0.0012** throughout. The calculation bounds the unknown exact weights. Substituting rounded weights would lose exact equality.

**What if the reference is random?** For $T=0$, a separate direct calculation at $L=8193$ applies the rational overlap factor before solving for the three stripe weights. They are about 0.393, 0.424 and 0.183. The resulting finite-dependent field has $\rho>0.48$. More than 74% of its nearest same-sublattice pairs have equal isotopes, yet its second moments at all angles match independent half occupation. The [converse bound](pair-nmr.md) forces a difference at 75%. This second example uses a different target from the perfect-rule theorem.

```sh
python research/dipolar.py
python research/pair_nmr.py
python research/dipolar_mimic.py
python research/domains.py
python -m pytest -q tests/test_dipolar.py tests/test_pair_nmr.py tests/test_domains.py
```

The calculation certifies inequalities for infinite lattice sums. The exact matching is an existence result from the enclosed linear systems and the continuous choice of weights. The large random crystals are not simulated. No claim is made that diamond growth realizes these laws.
