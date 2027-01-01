# How much order escapes every three-site measurement?

[OffPath](../README.md) · [Local geometry](nv-parity.md) · [Bulk moments](pair-nmr.md) · [Finite domains](domains.md) · [Calculation](../research/tetra_parity.py) · [Tests](../tests/test_tetra_parity.py)

Suppose **every three distinct sites** in diamond have exactly the eight equally likely isotope assignments of independent half occupation. Even with this information, the fraction $\theta$ of tetrahedra that violate the two-heavy, two-light rule can range from **one quarter to one**.

| Class of stationary cubic-symmetric isotope fields | Exact set of possible $\theta$ |
| --- | --- |
| Ergodic | $[1/4,1]$ |
| Finitely dependent | $(1/4,1)$ |

Both bounds include the requirement of three-wise independence. Any pair of interior fractions can be realized with the **same joint law of all nine individual labels** in the [three-plus-six NV geometry](nv-parity.md#the-geometry). Adding either one of the two remaining three-site orbits still leaves the observations identical. Within this family, counting all twelve sites of the third shell gives a way to distinguish the fields.

These are probabilities of actual labels before any substitution. We assume a probe position and orientation selected independently of the isotope field. No measured spectrum or growth mechanism is assumed.

## What information is missing?

Write $s=+1$ for ¹³C and $-1$ for ¹²C. A tetrahedron comprises the four neighbours of one site. For its signs $s_1,\ldots,s_4$ let $\mu=\mathbb E[s_1s_2s_3s_4]$. All lower products of distinct signs have zero mean. Expanding $\mathbb E\prod_i(1+t_i s_i)/16$ for $t_i=\pm1$ gives the full probability of the assignment $t$,

$$
\Pr(s=t)=\frac{1+\mu\prod_i t_i}{16},\qquad
\theta=1-\frac{6(1+\mu)}{16}=\frac{5-3\mu}{8}.
$$

Exactly six assignments are balanced. Since $-1\le\mu\le1$, this proves the necessary interval. The independent field has $\mu=0$ and $\theta=5/8$.

All two-site probabilities agree with independent occupation, including for different sublattices. Hence the [dipolar NMR second moment](dipolar.md#what-the-second-moment-counts) agrees at **every angle without any cubic averaging**. Each retained triple has count $K\sim\mathrm{Binomial}(3,1/2)$ even for a fixed direction. These observations leave the four-sign product undetermined.

## Constructing both endpoints

Use coordinates in units of $a/4$. The fcc sublattice A consists of even triples of sum zero modulo four. B is its translate by $(1,1,1)$. Choose independent fair signs $X_i,Y_j,Z_k$ for all coordinate planes. For $\epsilon=\pm1$ put

$$
s_\epsilon(x,y,z)=X_x Y_y Z_z\,
\epsilon^{\mathbf 1\{x\equiv y\equiv z\pmod 4\}} .
$$

Any pair of distinct sites differs in a coordinate, leaving an unpaired fair sign in its product. All odd moments vanish by flipping the whole $X$ sequence. This proves uniform one-, two- and three-site laws. The two sublattices use disjoint even and odd indices.

On A the four residue classes modulo four are

$$
(0,0,0),\quad (0,2,2),\quad (2,0,2),\quad (2,2,0).
$$

On B add $(1,1,1)$. Every tetrahedron visits all four classes of one sublattice, and every coordinate value occurs twice. All plane signs cancel in its product, leaving exactly $\epsilon$. This realizes both endpoints.

**Symmetry and ergodicity.** Diamond translations and cubic space-group operations permute the coordinate planes and the residue classes within or between sublattices. Changing which single class carries the minus sign changes the signs on just two classes. Those two classes are exactly the sites with one coordinate fixed modulo four on that sublattice. This change is absorbed by flipping the corresponding plane signs. Thus the law has the required symmetries. Translating a finite set sufficiently far by $(4,4,4)$ separates its plane indices from any other fixed finite set. This one translation acts mixingly on cylinder events and hence ergodically. The full translation action is therefore ergodic too.

### Why finite dependence excludes the endpoints

At an endpoint the elementary product is deterministic at every tetrahedron almost surely. Let $T=\{0,u_1,u_2,u_3\}$ be the four A representatives above. Multiply the four constraints at the translates $R+v+T$ for $v\in T$. Off-diagonal sums $u+v$ occur twice, leaving

$$
\prod_{v\in T}s(R+2v)=\epsilon^4=1.
$$

Iteration forces the product to be one at every scale $2^m$, $m\ge1$. The argument uses $-T$ on B. In a finitely dependent field these widely separated sites would eventually be mutually independent, giving expected product zero. The obstruction holds for **every** realization of the endpoint law with the stated marginals.

## Exact interpolation with finite dependence

Choose an odd width $W\ge7$. At each auxiliary point of $\mathbb Z^3$ independently place a continuous random priority and a mark. A mark is a fresh copy of the plane field above with $\Pr(\epsilon=+1)=p$, independent of the priority. Each diamond site reads its own sign from the mark of largest priority in its centred cube of side $W$. Two sets at sup-norm separation at least $W$ depend on disjoint random inputs. The construction preserves stationarity and cubic symmetry.

Condition on all priority winners. Any three sites are partitioned into groups reading independent marks. Each group has the uniform law, so the triple stays independent across all interfaces. A product of four distinct signs has zero conditional expectation unless all four read one mark.

By the [random priority argument](domains.md#3-count-all-pairs-crossing-interfaces), the probability of one winner is the intersection volume of the four cubes divided by their union volume. For an elementary tetrahedron let $d=W-2$. Pair intersections have volume $Wd^2$ and every triple or quadruple intersection has volume $d^3$. Thus

$$
h(W)=\frac{d^3}{4W^3-6Wd^2+3d^3},
\qquad
\mu=h(W)(2p-1).
$$

Given any interior $\theta$, choose $W$ large enough that $h(W)\ge |5-8\theta|/3$. This is possible since $h(W)\to1$. Then choose

$$
p=\frac12\left(1+\frac{5-8\theta}{3h(W)}\right).
$$

This reaches the requested fraction exactly. For any finite list of interior targets use one width large enough for them all. Ergodicity gives their limiting spatial frequencies almost surely. Countably many pair offsets and an absolutely summable dipolar kernel give the same conclusion for all field directions simultaneously.

Even at $\theta=5/8$, where each complete elementary tetrahedron has the independent law, the field retains structure. On a doubled tetrahedron every mark has product $+1$. The averaged product equals the strictly positive probability of one common winner.

## Which additional neighbours change the answer?

Place nitrogen at the origin and the vacancy at $(1,1,1)$. The three remaining first neighbours are $u_i$ and the six selected outer sites are $u_i-u_j$ for $i\ne j$. None has three equal coordinate residues. Couple the fields for different $\theta$ at the same width using the same priorities and plane signs. **All nine signs coincide in this coupling**, regardless of the parity choices. Symmetry gives equality of the marginal laws for each other fixed probe direction.

The other two orbits at squared distance 11 from the vacancy are the permutations of $(4,0,0)$ and of $(4,2,2)$. Adding only one orbit gives each new site a distinct plane index at coordinate 4, unused anywhere else in the enlarged observation. Its fresh sign masks any change of parity. This explains why each orbit considered alone fails.

Consequently even with all three-site probabilities and these single-probe marginal distributions, the minimax absolute error for $\theta$ is **$3/8$**. For any small $\delta>0$, the observations can agree at $1/4+\delta$ and $1-\delta$. The triangle inequality gives worst-case error at least $3/8-\delta$. The constant estimate $5/8$ attains the limiting bound. This argument concerns exact marginal laws. It does not cover joint data across probes or simultaneous measurements of both missing orbits.

### A statistic from one twelve-site count

Let $J$ count ¹³C on **all twelve** sites at squared distance 11. From this count alone compute the sum of all products of four distinct signs in the shell,

$$
H_4(J)=\sum_{j=0}^4(-1)^j {12-J\choose j}{J\choose 4-j}.
$$

Among the 495 quartets only three use each coordinate plane an even number of times. They are the axis permutations of

$$
\{(-2,0,2),\,(-2,2,0),\,(4,0,0),\,(4,2,2)\}.
$$

Each includes exactly one flipped class. Its coordinate spans are $6,2,2$. With $e=W-6$ the probability of a common winner is

$$
h'(W)=\frac{ed^2}{4W^3-2Wd^2-4Wed+3ed^2}.
$$

The six pair intersections comprise two of volume $Wd^2$ and four of volume $Wed$. All higher intersections have volume $ed^2$. Therefore

$$
\boxed{\mathbb E H_4(J)=3h'(W)(2p-1)
=(5-8\theta)\frac{h'(W)}{h(W)}}.
$$

For $W=13$, the two textures with $\theta=1/2$ and $3/4$ give respectively $+3343/6567$ and $-3343/6567$. Within this construction the sign distinguishes which side of $5/8$ the fraction lies on even if the width is unknown. The magnitude needs the width. The relation is specific to these fields. Whether experimental lines isolate this count is a separate question.

The separation is small compared with single-site sampling noise. For twelve independent fair signs the 495 quartet products have zero mean, unit variance and zero pairwise covariance. Thus $H_4$ has standard deviation $\sqrt{495}\simeq22.25$ under that reference, versus an expected shift of about 0.51 in either example. A measurement would need to account for the actual variance, correlations between probe sites and errors in the counts.

## Precedents and reproduction

[Peled's row and column example](https://www.math.tau.ac.il/~peledron/k_wise_percolation.html) gives the planar product construction. Plane flips occur in the [plaquette Ising model](references.md#Johnston2017). The fixed positive parity constraint is the [four-dot relation](references.md#Einsiedler2005) in primitive coordinates. [Baake and Ward](references.md#Baake2010) compare diffraction and higher correlations in the planar Ledrappier system. [Myerson-Jain et al.](references.md#MyersonJain2022) derive dyadic four-point correlations for a tetrahedral spin model on diamond. The calculation here combines these ideas with finite random domains and the geometry of the retained carbon sites.

Run `python research/tetra_parity.py` and `python -m pytest -q tests/test_tetra_parity.py`. The tests enumerate plane-sign assignments, diamond symmetries, the 495 quartets and explicit priority-cube intersections. No sampled tolerance enters the identities.

For rational targets the [patch sampler](../research/tetra_parity.py) can generate a finite marginal without storing all $W^3$ priorities. Pick an active cube uniformly and a point uniformly within it. Accept with probability reciprocal to the number of active cubes covering that point. This samples the union uniformly, as required for the highest priority. Assign its mark to every covered site and recurse on the rest. The unexposed priorities retain a uniform relative ordering. Request all jointly observed sites in one call.
