# Which spectral moment can see a tetrahedron?

[OffPath](../README.md) · [Local probes](probe-radius.md) · [Spin model](dipolar.md) · [Calibration](nmr-feasibility.md) · [Calculation](../research/higher_moments.py) · [Tests](../tests/test_higher_moments.py)

A tetrahedron consists of the four neighbours of an actual diamond site. Let $\theta$ be the fraction with other than two ¹³C atoms. How far does a dipolar NMR line constrain this four-site observable?

| Observation | Indistinguishable examples in the ideal model |
| --- | --- |
| Second and fourth moments at every angle | Half-filled fields with opposite parity on disjoint tetrahedra |
| Second, fourth and sixth moments at every angle | Half-filled fields with compensating parity on tetrahedra around real and empty centres |
| Entire normalized line at every angle | Two periodic crystals at 25% filling with $\theta=5/8$ and $1$ |
| Entire normalized line at every angle, separate bulk phases allowed | Two mixtures at 50% total filling with $\theta=8/11$ and $1$. A [sharp gap for matched inversion mixtures](#equal-bulk-composition-with-separate-phases) holds at every filling. |

**The sixth moment is the first that can depend on four-site occupations.** Its coefficient for an isolated fcc tetrahedron is strictly positive in every direction. Yet the spin Hamiltonian cannot tell which way the surrounding host lattice points. This distinction between an active spin configuration and its host causes the ambiguities below.

## A complete-line counterexample

Use [quarter-cell units](dipolar.md#what-the-second-moment-counts). Sublattice A has basis vectors $u_1,u_2,u_3$ given by the permutations of $(0,2,2)$, ordered by which coordinate vanishes. B is its translate by $\tau=(1,1,1)$. Write $T=\{0,u_1,u_2,u_3\}$. For $R$ on A, $R+T$ surrounds the real B site $R+\tau$, while $R-T$ surrounds the empty position $R-\tau$.

Put all B atoms in spinless ¹²C. Initially occupy half of A with ¹³C. Invert the **active positions** by $R\mapsto -R$, keeping the diamond host fixed. This is possible because A is an fcc lattice. Every dipolar bond tensor is unchanged by reversing its displacement. In any finite window symmetric about the origin and containing at least one active spin, the two active-spin Hamiltonians and the uniform transverse detection operator are thus identical after relabelling. The normalized free-induction decay (FID) agrees at every time, and the complete spectral measure agrees at every field orientation. This argument needs no truncation of the moment sequence.

A concrete period-four assignment makes the difference in $\theta$ sharp. Write $R=i u_1+j u_2+k u_3$ and write $i=a+2A$, $j=b+2B$, $k=c+2C$ modulo four, with all six digits binary. The capital digits here are the high bits. Set the ¹³C indicator to

$$
h=abc+(a+c)A+(a+b)B+(b+c)C\pmod 2 .
$$

When the low bits differ this is a nonconstant affine function of the high bits. The two remaining low-bit triples give constant zero and constant one respectively. Hence exactly half of A is active.

For $i\mapsto i+1$ the bit change modulo two is $bc+A+ac+B$. Adding its cyclic permutations gives zero. For $i\mapsto i-1$ the change differs from the forward one by $1+a+c$. These three differences sum to one modulo two. Thus the active count on $R+T$ is always even, and on $R-T$ it is always odd.

| A-site counts around the 64 B centres | 0 | 1 | 2 | 3 | 4 | Global $\theta$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 8 | 0 | 48 | 0 | 8 | $5/8$ |
| Inverted | 0 | 32 | 0 | 32 | 0 | $1$ |

All 64 A centres have four light neighbours in both crystals. To bound the gap for **any such A-only inversion**, let $k_\pm$ be the counts on $R\pm T$. Their mean squared deviations from two are equal. Expanding the square pairs each displacement with its reverse under translation averaging. If $v_\pm$ are the respective violation fractions and $D$ the common mean square, then $D/4\le v_\pm\le\min(D,1)$. Their gap is at most $3/4$, attained here at $D=1$. Only half the centres can change, so the sharp global gap in this inversion class is **$3/8$**.

A uniform translation of each periodic crystal is stationary and ergodic under fcc translations. It retains sublattice preference. Averaging matched copies over diamond symmetries restores exchange symmetry in law and can lose ergodicity. A finitely dependent variant uses the [parity packing](probe-radius.md#proof-by-packing-disjoint-tetrahedra) on A alone, with B still spinless. If a fraction $t$ of true A-vertex tetrahedra carry product $\epsilon$, their global rate is $13/16-3\epsilon t/16$. Inverting moves the packed constraints to empty centres, leaving the true tetrahedra on A with independent labels and the global rate $13/16$. Again the entire FID agrees.

### Equal bulk composition with separate phases

**At half filling the entire line can hide a difference of $3/11$ in the violation rate.** To reach this value, increase the active fraction of A without changing either tetrahedral parity. Use

$$
h'=h+\mathbf 1_{\{i+j\equiv1\pmod4\}}\pmod2 .
$$

On $R\pm T$ the sum of the first two indices takes the two values $i+j$ and $i+j\pm1$ twice each. The new term therefore flips an even number of vertices. Complementing $h'$ on A alone also preserves the parities. Counting one period gives

| A assignment, B spinless | Active A sites | Histogram on $R+T$ | Histogram on $R-T$ | Total filling $p$ |
| --- | ---: | --- | --- | ---: |
| $1-h'$ | 24/64 | $(16,0,48,0,0)$ | $(0,48,0,16,0)$ | $3/16$ |
| $h'$ | 40/64 | $(0,0,48,0,16)$ | $(0,16,0,48,0)$ | $5/16$ |

Both crystals again have $\theta=5/8$ before inversion and $1$ afterwards. Mix $8/11$ of the $h'$ crystal by atom count with $3/11$ fully ¹³C diamond. The total filling is $p=(8/11)(5/16)+3/11=1/2$. The two phases supply **$5/11$ and $6/11$ of the signal**, respectively. Inverting the first phase leaves the full FID unchanged. The violation rate uses **atom weights** and changes from $(8/11)(5/8)+3/11=8/11$ to $1$.

**Sharp envelope.** Consider pairs of mixtures matched phase by phase with equal atom fractions. Each matched pair consists of an A-only crystal and its inversion, or an identical filler phase in both mixtures. Take the spatial frequencies of each inversion pair in the same growing cubes centred at the origin, assuming the [bulk limits](#why-the-dipolar-bulk-limit-exists) below. At any total filling $0<p\le1$ the largest possible absolute difference is

$$
\boxed{\displaystyle \Delta_{\rm inv}(p)=\min\left\{2p,\;\frac38,\;\frac{6(1-p)}{11}\right\}.}
$$

To prove the upper bound, take an A-only phase of filling $x$ and write $\gamma=2x$ for its occupancy on A. In either orientation the mean of $k_\pm$ is $4\gamma$. A balanced tetrahedron uses two active and two spinless atoms. Thus its frequency among B centres is bounded by both $2\gamma$ and $2(1-\gamma)$, by taking means of $k_\pm$ and $4-k_\pm$. The absolute difference between two such frequencies satisfies the same bounds. Only half the centres are on B. Together with the mean-square bound above, the global gap in this phase is at most

$$
\min\{2x,1-2x,3/8\}\le\frac{6(1-x)}{11}.
$$

For the inequality on the right, use $3/8$ up to $x=5/16$ and $1-2x$ above it. Identical filler phases have zero gap at any $x\in[0,1]$. Each of the three affine bounds in the box survives atom-weighted averaging by the triangle inequality.

For equality interpolate by atom count between consecutive rows of the following table. All changes have the same sign. The slopes of the resulting gap are exactly $2,0,-6/11$.

| Phase | $p$ | $\theta$ before | $\theta$ after | Gap |
| --- | ---: | ---: | ---: | ---: |
| Pure ¹²C | $0$ | $1$ | $1$ | $0$ |
| $1-h'$ on A | $3/16$ | $5/8$ | $1$ | $3/8$ |
| $h'$ on A | $5/16$ | $5/8$ | $1$ | $3/8$ |
| Pure ¹³C | $1$ | $1$ | $1$ | $0$ |

In general, a phase with atom weight $a$ and filling $x$ contributes signal weight $ax/p$. Pure ¹²C contributes zero signal and has no normalized line of its own. This construction assumes noninteracting populations with common excitation, detection and frequency reference. It also applies to the [bulk limit](#why-the-dipolar-bulk-limit-exists) of growing regions with vanishing interface fraction. Sharpness concerns only the matched mixture class. The construction leaves open full-line equality in a homogeneous, finitely dependent half-filled crystal.

## Why the sixth moment is the first candidate

In a finite sample with $N>0$ active spins use the [secular pair Hamiltonian](dipolar.md#what-the-second-moment-counts) $H$ in Hz, with no site-dependent terms, and $X=\sum_i I_{ix}$. Use the infinite-temperature inner product $\langle U,V\rangle=2^{-N}\mathrm{Tr}(U^\dagger V)$ and $\mathcal L U=[H,U]$. The line assigns weight proportional to $|X_{ij}|^2$ to each energy difference in Hz. It is symmetric and $\|X\|^2=N/4$. Consequently

$$
F_{2m}=4\|\mathcal L^m X\|^2,\qquad M_{2m}=F_{2m}/N.
$$

Set $F_{2m}(\varnothing)=0$. Expand the **extensive numerator** in products of binary occupation indicators. The coefficient on a site set $S$ is the subset difference

$$
W_{2m}(S)=\sum_{J\subseteq S}(-1)^{|S|-|J|}F_{2m}(J).
$$

**Degree bound.** A nonzero commutator of a two-site Pauli term with a Pauli word anticommutes on exactly one endpoint. On the other endpoint it adds a previously absent factor or removes a matching factor. Thus support size changes by exactly one. A path of length $m$ from a single spin ending on $s$ sites makes $(m+s-1)/2$ additions. Only paths ending on the same word pair in the squared norm. Their visited sets share at least the $s$ final sites, so their union has size at most

$$
2\left(1+\frac{m+s-1}{2}\right)-s=m+1.
$$

Each term needs all its visited sites occupied. Unvisited spins drop out of the normalized trace. Therefore $W_{2m}(S)=0$ for $|S|>m+1$. The argument uses spin ½, a one-site initial operator and interactions acting on pairs only. It applies before taking the bulk limit. At equal limiting spin fraction $p>0$, divide the extensive numerator per lattice site by $p$.

## Exact angular sensitivity

For the tetrahedron $T$ every edge has physical length $a_{\rm lat}/\sqrt2$. Define the edge frequency

$$
b_0=\frac{\mu_0\hbar\gamma^2}{4\pi\,2\pi(a_{\rm lat}/\sqrt2)^3},\qquad
w(\mathbf n)=W_6(T)/b_0^6 .
$$

For an integer field vector $q$ with $\mathbf n=q/|q|$, the [calculation](../research/higher_moments.py) uses the integer matrices $8|q|^2 H/b_0$ and $2X$. On a bond with quarter-cell displacement $r$, put $d=2|q|^2-3(q\cdot r/2)^2$. Its diagonal contribution is $+d$ for parallel spins and $-d$ for antiparallel spins. The latter also have exchange matrix element $-d$. Taking all sixteen subset differences gives

| Direction | $W_2(T)$ | $W_4(T)$ | $w$ |
| --- | ---: | ---: | ---: |
| [100] | 0 | 0 | $72171/32768$ |
| [110] | 0 | 0 | $2503143/2097152$ |
| [111] | 0 | 0 | $28593/512$ |

**The extrema are global.** Six couplings give a homogeneous polynomial of degree twelve after clearing the directional denominator. Permuting axes and flipping two signs maps the tetrahedron to a translate. Reversing the field changes nothing. Hence the polynomial is symmetric in $x,y,z=n_x^2,n_y^2,n_z^2$. With $x+y+z=1$, $e=xy+yz+zx$ and $d=xyz$, seven exact evaluations in an invertible basis give

$$
65536w=P(e)+(14784120+168237162e)d+859221999d^2,
$$

$$
P(e)=144342+1658718e-8076591e^2+1535274e^3.
$$

For $0\le e\le1/4$, concavity of $P$ gives the lower bound $P(1/4)$. For $1/4\le e\le1/3$, Schur's inequality gives $d\ge(4e-1)/9$. Substitution gives an increasing lower bound on that interval. For the upper bound use $d\le e/9$ from the reciprocal arithmetic mean inequality. Substitution gives a polynomial increasing on $[0,1/3]$. Thus [110] minimizes and [111] maximizes $w$. In particular **no field direction zeros the coefficient**.

## A signal and its exact cancellation at half filling

First use the [packing of disjoint true tetrahedra](probe-radius.md#proof-by-packing-disjoint-tetrahedra) on both sublattices. Each true tetrahedron is kept with probability $t=p_4(L)/4$, where $p_4$ is the probability that all four vertices select the same priority winner. On each kept group take uniform signs of product $\epsilon=\pm1$ and put independent fair signs elsewhere. Every marginal of at most three sites is independent. For a fixed true tetrahedron the probability of four active sites changes from $1/16$ by $t\epsilon/16$. Other four-site sets have no change. There is one true tetrahedron per diamond site, including both centre types. Hence relative to independent occupation with $p=1/2$,

$$
\Delta M_2=\Delta M_4=0,\qquad
\Delta M_6(\mathbf n)=\frac{t\epsilon}{16p}b_0^6 w(\mathbf n).
$$

At $L=101$ with the [nominal carbon inputs](dipolar.md#scale-check-and-experimental-limits), $b_0\simeq0.47322$ kHz. The absolute changes in kHz⁶ are 0.000686, 0.000372 and 0.017404 along [100], [110] and [111] respectively. Conversely, placing a symmetric fraction $10^{-8}$ of the area at ±10 kHz contributes 0.01 kHz⁶ to the raw sixth moment before accounting for the area it replaces. The calculation does not establish practical sensitivity. [Spectral tails and calibration](nmr-feasibility.md) already challenge the second moment.

**Now allow empty centres.** For A vertices, candidates are $R+T$ and $R-T$. For B vertices use $\tau+R-T$ and $\tau+R+T$. In each pair the first surrounds a true site. On each vertex sublattice there are now eight possible centre residues modulo four. At each priority seed choose one of the eight uniformly for each sublattice. Keep a candidate only if its four vertices choose that seed and its centre has the selected residue. Assign product $\epsilon$ at true centres and $-\epsilon$ at empty centres.

The eight candidates touching a vertex have distinct centre residues, so the kept groups are disjoint. Diamond symmetries permute the two vertex sublattices and preserve the distinction between real and empty centres. The local rule is stationary, cubic-symmetric and finitely dependent, with independent choices of the assignments on different kept groups. Every candidate now has probability $t/2$ of being kept. The two types have equal densities and the same $W_6$ by inversion. Their opposite corrections cancel exactly, leaving

$$
(M_2,M_4,M_6)=(M_2^0,M_4^0,M_6^0)\quad\text{for every direction},
\qquad \theta=\frac58-\frac{3\epsilon t}{16}.
$$

Only true centres enter $\theta$. Switching parity changes it. This result leaves the eighth and higher moments of the two half-filled fields open.

## Why the dipolar bulk limit exists

The previous finite-volume identities require care because the absolute sum of dipolar couplings can diverge in three dimensions. Consider boxes with open boundaries, every side length tending to infinity and positive limiting active density. Require convergent spatial frequencies for every finite label pattern at fixed oriented offsets, counting anchors on each host sublattice separately. The periodic examples satisfy this assumption, as do the stationary finitely dependent fields almost surely along centred cubes. For mixtures assume the phase proportions converge, the pattern frequencies within each phase of positive limiting proportion converge to those of its specified bulk sample, and the fraction within any fixed distance of an interface tends to zero.

**Fixed moments.** Draw one edge for each commutator in two paths ending on the same word, retaining multiplicities. Their union is connected since each path grows from one site and they end on common support. No edge is a bridge. If a cut were crossed once, one path would stay on one side. The other path would have support on both sides just after crossing. Internal nonzero commutators cannot remove the last site on either side, contradicting the common final word.

Fix one vertex. For each edge $e$ let $\pi_e$ be the fraction of spanning trees containing it. The absence of bridges gives $0<\pi_e<1$. Apply the arithmetic–geometric mean inequality over all spanning trees $U$,

$$
\prod_e |r_e|^{-3}\le
\mathrm{mean}_U\prod_{e\in U}|r_e|^{-3/\pi_e}.
$$

Every tree sum converges by successively summing leaves, since each exponent exceeds three. At fixed order there are finitely many path types. This gives an absolute, direction-uniform bound on the displacement sums per site. For each fixed pattern of displacements, boundary effects vanish and its occupation frequency converges. Dominated convergence now justifies the bulk moments, including the interface claim and removal of a common growing bond cutoff.

**From all moments to the line.** Use the Pauli basis orthonormal in normalized trace. Let $B_s$ denote the block of $\mathcal L$ raising support size from $s$ to $s+1$. The lowering block is its adjoint. Bound each elementary transition in magnitude by $j=C|r|^{-3}$. For an input word, a supported site can couple to any active spin outside the support. For an output word, both endpoints must lie in its support. At most a fixed number of Pauli terms occur per pair. The $k$th closest partner has $j\le C'/k$ by three-dimensional lattice volume growth. Thus for $0<\eta\le1/2$,

$$
\sup_{\rm input}\sum_{\rm transitions} j^{1+\eta}\le C_1s/\eta,
\qquad
\sup_{\rm output}\sum_{\rm transitions} j^{1-\eta}\le C_2s^{1+\eta}/\eta .
$$

In the bilinear form of $B_s$, split each absolute coefficient into powers $(1+\eta)/2$ and $(1-\eta)/2$ and apply Cauchy–Schwarz over transitions. This bounds $\|B_s\|$ by $C_3 s^{1+\eta/2}/\eta$. Choose $\eta=1/(2+\log s)$. Since different raising blocks have orthogonal inputs and outputs, and likewise for lowering, the norm on words supported on at most $s$ sites is at most $C_4 s\log(s+2)$. Constants are uniform in the sample and direction.

Starting at support one and dividing by $\|X\|$ therefore gives $M_{2m}^{1/(2m)}\le C_5 m\log(m+2)$. The uniform second-moment bound gives tightness. For each power of frequency, a uniform bound on a strictly higher even moment gives uniform integrability. Every weak subsequential limit thus has the moments computed above. The series $\sum_{m\ge1} M_{2m}^{-1/(2m)}$ diverges, so [Carleman's criterion](https://arxiv.org/pdf/1703.01027#page=2) gives uniqueness. A vanishing positive even moment forces the point mass at zero directly. Hence the whole sequence converges weakly to a probability measure $\mu$.

The normalized FID converges at every fixed time $t$ to $\int e^{2\pi i t\nu}\,d\mu(\nu)$ since the integrand is bounded and continuous. For bulk mixtures the extensive moments per host site combine by atom fractions. Dividing by the total active fraction gives exactly the signal weights above, so uniqueness also identifies the limiting line as the corresponding mixture. This argument concerns uniform detection at infinite spin temperature in the stated secular model. It does not claim general convergence of operator-norm dynamics.

## Precedents and reproduction

[Van Vleck](https://doi.org/10.1103/PhysRev.74.1168) established the moment approach. [Knak Jensen and Kjaersgaard Hansen](https://doi.org/10.1103/PhysRevB.7.2910) computed sixth and eighth dipolar moments. [Drabold and Fedders](https://doi.org/10.1103/PhysRevB.37.3440) treated configuration-averaged moments through sixth order in diluted lattices. [Berger et al.](https://doi.org/10.1002/anie.201107626) discuss inversion insensitivity in residual dipolar couplings in a different setting. [Chen and Lucas](https://doi.org/10.1103/PhysRevA.104.062420) study Frobenius bounds for long-range operator growth in one dimension. The bulk argument here uses the three-dimensional lattice counting estimate above and [Lin's survey of moment determinacy](https://doi.org/10.1186/s40488-017-0059-2).

Run `python research/higher_moments.py` and `python -m pytest -q tests/test_higher_moments.py`. Independent tests use complex spin matrices and spectral gaps, including an extra coupled spin outside the tetrahedron. They also enumerate support paths, verify the angular polynomial at unseen orientations, reconstruct true and empty-centre geometry, count all three periodic assignments directly, compare finite-window FIDs and check the mixture weights across the three filling intervals.
