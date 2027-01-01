# One extra pair count changes what an NV probe can identify

[OffPath](../README.md) · [Registered sites](probe-radius.md) · [Three-site laws](tetra-parity.md) · [Calculation](../research/shell_access.py) · [Tests](../tests/test_shell_access.py)

The [first complete tetrahedron](probe-radius.md#the-first-complete-tetrahedron) occurs when the observation radius reaches $\sqrt{19}\,a/4$ from the vacancy. Suppose the measurement reports how many ¹³C atoms occupy each group of equivalent sites. Does that suffice to recover the fraction $\theta$ of tetrahedra with other than two heavy neighbours?

| Information at this radius | Determines $\theta$ for every allowed isotope law? |
| --- | --- |
| Joint counts of all five radial shells, 45 sites | No |
| Joint counts of all twelve symmetry classes of the oriented NV, 45 sites | No |
| Those twelve counts plus the isotope at any one specified site | No |
| Those twelve counts plus the count of one particular pair within a six-site class | Yes |
| Just the two joint count distributions below, eleven sites in total | Yes |

The pair is minimal in size among extra counts on subsets of these 45 sites. The chosen pair and the other groups must be identifiable as groups. No isotope need be localized to an individual site.

Assume a stationary isotope law invariant under the diamond space group, including exchange of sublattices. A tetrahedron comprises the four neighbours of an actual lattice site. Sample centres and orientations independently of isotope labels and leave the surviving labels undisturbed. These statements hold at any fixed heavy fraction $0<p<1$. The negative result persists for finitely dependent fields with all three-site distributions and all angular dipolar NMR second moments also known.

## Two count distributions suffice

Put nitrogen at $(0,0,0)$ and the vacancy at $(1,1,1)$, in units of $a/4$. Each entry gives the coordinates **before** subtracting the vacancy. The first three groups include all distinct permutations.

| Group | Coordinates | Sites | Squared distance from vacancy |
| --- | --- | ---: | ---: |
| $A$ | Permutations of $(0,2,2)$ | 3 | 3 |
| $B$ | Permutations of $(0,4,4)$ | 3 | 19 |
| $C$ | Permutations of $(2,2,4)$ | 3 | 11 |
| $D$ | $(-2,0,2)$ and $(0,-2,2)$ | 2 | 11 |

Measure the joint counts $(J_A,J_B,J_C)$ at one set of probes and $(J_A,J_D)$ at another representative set. The sets may coincide. There is no need to match individual probes between the sets. Within each set, the counts must be joint. The three choices of which coordinate is fixed at 2 in $D$ give the same answer by symmetry.

A measurement retaining only the usual coordinate-permutation classes of the NV axis merges $D$ with four other sites. Resolving the two-site subgroup would exploit a lower symmetry. For example, the reflection exchanging $x$ and $y$ preserves $D$. This suggests a spectral assignment to test under a change of field orientation. Symmetry alone gives no guarantee of resolvable transitions, a reliable count per group or an unbiased probe sample. In particular these count distributions are richer data than a single ensemble line area.

### An estimator from the counts

Write $s=+1$ for ¹³C and $-1$ for ¹²C. For a group $G$ of $m$ sites define

$$
G_k=[t^k]\,(1+t)^{J_G}(1-t)^{m-J_G}.
$$

This [Krawtchouk polynomial](https://doi.org/10.1007/s13373-018-0132-2) adds all products of $k$ distinct signs in $G$. In particular $G_1=2J_G-m$ and $G_2=(G_1^2-m)/2$. Compute the scores

$$
\begin{aligned}
U &= A_1 B_1 C_2 + A_2 C_2 -2 A_3(B_1+C_1),\\
W &= -6 A_3 D_1 -3 A_2 D_2.
\end{aligned}
$$

With bars denoting sample averages in the corresponding panel, an unbiased estimate is

$$
\boxed{\widehat\theta=\frac{5+2\overline{A_2}-\overline U-\overline W}{8}.}
$$

Take $\overline{A_2}$ from the first panel. The function `estimate(abc, ad)` accepts sequences of integer triples and pairs. An individual score can fall outside $[0,1]$. Clipping would change the expectation.

**Why it works.** Let $\rho$ denote the uncentred sign product averaged over the six edges of a tetrahedron and $\mu$ its mean four-sign product. The violation indicator gives $8\theta=5+6\rho-3\mu$. All three edges in $A$ are equivalent to a tetrahedral edge, so $\mathbb E A_2=3\rho$. The less immediate identity is

$$
\mathbb E(U+W)=3\mu.
$$

Expand each monomial into quartets and group those related by crystal symmetry. The table shows the multiplicities before applying the signed coefficients. The five other columns stand for distinct non-target crystal orbits.

| Term | Coefficient | Tetrahedron | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $A_1 B_1 C_2$ | 1 | 3 | 12 | 6 | 6 | 0 | 0 |
| $A_2 C_2$ | 1 | 0 | 0 | 0 | 0 | 3 | 6 |
| $A_3 B_1$ | −2 | 0 | 0 | 0 | 3 | 0 | 0 |
| $A_3 C_1$ | −2 | 0 | 0 | 0 | 0 | 0 | 3 |
| $A_3 D_1$ | −6 | 0 | 2 | 0 | 0 | 0 | 0 |
| $A_2 D_2$ | −3 | 0 | 0 | 2 | 0 | 1 | 0 |

Only the tetrahedron survives. For example, one contributing quartet consists of $(0,2,2)$, $(0,4,4)$, $(2,2,4)$ and $(2,4,2)$. Its centre is $(1,3,3)$. The second panel removes contributions from quartets with different geometries.

### A cost of using unresolved counts

For independent half occupation and $n$ independent probes per panel, the variance is $171/(64n)$. Products on distinct subsets are orthogonal. The sums of squared coefficients of $2 A_2$, $U$ and $W$ are 12, 60 and 99 respectively. The same calculation holds when the two panels use the same probes. Counting a specified intact tetrahedron directly would give variance $15/(64n)$ under this reference.

If every individual binary label is flipped independently at a known common rate $e<1/2$, put $\eta=1-2e$. A product of $k$ distinct signs is attenuated by $\eta^k$. The optional `flip` argument divides the pair term by $\eta^2$ and both quartet terms by $\eta^4$. At independent half occupation the resulting variance is $(12\eta^{-4}+159\eta^{-8})/(64n)$. This correction assumes errors at the label level. Confusion between whole count categories, spectral overlap and spatially correlated sampling require their own calibration.

## Why even the twelve-class histogram fails

The six coordinate permutations fix nitrogen and vacancy. They partition the 45 sites into twelve classes, each represented by its sorted triple of coordinates. A radial count is a sum of these class counts.

**Why one resolved site adds nothing.** Conditional on all twelve counts, every site in a fixed class has the same chance of being heavy. The group of coordinate permutations acts transitively on that class and preserves the conditioning event. If the count is $j$ out of $m$, that chance is $j/m$. This determines the entire conditional law of any one additional binary label. Even repeating the experiment separately for each possible singleton gives no new marginal information. Two labels observed jointly can behave differently.

For a quartet, call its **signature** the multiset of four class names. Its **shape** is its orbit under the full diamond space group, including translations. Count how many quartets in the patch have each signature and shape, giving an integer matrix $M$ with signatures as rows. We can restrict the counterexample to quartets lying on one sublattice. The patch has 27 sites of one type and 18 of the other, giving $\binom{27}4+\binom{18}4=20610$ such quartets. The two types are enumerated together.

To compare shapes, map a quartet on the second sublattice to the first by $x\mapsto(1,1,1)-x$. Apply the 24 signed permutations whose axis signs have product $+1$. Remove translations by subtracting the first point in sorted order. The least resulting list is a canonical representative. The implementation uses base 17 for coordinate differences between $-8$ and $8$, so there are no encoding collisions.

| Integer calculation | Result |
| --- | ---: |
| Rows | 271 |
| Columns | 628 |
| Rank | 205 |
| Nonzero entries of a verified vector $v$ with $Mv=0$ | 55 |
| Coefficient of the physical tetrahedron $v_T$ | −6 |

A rank deficiency alone would prove little. The important feature is $v_T\ne0$. Moreover, a linear obstruction to recovering a fourth moment does not by itself rule out using the **whole histogram** nonlinearly. To do so we realize the obstruction in two actual infinite fields.

### Realizing the relation by local random choices

All quartets in the selected orbits have maximum coordinate span at most eight. Give every diamond site independent continuous priorities and fresh random marks. Select a site if its priority exceeds all others within sup-norm distance 24. Selected sites are more than 24 apart. Write $\delta>0$ for the selection probability.

At each selected site choose one quartet containing the site, among **all** translates and orientations of the shapes with $v_j\ne0$. Give each distinct quartet of shape $j$ weight $|v_j|$. The total incident weight $Z$ is finite and the same at every site by symmetry. A particular quartet of shape $j$ is chosen with probability $4\delta |v_j|/Z$, since each vertex could have selected it and those events are disjoint.

Each patch touches at most one chosen quartet. Indeed two selecting sites would be at distance at most $8+8+8=24$ by passing through the patch. In particular chosen quartets are disjoint.

Use independent Bernoulli labels of mean $p$ outside the chosen quartets. On each chosen quartet $Q$ independently use the product Bernoulli law multiplied by

$$
1+\epsilon\,\mathrm{sgn}(v_j)\prod_{i\in Q}g(n_i),
\qquad
g(n)=\frac{n-p}{\max(p,1-p)},\qquad \epsilon=\pm1.
$$

Here $n_i=(1+s_i)/2$. The multiplier is nonnegative and has expectation one. Every proper marginal is unchanged because $g$ has mean zero. At half occupation this simply prescribes a fair parity assignment. Both choices of $\epsilon$ give stationary, space-group invariant, finitely dependent fields. A site's label needs only the independent inputs within distance 32. The two laws have the same probabilities on every triple and the same pair correlations at all distances.

### Matching every bin exactly

Fix any event $E$ determined by the twelve joint counts. Only a quartet entirely inside the patch can affect its probability. Under the independent reference, the quantity

$$
c_\sigma(E)=\mathbb E_0\left[\mathbf 1_E\prod_{i\in Q}g(n_i)\right]
$$

depends only on the signature $\sigma$ because labels within each class can be permuted. No product of perturbations occurs since at most one quartet touches the patch. Therefore

$$
\Pr_\epsilon(E)-\Pr_0(E)
=\frac{4\delta\epsilon}{Z}\sum_\sigma c_\sigma(E)(Mv)_\sigma=0.
$$

The complete count law is exactly the independent one for either field. For a specified elementary tetrahedron the change in its four-sign product is instead

$$
\mu_\epsilon-\mu_0
=\frac{4\delta\epsilon}{Z}v_T\,[2\min(p,1-p)]^4\ne0 ,
$$

since $\mathbb E_0[s\,g(n)]=2\min(p,1-p)$. The pair term stays fixed, so the two violation fractions differ. This sparse construction proves exact non-identifiability. It gives no large lower bound on the ambiguity. The result concerns a single-probe count law, with no joint observations across neighbouring probes.

## Precedents and reproduction

[Sanchez, Ducastelle and Gratias](https://doi.org/10.1016/0378-4371(84)90096-7) develop the cluster basis connecting local probabilities and multisite correlations. [Liu, Torrisi and Wolverton](https://doi.org/10.1002/smll.202514811) analyze FCC tetrahedral occupation probabilities and a four-site parity interaction in disordered rocksalt. [Dubiel, Żukrowski and Serruys](https://doi.org/10.1007/s11661-018-4656-6) illustrate the experimental distinction between separate and combined shell counts in Fe–Cr alloys. [Bradley](https://www.math.uh.edu/~hjm/Vol38-3.html) constructs stationary random fields with prescribed forms of independence and mixing. The result here concerns the specific loss of information under the NV permutation classes and a pair count that restores it. No experimental resolution of these count panels is claimed.

Run `python research/shell_access.py` and `python -m pytest -q tests/test_shell_access.py`. The script sums the estimator by shape, obtains an integer null vector by elimination and verifies it directly. The tests compare the estimate with explicit periodic cells, check the flip correction and enumerate all 2,048 assignments in the eleven-site measurement.
