# How far must an NV probe see?

[OffPath](../README.md) · [Local geometry](nv-parity.md) · [Four-site ambiguity](tetra-parity.md) · [Enumeration](../research/probe_radius.py) · [Independent cell check](../tests/test_probe_radius.py)

A nitrogen–vacancy centre removes one isotope label and replaces another. Could a perfect map of the remaining nearby isotope labels recover the bulk fraction of tetrahedra with other than two heavy neighbours?

**The first 33 surviving sites are insufficient. Four particular sites suffice.** One lies on the first shell, two on the third and one at squared distance 19 in units of $a/4$. The distinction is geometric. All four must be read jointly at the same probe. This is a threshold for information in an ideal measurement. Whether the four hyperfine labels can be resolved is an experimental question.

![Atoms close to the NV centre, an intact tetrahedron in projection, and a count by shell.](figures/probe-radius.png)

**a** Bonds to the two lost isotope labels are dashed. **b** The [orthographic projection](../research/radius_figure.py) adds only the outer site of one qualifying set. Thin teal lines mark the tetrahedron. Dark bonds run to the centre. **c** The highlighted dots are the four labels to read jointly. Heights count all surviving sites per shell.

## A criterion for any measurement geometry

Assume a stationary isotope law on diamond, invariant under the crystal symmetries including exchange of sublattices. A tetrahedron here is the set of four nearest neighbours of an actual lattice site. A congruent set around an empty interstice does not qualify. We know the full joint isotope distribution on each chosen finite observation patch. Each probe samples independently of the original labels and the remaining atoms keep those labels. Patches at different probes give separate marginal distributions. Positions within each patch are registered.

**Theorem.** These data determine the bulk fraction $\theta$ of violating tetrahedra for every such law **if and only if** some observed patch contains a complete tetrahedron. The statement remains true at known 50% filling, under finite dependence, and with every angular dipolar NMR second moment available.

Sufficiency follows by taking the four-site marginal and summing the probabilities of configurations with a count other than two. Stationarity and equivalence of the two centre types identify that probability with the bulk fraction. A resolved **count on those four sites** is already enough. For necessity the following fields work simultaneously for all patches containing no complete tetrahedron, regardless of patch size.

## Proof by packing disjoint tetrahedra

Use the [local priority construction](domains.md#2-make-domains-with-a-local-random-choice) at odd width $L\ge3$. At each auxiliary grid point store independent continuous priorities and a uniformly selected residue class of centres modulo four for each sublattice. Each has four such classes. Keep a tetrahedron if all four of its vertices choose the same winner and its centre belongs to that winner's selected class for the centre sublattice.

* Two tetrahedra sharing a vertex must use the same winner to be kept. The four possible centres adjacent to a given vertex have four distinct residues on the same sublattice. At most one is eligible. Thus all kept tetrahedra are disjoint.
* The retention probability at every centre is $p_4(L)/4$, where $p_4$ is the [four-cube overlap divided by the union](domains.md#4-set-the-actual-defect-fraction). It tends to $1/4$.
* Independently on each kept tetrahedron put a uniformly random sign assignment of prescribed product $\epsilon\in\{-1,+1\}$. Use independent fair signs at uncovered sites. These random choices can be attached in advance to every candidate centre and site. Deciding a site's sign uses inputs within a fixed finite distance. The rule is translation and space-group invariant in law because those operations permute the classes and the vertices. Finite dependence gives ergodicity.

Every proper subset of a kept tetrahedron has independent fair labels. Indeed given any three signs there is exactly one completion to the required product. Conditional on the entire packing, any patch containing no tetrahedron intersects each group in a proper subset. Its full law is therefore independent fair signs, for **either** value of $\epsilon$. The same holds for all pairs at every displacement. This gives independent-occupation [second moments at all angles](dipolar.md#what-the-second-moment-counts).

An unkept tetrahedron itself intersects every kept one in a proper subset. Its violation probability is $5/8$. A kept one violates with probability $(5-3\epsilon)/8$. Hence

$$
\theta_\epsilon=\frac58-\frac{3\epsilon}{32}p_4(L).
$$

For $L=101$ the two values are about 54.18% and 70.82%. Their limiting difference is $3/16$. The corresponding worst-case absolute error is at least $3/32$ for observations without any intact tetrahedron. This is a lower bound. The [plane-sign construction](tetra-parity.md) gives a larger, sharp ambiguity for a smaller set of observations.

## The first complete tetrahedron

Put N at $(0,0,0)$ and the vacancy at $(1,1,1)$. Write $d^2$ for the squared displacement from the vacancy in quarter-cell units. Remove both labels. The enumeration generates every surviving site inside the ball, then tests all adjacent centres. This is exhaustive since a complete tetrahedron must touch an observed site. The tests independently construct the conventional eight-site cell and infer bonds from distances.

| Maximum $d^2$ | Labels retained | Complete tetrahedra centred on A | Centred on B |
| ---: | ---: | ---: | ---: |
| 16 | 33 | 0 | 0 |
| 19 | 45 | 0 | 9 |
| 24 | 69 | 12 | 9 |

The 33 labels occupy shells $3,8,11,16$ with multiplicities $3,12,12,6$. There are no sites at 17 or 18. An optimal four-site observation has centre $(-1,1,3)$ on B.

| Site | $d^2$ |
| --- | ---: |
| $(0,2,2)$ | 3 |
| $(-2,0,2)$ | 11 |
| $(0,0,4)$ | 11 |
| $(-2,2,4)$ | 19 |

Thus the radius is $\sqrt{19}\,a/4$, about **3.89 Å** at $a=3.567$ Å. The centre itself need not be measured. At fixed probe polarity without sublattice equivalence, the example identifies only the B-centred fraction. Both centre types first occur at $\sqrt{24}\,a/4$, about 4.37 Å. The same packing with opposite parity choices varied only at the unobserved type proves necessity there. Equally weighted data at both polarities can instead exchange the roles.

The [earlier nine-site identity](nv-parity.md#a-local-test-with-an-exact-converse) tests whether the violation rate is zero under its stated conditions. This theorem concerns recovering the numerical rate across **all** textures. Both alternatives in the packing have positive rates. Nothing here assumes independent repetitions of the isotope field during an angular scan.

```sh
python research/probe_radius.py
python -m pytest -q tests/test_probe_radius.py
```
