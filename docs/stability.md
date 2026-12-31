# What a phonon path can certify

[Run the checks](#replay) · [Local stability](#a-local-proof-on-the-entire-lattice) · [Invisible interaction](#what-can-all-the-mirrors-miss) · [First instability](#enclosing-the-first-instability) · [Direct force tests](mirror-forces.md)

Consider two ideal diamond Hessians. At every measured point their **matrices** agree, so knowing the eigenvectors in addition to the frequencies does not separate them. Even the first seventeen orders of the long-wave expansion agree. Yet one Hessian is stable and the other has a negative direction in a fourteen-atom periodic cell.

![Standard Si spectrum, a section of the lowest eigenvalue and a transverse cut through the first pocket.](figures/instability.png)

**Reading the figure.** The reference is Si32 below. The second model subtracts $30\Psi I$ in THz². Panel **a** superposes both spectra. The jump from U to K is not sampled. Panel **b** shows the lower eigenvalue of the second model at $t_3=0.639602$. Rust contours are zeros and enclose negative values. White marks a mirror. The dashed segment at $t_2=0.373523$ is panel **c**, whose endpoints lie on two mirrors. The dot locates the first instability to plotting accuracy. The middle curve uses the upper end of the certified onset interval. [Figure code](../research/stability_figure.py)

This is an inverse problem about finite harmonic models. The perturbation is constructed. **It is not a prediction of unstable silicon.** The [direct force tests](mirror-forces.md) ask separately whether this interaction accounts for measured interpolation errors.

## The three reference models

Write $P=\mathbf 1\mathbf 1^T-I$ for the matrix of primitive vectors in units of $a/2$, and place the second atom at $(1,1,1)a/4$ relative to the first. Conventional reciprocal coordinates $t$ are in units of $2\pi/a$, with primitive fractions $q=Pt/2$. In the periodic gauge

$$
D(q)=\sum_R C_R e^{2\pi i R\cdot q},\qquad C_{-R}=C_R^T .
$$

We use squared ordinary frequencies in THz² and the quadratic form without a factor of one half. Each file defines a finite shortest-image interpolation. Round each coefficient to the nearest $10^{-9}$ THz², then add a single on-site scalar to impose the acoustic sum rule exactly. The code rejects inputs for which that correction fails. The certificates check every resulting rational coefficient against a cubic construction.

| Reference | Source | On-site addition | Estimated uniform bound on the change | $\ell$ at L | $x$ at X |
| --- | --- | ---: | ---: | ---: | ---: |
| NIMS | [32 points](../data/examples/149.yaml.xz) | 0 | 5.34 × 10⁻⁸ | 9.618325308 | 15.865363656 |
| Si32 | [CP2K, 32 points](../data/cp2k/silicon/phonopy_params.yaml) | 0.000088827 | 8.89 × 10⁻⁵ | 10.866781870 | 18.454121316 |
| Si108 | [CP2K, 108 points](../data/cp2k/silicon/108/phonopy_params.yaml) | 0.000684675 | 6.85 × 10⁻⁴ | 10.905054036 | 17.742812664 |

The change estimate is the sum of spectral norms of the coefficient differences, evaluated in floating point. The proof starts **after** rounding and acoustic correction. Even a small negative on-site offset matters at zero frequency. The CP2K models use different electronic meshes and different phonon grids. Their spread is not a convergence test. [Force provenance](silicon.md)

## A local proof on the entire lattice

Take the six unoriented nearest translations on each fcc sublattice, $v=e_i$ and $v=e_i-e_j$ for $i<j$. At each atom let $d_v=u(R+v)-2u(R)+u(R-v)$, $d$ the stack of these six vectors and $s=\sum_v d_v$. Subtract at that atom

$$
d^T A d + s^T B s,\qquad 0\preceq A\preceq\alpha I_{18},\quad 0\preceq B\preceq\beta I_3 .
$$

The matrices may change arbitrarily from atom to atom. These terms vanish on all affine displacements, including independent constant sublattice shifts. Their uniform symbols begin at order four. They leave the elastic quadratic form, including relaxation over constant internal shifts, unchanged.

**Exact region.** For each reference the quadratic form stays nonnegative for **every** such choice on **every** periodic supercell, or on all finitely supported fields on the infinite lattice, precisely when

$$
\boxed{48\alpha+144\beta\leq\ell,\qquad64\alpha+256\beta\leq x},
\qquad\alpha,\beta\geq0.
$$

![The local patch, exact stability region for Si32 and lowest branch where both bounds are active.](figures/robustness.png)

Inside both strict inequalities the only periodic zero modes are translations. At the intersection the uniform extremiser adds **four L doublets and three X doublets** on a cell containing all half-grid characters. No other wavevector can go soft there. The result also holds for any spatially uniform convex mixture of the three reference Hessians with the corresponding mixture of $\ell,x$. Its three nontrivial vertices depend linearly on those two numbers, so one can mix the certificates at corresponding vertices.

### Necessity

The uniform maximal choice subtracts $(\alpha F+\beta H)I$, where

$$
f_v=2-2\cos(2\pi v\cdot q),\qquad F=\sum_v f_v^2,\qquad H=\bigg(\sum_v f_v\bigg)^2.
$$

| Point in primitive fractions | Polarisation, A then B | $F$ | $H$ |
| --- | --- | ---: | ---: |
| L = (1,1,1)/2 | (1,−1,0,−1,1,0) | 48 | 144 |
| X = (0,1,1)/2 | (0,1,0,0,0,1) | 64 | 256 |

Direct integer multiplication gives the two eigenvalues above. Crossing either line gives a negative periodic displacement. Truncating many periods in a large box also gives a negative compactly supported displacement because the boundary cost grows like area.

### Sufficiency

The uniform choice dominates every admissible local subtraction in quadratic-form order. Put $u=\ell/48$, $v=x/64$. It suffices to prove positivity at $(u,0)$, $(4u-3v,v-u)$ and $(0,v/4)$ by convexity and downward closure. For each vertex the [archive](../data/stability) supplies a list of positions in units of $a/4$ and the upper triangle of a single rational symmetric Gram matrix $G$.

1. Restrict a displacement to one patch of 30 or 82 atoms. Sum its local energy over translations, then average the 24 signed permutations preserving the tetrahedron and their compositions with inversion about the bond centre. The [verifier](../src/offpath/stability.py) expands this expression and checks every Fourier block against the residual, including all zero blocks outside its support. Inversion exchanges the two basis sites.
2. On each basis site select one pair for each primitive direction separated by $2e_i$ in cell units. Subtract $10^{-5}$ times the sum of the six squared vector differences from $G$. For the resulting integer-scaled matrix $M$, every coefficient of $\det(zI+M)$ is nonnegative. This rules out a positive root, hence a negative eigenvalue. The verifier computes the polynomial over the integers.
3. Retain just the identity term of the average in the reserved energy. The residual dominates $(10^{-5}/48)\sum_i|1-e^{4\pi i q_i}|^2 I$. This controls the acoustic limit quadratically and confines all possible zeros to the eight half-grid characters. Integer ranks there give exactly three translations at Γ and two modes at each active L or X. Returning from a boundary point to the strict interior adds a positive scalar at every nonzero $q$.

The [search](../research/gram.py) removes the mandatory translations and active doublets, alternates reflections between an affine slice and a shifted positive cone, then repairs rounded entries in an integer basis of the kernel complement. A failed search is inconclusive. The verifier uses neither the floating iterates nor the orbit labels used in the search.

## What can all the mirrors miss?

Here the perturbation is **periodic**, unlike the possible disorder above. Put $x_i=\cos(\pi t_i)$. A reciprocal mirror has $t_i\in\mathbb Z$ or $t_i\pm t_j\in 2\mathbb Z$. The conventional grids with two and three repeats are contained in this union. Away from the integer planes they have at most two distinct cosine values.

Consider the signed sum over the 48 permutations and sign changes of a triple $h$,

$$
A_h(t)=\det\big[2i\sin(\pi h_j t_i)\big]_{i,j=1}^3.
$$

The signs are the determinants of the operations. With $V=\prod_{i<j}(x_i-x_j)$ and $S=\sum_i x_i$, expansion gives

$$
|A_{123}|^2=4096\,V^2\prod_i(1-x_i^2),\qquad
|A_{124}|^2=4S^2 |A_{123}|^2 .
$$

These are classical alternants. The frequency sets differ by **one integer**. This changes exactly which measurements see the force constants.

| Energy subtracted per unit strength | Invisible data | Interaction radius | First detecting primitive $q$ | Atoms |
| --- | --- | ---: | --- | ---: |
| $\Phi=\lvert A_{123}\rvert^2/432$ | All mirrors | $\sqrt{14}\,a$ | (1,2,4)/6 | 12 |
| $\Psi=\lvert A_{124}\rvert^2/343$ | All mirrors and the standard path | $\sqrt{21}\,a$ | (4,3,2)/7 | 14 |

Each filter has unit gain at its listed probe. The shifted signed sites in [the implementation](../src/offpath/mirrors.py) are all in a single fcc coset, so the autocorrelation is a finite interaction on either sublattice. The constant shift cancels. The radius is the greatest separation of coupled sites, not the radius of the 48-point set. The determinant is order nine at Γ. Squaring preserves all matrix derivatives through degree seventeen.

For the specified Si path Γ–X–U | K–Γ–L–W–X, every segment except L–W is on a mirror. Up to cubic symmetry the missing segment has $t=(r,1/2,1-r)$ for $0\leq r\leq1/2$. Its cosines are $(z,0,-z)$ and $S=0$. Thus L–W detects the first filter and misses the second. Other choices of path require a separate check.

### Why these ranges are sharp

Consider **any** nonzero finite Hermitian softening $K(q)\succeq0$ with diamond covariance that vanishes on the stated sets. Its trace is nonnegative, nonzero somewhere and supported on same-site translations within the interaction radius. Independent sign flips and permutations of $t$ make it a symmetric polynomial in $x$ by the cosine multiple-angle formula. Invariance under $t\mapsto t+(1,1,1)$ makes its total degrees even.

* The six faces $x_i=\pm1$ force the factors $1-x_i^2$. Vanishing on $x_i=x_j$ forces a double factor by symmetry. Hence the trace is $V^2\prod_i(1-x_i^2)$ times a symmetric even-total-degree polynomial $Q$.
* In Fourier units of $a/2$, the first factor has support polytope equal to the convex hull of all signed permutations of $(6,4,2)$. This follows by taking differences of the signed $(1,2,3)$ sites. The outermost terms cannot cancel. For products the support polytopes add, since a generic linear functional selects one leading monomial in each factor.
* Let $(b_1,b_2,b_3)$ be a nonnegative decreasing Fourier label of $Q$. The radius is at least $a\|(6,4,2)+b\|/2$. At $\sqrt{14}\,a$ only a constant remains. Up to $\sqrt{21}\,a$ the only additional even-sum labels are $(1,1,0)$ and $(2,0,0)$. Thus $Q$ is a linear combination of $1$, $\sum_{i<j}x_ix_j$ and $\sum_i x_i^2$. On $(z,0,-z)$ these reduce to $1,-z^2,2z^2$. Vanishing on L–W forces $Q$ proportional to $S^2$, which needs the last label.

This proves both lower bounds even for matrix perturbations. At equality it fixes the **trace** up to scale. The displayed scalar multiples of the identity attain both bounds. The proof does not classify differences of indefinite sign, which can have zero trace. It also does not claim that a real force field contains an interaction extending to $\sqrt{21}\,a$.

### Why these cell sizes are sharp

For primitive $q=m/n$, the three numerators of $t$ have the same parity. Reduce them modulo $2n$ and reflect into $[0,n]$. Avoiding the mirrors requires three distinct interior integers of the same parity. For $n\le5$ this is impossible. For $n=6$ they must be $1,3,5$ and $S=0$. For $n=7$ the listed probe works. Each character of an index-$N$ supercell has order dividing $N$. Conversely, the kernel of a reduced order-$n$ character has index $n$. This proves minimality among all periodic cells, including skew cells.

The second filter folds on the seven-cell probe to a particularly simple energy. With its normalisation it is exactly the identity on the mean-zero subspace. The integer cyclic autocorrelation has diagonal 294 and off-diagonal −49. A single cell therefore separates the two models without tuning the polarisation. For the specific negative displacement see [witness](../src/offpath/mirrors.py). Its exact Rayleigh quotient on Si32 falls from 22.624162… to −7.375837… THz² under $30\Psi I$. Seven cells are the first detector of this interaction, not necessarily the first unstable cell at smaller strengths.

## Enclosing the first instability

For $D_\eta=D-\eta\Psi I$ the first nontranslation zero occurs at the infimum of $\lambda_{\min}(D)/\Psi$ over $\Psi>0$. The X bound controls Γ, where the ratio diverges. Elsewhere the unperturbed spectrum is strictly positive. The infimum is attained.

| Model | Enclosure of $\eta_*$ in THz² | Centre of the enclosing box in conventional coordinates |
| --- | --- | --- |
| NIMS | [11.733191, 11.733192] | (0.166818, 0.373132, 0.639452) |
| Si32 | [12.713756, 12.713757] | (0.166207, 0.373523, 0.639602) |
| Si108 | [13.241595, 13.241596] | (0.166312, 0.373706, 0.639000) |

Every minimiser is within $10^{-4}$ in each coordinate of the indicated centre after symmetry reduction. This does not establish uniqueness inside a box. The numerical width is a proof tolerance for a specified Hamiltonian. The much larger differences across input models set the scale for physical interpretation.

### Independent checks behind each interval

The [onset verifier](../research/onset.py) checks the X Gram matrix first. It covers $0\le t_1\le t_2\le t_3\le1$ with $\sum t_i\le3/2$. Signed permutations, even translations and the simultaneous odd shift followed by reflections generate this reduction. On closed dyadic cubes it proves positivity at the **upper** endpoint except on cubes entirely inside the stated box, where it uses the **lower** endpoint. It also proves a negative mode at the box centre for the upper endpoint.

1. Set $s=3-\sum_{i<j}x_i x_j$. The X certificate gives $D\succeq(x/256)16s^2 I$ with $x$ the X eigenvalue in the table. Compare this with an upper bound on $\eta\Psi$. The inequality $\prod_i(1-x_i^2)\le(s/3)^3$ handles the cube touching Γ without dividing by zero. The reserved two-cell differences ensure strictness away from the half grid. At nonzero half-grid points the filter vanishes.
2. Else use tensor linear interpolation on a cube of side $h$. For each coordinate the operator error of linear interpolation is bounded by $h^2\sup\|\partial_{ii} D_\eta\|/8$. The interpolation operators are contractions, so the errors add. For each coefficient multiply an upper bound on its Frobenius norm by $10\|PR\|^2$, using $\pi^2<10$. Apply the same estimate to the scalar filter with absolute coefficients.
3. Use Arb to bound trigonometric table errors by $10^{-14}$. From then on the code uses integers, paying twice that unit times the sum of block norm bounds for the complex phases. At each vertex the Hermitian matrix is realified and shifted by the full error budget. Positive coefficients of its characteristic polynomial with reversed matrix sign give strict positivity. For the negative witness the errors are paid in the opposite direction and a negative coefficient forces a negative eigenvalue.

The three proofs finish at depth 17. No sampled eigenvalue or optimiser stopping criterion enters acceptance.

## Replay

From the repository root with `.[phonopy,proof]` installed, run

```sh
python research/stability.py
python research/onset.py
python research/mirrors.py
```

To search again, install SciPy and use a fresh directory. Numerical solvers can return different valid Gram matrices. Verification checks the identities rather than their byte representation.

```sh
python research/stability.py --build --proofs out/grams
python research/stability.py --proofs out/grams
python research/stability.py --model path/to/phonopy_params.yaml --build --proofs out/custom
```

The custom search assumes the ideal two-site setting above, both active bounds and a patch large enough for the force constants. Increase `--radius-squared` from 12 to 27 for the larger patch. Failure to find a certificate gives **no verdict**. The precomputed onset boxes are specific to the three supplied models.

## Context

The local certificate uses the Gram representation of multivariate trigonometric sums of squares described by [Dumitrescu](https://doi.org/10.1007/978-3-319-53688-0). The energy-norm interpretation of phonon stability for multilattices has a precedent in [Olson and Ortner](https://wrap.warwick.ac.uk/id/eprint/86338/7/WRAP_Regularity_Locality_%20Ortner.pdf). The signed determinants are the type-C Weyl alternants, see [Sam, theorem 2.4.3](https://mathweb.ucsd.edu/~ssam/old/20S-251C/notes.pdf). The path convention follows [SeeK-path](https://doi.org/10.1016/j.commatsci.2016.10.015). The claims to check here are the sharp range and cell bounds under the stated observations, the two active stability constraints for these data and the continuous enclosures. No claim of publication priority is made.
