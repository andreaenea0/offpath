# What OffPath verifies

## The input defines the problem

Let $q$ have reduced coordinates in the reciprocal basis of the input primitive cell. The real-space lattice vectors are rows. We use **ordinary frequency squared** in THz² and report $\operatorname{sign}(\lambda)\sqrt{|\lambda|}$ in THz. A negative plotted value denotes an imaginary harmonic frequency.

At a user-chosen $\tau\geq 0$, a witness satisfies $\lambda_{\min}(D(q))<-\tau^2$. A threshold of 0.5 THz therefore admits **some imaginary modes** on a clear path. At zero threshold the translational zero modes alone can defeat a strict positivity proof.

The input is a finite matrix Fourier series in the cell-periodic gauge,

$$
D(q)=\sum_{R\in\mathbb Z^d} C_R\,e^{2\pi i q\cdot R},
\qquad C_{-R}=C_R^\mathsf T,\quad C_R\in\mathbb R^{m\times m}.
$$

The [Phonopy adapter](../src/offpath/phonons.py) splits each mass-weighted block equally among shortest images. It subtracts the basis offset from each displacement to recover its integer translation. It averages each opposite pair with the transpose, reproducing the Hermitian projection in [Phonopy's formulation](https://phonopy.github.io/phonopy/formulation.html). With $U_{jj}=\exp(2\pi i q\cdot s_j)$ repeated in all Cartesian directions, the matrices obey $D=U D_{\rm ph} U^\dagger$. The [integration tests](../tests/test_phonons.py) compare complex matrices and spectra.

Only finite short-range VASP models are supported for crystal export. A direction-dependent non-analytic term generally lies outside this representation. The grid screen evaluates NAC separately through Phonopy when available. It makes no interval claim about the corrected problem.

## Search and exclusion

A reciprocal box is parameterized by $q=q_0+\sum_i t_i b_i$. The width in parameter $t_i$ is $h_i$. A line segment has a single direction $b_1=q_{\rm end}-q_{\rm start}$. On the primitive reciprocal torus use the coordinate axes.

The second directional derivative has norm bounded by

$$
M_i=(2\pi)^2\sum_R\lVert C_R\rVert_F(R\cdot b_i)^2.
$$

For any unit vector $v$, apply the one-dimensional linear interpolation error bound to $v^\dagger Dv$. Each coordinate interpolation is a contraction in the supremum norm. Telescoping the product of interpolants bounds the error by $\sum_i h_i^2 M_i/8$. The multilinear interpolant is a convex combination of the corner matrices. Taking the infimum over $v$ gives

$$
\lambda_{\min}(D(q))\ge
\min_{p\ \mathrm{corner}}\lambda_{\min}(D(p))
-\sum_i h_i^2 M_i/8.
$$

This argument also covers degeneracies and branch crossings. It never differentiates an ordered eigenvalue.

[The search](../src/offpath/search.py) bisects along the largest error contribution, reuses equivalent corners modulo the lattice and skips boxes that pass the floating-point bound. On a hit it spends remaining evaluations on a periodic pattern search. The reported frequency can still be improved. The exclusion bounds can be loose, particularly in large or weakly gapped systems. An early witness can be more useful than global coverage.

| Output | Interpretation |
| --- | --- |
| `no_sample_hit` | The prescribed discrete line sample contains no hit |
| `witness` | A numerical point lies below the threshold |
| `bounded_float` | The numerical bound excluded every box subject to roundoff |
| `unresolved` | Work or precision limits prevent a conclusion |
| `certified` | The requested strict interval checks succeeded |

`excluded_fraction` counts only whole boxes retired by the numerical bound. It is neither a probability nor a measurement of unstable volume. A budget counts evaluations in the 3D or scalar search separately from path sampling, cell enumeration and interval work.

## Independent interval calculation

[The verifier](../src/offpath/proof.py) reconstructs entries with FLINT Arb and Acb balls at 100-bit working precision. Input binary64 coefficients and path endpoints are taken as exact dyadics. Rational cell wavevectors are formed by integer division in ball arithmetic. The verifier uses $5>\pi^2/2$ in the interpolation penalty, with a Frobenius norm bound for each coefficient. It visits both children after every split. A depth or box cap leads to `unresolved`.

For each corner let $A=D(p)+(\tau^2-E)I$ with $E$ the error bound. Floating-point Cholesky provides a candidate inverse factor $V$. Using interval arithmetic, the verifier checks that $B=VAV^\dagger$ has

$$
B_{ii}>\sum_{j\ne i}|B_{ij}|\qquad\text{for every }i.
$$

Hermitian strict diagonal dominance with positive diagonal implies $B\succ0$. Since $V$ is square this also implies full rank of $V$ and $A\succ0$. An inaccurate preconditioner can make this check inconclusive. The correctness argument needs no accuracy assumption on it.

For a proposed witness the verifier encloses $v^\dagger(D(q)+\tau^2 I)v$ for a trial floating-point eigenvector. A strictly negative upper endpoint suffices. No interval eigensolver or isolated spectral band is required. FLINT precision is process-global. Run parallel replays in separate processes.

## Why the smallest cell is a finite question

Write $q=m/N$ in lowest common terms, so $\gcd(m_1,m_2,m_3,N)=1$. The map $t\mapsto m\cdot t\bmod N$ from $\mathbb Z^3$ onto $\mathbb Z/N\mathbb Z$ is surjective by Bézout's identity. Its kernel is the full translation lattice compatible with the phase. It has index $N$. Any compatible supercell is a sublattice of that kernel and its index must be a multiple of $N$.

[Cell enumeration](../src/offpath/cell.py) visits all reduced triples at increasing orders, identifying $q$ with $-q$ by real-force-constant symmetry. It constructs a row Hermite basis $S$ of the kernel and applies integer row additions to shorten it. The tests verify $\det S=N$, $Sm\equiv0 \pmod N$ and a complete set of coset representatives. For mp-6340 the selected matrix is

$$
S=\begin{pmatrix}0&-1&3\\-1&1&0\\-1&-1&-1\end{pmatrix}.
$$

The optional minimum-index proof checks a witness at order $N$ and strict positivity of $D+\tau^2 I$ at **every** smaller order. Work grows as $O(N^4)$ wavevectors. This is intended for small indices. Minimality is over any individual qualifying wavevector. The deepest observed mode may need another cell, as may a combination of several arms of a star.

For primitive translation $t$ and mass $M_j$, the Cartesian displacement is proportional to

$$
u_j(t)=M_j^{-1/2}\operatorname{Re}\left[v_j e^{2\pi i q\cdot t}\right].
$$

The largest component of $v$ sets the phase. A degenerate eigenspace can yield different valid real patterns. The largest atomic displacement sets the scale. The exported structures are initial conditions for an independent energy calculation.

## Threshold intervals

Let $0<a\le b$. Suppose the verifier proves that $D(q)+a^2I$ is positive definite on the path and at every rational point of order below $N$. For any $\tau\in[a,b]$ the difference $(\tau^2-a^2)I$ is positive semidefinite. The same exclusions therefore hold at $\tau$.

Now suppose a verified trial vector has $v^\dagger (D(m/N)+b^2I)v<0$. Subtracting $(b^2-\tau^2)\lVert v\rVert^2$ preserves strict negativity. Together, the two checks prove that the *same* order-$N$ witness works and remains minimal throughout the closed interval. No uniform mesh in the threshold variable is required.

`verify_window` in [proof.py](../src/offpath/proof.py) moves the binary64 endpoints outwards by one representable step before the checks. The archived replay additionally checks the order-eight grid point at the upper endpoint. Arbitrary models can call the function directly, without a prescribed grid point.

```python
from offpath import from_phonopy, load_phonopy, symmetry_path
from offpath.proof import verify_window

model = from_phonopy(load_phonopy("data/examples/6340.yaml.xz"))
result = verify_window(model, symmetry_path(model), (1, 1, -2), 7, 0.48, 0.95)
print(result["status"])
```

Widening the interval can require a different witness or reveal a smaller index. Failure to establish the family of inequalities is inconclusive. The interval quantifies sensitivity to the decision threshold only. The force constants stay fixed.

## Where the proof ends

The calculation starts at stored coefficients, after fitting and symmetrization. It does not bound DFT errors, force-constant truncation, uncertainty in atomic positions or the correctness of the crystallographic path convention. It says nothing about anharmonic or thermal stabilization. Before a materials claim, check Born charges and the dielectric tensor, increase the force-constant supercell, converge the electronic calculation, and evaluate energies along both signs of the mode. No such first-principles validation is included.
