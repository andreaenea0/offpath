# From one matrix to a stable diamond lattice

[Two-phase obstruction](two-phases.md) · [Three-phase inverse](self-calibration.md) · [Geometry](circular.md#eighteen-directions) · [Code](../research/diamond_lift.py)

The [two-phase counterexample](two-phases.md) prescribes force matrices at one reduced wavevector. Could the apparent ambiguity disappear once those matrices must come from stable crystals with the full diamond space group? We construct the crystals explicitly.

**Result.** At $q_0=(1,2,3)/7$ in conventional units of $2\pi/a$, every Hermitian target $K_\star$ with $X\overline{K_\star}X=K_\star$ and $\lambda_{\min}(K_\star)>1/2$ occurs as the value of a real, finite-range, diamond-symmetric harmonic force field. Here $X$ exchanges A and B. The lattice is positive definite away from Γ, with only translations in its kernel at Γ. Rescaling handles arbitrary strictly positive targets. The two constructed parents have a common acoustic limit.

Apply this to both $K_s$ in the two-phase construction. Their local compliance matrices have norm below 2. Hence for **each** pair of the four physical phase classes at $q_0$ there are two stable parents with opposite isotope order and identical complete displacement spectra at both phases. Each parent admits the three-phase reconstruction. The pair is allowed to depend on the chosen phases.

This is an existence result for harmonic force constants. The interactions are deliberately chosen. The two parents are different and are not estimates of the forces in carbon. The [carbon calculations](isotope-order.md) use a different point $q_\ast=(0,8,15)/16$, with an additional symmetry that constrains the local matrix.

## A strictly stable background

Set $a=1$. Use an fcc Bravais lattice with basis $b_1=(0,1,1)/2$, $b_2=(1,0,1)/2$, $b_3=(1,1,0)/2$ and sites $0,\tau=(1,1,1)/4$. Let $V=\{0,b_1,b_2,b_3\}$. Define $K_0(k)$ by unit longitudinal springs in the following two complete shells.

* On each sublattice, use the six undirected differences between the four vertices in $V$. A bond $r$ gives $|1-e^{2\pi i k\cdot r}|^2\hat r\hat r^T$ on its site.
* From A connect to B along the four bonds $r=\tau-v$ with $v\in V$. Each contributes the outer product of the row $[\hat r^T,-e^{-2\pi i k\cdot v}\hat r^T]$ with its adjoint, in the order row-adjoint times row.

Away from Γ the four Bloch phases of the vertices are not all equal. Edges between unlike phases form a connected complete multipartite graph. Summing edges along paths spans every tetrahedron difference, so the active dyads span three dimensions on each site. At Γ the four intersite dyads sum to $4I/3$ on the relative displacement. The eigenvalues there are zero and $8/3$, each threefold. Also $\lVert K_0\rVert_2\le6\cdot4+4\cdot2=32$ because the like-site contribution is block diagonal. Thus $R=K_\star-K_0(q_0)/128$ is strictly above $I/4$.

## Interpolation without a negative stiffness

Use a nonnegative trigonometric polynomial

$$
w(k)=\prod_{\ell=1}^3
\left|\frac{1}{7}\sum_{n=0}^6
\exp\!\left[2\pi i n(k_\ell-q_{0,\ell})\right]\right|^2 .
$$

The 48 signed permutations $O$ produce 48 distinct vectors $O^T q_0$ modulo the integer grid, since the six residues $\pm1,\pm2,\pm3$ are distinct modulo seven. The finite geometric sum gives $w(q_0)=1$ and zero at all the other vectors. At Γ each factor vanishes quadratically, so $w(k)=O(\lVert k\rVert^6)$.

Write $\sigma$ for the product of the three row signs of $O$. The diamond operation acts by $x\mapsto Ox$ for $\sigma=+1$, and $x\mapsto Ox+\tau$ for $\sigma=-1$. The second case exchanges the sites. Put $d_O=O\tau-\sigma\tau$, an fcc translation. If $\pi_O$ denotes the site permutation, the pullback of a Bloch vector at $k$ is

$$
U_O(k)u=
\begin{pmatrix}
O^T u_{\pi_O(A)}\\
e^{2\pi i k\cdot d_O}O^T u_{\pi_O(B)}
\end{pmatrix}.
$$

Now define the **sum**, with no division by the group order,

$$
K(k)=\frac{K_0(k)}{128}+
\sum_O w(O^T k) U_O(k)^\dagger R U_O(k).
$$

At $q_0$ only the identity term survives and gives the prescribed target. Every summand is positive semidefinite. The background proves strict stability everywhere except Γ. The correction starts at sixth order, leaving the low-wavevector expansion through fifth order unchanged. In real space the scalar filter inside the squared modulus is a product of three one-dimensional sums with zero constant response. It annihilates affine displacements, including rigid rotations, on each sublattice. The background consists of unstressed central springs.

**Symmetry and reality.** Successive pullbacks compose up to a common Bloch phase from the choice of cell origin. This phase cancels in each conjugation, and reindexing the group sum gives $K(O^T k)=U_O(k)K(k)U_O(k)^\dagger$. Moreover $X\overline{U_O(k)}X=e^{-2\pi i k\cdot d_O}U_O(k)$. Thus $X\overline{K(k)}X=K(k)$. Using inversion $U_{-I}=-X$ gives $K(-k)=\overline{K(k)}$, which ensures real force constants. Isotope labelling can of course lower the symmetry of the mass-weighted problem.

**Range.** Each squared modulus contains integer translations from −6 through 6. The pullbacks add at most one shift $\pm d_O$ to a term. All Fourier coefficients lie on fcc translations with Cartesian components at most $6.5a$ in absolute value. This upper bound is for cell translations and is not a minimal-range claim.

## Checks

At $q_0$ the [direction generator](../research/zone_directions.py) again finds six independent longitudinal dyads in each of the three classes $z,-z,iz$. With integer transfers $7Q$, the three unnormalised determinants are 4155821981696, −1983460491264 and −6694179158016. The corresponding unit-direction condition numbers are 5.85, 10.18 and 7.74.

```sh
python research/zone_directions.py
python research/two_phases.py
python research/diamond_lift.py
```

The last command constructs 12 parents, tests every symmetry at three further wavevectors per parent, checks Γ, compares the full two-phase residues and recovers the orders from the three-phase data. Maximum absolute errors in the recorded run were below $5\times10^{-16}$ for reality, covariance, reciprocal periodicity and target interpolation, and $7.1\times10^{-14}$ for the recovered orders. Stability follows from the construction over the continuous zone, independently of these spot checks.
