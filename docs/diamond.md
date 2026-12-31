# How small can a single phonon supercell be?

[Proof and measurements · PDF](diamond.pdf) · [NumPy implementation](../src/offpath/diamond.py) · [Integer checks](../research/diamond.py) · [Force protocols](diamond-protocol.md) · [Numerical results](silicon.md)

Take the conventional cubic unit cell of an ideal diamond crystal and repeat it $n$ times in each direction. Its $8n^3$ atoms correspond to $4n^3$ primitive wavevectors. Can one periodic calculation in a smaller cell determine **every entry of every complex dynamical matrix** on that grid?

**Yes.** If $3\mid n$, one third of the atoms suffice. Otherwise one half suffice. These are the minimum atom counts for a *single* periodic supercell, even if it is allowed arbitrarily many independent displacements. In either case one direction on one atom attains the bound. A central difference uses two force evaluations.

![The 32-atom silicon prism, the four primitive reciprocal layers and a direct test at the missing points.](figures/diamond.png)

**a** Silicon sites inside the tilted prism form a complete set of 32 representatives. The highlighted site is displaced in opposite directions. **b** Within each layer, $h$ increases to the right and $\ell$ upwards from 0 to 3. **c** The eight rows give one member of each missing reciprocal pair. We measured an independent z column at all 16 points with a 64-atom calculation. Hollow rings show the error if the local imaginary blocks are removed. A ring around a dot means the deletion has no effect. [Plot code](../research/diamond_figure.py)

## What is assumed?

The unknown is a real harmonic model on an ideal two-site diamond lattice with full space-group covariance, transpose reciprocity and equal masses. A measurement is the exact linear response to a displacement, repeated with a single cell's periodicity. Finite displacement, force noise and electronic quadrature enter when testing this idealisation. The proof allows acoustic translation invariance. It assumes no known finite interaction range. It gives no corresponding bound for several cells, a fitted short-range model, density-functional perturbation theory or total CPU time.

| Conventional repeats | Matrices | Full atoms | Minimum atoms | Optimal condition number |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 8 | 4 | √3 |
| 2 | 32 | 64 | 32 | √3 |
| 3 | 108 | 216 | 72 | √6 |
| 4 | 256 | 512 | 256 | √3 |
| 6 | 864 | 1,728 | 576 | √6 |

The condition number compares the Frobenius norm across the entire field with the Euclidean norm of the measured Fourier columns. Optimality is among minimum-volume designs displacing one site along one unit vector. A different weighting of the output changes this question.

## Run it with your own forces

Install the package from the repository. Only NumPy is needed for this example. The direction, atom order and primitive axes are part of the design. To export both geometries and match the primitive electronic quadrature to the full cell, use

```python
from offpath.diamond import DiamondPlan
from offpath.quadrature import common_mesh

plan = DiamondPlan(n=3)
plus_cell, plus_positions = plan.structure(lattice_constant=5.43457256, step=0.010)
minus_cell, minus_positions = plan.structure(lattice_constant=5.43457256, step=-0.010)
print(plus_cell, plus_positions.shape, plan.direction)

mesh = common_mesh(plan.target.matrix)
k = mesh.fold(plan.sample.matrix, time_reversal=True)
print(k.points, k.weights)
```

The Cartesian lattice vectors are rows. Positions are in Å. Use the same lattice, electronic settings and atom order for both signs. The origin may be wrapped into the cell. Save the Cartesian forces as two whitespace-separated tables, one row per atom, in eV/Å.

```python
import numpy as np

y = plan.columns(np.loadtxt("plus.txt"), np.loadtxt("minus.txt"), step=0.010)
K = plan.decode(y)
print("relative column residual", np.linalg.norm(plan.predict(K) - y) / np.linalg.norm(y))
np.savez("silicon.npz", q=plan.target.points, stiffness=K)
```

`K` is in eV/Å². Divide by the common atomic mass in u and multiply by the squared frequency conversion factor for THz². The repository uses the conversion from the source Phonopy file. Frequency signs, acoustic drift and degeneracies deserve separate checks. The default projection enforces Hermiticity. Use `hermitian=False` to inspect the raw fit. An input column consistent with the symmetry can still be wrong. Always compare at least one unused observable. The [CP2K example](silicon.md) includes two direct tests and every force vector.

To save full-cell force constants for Phonopy, install the optional Phonopy dependency and continue with

```python
model = plan.to_phonopy(K, symbol="Si", lattice_constant=5.43457256, mass=28.0855)
model.save("phonopy_params.yaml", settings={"force_constants": True})
```

The inverse discrete transform returns **periodised** compact force constants. No acoustic correction is imposed. The target q points are fixed by the data. Interpolated dispersion between them depends on the image convention. `python research/silicon.py --export out/si` writes and reloads a complete example from the archived CP2K measurements. Choose a new directory.

## Proof of minimum volume

Write the fcc primitive basis as $(a/2)F$ with $F$ equal to the all-ones matrix minus the identity. Represent the conventional reciprocal grid by integer labels $t=(x,y,z)$ in units $2\pi/(na)$. The primitive reduced coordinates are $q=Ft/(2n)$. Two labels are equivalent if they differ by $n$ times a triple of equal parity. Thus the group $G$ has $4n^3$ points. The cubic stars are signed permutations of $t$ modulo these periods.

A periodic cell with $m$ primitive units observes only its dual subgroup $K$, of order $m$. Its intersection $H=K\cap G$ must meet every star. Otherwise change the field by a scalar multiple of the identity on a missing star, with zero elsewhere on $G\cup K$ and its cubic images. These values extend to a real, even cubic trigonometric polynomial by Fourier inversion on a common finite grid. This perturbation is Hermitian, covariant and zero at Γ, so it leaves the acoustic sum rule intact. It changes no response accessible in $K$, even with a complete displacement basis.

Lift $H$ to a sublattice of $\mathbb Z^3$. Its index equals $[G:H]$. Any larger sublattice containing that lift must still meet each signed-permutation orbit. Here is the full obstruction.

1. **Prime quotients.** An index-$p$ superlattice of the lift is the kernel of a nonzero linear form modulo $p$. A normal with three nonzero entries misses the orbit of $(1,0,0)$. One nonzero entry misses $(1,1,1)$. For two nonzero entries, $(1,1,1)$ forces their magnitudes to agree up to sign. At $p\ge5$, $(0,1,2)$ has three distinct unsigned residues. Only equalities of two coordinates up to sign at 2 or 3 survive.
2. **Two independent quotients.** At the same prime, distinct surviving conditions either demand all three magnitudes agree or force a particular pair to vanish at 3. Either misses $(1,1,0)$. For a condition at 2 and one at 3, prescribe residues $(0,0,1)$ at 2. The odd entry must occupy the axis outside the parity pair. Give that entry the unique nonzero residue at 3 if that axis belongs to the comparison at 3. Otherwise give a single even entry that residue. The Chinese remainder theorem realises the prescription. No signed permutation works.
3. **A cyclic quotient of order $p^2$.** Up to signs and order the normal reduces to $(1,-1,0)$ modulo $p$. The star of $(0,0,1)$ forces its last entry to vanish modulo $p^2$ because the other two coefficients are units. Now $(p,0,1)$ cannot work. The unit must lie on the third axis, leaving one nonzero multiple of $p$ in the form.

In step 2 the lifts of both primes act on the same integer triple. The obstruction is independent of the chosen cubic periods. Every finite abelian quotient of composite order has a quotient of one of the excluded types. Therefore the only possible indices are 1, 2 and 3. An equality modulo three respects the target periods only for $3\mid n$. This proves the claimed lower bound, including cells with points outside $G$.

## Constructive inverse and optimal direction

The two subgroups used in the code are

| Case | Conventional labels retained | Conventional cell rows in units of $na$ | Unit displacement |
| --- | --- | --- | --- |
| $3\nmid n$ | $x=z\bmod 2$ | $(0,1,0),(1,0,1)/2,(1,0,-1)/2$ | $(1,1,1)/\sqrt3$ |
| $3\mid n$ | $x=y\bmod 3$ | $(1,-1,0)/3,(1,2,0)/3,(0,0,1)$ | $(\sqrt2,0,1)/\sqrt3$ |

In the first case two of three entries share parity. In the second case two agree up to sign modulo three. In either case the 24 signed permutations with sign product +1 suffice. They preserve the first sublattice. An unused sign on the third axis can restore the sign product.

A rotation or reflection $O$ sends primitive $q$ to $q'=FOF^{-1}q$. With the first site as origin and the second at $a(1,1,1)/4$, the latter also translates by a primitive integer vector $s$. In the periodic gauge a measured six-vector transforms by

$$
U_O(q')=\operatorname{diag}(O,e^{-2\pi i q'\cdot s} O).
$$

For a target $q'$ collect all operations taking a measured point to it, giving $c$ transformed directions $Od$. In the parity case, sign changes of two axes cancel the cross terms of $dd^\mathsf{T}$. In the mod-three case, exchanging the first two axes and jointly reversing them cancels cross terms and equalises the first two diagonal entries. The chosen lengths make all three equal. The operations form a union of cosets of these preserving subgroups. Hence the sum of direction outer products equals $(c/3)I$.

The first three columns are exactly $3/c$ times the sum of the transformed six-vectors times $(Od)^\mathsf{T}$. Inversion about the bond midpoint composed with time reversal gives the last three by complex conjugating and exchanging the two site rows. This step uses the equal species. Direct use for a zincblende compound or an isotope-ordered crystal would require a new derivation.

On a star with measured fraction $f=c/24$, summing the frame identity and using equal norms of the two column blocks gives

$$
\sum_{q\ \mathrm{measured}} \|D(q)(d,0)^\mathsf{T}\|^2
= \frac f6 \sum_{q\ \mathrm{in\ star}} \|D(q)\|_F^2 .
$$

In the parity case $1/3\le f\le1$. In the mod-three case the minimum is $1/6$ when one coordinate vanishes modulo three and two are nonzero. The retained pair must be the two nonzeros and their signs must agree. Both extrema occur. A field proportional to the identity on a minimum-fraction star attains the small gain **for every direction**. An optical projector at Γ attains the large gain even with the acoustic rule. All minimum cells are equivalent under cubic symmetry by the quotient proof. Thus the condition numbers $\sqrt3$ and $\sqrt6$ cannot be improved within the stated class.

[Integer checks](../research/diamond.py) enumerate the small-index obstructions, verify the frame identity in integer arithmetic through $n=12$ and replay three Phonix XML files. [Tests](../tests/test_diamond.py) compare the FFT implementation with direct sums, including on noisy inputs. [Related work and scope](prior-art.md).
