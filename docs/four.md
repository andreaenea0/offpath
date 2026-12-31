# How many dynamical matrices determine a model?

[Technical note 02](four.pdf) · [LaTeX](../research/four.tex) · [Four-point proof](../research/four.py) · [Plane proof](../research/planes.py) · [Construct a counterexample](../research/blind.py)

A full matrix at one wavevector can be more informative than a continuum of measurements in the wrong directions. Here is a case with a sharp answer, an exact inverse and a way to challenge it with your own choice of points.

![Two alternating layers of force changes cancel on two reciprocal planes. The smallest gain peaks at the quarter-layer point.](figures/planes.png)

## What is being counted?

Use the primitive coordinates of [CdGeO₃, mp-2951](https://mdr.nims.go.jp/concern/datasets/8336h5937). Keep all real force-constant blocks on site images within 8.193 Å. Differences must respect transpose reciprocity, the ideal C2/c action, translation and infinitesimal rotation sum rules and a fixed global second moment. The last condition is stronger than the Huang equilibrium conditions. Each input is an exact, complex, mass-weighted $60\times60$ dynamical matrix in the periodic gauge. The range and constraints are hypotheses. No band frequencies, source matrices or prior Γ matrix are given for free.

| Observations | Remaining real dimension | Proof |
| --- | ---: | --- |
| Any three points in the reciprocal torus | At least 52 | Independent pair orbits and an upper bound on the cost of the moments |
| Entire planes $h=0$ and $k=0$ | Exactly 469 | Projected sums, signed symmetry orbits, integer rank |
| Those planes and $(2,2,1)/4$ | 0 | All 469 singular values of the last measurement are 2 |
| $(0,1,0)/3$, $(0,1,1)/3$, $(0,1,-1)/3$, $(2,2,1)/4$ alone | 0 | Positive integer Gram tests after glide expansion |

The first and last rows establish a minimum of four. The two middle rows describe a different information set. The glide relates the planes. The four-point proof does not assume that three points determine the two planes. The minimum of four persists on the closed interval [8.09998, 8.24272] Å. The dimension 469 refers to the reference radius only.

## Replay the argument

Use a fresh checkout of `main` with Python 3.12. All inputs are local.

```sh
python -m pip install -c research/constraints.txt -e ".[phonopy,proof]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
python research/four.py
python research/planes.py
python research/blind.py --q 0 0 0  0.1 0.17 0.29  -0.3 0.2 0.4 --save delta.npz
```

The first two scripts compare newly computed integer counts against [four.json](../data/four.json) and [planes.json](../data/planes.json). The third constructs a perturbation for three user-supplied vectors. It checks all site moments, support, covariance and the three observations numerically. Its overall scale is arbitrary. Different SVD implementations can return different valid perturbations. The universal dimension proof uses no SVD or grid search.

```python
import numpy as np
from offpath import Model

with np.load("delta.npz") as file:
    delta = Model(file["r"], file["c"])
    print(abs(delta.matrices(file["q"])).max())
print(abs(delta.matrices(np.array([1, 2, 3]) / 7)).max())
```

An arbitrary fourth point may still be blind. One of the four design points must see the perturbation.

## Use four matrices

```python
from offpath import from_phonopy, load_phonopy
from offpath.stars import StarPlan

model = from_phonopy(load_phonopy("data/examples/2951.yaml.xz"))
glide = ([[0, 1, 0], [1, 0, 0], [0, 0, 1]], [0, 0, 0.5])
points = [(0, 1, 0, 3), (0, 1, 1, 3), (0, 1, -1, 3), (2, 2, 1, 4)]
plan = StarPlan(model.crystal, "8.193", points, [glide])
print(plan.report(bounds=("0.213", "16.494")))
measured = model.matrices(plan.points)  # replace with independent matrices
fit, residual = plan.fit(measured)
print(residual)
```

`StarPlan` accepts integer fractional rotations and fractional translations in the column convention used by spglib. It verifies site matching, masses and support closure. It uses the integer cell offsets in the phase of each transformed block. The repeated image of the fourth point is included in the Gram bounds. Symmetry images are correlated copies. If a magnetic order, perturbation or boundary condition lowers symmetry, exclude the broken operations. A failed rank test may still be rescued by further constraints.

The code uses $D_{ij}(q)=\sum_R C_{ij}(R)e^{2\pi i q\cdot R}$. Remove the basis phase before importing Phonopy matrices. [The direct comparison](../research/tomography.py) implements the conversion. Do not mix primitive gauges, atom orderings, units or long-range conventions. A small fit residual only measures consistency at the inputs.

## Invert the missing signal

Consider two models that agree on the two planes. For each pair, the remaining interaction is an alternating square or a stack of two such squares. The square contributes the factor $(1-e^{2\pi i h})(1-e^{2\pi i k})$. At $(1/2,1/2,1/4)$ the first layer and second layer appear in the real and imaginary parts after removing a known phase. This gives a direct inverse with no large solve.

```python
from offpath.planes import PlanePlan

planes = PlanePlan(model.crystal, "8.193")
probe = planes.point
difference = fit.matrices(probe) - model.matrices(probe)
correction, unexplained = planes.fit(difference)
print(unexplained)
```

The example uses a round trip, so the input is near zero. In a calculation, subtract the reference matrix from a new matrix at `probe`. A significant unexplained norm rules out a correction confined to the declared support and invisible on both planes, up to input error. A small residual is necessary but insufficient for physical compatibility. The solver projects onto the larger reciprocal plane kernel. It does not impose space-group or global moment constraints. The geometry test rejects supports where the square argument fails. [Tests](../tests/test_planes.py) verify the norm identity, orthogonality and idempotence on nonzero data.

## Which conclusion changes with the assumptions?

The uniform $3^3$ grid has **ten** inequivalent points under swap and inversion. With only transpose reciprocity it leaves oxygen-image collisions, as in [note 01](locality.md). Add the glide and local rotation constraints and those collisions disappear. The sign reversal required by the glide is incompatible with the longitudinal tensor required by the two site moments. The uniform grid then works too. Four full matrices need not cost less than that grid in CPU time. The number of independent perturbations at each wavevector varies.

The precise claims are about a finite linear space. A polar long-range contribution or an omitted outer shell can invalidate that model even when the inversion is exact. See the [one-shell failure](locality.pdf) and [data provenance](../data/README.md).

## Relation to existing methods

| Prior work | Established contribution | Question addressed here |
| --- | --- | --- |
| [Hajdu and Tijdeman (2001)](https://doi.org/10.1515/crll.2001.037) | Zero line sums and switching components in discrete tomography | Which tensor-valued changes survive the space group and moments, and how should one measure them? |
| [Fu et al. (2019)](https://doi.org/10.1103/PhysRevB.100.014303) and [Bandi et al. (2023)](https://doi.org/10.1103/PhysRevB.107.174302) | Irreducible derivatives, symmetry and displacement efficiency | How many full matrices are necessary for a specified real-space support? |
| [Chen, Salzbrenner and Monserrat (2022)](https://doi.org/10.1103/PhysRevB.106.155102) | Nonuniform sampling for integration and interpolation | Can one point resolve every ambiguity after continuous plane data? |
| [Seko and Togo (2024)](https://doi.org/10.1103/PhysRevB.110.214302) and [Zhou et al.](https://doi.org/10.1103/PhysRevB.100.184309) | Symmetry projectors and sparse force fitting | What is identifiable without sparsity selection inside the cutoff? |
| [Lin, Poncé and Marzari (2022)](https://doi.org/10.1038/s41524-022-00920-6) | Physical invariance and equilibrium conditions | Which null directions survive those conditions and a fixed second moment? |

The proofs use familiar Fourier and linear-algebra tools. The specific results to check are the support-dependent dimensions, the global optimality over arbitrary triples and the sharp minimum-gain formula. No priority claim or independent validation of a material cutoff is implied.
