# Identifying finite-range force constants

[Five-page technical note](locality.pdf) · [LaTeX source](../research/locality.tex) · [Sampling code](../src/offpath/sampling.py) · [Results](../data/tomography.json) · [Robustness certificates](../data/compact.json)

**Follow-up** — [Technical note 02](four.md) imposes crystal symmetry and moment constraints. In that smaller class four matrices suffice, and the 3³ mesh ambiguity disappears.

A sampling plan can be checked **before** calculating forces. Supply a primitive structure, an interaction cutoff in Å and reciprocal points. OffPath enumerates every allowed image of each atom pair and checks whether those images have linearly independent phase signatures.

## Reproduce the two cases

From a clean checkout of the research version on `main`, with Python 3.12 and no ambient Phonopy inputs, run

```sh
python -m pip install -c research/constraints.txt -e ".[phonopy,proof]"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
python research/tomography.py
python research/replay.py
python research/compact.py
```

The first command after setting the thread counts checks the observation matrices by integer arithmetic, reconstructs the short-range models using six direct Phonopy evaluations each and tests them on 128 other points. The next command verifies the original path and minimum-index results. The last verifies both sides of the robustness brackets using 110-bit ball arithmetic. These steps run in CI. The source YAML files and precomputed Fourier coefficients are [tracked with provenance](../data/README.md).

## Use the sampling plan

```python
from offpath import from_phonopy, load_phonopy
from offpath.sampling import SamplingPlan

model = from_phonopy(load_phonopy("data/examples/2951.yaml.xz"))
probes = [
    (0, 0, 0, 1),
    (0, 1, 1, 3),
    (1, 0, -1, 3),
    (1, 1, -1, 3),
    (1, -1, 0, 3),
    (1, -1, 1, 4),
]
plan = SamplingPlan(model.crystal, "8.193", probes)
print(plan.report(bounds=("0.38", "13.6")))
observations = model.matrices(plan.points)
recovered, residual = plan.fit(observations)
print(residual)
```

Each tuple is an integer numerator followed by a common denominator. The exact Gram implementation accepts 1, 2, 3, 4 and 6. The crystal needs fractional basis sites in $[0,1)$, mass and species order consistent with the observations, and Cartesian lattice vectors in rows. For an independent design study pass an `offpath.Crystal` directly. No fitted coefficients are used by `report`.

Replace `observations` with an array of shape $(N_q,3N,3N)$ in the [periodic gauge](method.md#the-input-defines-the-problem). Use mass-weighted Hermitian matrices in THz². The function [phonopy_matrices](../research/tomography.py) illustrates the basis-phase conversion. Results depend on the exact primitive basis. A coordinate change requires a corresponding change to the probes.

`deficient_pairs` lists zero-based ordered triples `[site_i, site_j, nullity]` per scalar Cartesian entry. The optional bounds refer to the unnormalized Gram matrix. `fit` solves the real least-squares problem, enforces transpose reciprocity and returns the largest absolute training residual in THz². It rejects a rank-deficient fit. Hold back independent matrices to test the assumed cutoff. The code does not impose space-group, acoustic, electrostatic or rotational constraints on the fit.

## Why these points?

We explored low-order rational designs on two selected geometries. The same combination of Γ, four thirds and a quarter worked for both. It has a certified worst-case condition number below six. We did not optimize a cost model for electronic-structure calculations. A point count measures information, not runtime.

For each ordered pair with image set $T$, stack the real and imaginary parts of $V_{qR}=e^{2\pi i q\cdot R}$ into $B$. Each row of $2B^\mathsf{T}B$ is a sum of twice-cosines, all integers for these denominators. Every nonempty pair passes $0.38 I < B^\mathsf{T} B < 13.6 I$ by exact leading principal minors. One self pair alone contains six independent even scalar amplitudes including the origin. Setting all other blocks to zero shows why no five full matrices suffice for this class.

| Geometry | Allowed ordered image blocks | Deficient ordered pairs on 3³ | First failure of six points (Å) |
| --- | ---: | ---: | ---: |
| LiAlSi₂O₆ | 3,192 | 0 | (7.66295, 7.66296] |
| CdGeO₃ | 3,512 | 4 | (8.24272, 8.24273] |

The radii 7.087 and 8.193 Å include the original models' last nonzero shells. They are hypotheses for this calculation. They have no status as measured cutoffs. The mesh counterexample uses oxygen sites 4 and 7 of the second structure. Translations $(0,0,-1)$ and $(0,0,2)$ at 8.1643 Å have identical phases on the uniform grid. Opposite block changes there, with transpose partners, are invisible on that grid. The explicit test is synthetic. The six-point result is a statement about every allowed set of coefficients, irrespective of how those coefficients were fitted.

## How large a change matters?

Here we impose different information. Hold fixed the matrices of the fitted source grid and the entire ideal path. Require the perturbation to obey the input C2/c site symmetries, satisfy transpose reciprocity and stay inside the distance cutoff. A scalar null vector survives for each self pair. All distinct-site entries are determined. Writing $(x,y,z)=2\pi q$ and $[b]_\times v=b\times v$, every allowed difference has blocks

$$
\Delta D_{jj}=2i g(q)[b_j]_\times,\qquad
g=\sin x+\sin y+2\sin z-\sin(x+z)-\sin(y+z).
$$

This odd stencil preserves real-space moments through second order. The full Hessian is symmetric in real space although individual opposite-image blocks may be skew. Fixing equal weights for all shortest images by assumption would remove this freedom. The maximum $|g|=3\sqrt3$ is attained at $(1,1,1)/3$. This single probe solves the residual problem only if the prescribed path constraints hold. Curves computed by interpolating the source cell are dependent data.

At a threshold of 0.5 THz define the budget as the largest ratio of perturbation to original Frobenius norm across changed $3\times3$ blocks. All changes lie on originally nonzero blocks.

| Archived model | Minimum index | No decrease through | Constructive decrease by |
| --- | ---: | ---: | ---: |
| LiAlSi₂O₆ | 7 → 6 | 5.515829% | 5.515830% |
| CdGeO₃ | 8 → 7 | 42.851082% | 42.851083% |

The lower end excludes every smaller supercell for every admissible perturbation in the budget. The upper end gives one admissible perturbation, stored as rational vectors. The two ends use different checks, a uniform matrix inequality and a negative Rayleigh quotient. This measures a worst-case margin in a specified model space. It gives no probability or estimate of density-functional error.

The [earlier construction](aliasing.md) increases the index using a longer-range positive perturbation with a different norm. The two bounds answer different questions.

## What is established already?

The role of image partitioning is discussed by [Lee, Hsu and Hsueh](https://doi.org/10.1088/1361-648X/abc358). Nondiagonal cells for economical rational wavevectors are treated by [Lloyd-Williams and Monserrat](https://doi.org/10.1103/PhysRevB.92.184301). [Chen et al.](https://doi.org/10.1103/PhysRevB.106.155102) develop nonuniform Farey grids for integration and interpolation. For physical invariance conditions see [Lin, Poncé and Marzari](https://doi.org/10.1038/s41524-022-00920-6).

The specific claims here concern rank, conditioning and robust margins under the stated constraints. No priority claim is made. The numerical oracle uses the same published force data. Independent calculations with matched electronic settings, electrostatics and primitive gauge are still required to test the physical range hypothesis.
