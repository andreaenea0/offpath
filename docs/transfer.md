# From CdGeO₃ to seven primitive lattices

The [one-point inverse](four.md) depends on the geometry of the allowed translations. A more general question is how many **additional full matrices** are needed when the matrices on $h=0$ and $k=0$ are already fixed.

Here we change the assumptions deliberately. Take **8 Å** on each of the seven archived primitive geometries and impose **only reality and transpose reciprocity**. We use neither a space group nor moments. The same ordered list of eleven points attains the exact lower bound on every example. Read only the first $m$ entries for a row requiring $m$ new matrices.

| Lattice | ID | Real dimension after both planes | After adding $(2,2,1)/4$ | Minimum $m$ |
| --- | ---: | ---: | ---: | ---: |
| CdGeO₃ | 2951 | 1,440 | 0 | 1 |
| CsAuSe₃ | 567913 | 180 | 30 | 1 |
| BiSbO₄ | 23018 | 792 | 180 | 2 |
| Ga₂O₃ | 886 | 702 | 408 | 2 |
| LiAlSi₂O₆ | 6340 | 3,024 | 144 | 2 |
| SrTiO₃ | 5229 | 1,476 | 1,251 | 8 |
| Si | 149 | 333 | 297 | 11 |

Notice the reversal for Si and LiAlSi₂O₆. Silicon has fewer unknowns, yet needs more points. Each matrix observes different pairs in parallel. The hardest single pair, including its parity under translation reversal, sets a lower limit. Also, the quarter-layer point that works for CdGeO₃ misses 30 dimensions for CsAuSe₃, where a different single measurement succeeds.

## Reproduce or substitute a new structure

```sh
python -m pip install -c research/constraints.txt -e ".[phonopy,proof]"
python research/transfer.py
```

```python
from offpath import from_phonopy, load_phonopy
from offpath.sampling import SamplingPlan

crystal = from_phonopy(load_phonopy("data/examples/149.yaml.xz")).crystal
probes = [
    (1, 3, 2, 6), (3, 2, 3, 6), (1, 1, 0, 4), (1, -2, 1, 6),
    (1, -1, 1, 6), (1, 2, -1, 6), (1, 2, 3, 6), (1, -1, -1, 4),
    (2, 2, 3, 6), (2, -2, 3, 6), (3, 3, 2, 6),
]
print(SamplingPlan(crystal, "8", probes).after_planes())
```

Each tuple gives three numerators and a common denominator in the supplied primitive basis. The list was selected numerically on the same seven examples. [The verifier](../research/transfer.py) proves the ranks for this list and these structures independently of how the points were chosen. This is an in-sample existence result. The sample does not estimate performance on other structures.

## Exact rank and minimality

For one ordered pair and one real tensor entry, index the coefficients by the finite set of cell translations. Build a bipartite graph. An edge $(x,y,z)$ connects the left vertex $(y,z)$ to the right vertex $(x,z)$. Plane data fix each vertex sum. After negating one side the constraint matrix $P$ is an oriented incidence matrix, so the scalar nullity equals the number of independent cycles.

Let $V$ stack the real and imaginary parts of the Fourier rows of the new measurements. The intersection of the two kernels is exactly the kernel of

$$
G=P^\mathsf{T}P+2V^\mathsf{T}V .
$$

Every entry is integral for the supported denominators. Let $d$ be the nullity. For distinct sites, the reverse pair is fixed by transposition. The unordered pair contributes $9d$ dimensions. A new measurement removes at most two scalar directions, so at least $\lceil d/2\rceil$ additional points are necessary.

For self pairs, let $J$ reverse $R$ to $-R$. The even part has dimension $e=\mathrm{nullity}(G+I-J)$ because both summands are positive semidefinite. The odd part has dimension $o=d-e$. Symmetric tensors carry the even part, skew tensors the odd part. The contribution is $6e+3o$. A measurement supplies at most one row in each parity, requiring at least $\max(e,o)$ more points.

Take the largest pair lower bound. If a sequence of that length has zero residual dimension, minimality follows against arbitrary wavevectors, including irrational coordinates. On other inputs a positive residual reports missing information and the lower bound may be loose. Conditioning, symmetry reduction, range error and the actual cost of probing a wavevector require separate checks.
