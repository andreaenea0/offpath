# Which supercells can see an odd force response?

[Replication on raw force constants](replication.md#results)

[Technical note 03](parity.pdf) · [Test on new forces](prediction.md#results) · [Source data](https://huggingface.co/datasets/phonix-db/phonix-full/tree/a2a9dfc422a088003b05a9dfd45396d0b233a872) · [17,364 cell records](../data/phonix/cells.csv.gz) · [4,721 alternative cells](../data/phonix/designs.csv.gz) · [Design code](../src/offpath/design.py) · [Provenance](../data/README.md#phonix)

A larger displacement set cannot recover a difference between two forces if the periodic boundary conditions put both forces on the same atom. For **8,912 of 17,364** verifiable Phonix records, this happens for *every* pair of opposite images of a given basis atom. It affects an entire class of harmonic responses even at infinite force precision.

The count concerns the information in one periodic supercell. It gives no error rate for phonon frequencies or conductivities. The physical response can be zero, negligible or constrained by symmetry. A potential fitted to other cells can carry extra information.

![Cumulative change in image distance after redesign. On the CdGeO3 lattice, two cells of the same size and separation can have opposite sensitivity to one stencil.](figures/design.png)

**a** Among the affected calculations with index four or eight, keep the same number of atoms and require at least one distinct pair of opposite wavevectors. Optimising the shortest periodic translation gives a median gain of 16.4%. The empirical cumulative curve is cropped at +74% for readability. **b** A separate calculation on the [NIMS CdGeO₃ geometry](https://mdr.nims.go.jp/concern/datasets/8336h5937) compares all index-four sublattices. Marker area counts coincident designs. Overlapping classes at zero are offset vertically. The arrow shows the move from the original grid to a cell containing $q_4$. The signal here is the [path stencil](locality.md#how-large-a-change-matters), distinct from the 469-dimensional plane problem. [Plot code](../research/design_figure.py)

## Choose a cell before calculating forces

With the primitive lattice vectors in rows of $A$, supercell vectors are $SA$. The package needs only NumPy for this step.

```python
from offpath.design import design_cell, nested_cell

A = [[5.104875234345545, -4.84834915615177, 0],
     [5.104875234345545,  4.84834915615177, 0],
     [-1.13014825895578,  0, 5.279811232493833]]
S = [[1, 1, 0], [-1, 1, 0], [0, 0, 2]]
q4 = ((2, 2, 1), 4)

print(design_cell(A, S))                  # any distinct opposite pair
print(design_cell(A, S, require=q4))      # specify the measurement
print(nested_cell(S, *q4))                # retain all previous measurements
```

For the relaxed **Phonix** structure of mp-2951 the choices are

| Objective | Atoms | Shortest translation (Å) | Original q points retained | Distinct opposite pairs |
| --- | ---: | ---: | ---: | ---: |
| Published supercell | 80 | 9.6967 | 4 | 0 |
| Maximum separation with an opposite pair | 80 | 10.2098 | 2 | 1 |
| Require $(2,2,1)/4$ | 80 | 9.6967 | 2 | 1 |
| Keep the full grid and add $(2,2,1)/4$ | 160 | 9.6967 | 4 | 2 |

The first redesign samples $\pm(1,-1,2)/4$. Both give zero for the function $g$ in the [prediction](prediction.md). The second samples $\pm(2,2,1)/4$, where $|g|=4$, the largest value for any index-four cell. This is why the choice of observable matters even after a cell has passed the parity check. The NIMS structure has slightly different distances. It is the one used for the CP2K measurements.

To try the same design with the archived NIMS input, run

```sh
offpath data/examples/2951.yaml.xz --short-range --design-cell --include-q 2 2 1 4
```

Remove `--include-q 2 2 1 4` for the unconstrained search over cells with an opposite pair. `design.matrix` uses the row convention. Transpose it for software that uses column transforms. The output is a Hermite basis. A unimodular basis reduction can make it more convenient for electronic calculations.

## A parity test

For real harmonic force constants, $C_{ii}(-R)=C_{ii}(R)^\mathsf{T}$. In the same-site block of $D(q)$ an opposite pair contributes, up to mass normalisation,

$$
(C+C^\mathsf{T})\cos(2\pi q\cdot R)
+i(C-C^\mathsf{T})\sin(2\pi q\cdot R).
$$

The sampled subgroup is $Q=S^{-1}\mathbb Z^3/\mathbb Z^3$, with $n=|\det S|$ points. At $q=-q$ modulo reciprocal vectors every sine vanishes. All points have this property precisely when $2S^{-1}$ is integral. Equivalently, the translation lattice contains $2\mathbb Z^3$. Every image is then identified with its negative. This condition is basis independent.

Count the self-inverse points independently by testing $Sv=0\bmod 2$ for the eight binary triples $v$. Each solution corresponds to $q=v/2$. If there are $f$ solutions, there are $(n-f)/2$ distinct opposite pairs. Equality $f=n$ is possible only at indices 1, 2, 4 and 8. At index eight, $2I$ is blind while $\mathrm{diag}(1,1,8)$ has three distinct pairs. A dense transport grid evaluated by Fourier interpolation adds no independent periodic force measurements.

### Can a crystal actually have such a term?

Inversion **about the site** forbids it. Inversion exchanging two sites need not. If every site were an inversion centre, composing two such inversions would make twice every site difference a lattice translation. Among the 8,912 affected records, **8,904** have at least one component of $2(p_i-p_0)$ differing from an integer by at least $10^{-4}$ in reported primitive coordinates. This is a sufficient geometric screen under exact primitive periodicity. Rounded coordinates and missed translations can invalidate that interpretation. The other eight rows are inconclusive under this test.

For a site without inversion there is a constructive ambiguity if interactions may extend to arbitrary finite range. Choose an integer vector $t$ outside the finitely many proper subspaces $Wt=\pm t$ for nonidentity elements of its site point group. For a nonzero skew Cartesian matrix $B$, set the same-site coefficients at $t,-t,2t,-2t$ to $B,-B,-B/2,B/2$. Their zeroth, first and second moments vanish. The Fourier change is

$$
i\left(2\sin x-\sin 2x\right)B,\qquad x=2\pi q\cdot t.
$$

It obeys reciprocity and vanishes on an all-self-inverse grid. Sum over the site stabiliser, rotating the tensor along with the vector. The choice of $t$ prevents cancellation on its original support. Extend to the other sites in the orbit by space-group covariance. Translational shifts cancel between the two identical site labels. This preserves the local translational and rotational sum rules and the global second moment. Disjoint longer orbits give independent examples. This argument assumes no fixed cutoff. It does not assert energetic stability or a particular electronic energy functional.

## How often can shape help?

The data are the [Phonix v2026.03.28 archive](https://huggingface.co/datasets/phonix-db/phonix-full) of [Ohnishi et al.](https://doi.org/10.1038/s41524-026-02033-w). We use the transformation matrices, primitive structures and atom counts. The later Born-charge revision is outside this snapshot. No Born charges are used here.

| Primitive cells | All records | All q self-inverse | Longer | Equal | Shorter |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,130 | 1,130 | — | — | — |
| 2 | 3,061 | 3,061 | — | — | — |
| 4 | 5,052 | 3,738 | 2,480 | 1,001 | 257 |
| 8 | 2,676 | 983 | 859 | 119 | 5 |
| Other | 5,445 | 0 | — | — | — |
| **Total** | **17,364** | **8,912** | **3,339** | **1,120** | **262** |

The last three columns partition only the 4,721 affected rows allowing redesign at the same index. **4,459 of 4,721** have no loss in separation. The comparison uses the input binary64 values as exact numbers. At a tolerance of 0.0001 Å the corresponding counts are 3,333 longer, 1,126 tied and 262 shorter. The strict last-digit distinction has no physical significance.

There are 13,583 distinct raw `mp_id` strings. Nine include the calculation suffix `-2`. Grouping by numeric Materials Project ID gives 13,574 IDs, including 6,812 with only all-self-inverse records. No ID has both statuses in this snapshot. Repeated inputs are retained as calculations, so the percentages describe this archive, with no sampling inference about materials at large. Of 17,368 input rows, `mp-12240-2`, `mp-12532-2`, `mp-12954-2` and `mp-13002` lack required metadata. Each remaining record passes the integer matrix and atom-count checks. For column transforms $P,M$ from conventional to primitive and supercell bases, respectively, we use $S=(P^{-1}M)^\mathsf{T}$.

### Search and certificate

For indices three through eight, enumerate every upper triangular row Hermite normal form. At index four there are 35 distinct sublattices and 28 have an opposite pair. At index eight there are 155 and 154 respectively. For each candidate maximise

$$
d(S)=\min_{0\ne t\in\mathbb Z^3 S}\|tA\|_2.
$$

The implementation multiplies every input coordinate by the same power of two, converting the problem to an integer Gram matrix $G$. Within squared radius $L$ every candidate vector satisfies $t_i^2\le L(G^{-1})_{ii}$ by Cauchy–Schwarz. Enumerate that box, discard vectors outside the ball, sort squared lengths and mark each lattice at its first hit. Double $L$ until all lattices have a hit. Membership depends only on residues modulo the index. The test suite compares the result for all 382 sublattices on a skew metric against direct enumeration with a separate membership test.

Maximising the minimum image distance is an established objective, for instance in [doped](https://doped.readthedocs.io/en/stable/doped.utils.html). Here we additionally require a non-self-inverse pair or a particular rational measurement. Ties favour more distinct pairs, then the first Hermite form. No point-group, stress, aspect-ratio or electronic cost constraint is imposed. A less symmetric cell may need more independent displacements. The shortest translation measures periodic separation alone. Replacing a grid can discard measurements and affect other errors.

If every source point must survive, the smallest admissible translation lattice by index is obtained by restricting $tS$ to $tSm=0\bmod N$ for the requested $m/N$. The index multiplier is $N/\gcd(N,(Sm)_1,(Sm)_2,(Sm)_3)$. This is the order of the added character on the original translation lattice. Any cell retaining the old grid and adding the new point must satisfy those same congruences. See also [Lloyd-Williams and Monserrat](https://doi.org/10.1103/PhysRevB.92.184301) on non-diagonal cells.

## A check beyond metadata

For mp-2951, the [original ALAMODE XML](../data/phonix/mp-2951.xml.gz) independently supplies the 80-atom lattice and all four translation maps. The basis agrees with $SA$ to within $10^{-8}$ Å. Each doubled fractional translation is integral. After summing all periodic images of the 15,768 harmonic entries, the 80 same-site blocks have maximum entry magnitude 0.70424 and maximum absolute transpose residual $1.39\times10^{-17}$ in the file's units. The script applies no symmetrisation. This verifies the periodised blocks for one structure. It gives no independent measurement at the off-grid probe, and no claim about how a particular interpolator distributes the images.

```sh
python research/phonix.py
python research/phonix_cell.py
```

Both checks run offline. To rebuild the table from all 477 original Parquet files, install `pyarrow` and run `python research/phonix.py --cache out/phonix --download`. Every shard is checked against its SHA-256. Add `--write` only to regenerate the derived records. Run `python research/design_figure.py` with Matplotlib and Phonopy to rebuild the figure.
