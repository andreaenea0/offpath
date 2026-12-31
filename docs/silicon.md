# Silicon, two direct checks of a symmetry reconstruction

[Minimum-volume result](diamond.md) · [Small-cell protocol](https://github.com/andreaenea0/offpath/blob/e548bd9f8c5ba22afed0b567f0bfefaae750c7c8/docs/silicon-protocol.md) · [32-atom protocol](https://github.com/andreaenea0/offpath/blob/03b9ccafc6e4122e0fd0ecb7978a82216dd9505b/docs/diamond-protocol.md) · [Direct comparison](https://github.com/andreaenea0/offpath/blob/cdee04a3f2de296f4eb7008523b844b930d43210/docs/diamond-protocol.md) · [Force records](../data/cp2k/matched) · [Analysis](../research/silicon.py)

There are two different error scales. A 32-atom CP2K calculation predicts an independently measured column in the **same electronic approximation** to about two parts in ten thousand. Comparing to **another electronic calculation** gives differences of several percent. Agreement in the first test is compatible with a substantial discrepancy in the second.

## A direct test at 16 absent points

At fixed primitive electronic sampling (32 points), displace the first Si along the unit [111] direction in 32 atoms. Fourier transform the central difference on the 16 commensurate points. Apply the symmetry inverse and then Hermitian projection. These two force evaluations are the only inputs to the prediction. Now displace the first Si along z in the full 64-atom cell. Compare all six components at each q against the measured column, **before** projecting the measurement.

![Silicon cell geometry, sampled layers and a comparison against measurements on the larger cell.](figures/diamond.png)

| Primitive q points | Relative column error | Zero local imaginary blocks | Error on local imaginary column only |
| --- | ---: | ---: | ---: |
| 16 in the small cell | 0.01732% | 2.457% | 0.00762% |
| 16 absent from it | **0.01619%** | **3.095%** | **0.01035%** |

The denominator is the norm of the raw measured entries concatenated across the indicated points. The deletion control changes only the imaginary part of the predicted first three entries. At the absent points the largest individual error is below 0.020%. Opposite points are complex conjugates. The 16 values do not constitute 16 independent tests. This holdout checks one column of each matrix. It has no adjustable scale or fit to the larger cell. Relative summed force derivatives are 1.88 × 10⁻⁵ (small cell) and 2.44 × 10⁻⁵ (large cell).

## A complete off-cell matrix

[Protocol fixed before the 108-point calculations](https://github.com/andreaenea0/offpath/blob/3207285c239ce98afc17e8d0f65477e4d47999d9/docs/diamond-protocol.md#a-test-of-the-factor-of-three)

The minimum-volume cell for the $3\times3\times3$ conventional target contains 72 atoms. One displacement pair in the direction $(\sqrt2,0,1)/\sqrt3$ supplies 36 Fourier columns. Symmetry gives a prediction at all 108 points. For a direct check choose $q=(1,2,1)/3$ in primitive coordinates. Its conventional label $(2,0,2)$ fails the cell's congruence, and only one sixth of the star is present.

A second instrument uses a six-atom cell commensurate with that point. All three Cartesian directions on both sublattices are displaced separately in both signs. The **12 control runs** give all six columns without invoking the symmetry inverse. They share the same 108 primitive electronic points with the predictor. No forces from these runs enter the prediction.

![Predicted real and imaginary parts, with absolute error against an independent six-atom calculation for all 36 complex entries.](figures/matrix.png)

**a,b** Predicted dynamical matrix in the periodic gauge. The two colour scales differ. **c** Magnitude of each complex difference from the raw matrix in thousandths of THz². The largest error occurs on the second site's yy entry. [Plot code](../research/matrix_figure.py)

The relative Frobenius error is **0.01143%** on all 36 entries and **0.00273%** on the two local imaginary blocks together. The latter have a combined measured norm of 11.354 THz². The direct matrix has a relative Hermiticity defect of 1.327 × 10⁻⁵. We project the direct measurement only for the spectral comparison.

| Frequencies (THz) | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Predicted | 4.35375 | 6.66255 | 10.19095 | 11.39268 | 13.97108 | 14.57630 |
| Direct | 4.35360 | 6.66230 | 10.19027 | 11.39218 | 13.97021 | 14.57553 |

We checked **one** of the 108 reconstructed matrices directly. The maximum absolute frequency discrepancy there is 0.00087 THz. This assesses transfer within the chosen CP2K settings. There was no 216-atom electronic calculation.

The 72-atom summed derivative defect is 1.383 × 10⁻⁵ and the column residual is 3.628 × 10⁻⁵. The six separate summed derivative defects, in units of 10⁻⁶ and xyz order, are (4.98, 5.02, 5.10) and (12.10, 8.31, 11.88). The initial description of the 72-atom cell exhausted memory before the first SCF iteration. Adding the first lattice row to the second reduced the FFT dimensions from 144 × 300 × 300 to 144 × 225 × 300 without changing the lattice, the electronic mesh or the 900 Ry cutoff. The 72-atom calculation uses three Broyden history vectors.

## Electronic sampling matters more than the inverse

These are separate pairs of 32-atom calculations at three primitive electronic densities. The phonon q points remain fixed. The reference is the [NIMS mp-149 file](https://mdr.nims.go.jp/concern/datasets/m039k924j), fitted with the traditional short-range Phonopy solver. Each matrix error uses all 32 points. The local error uses just the imaginary parts of the two same-site blocks. Here $q_a=(0,1,-1)/4$ and $W=(1,2,-1)/4$ in the archived primitive axes.

| Primitive k | Im D<sub>xz</sub> at qₐ | Im D<sub>xz</sub> at W | Middle W doublet (THz) | Error in D | Error in local imaginary part |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 3.84560 | 8.58705 | 10.69627 | 5.209% | 23.416% |
| 256 | 3.33248 | 7.79558 | 10.61616 | 2.697% | 9.652% |
| 864 | 3.24526 | 7.65967 | 10.61354 | 2.545% | 7.336% |
| NIMS | 3.03006 | 7.12527 | 10.48037 | — | — |

The first two columns are in THz². The change between the last two CP2K meshes is **0.190%** of the previous matrix norm and **2.156%** of the previous local imaginary norm. The doublet moves by only 0.00262 THz. These are measured increments. They give no bound on remaining electronic or basis error. The 864-point refinement was added after the two-mesh protocol. No agreement with experiment is claimed.

| Primitive k | Raw decoded Hermiticity defect | Column residual before / after projection | Force-sum defect |
| ---: | ---: | ---: | ---: |
| 32 | 8.39 × 10⁻⁶ | 7.272 / 7.280 × 10⁻⁵ | 1.88 × 10⁻⁵ |
| 256 | 4.49 × 10⁻⁶ | 7.564 / 7.566 × 10⁻⁵ | 1.95 × 10⁻⁵ |
| 864 | 4.21 × 10⁻⁶ | 7.584 / 7.586 × 10⁻⁵ | 1.96 × 10⁻⁵ |

The residual compares the decoded field applied to the input displacement with the measured column. A component compatible with all the symmetries can have zero residual while still being inaccurate.

## Can two real numbers encode the local imaginary blocks?

For the 32-point target, yes. Define the axial vector of the skew part of a site's imaginary block in the order $(zy,xz,yx)$. Under an orthogonal site operation $O$ the vector transforms as $\det(O)O b$. Time reversal changes its sign. Inversion exchanges the sites, so the two vectors are opposite at the same q.

The six orbits on this grid have sizes 1, 4, 6, 12, 3 and 6 for representatives 000, 002, 011, 013, 022 and 123 divided by four. Requiring all paths to a given point to yield the same axial vector gives real dimensions 0, 0, 0, 1, 0 and 1. In [the integer check](../research/silicon.py) these are ranks of matrices with three columns, evaluated by minors. At $q_a$ the vector is $(0,b,b)$ and at W it is $(0,c,0)$. Thus **two entries** determine the entire local field, despite the best single fixed axis missing $\sqrt{2/3}$ of its norm. The latter follows because the full cubic Gram matrix is isotropic. The signal is 2.863% of the NIMS same-site norm.

The following independent eight-atom z pairs implement the original [small-cell test](silicon-protocol.md). The last column compares the field reconstructed from just the two entries to NIMS. The amplitudes differ from the 32-atom estimates by less than 0.00059 THz² at matched sampling.

| Primitive k | b | c | Re D<sub>zz</sub> at W | W frequency (THz) | Local field error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 3.845009 | 8.587251 | 122.974921 | 10.695217 | 23.408% |
| 256 | 3.332244 | 7.795639 | 120.475837 | 10.615093 | 9.649% |
| NIMS | 3.030055 | 7.125271 | 116.963526 | 10.480375 | — |

At 32 k points a reverse x pair gives $-\mathrm{Im}\,D_{zx}=8.587323$ and $\mathrm{Re}\,D_{xx}=122.974182$ THz². The relative eigenvector residual for the circular combination below is 5.11 × 10⁻⁶, including 2.20 × 10⁻⁶ on the partner site. Force-sum defects at 32 points are 3.78 × 10⁻⁶ (W, z), 4.39 × 10⁻⁷ (W, x) and 3.08 × 10⁻⁵ (qₐ, z). At 256 they are 3.74 × 10⁻⁶ and 3.12 × 10⁻⁵ for W and qₐ along z.

## Why this W frequency?

Use the first Si as origin. The operation $(x,y,z)\mapsto(z,-y,-x)$ fixes W modulo a reciprocal vector and translates the second site by minus the first primitive vector. Its periodic-gauge matrix is $\operatorname{diag}(O,iO)$. The eigenvalue $i$ is simple, with eigenvector $(\hat x+i\hat z)/\sqrt2$ on the first site only. Since the dynamical matrix commutes with this operator, the squared frequency is $\mathrm{Re}\,D_{zz}-\mathrm{Im}\,D_{xz}$. Inversion times time reversal supplies the partner. These modes form the middle doublet in the reference spectrum. The ordering is a property of the calculation.

For a degenerate multiplet use its orthogonal projector $P$. The local circular weights are twice the axial vector of $\mathrm{Im}\,P_{ii}$. They are unchanged by arbitrary unitary mixing within the multiplet. The [trace helper](../src/offpath/axial.py) takes an orthonormal frame.

| W doublet in NIMS (THz) | Site A, y | Site B, y |
| ---: | ---: | ---: |
| 5.85130 | +0.43442 | −0.43442 |
| 10.48037 | −1.00000 | +1.00000 |
| 13.89617 | +0.56558 | −0.56558 |

The traces sum to zero. Weighting them by squared frequency gives twice the axial vector of the local imaginary dynamical matrix by the spectral theorem. The result is a subspace diagnostic. An arbitrary eigenvector returned by a solver need not be sublattice polarised. [Precedents](prior-art.md#physical-interpretation)

## Reproduce

From the repository root with the Phonopy extra installed, run

```sh
python research/diamond.py
python research/matched.py
python research/silicon.py --export out/si
python research/diamond_figure.py
python research/matrix_figure.py
python research/diamond_note.py
```

The first command checks the integer obstructions and direction sums, then uses the original Phonix FC2 files of carbon mp-66 and two variants of Si mp-149. After selecting only one column from the reduced cell the three full matrix round trips have relative errors below 4 × 10⁻¹⁶. That checks the mathematics on archived data. No additional carbon forces were calculated. Plotting needs Matplotlib and the report also needs ReportLab. The export directory must be new.

To run new forces, install CP2K 2025.1 with the accompanying `BASIS_MOLOPT` and `GTH_POTENTIALS`. Set `CP2K_DATA_DIR` to its data directory. With a fresh folder, the following command writes inputs and runs the first paired comparison. Omit `--run cp2k.psmp` to inspect the decks only.

```sh
python research/matched.py --inputs out/test32 --run cp2k.psmp --cases diamond full
```

Use `diamond256 diamond864` for refinement, `siw sia siw256 sia256` for the separate probes and `third checka checkb` for the 108-point test. All calculations use PBE, GPW, periodic boundaries, Si q4 GTH-PBE, DZVP-MOLOPT-SR-GTH-q4, SCF tolerance 10⁻⁸, cutoff 900 Ry, relative cutoff 40 Ry and ±0.010 Å at fixed geometry (5.43457256 Å, 28.0855 u). Each sequence runs in its own directory, reusing the last wavefunction when available. No acoustic correction is applied. The force-sum defect is the norm of the sum of force derivatives divided by the norm of the full column before Fourier transformation. Each transcript records input digest, electronic mesh, SCF history, energy, end marker and atomic force components. New runs can differ in the last digits.
