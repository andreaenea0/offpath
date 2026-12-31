# Carbon force constants and test points

[Result and assumptions](../../docs/isotopes.md) · [Reader](../../research/dfpt.py) · [Analysis](../../research/carbon.py) · [Prediction fixed before the direct tests](https://github.com/andreaenea0/offpath/blob/4a39a8b046eabfa76c3fe8ce0395dab5b52cfa65/docs/carbon-prediction.md)

## Offline replay

From the repository root, use Python 3.12. The short run proves two representative nodes for each raw and translation-corrected field. Add `--stars` to certify every reported raw node, or `--boxes` to print root enclosures. No electronic-structure program is needed for the replay.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
python -m pip install -c research/constraints.txt -e ".[phonopy,proof,dev]"
python research/carbon.py --stars --boxes
python research/isotope_figure.py
python research/dfpt.py --unpack out/carbon
```

Every compressed JSON contains input decks, selected output lines and all original `.dyn` text files for that job. The excerpts include the calculation version, convergence messages, frequencies where printed and completion markers. They omit the full iterative output. Only inputs and pseudo files are needed to repeat a job. Leave the unpacked originals intact for comparison.

## Comparing displacement laws

[Two-order records](two-orders.csv) · [Assumptions and proof](../../docs/two-orders.md) · [Verifier](../../research/two_orders.py)

Run `python research/two_orders.py` to reproduce eight cases and check the opposite-order construction. Add `--csv data/carbon/two-orders.csv` to regenerate the table. The two 432-site fields enter the [prospective comparison](https://github.com/andreaenea0/offpath/blob/4c121efde94dd5561222491347d91e1faaa53c29/docs/two-orders-protocol.md). The 1,024-site fields are reused from the earlier test below.

`var_A` and `var_B` are conditional inverse-mass-weighted phase variances in rad². `re1`, `im1` and the higher orders are components of normalized ionic coefficients along [111]. `re4` is the harmonic reference at 444. The four pairs of endpoints are dimensionless light-fraction differences under a single order, two orders with Gaussian mixtures, and two or three orders with symmetric motion. The coefficient error budget here is `1e-5`.

## Thermal isotope-order test

[Recoil data](recoil.csv) · [Derivation, protocol and limitations](../../docs/recoil.md) · [Forward calculation](../../research/recoil_carbon.py)

The 16 rows come from **static** quantum harmonic covariances of the 1,024-site exchange pattern with `gp8` and Phonix `mp-66`. The signed spectral test in a separate anharmonic dimer does not enter these rows. Rules 2 and 3 were specified [before the calculation](https://github.com/andreaenea0/offpath/blob/dba7ed8ae9eea53a3ce0af7c4bf29e2a6a02b4cb/docs/recoil-protocol.md). The labels `compact` and `local` denote subsequent 93-pair and 56-pair constructions.

`U_A2` is the mean trace of the site covariance divided by three, in Å². `center`, `lower` and `upper` are light-fraction differences, dimensionless. `witness` and `tail` are the intrinsic radius and the excursion allowance in inverse-mass contrast units. `cost` multiplies the absolute complex error per nonconstant coefficient. Add `witness + tail + cost * 1e-6`, then divide by the 50:50 isotope gain to obtain the interval half-width.

```sh
python research/recoil_carbon.py --full
python research/recoil_carbon.py --full --csv data/carbon/recoil.csv
python research/recoil_figure.py
```

The first command checks the stored rows. The second regenerates them. Running without `--full` uses a smaller repeat for a quick check.

## Original Weyl and polarization calculations

All new results are [Quantum ESPRESSO](https://doi.org/10.1088/0953-8984/21/39/395502) 6.7MaX calculations for OffPath. A single carbon species with a nominal mass of 12 is used in `pw.x` and `ph.x`. The force-constant matrices precede mass weighting. We apply the [NIST masses](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=6) offline. There is no chemical substitution, relaxation of individual sites, non-analytic polar term or fitted interaction. Exploratory carbon CP2K jobs did not produce a validated pair of opposite displacements, so no CP2K force enters this analysis.

| Directories | Approximation | $a$ (Å) | Electronic grid | Ry, wave / density | Phonon sampling | SCF pressure (kbar) |
| --- | --- | ---: | --- | --- | --- | ---: |
| `pbe_10`, `lda_10` | PBE, LDA | 3.5763241, 3.5189800 | 10³ | 80 / 320 | stress checks | −0.00, −0.01 |
| `gp`, `gp8` | PBE | 3.576324 | 4³ | 55 / 220 | 6³, 8³ | +3.75 |
| `gl` | LDA | 3.518980 | 4³ | 50 / 200 | 6³ | −29.36 |
| `gp6` | PBE | 3.576324 | 6³ | 65 / 260 | 6³ | +3.33 |
| `q4` | LDA, expanded | 3.55668874 | 4³ | 50 / 200 | 22 direct | −169.02 |
| `f6`, `fx fy fz`, `gx gy gz`, `hw hx hy hz` | PBE | 3.576324 | 6³ | 65 / 260 | 23 direct | +3.33 |
| `tp`, `tl` | PBE, LDA | 3.576324, 3.518980 | 8³ | 80 / 320 | one direct each | +0.02, +0.02 |

Electronic meshes are unshifted. All electronic and response thresholds are $10^{-12}$ in the corresponding QE input conventions. The two lattice constants were chosen from hydrostatic stress calculations at the finer electronic settings. Residual pressures at coarser settings are shown explicitly. The stretched LDA case uses the Phonix lattice constant and serves only as a stress test.

The original 47 direct requests include pilot points, five centres, 30 octahedron vertices and the two prospective checks. The adaptive centres are exploratory. We followed small gaps in the $x=0$ plane with local estimates from the Phonix and QE interpolants and differences to pilot matrices, then tested the surroundings by direct DFPT. Only `tp` and `tl` were held out for the separately specified fourth-mode prediction. Different direct requests can be symmetry related. The vertices are not independent statistical observations.

## Matrix conventions

The primitive vectors are $(0,1,1),(1,0,1),(1,1,0)$ in units of $a/2$. Sites A and B have conventional positions 0 and $(1,1,1)/4$. With the primitive integer row matrix $P$ above, conventional coordinates $t$ in $2\pi/a$ map to primitive reciprocal fractions $q=tP/2$. We use the sign in the archived matrices and reconstruct $D(q)=\sum_R C_R\exp(2\pi i q\cdot R)$. Conjugating every input would reverse the quoted signs at fixed coordinates.

* Multiply the printed blocks by $(13.605693/0.529177210903^2)\,15.6333023^2/12$ for THz² at mass 12. For the direct points used in the tests the equal-mass spectra are compared to QE's printed frequencies to 0.00002 THz.
* The four regular grids include symmetry-generated matrices from each irreducible star. Reject missing or duplicate points. Fourier transform and split every pair block equally among its nearest Cartesian periodic images. For grid size $n$ and site indices 0 and 1 we minimise $\|2(R+nk)P+j-i\|^2$, adding the scalar to each component. The search uses $k_i=-2,\ldots,2$. Rounding the shifted primitive components separately gives a candidate of norm at most $\sqrt{3}n$ in units of $a/2$ since the largest singular value of $P$ is 2. A shift outside the box has at least one primitive component exceeding that bound for $n=6,8$, and the smallest singular value is 1.
* Check the exact grid replay to $10^{-9}$ THz² before rounding the real coefficients to $10^{-8}$ THz². The interval proof takes the resulting mass-weighted floating-point coefficients as exact. The onsite control subtracts one third of the trace of the equal-mass translational residual from every onsite diagonal entry.
* The fifth field starts from [Phonix mp-66](../phonix/mp-66.xml.gz), a 64-atom calculation at 3.55668874 Å. We use the original ALAMODE atom map and all harmonic blocks, reconstruct the 32-point target and apply Phonopy's shortest-vector convention. [Phonix Group, v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full/tree/a2a9dfc422a088003b05a9dfd45396d0b233a872) · [Ohnishi et al.](https://doi.org/10.1038/s41524-026-02033-w) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The isotope ordering and derived predictions are ours.

## Folded isotope spectra

The [eight-atom prediction](https://github.com/andreaenea0/offpath/blob/5f523899bd577e31a9f00dde4453633bdfa43de3/docs/texture-prediction.md) uses four points in this order, in conventional fractions of $2\pi/a$.

| Wavevector | Coordinates | NC | PAW | PAW repeat |
| --- | --- | --- | --- | --- |
| $q_\ast$ | (0, 0.5, 0.9375) | `tp` | `pai` | `pci` |
| $q_\ast-Y$ | (0, −0.5, 0.9375) | `ncj` | `paj` | `pcj` |
| $q_\ast-Z$ | (0, 0.5, −0.0625) | `nck` | `pak` | `pck` |
| $q_\ast-Y-Z$ | (0, −0.5, −0.0625) | `ncl` | `pal` | `pcl` |

All three calculations use PBE at 3.576324 Å. NC reuses `tp` with three new responses at the same settings. The PAW series uses `C.pbe-n-kjpaw_psl.0.1.UPF` from the same Debian package, 55/440 Ry, unshifted $6^3$ electronic sampling and residual pressure −21.52 kbar. The PAW comparison thus changes more than one variable. It is not a one-parameter convergence study. The original ground-state solver reported five intermediate Davidson eigenvalue warnings during iteration 34 and achieved convergence at iteration 43. The archives retain the warnings. For the repeat we changed the electronic diagonalisation to `cg`, with convergence in 33 iterations. Every response reported convergence. See [Blöchl](https://doi.org/10.1103/PhysRevB.50.17953) and [Dal Corso](https://doi.org/10.1016/j.commatsci.2014.07.043) for PAW and the pseudopotential library.

The four-sector character table is the unnormalised real Hadamard matrix of the two order-two modulations. The observed sector comes first. The replay performs a unitary Fourier change of basis to the four chemical cells, applies the real-space isotope masses, diagonalises the 24-dimensional matrix and projects back onto the observed sector. The [full derivation](../../docs/isotope-order.md) gives separate checks on the spectral integrals.

```sh
python research/carbon_check.py
python research/isotope_order.py --random
python research/contrast_bound.py
python research/one_pair.py
python research/order_figure.py
```

The [independent reader check](../../research/carbon_check.py) covers all 58 direct requests, including pilots. It compares printed QE eigenvectors to the original and conjugated matrices and solves the generalised eigenproblem in physical displacements. The largest relative printed-vector residual is below $8\times10^{-7}$. Conjugating the input raises even the smallest residual above 0.28. The two mass-weighting routes agree within $3\times10^{-12}$ THz².

## Recompute a direct point

Use a fresh directory per SCF. The binaries came from Debian `quantum-espresso` 6.7-3+b1. The norm-conserving and PAW pseudopotentials are in [quantum-espresso-data 6.7-3](https://deb.debian.org/debian/pool/main/e/espresso/quantum-espresso-data_6.7-3_all.deb) under `usr/share/espresso/pseudo`. They are not redistributed here.

| File | SHA-256 |
| --- | --- |
| `quantum-espresso-data_6.7-3_all.deb` | `f6b6ca4c800730e10698a0234fae0cb4dee11807f173bb0f943464e9cffe77c1` |
| `C.pbe-mt_gipaw.UPF` | `a30eca0fbeec806e3015e87dd58d945146f7e10b3337380053d9bf4089e71504` |
| `C.pbe-n-kjpaw_psl.0.1.UPF` (PAW) | `edee02c289adea864d21a70d9fa3d40db3d477348030456f5e86ff1ef7aa2aef` |
| `C.UPF` (Perdew–Zunger LDA) | `9c06aa642d22981491b32a18ec129086fe8366164984930389e4fc071c978639` |

After unpacking, set `PSEUDO` to the directory containing the verified UPF files. With `pw.x` and `ph.x` on the path, the following repeats the PBE target.

```sh
mkdir -p out/recompute/tp
cp out/carbon/tp/*.in "$PSEUDO/C.pbe-mt_gipaw.UPF" out/recompute/tp/
cd out/recompute/tp
pw.x -in scf.in > scf.out
ph.x -in target.in > target.out
```

Use `tl` and `C.UPF` for LDA. For the regular grids the phonon input is `grid.in`. For a multi-point folder run `ph.x` once per remaining `.in` file after the initial SCF. To compare new results, read the first matrix from each new direct `.dyn` file or every star for a mesh. The optional `--pack` flag rebuilds the tracked archives from a completed job tree and therefore belongs in a separate checkout.
