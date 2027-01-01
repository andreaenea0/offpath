# Reproducing the calculations

[Carbon DFPT calculations and ordered isotopes](carbon/README.md) · [Phonix path screen](../docs/replication.md#where-the-instability-search-came-up-empty)

## Isotope measurements and spin models

[odmr.csv](carbon/odmr.csv), [window.csv](carbon/window.csv) and [profile.csv](carbon/profile.csv) store derived statistics of [Parker et al., preprint Figs. 2(b) and 3](https://arxiv.org/pdf/1708.00561v1). The [extraction procedure](../docs/window.md#reproduce) checks the source PDF fingerprint. Frequencies and effective widths are in MHz. Areas, Fourier magnitudes and negative-mass fractions are dimensionless. [Profile bins](../docs/profile.md#beyond-independent-substitution) are ordered from the centre out. The same acquisitions and baseline variants recur in all three tables.

[unden.csv](carbon/unden.csv) transcribes sample A of [Unden et al., Table 1](https://doi.org/10.1038/s41534-018-0089-8), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The four reported groups have been relabelled by first-shell ¹³C count. See [analysis and uncertainties](../docs/unden.md).

The [domain theorem](../docs/domains.md) and [probe geometry](../docs/probe-radius.md) use the ideal lattice. No external spectra enter their calculations. With the development dependencies installed, regenerate the plates using `python research/domain_figure.py` and `python research/radius_figure.py`.

## Phonopy frequency screen

Atsushi Togo's [MDR phonon calculation database](https://doi.org/10.48505/nims.4197) contains VASP and Phonopy calculations. The source files and derived scientific data here are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The software is MIT-licensed. There is no endorsement by the original authors.

## Selection

We explored common reference crystals and a convenience sample favoring small chemical formulas and lower symmetries from the [PhononDB index](https://github.com/atztogo/phonondb/blob/main/mdr/phonondb/README.md). The frozen [manifest](sources.csv) defines the 172 records used. We excluded 23 with more than 24 atoms per primitive cell from the frequency screen. The three proof examples and the 0.5 THz cutoff were chosen after exploration. No incidence rate for the database or for physical crystals can be inferred.

[Screen results](screen.csv) cover the manifest in the same order. For each of 149 eligible records, Phonopy evaluated all branches at 101 points per segment of the SeeK-path HPKOT path in the input primitive basis and at $q=(i,j,k)/8$ with $0\le i,j,k<8$. The two sample sizes differ. Each segment includes both endpoints. These are complementary baselines, with no speed comparison implied.

| Imaginary magnitude above 0.5 THz | Both | Path only | Grid only | Neither | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Short-range, all eligible | 41 | 3 | 6 | 99 | 149 |
| NAC enabled, inputs available | 17 | 0 | 0 | 118 | 135 |

The second row uses a subset. Of the original six grid-only cases, mp-8762, mp-17722, mp-23018 and mp-540783 have NAC inputs and move to neither. The files for mp-2951 and mp-6340 lack these inputs. At Γ the sampled NAC calculation uses Phonopy's default without a direction. The screen does not sample directional limits there.

## Files

* `sources.csv` gives the numeric Materials Project ID, formula, space group, NIMS record key and SHA-256 of the extracted `phonopy_params.yaml.xz` member. For record key `KEY` use `https://mdr.nims.go.jp/concern/datasets/KEY`.
* `screen.csv` gives primitive atom count, NAC availability, total line evaluations, signed minima (THz) and a minimizing grid triple for the short-range model. The two final fields are signed minima with NAC enabled. Blank fields mean skipped or unavailable. Degenerate grid points may exchange order across platforms.
* `examples/` contains seven unmodified compressed YAML members. The original source records are [Si](https://mdr.nims.go.jp/concern/datasets/m039k924j), [Ga₂O₃](https://mdr.nims.go.jp/concern/datasets/4t64gv244), [CdGeO₃](https://mdr.nims.go.jp/concern/datasets/8336h5937), [LiAlSi₂O₆](https://mdr.nims.go.jp/concern/datasets/jd473248v), [SrTiO₃](https://mdr.nims.go.jp/concern/datasets/5712mb81d), [CsAuSe₃](https://mdr.nims.go.jp/concern/datasets/73666b29z) and [BiSbO₄](https://mdr.nims.go.jp/concern/datasets/6m311v72g).
* `proofs/` contains real Fourier coefficients `c` (THz²), integer translations `r` and JSON records with exact round-tripping endpoints, file digests, the chosen cell and replay results. The archived spectra agree with Phonopy at 64 reproducible random points per model to within $8\times10^{-12}$ THz² over every branch.
* `docs/atlas.js` stores 41³ isosurfaces at −0.25 THz², displacements, coordinates and table rows. Surface geometry uses linear edge interpolation. It has no role in the interval proof.

## Commands from the repository root

Use Python 3.12 for the reference dependency versions. The following environment variables limit nested parallelism on a laptop.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
python -m pip install -c research/constraints.txt -e ".[phonopy,proof,dev]"
python -m pytest -q
python research/replay.py
```

The replay needs no internet or electronic structure software. To recalculate coefficients locally and regenerate the images and browser data, use a fresh checkout. These commands overwrite tracked outputs.

```sh
python research/replay.py --rebuild
python research/figures.py
python research/atlas.py
python research/ambiguity.py
```

To repeat the 172-record collection, run the following from a clean directory at the repository root without ambient `BORN`, `FORCE_SETS` or `FORCE_CONSTANTS` files. The script downloads the NIMS ZIP archives, validates the extracted member digests and caches the compressed YAML files.

```sh
python research/screen.py --cache out/cache --output out/screen.csv
```

Compare numeric columns with [screen.csv](screen.csv). Use `--output data/screen.csv` before regenerating the atlas if intentionally replacing that table. The calculation uses the traditional force-constant solver with symmetrization enabled. Changes in Phonopy, BLAS and symmetry detection can change coefficients or branch choices slightly. Preserve the frozen archives to check the original statements.

## Threshold sensitivity

The endpoint tests below use the same frozen matrices and path definitions as the original replay. They also verify that the grid witness persists at the upper endpoint. The intervals were selected after numerical exploration and leave margins on both sides.

```sh
python research/replay.py --case 6340 --window 0.48 0.95
python research/replay.py --case 2951 --window 0.48 0.54
python research/replay.py --case 23018 --window 0.36 0.56
```

To rebuild the interval plate, run the two commands at the top of [order.tex](../research/order.tex) from the research directory with XeLaTeX, DejaVu Sans and Poppler. Move the resulting PNG to `docs/figures/order.png`. The schematic lattice in panel a is a fractional-coordinate section. Its aspect ratio has no metric significance.

## Interpolation and force sensitivity

[identifiability.json](identifiability.json) records two distinct checks on the archived models. One builds a globally clear continuation using just the source matrices. The other changes the minimum index while protecting the symmetry lines. [pinned.json](pinned.json) covers the separate CsAuSe₃ case. It already had a path hit in the original screen. The follow-up question concerns the depth of the instability and uses a different, exploratory threshold. See [derivations and limitations](../docs/aliasing.md).

```sh
python research/identify.py
python research/pinned.py
```

Add `--write` to replace the corresponding JSON. Use a clean working directory with no external Phonopy inputs. The pinned case refits the published force data on each run. Its short-range interval checks apply to those local binary64 fits. The continuous NAC-corrected paths have no such certificate. The alternative-model slider and opening plate share the same source in [ambiguity.py](../research/ambiguity.py), which writes `docs/section.js` and `docs/figures/ambiguity.png`. The schematic workflow is separate. Build it from [workflow.tex](../research/workflow.tex) as for the interval plate, using `-scale-to 2350`.

## Finite-range inverse problems

[Reproduction guide](../docs/locality.md) · [Technical note](../docs/locality.pdf) · [Probe sets and holdouts](tomography.json) · [Rational perturbations](compact.json)

The study reuses the unmodified mp-6340 and mp-2951 inputs and their short-range archives. The six-point and 27-point designs both use full matrices. The mesh null-vector example is synthetic. The cutoff controls refit the same six observations after omitting the last shell. The 128 held-out observations per model are Phonopy evaluations on the same input. No external force measurements were added.

Use `python research/tomography.py --write` and `python research/compact.py --write` only to regenerate records. To regenerate the vector figure, install ReportLab 4.4.10 and run `python research/resolution.py`. Then run `pdftocairo -png -singlefile -scale-to 2280 docs/figures/sampling.pdf docs/figures/sampling`. Build the note with two XeLaTeX passes on `locality.tex` from the research directory and place the result in `docs/locality.pdf`.

## Symmetry and plane measurements

[Four-point transcript](four.json) records the exact Gram tests and the terms in the lower bound. [Plane transcript](planes.json) counts complete square orbits and the surviving global moment rank. Run `python research/four.py` and `python research/planes.py` to compare against both transcripts. Add `--write` to refresh them. Rebuild the [second technical note](../docs/four.pdf) with `python research/plane_figure.py` and `python research/probe_figure.py` followed by two XeLaTeX passes on `four.tex` from the research directory. The first figure uses the analytic minimum gain. The second uses the force records below.

## Independent CP2K experiment

The top level of [cp2k](cp2k) contains 20 three-cell calculations on the [archived geometry of CdGeO₃](https://mdr.nims.go.jp/concern/datasets/8336h5937). Each text file contains the input SHA-256, CP2K version, SCF iteration trace, final energy, end marker and the 60 raw force vectors in Hartree/bohr. The three filename fields are grid cutoff in Ry, zero-based Cartesian displacement axis and signed displacement in thousandths of an Å. No symmetry averaging or drift removal is applied. These force calculations were performed for OffPath. The data are available under CC BY 4.0 with attribution to the source geometry and OffPath. See the [experiment, convergence checks and replay commands](../docs/probe.md).

The [quarter](cp2k/quarter) subdirectory adds ten 80-atom calculations at a second wavevector, including four prospective measurements and six controls. It uses the same transcript format with 80 raw forces, data licence and source geometry. [Protocol, results and replay](../docs/prediction.md) explain the selection of entries and the numerical checks. To rebuild [technical note 03](../docs/parity.pdf), run `python research/design_figure.py`, `python research/response_figure.py` and `python research/letter.py` with the research dependencies and ReportLab 4.4.10.

## Phonix

[Phonix Group, v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full/tree/a2a9dfc422a088003b05a9dfd45396d0b233a872), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite M. Ohnishi et al., *Database and deep-learning scalability of anharmonic phonon properties by automated brute-force first-principles calculations*, npj Computational Materials **12**, 150 (2026), [DOI](https://doi.org/10.1038/s41524-026-02033-w). This independent analysis uses the archived release. Later revisions are outside the study.

* [SHA256SUMS](phonix/SHA256SUMS) pins all 477 original files under `subset_parquet/`. [cells.csv.gz](phonix/cells.csv.gz) is an adapted table with IDs, atom counts, derived row transforms, a site-difference flag and primitive lattice vectors in Å. Matrices are flattened in row order. Four incomplete records are excluded.
* [designs.csv.gz](phonix/designs.csv.gz) contains the fixed-size design results, matched by `input_dir`. Distances are rounded for display after the comparison. [counts.json](phonix/counts.json) contains aggregate counts. See [derivation, caveats and regeneration](../docs/phonix.md). The tables are available under CC BY 4.0 with credit to Phonix and OffPath.
* [mp-2951.xml.gz](phonix/mp-2951.xml.gz) contains the original unmodified ALAMODE XML, compressed here. In [the source shard](https://huggingface.co/datasets/phonix-db/phonix-full/blob/a2a9dfc422a088003b05a9dfd45396d0b233a872/subset_tar/data_0002001-0003000.tar.gz) (SHA-256 `b7c3f4a31ec0483d9a9dc17664510be530356fe6ebfd3c636bb852f53d6760ac`), open `data_2001-3000/mp-2951.tar.gz` and read `mp-2951/force_constants/FC2.xml`. [The replay](../research/phonix_cell.py) verifies the uncompressed digest and compares the lattice and translations with the metadata. This is a separate calculation from the NIMS file with the same Materials Project ID.
* [First projection](phonix/images-2001.json.gz) and [second projection](phonix/images-1.json.gz) retain unrounded Cartesian same-site harmonic blocks by translation, symbols, relative metric error and original XML digest. The [site table](phonix/sites.csv) reports rounded diagnostics. The [replication record](phonix/replication.json) uses the unrounded values. [Release, selection and rebuild](../docs/replication.md). Adapted from Phonix by OffPath under CC BY 4.0.
* [Carbon](phonix/mp-66.xml.gz) and two [silicon](phonix/mp-149.xml.gz) [variants](phonix/mp-149-2.xml.gz) are original ALAMODE XML files from the second shard, gzip-compressed without changing the contents. Their uncompressed digests are recorded in the second projection. Each is the member `<input_dir>/force_constants/FC2.xml` of the corresponding inner archive.

## Common electronic meshes and the diamond inverse

The [matched](cp2k/matched) directory contains 50 silicon and 12 CdGeO₃ force evaluations performed for OffPath, CC BY 4.0 with attribution to OffPath and the source geometry. The Si structure is from [A. Togo, NIMS mp-149](https://mdr.nims.go.jp/concern/datasets/m039k924j), the CdGeO₃ structure from [NIMS mp-2951](https://mdr.nims.go.jp/concern/datasets/8336h5937). Both inputs are covered by the NIMS attribution above. Each file retains the raw force table in Hartree/bohr, CP2K version, SCF trace, energy, end marker, printed electronic mesh and the SHA-256 digest of its generated input deck.

| Folder | Atoms | Input | Primitive electronic points |
| --- | ---: | --- | --- |
| siw, sia | 8 | W, qₐ probes | 32 |
| siw256, sia256 | 8 | W, qₐ probes | 256 |
| diamond, diamond256, diamond864 | 32 | [111] direction | 32, 256, 864 |
| full | 64 | z column | 32 |
| third | 72 | mixed direction | 108 |
| checka, checkb | 6 | xyz for each sublattice | 108 |
| mirror864, mirror256 | 12, 16 | xyz on W–L | 864, 256 |
| path864 | 24 | xyz outside mirrors and the standard path | 864 |
| cd3, cd4 | 60, 80 | xyz for oxygen site 8 | 12 |

The two filename fields encode the axis (0, 1, 2), [111] (111) or the normalised (√2, 0, 1) direction (mix), followed by the signed length in thousandths of an Å. See [silicon](../docs/silicon.md#reproduce) and [CdGeO₃](../docs/matched.md#replay) for regeneration. Run `python research/diamond_figure.py`, `python research/matrix_figure.py` and `python research/diamond_note.py` with the research constraints and ReportLab 4.4.10 to regenerate the plate and technical note 04.

The ready-to-use [32-point silicon model](cp2k/silicon/phonopy_params.yaml) and [108-point silicon model](cp2k/silicon/108/phonopy_params.yaml) are derived from the diamond864 and third pairs, respectively. They use different electronic sampling (864 and 108 points). Both are full-cell representations of the recovered grids. No direct force run on a 216-atom supercell is implied. Files were written with Phonopy 4.16.0 under the same CC BY 4.0 data terms. Run `python research/silicon.py --export out/si` in a fresh directory to regenerate and check. To preserve the uncorrected force constants when loading them, set `symmetrize_fc=False`.

## Local stability proofs

The [nine certificates](stability) are compressed JSON. Each holds an array of site coordinates in units of a/4, one positive denominator and the integer upper triangle of a symmetric quadratic form. The ordering is site-major, then Cartesian x, y, z. The names identify the [source models and boundary vertices](../docs/stability.md). Derived from the Si inputs above by OffPath, CC BY 4.0 with the same attribution. Run `python research/stability.py` for direct verification, `python research/onset.py` for the continuous enclosures and `python research/stability_figure.py` to regenerate the two README plates. The [probe protocol](../docs/mirror-forces.md) gives the force replay commands.
