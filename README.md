# OffPath

**How much of a crystal can a measurement recover?** OffPath constructs different atomic arrangements that give exactly the same data, then asks what extra measurement separates them. The examples span isotope order, phonon topology and lattice stability.

[NMR of isotope layers](docs/layer-nmr.md) · [Limits of inference](docs/domains.md) · [Local probes](docs/probe-radius.md) · [Measured spectra](docs/window.md) · [Thermal motion](docs/displacement.md) · [Weyl phonons](docs/isotopes.md) · [Silicon stability](docs/stability.md) · [Phonopy tools](#audit-your-calculation) · [References](docs/references.md)

## Can NMR see a shift of one atomic plane?

Grow a diamond crystal in alternating ¹²C-rich and ¹³C-rich layers along [100]. Move the isotope pattern by one atomic plane, about **0.089 nm**. The chemical composition and the layer thicknesses are unchanged. What can a bulk measurement see?

**Four field directions predict a sign reversal.** The nearest bonds between successive planes alternate between two projected diagonals. Compare the ¹³C line variances along the four body diagonals. In the ideal dipolar model this signed contrast vanishes for equal, odd-width layers. For every even width it changes sign under the shift.

![Bonds in successive planes, the predicted opposite signals for even layer widths and their cancellation in a mixed specimen.](docs/figures/registry.png)

**a** A₀ and A₂ are carbon planes on opposite sides of B₁. **b** The first high-¹³C plane can lie on A or B. For twelve planes per layer the periodic prediction is **±0.688 kHz²**. **c** In the nominal film on a natural diamond substrate it falls to **±0.146 kHz²**. Equal populations of opposite registries cancel the signal. These are predictions for an existing growth geometry. The [original experiment](docs/references.md#Weng2021) measured acoustic propagation.

| What can be inferred? | Result in the model |
| --- | --- |
| [Which interfaces dominate?](docs/interface-nmr.md) | Six directions estimate the difference between adjacent heavy-pair densities with absolute model error below 0.0000195. Instrument error is separate. |
| [Is there modulation beyond two planes?](docs/layer-control.md) | A nine-direction combination has a strict sign and cancels any rigidly rotated cubic background. |
| [Which binary stack maximizes axial contrast?](docs/layer-optima.md) | At equal duty, blocks of two planes maximize it and blocks of five minimize it over **all stationary sequences**. Partial mixing can strengthen the negative signal by over 32%. |

[Model and finite films](docs/layer-nmr.md) · [Calibration on published data](docs/nmr-feasibility.md) · [Prior work and challenges](docs/priority.md) · [Figure source](research/layer_figure.py)

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e .
python research/layer_nmr.py
python research/layer_optima.py
python research/layer_control.py
python research/interface_nmr.py
```

## One NMR curve, every defect fraction

Imagine a diamond made of equal parts ¹²C and ¹³C. In the perfectly ordered reference, every atom has two neighbours of each isotope. Now rotate the magnetic field and measure the second moment of the ¹³C NMR line at **every angle**, without noise. How many tetrahedra could be breaking the rule?

**Any fraction strictly between zero and one.** For the cubic average of every perfect reference, we construct a disordered crystal with exactly the same angular second moment and a prescribed fraction of violations. The equality survives the boundaries between domains. Each construction uses one stationary random crystal with independence beyond a finite distance.

![Two isotope tetrahedra and the shared angular second moment. The red interval shows where identical three-site probabilities leave a wide range of possible defect fractions.](docs/figures/domains.png)

**a** Filled sites are ¹³C. The central atom can be either isotope. **b** The shared curve is the cubic average of the ordered X pattern, shown along one rotation. **c** Remove one uniformly chosen vertex. Every point in the green band at an interior defect fraction is attainable with the curve in **b**. On the red segment **all eight labelled triples are equally likely**, yet **42.94% to 93.02%** of tetrahedra can violate the rule. At 62.5%, even the sixteen four-neighbour assignments are equiprobable.

These are results for the thermodynamic limit of an ideal high-field dipolar model. They concern a second moment. Full line shapes and individual anisotropic domains may differ. The constructions establish possibilities for isotope fields. Whether growth produces them is open.

**What if the entire line is measured?** Invert the active spins on one sublattice while leaving the host in place. Every dipolar bond tensor is unchanged. At 25% ¹³C two periodic crystals then have identical spectra at every angle with violation rates **5/8 and 1**. At 50% the [sharp gap in a class of phase mixtures](docs/higher-moments.md) is **3/11**. This leaves the homogeneous half-filled problem open.

[Proof including interfaces](docs/domains.md) · [Simultaneous local and bulk data](docs/domain-pairs.md) · [Seven-direction test](docs/dipolar.md) · [Limits on clustering](docs/pair-nmr.md) · [Related work](docs/moment-literature.md) · [Figure source](research/domain_figure.py)

## Which four atoms should a probe read?

A nitrogen–vacancy centre replaces one carbon and removes another. Suppose a probe reports the joint isotope distribution on the **33 closest surviving carbon sites**. Even this information, combined with the entire angular NMR second moment, can leave the violation fraction uncertain by over 18 percentage points.

![The 33 closest remaining sites contain no complete tetrahedron. One additional site at squared radius 19 closes a four-site set spanning three shells.](docs/figures/probe-radius.png)

**Four well-chosen sites suffice.** Under stationary, unbiased sampling with equivalent sublattices, the numerical violation fraction is identifiable for every isotope law exactly when at least one patch includes all four neighbours of an actual lattice site. The first such set reaches $\sqrt{19}\,a/4$, about **3.89 Å** from the vacancy. Reading its four-site count jointly would suffice. This geometric threshold is independent of instrumental resolution.

A different construction shows what can hide even from **every three-site distribution anywhere in the crystal**. They can all match independent half occupation while the defect fraction ranges over $(1/4,1)$ for finitely dependent fields. A fourth-order statistic from a twelve-site count distinguishes members of this family.

Grouping by symmetry changes the answer. Even the [joint counts of twelve groups covering 45 sites](docs/shell-access.md) plus one identified atom can leave the rate undetermined. A specific two-site count restores it. A [tensor-level test](docs/nv-feasibility.md) identifies a different four-site target in 672 dilute environments. Its sparse neighbourhood assumption fails overwhelmingly at half enrichment.

[Optimal radius and coordinates](docs/probe-radius.md) · [Sharp three-site result and sampler](docs/tetra-parity.md) · [Projection source](research/radius_figure.py)

```sh
python research/probe_radius.py
python research/shell_access.py
python research/strong_shells.py
python research/nv_feasibility.py
python research/higher_moments.py
python research/nmr_feasibility.py
python research/tetra_parity.py
python research/dipolar.py
python research/pair_nmr.py
python research/dipolar_mimic.py
python research/domains.py
python research/domain_pairs.py
```

## What do published spectra actually support?

**Testing perfect order is easier than estimating how often it fails.** On a periodic, half-filled sublattice, the [three inner and six outer counts](docs/nv-parity.md) for a fixed directed probe obey $L=2K$ at every placement exactly when the rule holds. The [strong groups near 13 MHz](docs/strong-shells.md) occupy different sites from this six-site orbit. Merging their counts for one directed orientation can hide **two-thirds violations**. One more parity bit closes the ambiguity. The earlier illustration at 14 MHz is [a synthetic test with a corrected assignment](docs/nv-parity.md#the-geometry). Can optical contrast supply the needed probabilities?

A random model with unequal response per centre [matches two Fourier coefficients](docs/joint-harmonics.md) of each published 50% scan. We froze a further check on those same figures before extracting additional statistics. The model fails at both microwave settings.

![A central-band test of the digitized ODMR curves and its sensitivity to the assumed baseline.](docs/figures/window.png)

The 50% scans in [Parker et al., preprint Figs. 2(b) and 3](https://arxiv.org/pdf/1708.00561v1#page=6) put **50.13–50.28%** and **43.74–44.65%** of their displayed areas in the central band. The model ceiling is **39.96%** with response ratio at most 1.70, equal initial weights and four central tensor assignments. It allows arbitrary shared broadening and clips every shifted spectrum to the measured window. The 25% control stays below its ceiling.

The comparison tests a response model. For the second trace, restoring a constant as small as **1.82% of peak height** can bring the statistic to 40%. These plots alone cannot establish isotope order. A [separate single-centre study](docs/unden.md) motivates a direct test of the outer-neighbour counts.

[Frozen protocol](https://github.com/andreaenea0/offpath/blob/f2897c977f58eb77f72843e207b9298e6e5dfbe9/docs/window-protocol.md) · [Results and controls](docs/window.md) · [Further profile tests](docs/profile.md) · [Microwave saturation](docs/saturation.md) · [Unresolved spectra](docs/shell-spectrum.md) · [Original comparison](docs/odmr.md)

```sh
python research/line_window.py
python research/profile_bounds.py
python research/saturation.py
python research/unden.py
```

## Same three measurements. Opposite isotope order.

In a simulation of diamond, exchange a single ¹²C atom with a ¹³C atom across two initially balanced sublattices. Among 1,024 sites the difference in light-isotope fractions is now **+1/256**. Could a crystal with **−1/256** give exactly the same data?

![At 1,200 K, two candidate displacement distributions with opposite isotope order agree on three complex Fourier coefficients. Their predictions separate at 444.](docs/figures/two-orders.png)

**a** In a harmonic simulation at 1,200 K the complex ionic Fourier coefficients 111 and 333 determine the sign. With only symmetric projected motion assumed, adding 555 recovers a positive lower bound. **b** Allow asymmetric motion and a second distribution matches all three coefficients, the zero means and both projected variances, yet reverses the order. The curves show sublattice A. **c** The two explanations give different predictions at 444.

**What changes in three dimensions?** Require tetrahedral symmetry of each sublattice distribution and keep the two projected variances fixed. Both simulations have 257 light atoms on A. The fourth coefficient makes the two force fields behave differently.

| Exact coefficients | Possible light counts on A, `gp8` | Possible light counts on A, `mp-66` |
| --- | ---: | ---: |
| 111, 333, 555 | Include 255 and 257 | Include 255 and 257 |
| Add 444 | **257 only** | **256, 257, 258** |

For `gp8` the distance to the nearest signal with a different count is in $(2.60, 2.62]\times10^{-7}$, measured by the largest complex coefficient change. For `mp-66` it is zero. [Interval proof and explicit three-dimensional alternatives](docs/tetrahedral.md)

**Can more measurements give a guarantee?** With an independent tenth-moment bound, 24 complex coefficients along four directions suffice to recover the counts for every 50:50 arrangement in the 1,024-site cell at errors up to $1.83\times10^{-5}$ per coefficient. This allows skew motion. The [derivation](docs/thermal-bound.md) gives sufficient conditions on a common quantum potential. The required phase-sensitive ionic coefficients remain an experimental proposal.

**A check against diffraction.** At 973 K, all five force fields underestimate the mean square displacement inferred by Beyer et al. The discrepancies for `gp8` and `mp-66` are 8.1% and 3.3%. These data test the displacement scale alone. [Eleven observations and integration checks](docs/displacement.md)

[Projected distributions](docs/two-orders.md) · [Original protocol](https://github.com/andreaenea0/offpath/blob/4c121efde94dd5561222491347d91e1faaa53c29/docs/two-orders-protocol.md) · [Probe assumptions](docs/recoil.md#from-interference-to-ionic-fourier-data)

```sh
python -m pip install -e ".[phonopy,proof]"
python research/two_orders.py
python research/tetrahedral.py
python research/thermal_bound.py --carbon
python research/displacement.py --full
```

## When does an estimate deserve an error bar?

Without a distributional model, how much reciprocal space is needed to estimate a geometric contrast and to decide whether its sign is reliable?

![Diamond basins and the 533 and 444 limits in reciprocal space. Two thermal calculations distinguish the order at 300 K and leave it unresolved at 1,200 K.](docs/figures/recoil.png)

**a** The curve divides space into two regions associated with A and B. **b** Given complex Fourier coefficients of the inverse-mass-weighted ionic distribution, a sixth-order estimate of the contrast between regions needs the 533 family. Putting a guaranteed error bar on it from the same data requires reaching 444. **c** The two designs shown both recover the sign in simulated carbon at 300 K. At 1,200 K their centres still track the true value, yet both designs give intervals containing zero.

**The empty sites matter.** Two ways of measuring localisation agree to leading order around every atom. One also vanishes at eight unoccupied positions. That difference changes the smallest squared Fourier radius $R=h^2+k^2+l^2$ required for a uniform guarantee, even for nonlinear methods.

| Information available | Estimate | Interval or reliable sign |
| --- | ---: | ---: |
| General position distribution, sixteen zeros of the cost | 43 | 48 |
| Motion confined near the eight physical sites, all Fourier indices | 20 | 24 |
| Same confinement, only ideal diamond reflections | 27 | 27 |

These are exact-data theorems for the specified sixth-order error criterion. The 56-pair construction at 27 amplifies input errors about **14 times** as much as the 93-pair construction at 48. The carbon calculation uses simulated coefficients from two harmonic force fields. The proposed ionic interference measurement still needs experimental validation.

[Proof of 43 and 48](docs/recoil-limit.md) · [Why the limits change](docs/recoil-local.md) · [Physical observable and failure tests](docs/recoil.md) · [Protocol fixed before the thermal test](https://github.com/andreaenea0/offpath/blob/dba7ed8ae9eea53a3ce0af7c4bf29e2a6a02b4cb/docs/recoil-protocol.md) · [Prior work](docs/recoil.md#precedents-and-scope)

```sh
python research/recoil_limit.py
python research/recoil_local.py
python research/recoil_carbon.py --full
```

[Run all exact checks and reproduce the figure](docs/recoil.md#reproduction)

## What can separate phonon spectra reveal?

Take a diamond lattice with more ¹²C on sublattice A than on B. Invert the isotope pattern about the midpoint of a bond. Now B is richer in ¹²C. Every phonon frequency stays fixed, as does every real linear intensity of the equal-weight coherent displacement. When the circular response is nonzero, its sign tells the twins apart.

![The spectra of inversion twins and the result of removing each of 270 lines in turn.](docs/figures/circular.png)

**a** In a simulated 90-atom sample, the two linear spectra coincide and their circular differences have opposite signs. **b** Remove one frequency at a time. Summing the remaining lines gives the wrong sign in 28 cases. With the parent response and bulk composition known, two moment bounds recover the correct order in all 270 cases. [Proof and missing-band tests](docs/circular.md)

### What if the forces are unknown?

Looking in different Brillouin zones changes the relative phase of the two sites. At one reduced wavevector, in a harmonic model where isotopes change only the masses, there is a sharp distinction.

* **Two phase classes can fail even with every spectral line.** For any fixed pair we construct two positive parent matrices with opposite isotope orders, identical frequencies and identical complex displacement tensors at both phases. The example extends to [stable, finite-range lattices with full diamond symmetry](docs/diamond-lift.md).
* **Three phase classes suffice under a rank condition and nonzero circular contrast.** Eighteen ideal longitudinal spectra recover the parent matrix at that wavevector. One signed circular integral then gives the order. The [reconstruction](docs/self-calibration.md) was tested on 2,048 simulated cases from eight sets of carbon inputs.

[Two-phase proof](docs/two-phases.md) · [Three-phase reconstruction](docs/self-calibration.md) · [Numerical sensitivity](docs/self-calibration.md#the-signed-measurement-and-its-sensitivity) · [BibTeX](references.bib)

The counterexample uses deliberately constructed interactions. The carbon calculations test the inverse with first-principles inputs. Relating the required absolute displacement weights to an experimental cross section remains open.

```sh
python research/two_phases.py
python research/diamond_lift.py
python research/self_calibration.py
python research/twins.py
```

## When a polarization estimate gives the wrong sign

In diamond, alternate ¹²C and ¹³C along one direction on sublattice A and a different direction on B. Both sites have **exactly the same isotope fractions**. Yet a calculation from first principles predicts two strong, oppositely polarized features. Exchanging the directions reverses them.

![Isotope rows on two sublattices, the signed spectrum for three arrangements, and a sign error after exchanging one pair.](docs/figures/isotope-order.png)

**a** Circles and squares mark the two sublattices. **b** Two sets of direct density-functional perturbation theory calculations passed a [quantitative test fixed in advance](https://github.com/andreaenea0/offpath/blob/5f523899bd577e31a9f00dde4453633bdfa43de3/docs/texture-prediction.md). **c** Exchange one heavy A with one light B. In a repeat of 1,024 atoms, the true difference in light-isotope fractions is **+0.003906**. An estimate from the mass-weighted angular spectrum gives **−0.001129**.

The difference comes from spatial correlations. A spectral sum combining displacement and momentum recovers the imbalance exactly in the harmonic mass-only model. We checked the identities by diagonalising all 65,536 arrangements on 16 sites. The isotope patterns are theoretical. Experimental access to the required vector correlations is an open question.

[Derivation and counterexample](docs/isotope-order.md) · [Raw calculations](data/carbon/README.md) · [Code](src/offpath/isotope.py) · [BibTeX](references.bib)

## Same frequencies everywhere. Opposite motion.

Consider diamond with ¹²C on one sublattice and ¹³C on the other. Exchange the isotopes. Every frequency stays the same throughout the Brillouin zone, even though the phonon angular momentum and the charges of the Weyl points reverse at fixed wavevector.

![Sixteen Weyl points near the plane qx = 0, a cut through two crossings and the fourth-mode orbits after an isotope exchange.](docs/figures/isotopes.png)

**a** A section of reciprocal space shows 16 of **at least 48 Weyl points**. **b** A cut near W passes through the 2–3 and 3–4 crossings. We certified each of the 48 roots in five finite harmonic models built from first-principles data. **c** At the star, the fourth mode carries $+0.851\,\hbar$ along $y$ in one arrangement and $-0.851\,\hbar$ in the other. The arrows show the sense of rotation.

**A prediction made before the calculation.** At $(0,8,15)/16$ in units of $2\pi/a$, we specified a frequency window, a minimum gap and two angular momentum bounds. Two direct density-functional perturbation theory calculations passed all four tests. The ideal isotope order remains hypothetical. The charge signs survive changes of model, while the cone types do not.

[Read the result and its limits](docs/isotopes.md) · [Original prediction](https://github.com/andreaenea0/offpath/blob/4a39a8b046eabfa76c3fe8ce0395dab5b52cfa65/docs/carbon-prediction.md) · [Rebuild the force fields](data/carbon/README.md) · [Check the interval proof](src/offpath/weyl_proof.py)

## Can identical path spectra hide an instability?

Yes, even if you also know the full complex dynamical matrix on **every cubic mirror plane**, two complete phonon grids and every derivative through order 17 at Γ. OffPath constructs a pair of finite harmonic models on the silicon lattice and proves where the first unstable mode appears.

![Identical silicon path spectra, two pockets of negative squared frequency off the path, and a cut across the first instability.](docs/figures/instability.png)

**a** Both models give the same six branches. **b** A section through reciprocal space reveals two pockets with negative squared frequency. **c** The lowest branch touches zero away from the mirrors, then goes negative. The reference comes from CP2K. The additional interaction is constructed to test what the measurements can establish. **No instability of real silicon is inferred.**

## What would distinguish the two models?

A single wavevector in a **14-atom** periodic cell suffices. Every smaller periodic cell is blind to this interaction, regardless of its shape or the displacement pattern. The conventional 64- and 216-atom cells are blind too. The distinction comes from which waves fit inside the cell.

| Exact observations | Shortest invisible softening | First detecting probe, primitive fractions |
| --- | ---: | --- |
| All cubic mirror planes | $\sqrt{14}\,a$ | $(1,2,4)/6$ in 12 atoms |
| All mirrors plus Γ–X–U and K–Γ–L–W–X | $\sqrt{21}\,a$ | $(4,3,2)/7$ in 14 atoms |

Here $a$ is the conventional lattice constant. The range bounds apply to finite diamond-symmetric perturbations that can only soften the crystal. The W–L segment makes the difference between the two rows. [Derivation and scope](docs/stability.md#why-these-ranges-are-sharp)

For the second row, normalise the softening to unit gain at the seven-cell probe. On the Si32 reference its first instability occurs between **12.713756 and 12.713757 THz²** of coupling, near conventional coordinates $(0.1662,0.3735,0.6396)$. The enclosure covers the continuous Brillouin zone. Changing the reference moves the threshold substantially more than the numerical proof tolerance. [All three enclosures](docs/stability.md#enclosing-the-first-instability)

```sh
python research/stability.py
python research/onset.py
python research/mirrors.py
```

These commands verify the archived rational energy identities, enclose the onset and replay the force calculations offline.

**A check against new forces.** In 18 additional CP2K calculations, the best scalar correction predicts the wrong sign for the change in the lowest eigenvalue at all three probes. At the off-path point, 97.0% of the matrix residual survives the fit. [Raw forces, matched controls and limitations](docs/mirror-forces.md)

## What if the perturbation varies from atom to atom?

For two families of local changes that leave uniform strain untouched, the full stability region has just **two straight edges** on each of the three reference models. One is set by a transverse L mode, the other by X. The bounds hold even when the changes break translation symmetry.

![A 30-atom Gram certificate, the stability polygon for Si32 and the two transverse modes that soften together.](docs/figures/robustness.png)

**a** A rational quadratic form on a finite patch proves a lattice-wide inequality. **b** The axes bound two local curvature energies. **c** At the corner, L and X both reach zero. The three rigid translations at Γ are retained throughout. [Definition, sharpness and independent verifier](docs/stability.md#a-local-proof-on-the-entire-lattice)

## Designing a calculation

| Goal | Reproducible result |
| --- | --- |
| Recover a prescribed grid in diamond | [One displaced atom in 32 atoms recovers all 32 matrices of a 64-atom calculation](docs/diamond.md) · [direct holdout error of 0.0162%](docs/silicon.md) |
| Identify a finite-range force field | [Four matrices suffice for a constrained model of CdGeO₃. Any three leave at least 52 degrees of freedom](docs/four.md) |
| Test a missing response with new forces | [A prediction within 1% in one entry leaves a 20% full-block discrepancy](docs/prediction.md) |
| Change a cell without adding atoms | [4,459 alternative cells in a survey of 17,364 calculations](docs/phonix.md) |
| Check whether a symmetry reduction is justified | [Imaginary same-site responses across 112 independent calculations](docs/replication.md) |

[Figures, controls and experimental protocols](docs/results.md) · [Prior work on cell design](docs/prior-art.md) · [Interactive survey](https://offpath.ableoasis34.chatgpt.site/#screen)

## Audit your calculation

OffPath reads a self-contained VASP Phonopy YAML and returns a rational wavevector, a minimum-index supercell and opposite frozen displacements. It checks where interpolation enters and whether a shared force offset could change the result.

![Workflow. Inspect opposite force pairs, find the source grid, prove a threshold crossing and export both signs of a frozen displacement.](docs/figures/workflow.png)

[Schematic in TikZ](research/workflow.tex) · Python 3.11+ · Runs offline after installation

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e ".[phonopy,proof]"
offpath data/examples/6340.yaml.xz --short-range --threshold 0.5 \
  --cell out/li --prove-grid --audit-forces
```

Read `out/li/mode.json` alongside `POSCAR.reference`, `POSCAR.plus` and `POSCAR.minus`. The maximum atomic shift is 0.05 Å by default. Choose a fresh directory for each run.

| In the JSON | What to check | LiAlSi₂O₆ |
| --- | --- | --- |
| `cell` | How many atoms would a follow-up need? | 140 atoms in 7 primitive cells |
| `source.point.pinned` | Does this exact wavevector fold into the input supercell? | `false` |
| `source.parity.odd_channel_blind` | Does the cell merge every pair of opposite images? | `true` |
| `source.grid_status` | Do all compatible finite models have a hit? | `clear_extension` &nbsp; One model clears the threshold everywhere |
| `forces` | What if the mean center of opposite force pairs were subtracted? | −0.953 → −0.923 THz |

Use `--prove-cell --prove-path` as well to verify the minimum index and every point along the continuous path. For a new calculation replace the example with your `phonopy_params.yaml` or `.yaml.xz`. The flag `--short-range` explicitly omits non-analytic corrections (NAC). Negative frequencies denote imaginary modes. A clear path at this threshold may contain smaller imaginary modes.

## What else can you check?

| Question | Reproducible case |
| --- | --- |
| Can identical input forces imply different minimum cell sizes? | [LiAlSi₂O₆ needs seven or eight cells, depending on interpolation](docs/cases.md#how-much-does-interpolation-matter) |
| Does the answer change with the chosen threshold? | [Three intervals verified over continuous symmetry paths](docs/cases.md#does-the-choice-of-threshold-decide-the-result) |
| Can a mode change sign at a point the cell measures directly? | [Displacement-pair offsets in CsAuSe₃](docs/cases.md#what-if-the-wavevector-is-fixed) |
| What changes with long-range electrostatics? | [Four discrepancies disappear when non-analytic corrections are enabled](docs/cases.md#what-changes-in-a-larger-screen) |
| Can I run a minimal example without a crystal file? | [Two square lattices with identical paths](docs/cases.md#a-controlled-counterexample) |

## Use the Python API

```python
from offpath import from_phonopy, load_phonopy, path_scan, search
from offpath.cell import smallest_cell
from offpath.proof import verify_witness

model = from_phonopy(load_phonopy("data/examples/6340.yaml.xz"))
print(path_scan(model, tol=0.5))
hit = search(model, tol=0.5, budget=4096)
if hit.status == "witness":
    print(verify_witness(model, hit.q, tol=0.5))
    cell = smallest_cell(model, tol=0.5, max_index=10)
    if cell is not None:
        print(cell.index, cell.matrix)
```

A scan can return `unresolved`. A floating-point bound has its own status, `bounded_float`. Only a successful interval check returns `certified`. See the [method, guarantees and limitations](docs/method.md).

## Reproducibility and credit

[Bibliography](docs/references.md) · [BibTeX](references.bib) · [Rebuild the data and figures](data/README.md) · [Contributing](CONTRIBUTING.md) · [Software citation](CITATION.cff) · [MIT license](LICENSE)

The original Phonopy inputs are by Atsushi Togo, [MDR phonon calculation database](https://doi.org/10.48505/nims.4197), NIMS, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OffPath derives new spectra, sections, displacement fields and proof inputs. Cite the source records, [Phonopy](https://phonopy.github.io/phonopy/citation.html), [SeeK-path](https://doi.org/10.1016/j.commatsci.2016.10.015) and [spglib](https://doi.org/10.1080/27660400.2024.2384822) when using these results.

The supercell survey and one carbon field use [Phonix v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full) by [Ohnishi et al.](https://doi.org/10.1038/s41524-026-02033-w), CC BY 4.0. The [Quantum ESPRESSO](https://doi.org/10.1088/0953-8984/21/39/395502) and [CP2K](https://doi.org/10.1063/5.0007045) calculations were performed for OffPath. See [data provenance and licences](data/README.md).
