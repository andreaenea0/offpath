# How much does diamond move at 973 K?

[OffPath](../README.md) · [Measured and computed values](../data/carbon/wilson.csv) · [Replay](../research/displacement.py) · [Force constants](../data/carbon/README.md) · [Thermal bounds](thermal-bound.md)

**All five archived force fields predict less motion than the hottest Wilson estimate.** At 973 K the closest, `gp6`, falls short by 2.6%. The two fields used for the [1,024-site isotope test](recoil.md), `gp8` and `mp-66`, fall short by 8.1% and 3.3%. Refining the Brillouin-zone integral changes these predictions far less than switching force fields.

This is a retrospective, no-fit check against synchrotron powder X-ray diffraction. We compare the mean square displacement per Cartesian coordinate, $U_{\rm iso}$. The comparison uses a virtual crystal of mass 12.011 u at every site. It does **not** measure the complex ionic Fourier coefficients required for isotope inference.

## Comparison with experiment

[Beyer et al. (2023)](https://doi.org/10.1107/S2053273322010154) inferred thermal motion by combining measured diffraction intensities with DFT static structure factors in an iterative refinement. We use **calibrated** temperatures from [Table S1](https://journals.iucr.org/a/issues/2023/01/00/pl5020/pl5020sup1.pdf#page=5). For example, the sample labelled `1000K` was at 973 K. Both 299 K observations count separately. The table gives equal weight to all eleven rows. Errors are calculated minus Wilson in units of $10^{-6}$ Å².

| Calculation | Mean error | Mean absolute error | Root mean square error | Error at 973 K |
| --- | ---: | ---: | ---: | ---: |
| Paper's harmonic calculation | −16.6 | 37.4 | 43.9 | −83.0 |
| PBE `gp` | −70.4 | 73.1 | 97.5 | −202.6 |
| PBE `gp6` | −10.2 | 38.3 | 47.3 | −93.7 |
| PBE `gp8` | −119.9 | 119.9 | 150.0 | −295.4 |
| LDA `gl` | −162.2 | 162.2 | 191.1 | −360.4 |
| Phonix `mp-66` | −28.0 | 46.0 | 57.3 | −121.9 |

The paper's harmonic phonon calculation used PBE, finite displacements in VASP, experimental lattice parameters from preliminary refinements and a $58^3$ phonon mesh. Our force fields keep their original volumes at every temperature. No experimental lattice parameter, displacement or scale enters their prediction of $U_{\rm iso}$.

**What precision does the comparison support?** The two 299 K estimates are 1802(19) and 1855(19), with the latter measured after cooling. In [Table 2 of the paper](https://journals.iucr.org/a/issues/2023/01/00/pl5020/index.html), changing the background points for the same cooled data yields 1789 to 1859. We retain the reported standard uncertainties in the CSV. These uncertainties alone cannot establish a significant difference between two similar error scores. The high-temperature discrepancy does not isolate anharmonicity, volume effects, force errors or experimental systematics.

## Separating numerical integration from the force model

For the two-atom primitive cell, the trace of the site covariance divided by six gives

$$
U_{\rm iso}(T)=\frac{1}{6}\int_{[0,1)^3}
\sum_{j=1}^6\frac{\hbar}{2m\omega_j(q)}
\coth\left(\frac{\hbar\omega_j(q)}{2k_BT}\right)\,d^3q .
$$

The trace sums over both sites and all three axes. The mass $m$ is in kg, and $\omega_j=2\pi\,10^{12}\sqrt{(12/12.011)\lambda_j}$ in rad/s for an archived eigenvalue $\lambda_j$ in THz². The factor $10^{26}$ converts square metres to the table units. We apply the [isotropic sum correction](../research/carbon.py), then subtract the small remaining translation residual $D(0)-P D(0)P$ from the zero-cell block. Here $P$ projects onto internal motion. The verifier checks a residual norm below $10^{-6}$ THz² before this last step.

At positive temperature the acoustic integrand near $\Gamma$ behaves as $1/|q|^2$. The integral over a region of linear size $1/n$ therefore scales as $1/n$. We use midpoint grids shifted by half a step on each primitive reciprocal axis, pair $q$ and $-q$ by time reversal, and extrapolate with $2U_{2n}-U_n$. The saved numbers use $n=16$.

- Switching from the 8/16 to the 16/32 pair changes any of the 55 predictions by at most 1.57 in the table units. Switching again to 32/64 changes them by at most 0.192. These are convergence diagnostics, with no rigorous quadrature error bound.
- The verifier checks positivity at every sampled point. On the full $8^3$ grid it also recomputes the 973 K result from eigenvectors and Bose occupation numbers. This checks the trace normalization and the time-reversal reduction.

**Where does the spread come from?** At 973 K the difference `gp6` minus `gp8` is 201.72. Replacing the oscillator factor in the integral by its classical part $k_BT/(m\omega_j^2)$ gives 201.57. The same comparison for `gp` minus `gp8` gives 92.805 and 92.809. The latter two fields share the lattice constant, electronic grid and cutoff but use different *source* phonon meshes. Nearly all of both differences are already present in the inverse squared frequency moment. This cancellation in differences does not justify dropping quantum motion from an absolute prediction.

## Implication for the isotope calculation

Hold the length scale fixed at the 973 K refined lattice constant $a=3.575119$ Å for this diagnostic. **If** a common centred isotropic Gaussian described every site, its 111 phase variance would be $v=3(2\pi/a)^2U_{\rm iso}$ with $U_{\rm iso}$ in Å². The 777 attenuation $\exp(-49v/2)$ would be 0.43536 from the Wilson estimate and 0.44472 from `gp6`. Even this small displacement discrepancy visibly changes a high-order attenuation.

These are hypothetical factors. They cannot substitute for measured complex coefficients, and a fitted second moment cannot establish the eighth or tenth raw moment in the [counting theorem](thermal-bound.md). The experiment stops at 973 K. Its calibrated range does not reach the 1,200 K endpoint of the finite-cell tests.

## Data and reproduction

[`wilson.csv`](../data/carbon/wilson.csv) transcribes and rescales data from Jonas Beyer, Thomas Bjørn Egede Grønbech, Jiawei Zhang, Kenichi Kato and Bo Brummerstedt Iversen, *Electron density and thermal motion of diamond at elevated temperatures*, Acta Cryst. A **79**, 41–50 (2023), [supporting information](https://doi.org/10.1107/S2053273322010154/pl5020sup1.pdf), CC BY. Table S1 supplies `sample`, `calibrated_K`, `wilson`, `wilson_su` and `paper_hpc`. Table S2 supplies `a_A` in Å. The five appended prediction columns and the three source displacement columns use $10^{-6}$ Å². Extra digits in the predictions support numerical replay.

With the [research dependencies](../data/carbon/README.md#offline-replay) installed, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2
python research/displacement.py
python research/displacement.py --full
```

The first command regenerates and checks the five prediction columns in memory. The second also performs the 32/64 convergence test. Both commands run offline.
