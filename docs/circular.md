# Which sublattice carries the lighter isotope?

[OffPath](../README.md) · [Self-calibration](self-calibration.md) · [Why two phases can fail](two-phases.md) · [Missing data](#when-part-of-the-spectrum-is-missing) · [Code](../src/offpath/circular.py) · [References](references.md)

In a harmonic crystal, two distributions of isotopes can give exactly the same frequencies and every real linear displacement intensity, yet have opposite sublattice order. A **single signed moment of circular displacement** distinguishes them, provided its calibration is nonzero. The calibration can itself be inferred from real spectra under an additional nondegeneracy condition.

![A 90-site sample and its inverse have identical linear spectra and opposite circular spectra. Omitting one line at a time gives 28 wrong signs before correction and none after.](figures/circular.png)

**a** A periodic sample with 23 light atoms on A and 22 on B, and its inversion twin. The linear direction is parallel to $q_\ast$. Gaussian width 0.045 THz, unit peak height. **b** Remove each of the 270 lines in turn. Directly summing the remaining weights gives 28 negative estimates, shown in rust. The horizontal line gives the recovered result from the two positive measures, with the global composition supplied. The vertical scale is linear for absolute values below 0.04 and logarithmic outside. [Generate the figure](../research/circular_figure.py)

## What information is needed?

| Input | Conclusion in the model |
| --- | --- |
| All real linear intensities at all frequencies, directions and phases | The two inversion twins remain indistinguishable. |
| Known parent at $q$, one complete circular difference spectrum | One weighted integral gives the signed order when its gain is nonzero. |
| Unknown parent, real moments at three phase classes and one signed integral | [Reconstruct the parent and the order](self-calibration.md) if the matrix inverse is identifiable and the gain is nonzero. |
| Unknown parent, any two fixed phase classes, every spectral line | [There is a counterexample](two-phases.md), even with nonzero circular contrast and full commutator rank. |
| Known parent and composition, incomplete circular spectra | Bound the order. The interval collapses for a single missing frequency in exact data. |

A phase class means a relative complex factor between sites in the coherent response. Three classes do **not** mean three individual intensities. The obstruction holds for the full spectral tensors at the two phases separately. It extends to [stable diamond-symmetric lattices](diamond-lift.md). A restricted force model can supply additional information. The [ionic recoil calculation](recoil.md) explores another observable that includes interference between transfers.

## Convention and hypotheses

The [order parameter](isotope-order.md) is $\eta=f_A-f_B$, the difference in the two light-isotope fractions. Write $f=(f_A+f_B)/2$, $\rho=m_L/m_H$, $\delta=1/\rho-1$ and $\tau=f+(1-f)/\rho$. The two sites are exchanged by inversion. The force constants of the parent are real, periodic and independent of the isotopes. Masses may form **any finite periodic pattern**. Fix an observed wavevector $q$. All folded force blocks must be positive definite.

Use the cell-periodic basis with the observed Bloch phase absorbed into the kernel $K$. Divide forces by the light mass and use squared ordinary frequencies $\lambda_j=\nu_j^2$. The full-cell eigenproblem, projection and displacement are

$$
D=SKS,\qquad Dv_j=\lambda_j v_j,\qquad S_{ii}=\sqrt{m_L/m_i},
\qquad u_j=PSv_j.
$$

The eigenvectors are orthonormal. The matrix $P$ sums over the $N$ primitive cells with factor $1/\sqrt N$, retaining both sites. It obeys $PK=K(q)P$. Let $H=K(q)^{-1}$ and $J=\operatorname{diag}(-I_3,I_3)$.

For a phase $z$ with $|z|=1$, put $T_z=[I_3,zI_3]$ and $w_j=T_z u_j$. The two sites enter with equal modulus. For the $y$ component, use the circular rows $r_\pm=(\hat z^T\mp i\hat x^T)/\sqrt2$. Our ideal observables are **unnormalised** weights

$$
W_{j,\pm}=|r_\pm w_j|^2,\qquad
W_{j,+}-W_{j,-}=\operatorname{Im}(w_j^\ast\times w_j)_y .
$$

At degeneracy sum over the multiplet. The site origin, sign of $q$ and circular convention must be fixed. The weights exclude any Bose, oscillator, probe and instrumental factors. This defines a displacement correlation that a simulation can supply. A raw scattering count is not this quantity.

## Why linear intensities cannot orient the sample

For labels $\sigma_s(R)$ on the two sublattices, the twin has $\sigma'_s(R)=\sigma_{\bar s}(-R)$. Spatial inversion exchanges sites and sends $q$ to $-q$. Time reversal conjugates the displacements and returns to $q$. The resulting displacement vectors transform by site exchange and complex conjugation up to a common phase. For site exchange $X$, $T_z X=z\overline{T_z}$. Hence each real intensity $|d^T w_j|^2$ is unchanged for real $d$, whereas the two circular channels are exchanged. This argument also holds for spectral projectors.

The distinction between inversion and swapping labels within each cell matters. In the 90-site example the latter operation changes some frequencies by up to 0.06576 THz. Actual inversion preserves them within $8.3\times10^{-14}$ THz at $q_\ast$ in a separate generalised eigensolve. [Independent implementation](../research/twins.py)

## One circular moment suffices with a known parent

Define $F_p=\sum_j w_j w_j^\dagger/\lambda_j^p$. The first three identities are

$$
F_0=2[f+(1-f)\rho]I_3,\qquad F_1=T_z H T_z^\dagger,
$$

$$
F_2=\tau T_z H^2 T_z^\dagger
+\frac{\delta\eta}{2}T_z H J H T_z^\dagger .
$$

**Proof.** By spectral resolution the middle factor of each projected sum is $S D^{-p}S$. The three factors are $S^2$, $K^{-1}$ and $K^{-1}S^{-2}K^{-1}$. In the third case both inverse kernels pass through the primitive projection. The only remaining mass factor is $P S^{-2} P^\dagger=\tau I_6+\delta\eta J/2$. This identity removes all higher correlations in the labels. The same derivation for general positive masses measures a difference of **mean masses**. Converting that difference to isotope fractions uses the binary assumption.

Inversion and time reversal imply $X\bar H X=H$ while $XJX=-J$. The first term of $F_2$ is real symmetric. The second is imaginary antisymmetric. In particular with $h=H T_z^\dagger r_+^\dagger$ and $g=\delta h^\dagger J h$,

$$
\boxed{\displaystyle
\sum_j \frac{W_{j,+}-W_{j,-}}{\nu_j^4}=g\,\eta .}
$$

The corresponding differences at powers zero and minus two vanish. No global composition, site-resolved displacements or momenta are required for this complete-spectrum formula. The gain differs from the first-moment coefficient in the [mass-weighted angular calculation](isotope-order.md). Using the PBE $4^3/8^3$ field at $q_\ast$, the ordered crystal gives $g=-4.31037543\times10^{-8}$ THz⁻⁴.

**Why exclude zeros?** If an acoustic mode folds into the calculation, the projected intensity of a zero mode may vanish. Dropping that mode can still change this identity. For kernel nullspace basis $U$ with $PU=0$, a particular solution of $D Y=S P^\dagger$ is $Y=S^{-1}P^\dagger H$. The spectral inverse selects its component orthogonal to $S^{-1}U$. Its squared norm matrix therefore loses a positive semidefinite contribution. [A synthetic regression test](../tests/test_circular.py) exhibits the bias. The public inverse takes moments as inputs and cannot diagnose dark folded modes on its own.

## Eighteen directions

For diamond, take $q_\ast=(0,8,15)/16$ in units of $2\pi/a$. Write $Q=q_\ast+G$ with all three integer indices of $G$ of the same parity. The basis gives a relative phase $\exp[-2\pi i(Q_x+Q_y+Q_z)/4]$. The three residues of $\sum_i G_i$ used below give the phases needed to [reconstruct the unknown parent](self-calibration.md).

For fixed phase the longitudinal measurement is a quadratic form in $d=Q/|Q|$. Six independent dyads $dd^T$ span the real symmetric tensors. Choosing the six shortest transfers in each class gives the following geometry. Determinants use the integer rows $(x^2,y^2,z^2,yz,xz,xy)$ for $(x,y,z)=16Q$. Condition numbers use unit directions and an orthonormal symmetric matrix basis.

| Residue mod 4 | Phase | Exact determinant | Condition number | Largest $\lvert Q\rvert$ |
| ---: | --- | ---: | ---: | ---: |
| 0 | $z$ | −62065232364699648 | 6.334 | 2.67001 |
| 2 | $-z$ | 103903848824832000 | 6.691 | 2.71642 |
| 3 | $iz$ | −101964310313435136 | 6.282 | 2.69331 |

[Generate the transfers and check integer ranks](../research/zone_directions.py). These are sufficient directions. No minimum number of individual directions is asserted. The sign still requires a separate circular difference. Probe couplings, energy access, background and resolution have not been treated.

## When part of the spectrum is missing

The following analysis assumes exact observed weights, known calibration and known $f$. It is separate from reconstructing the calibration from **complete** data. Set $x=\nu^{-2}$. The code rescales $x$ by a common positive constant to improve conditioning. For each sign, subtract the observed zeroth and first moments from the known totals $2[f+(1-f)\rho]$ and $r_+F_1r_+^\dagger$. Denote the missing mass and first moment by $A_\pm,B_\pm$, and the observed second moment by $E_\pm$.

If the missing frequencies put $x$ in $[a,b]$, the missing second moment satisfies

$$
\frac{B_\pm^2}{A_\pm}
\le \tau\lVert h\rVert^2\pm g\eta/2-E_\pm
\le (a+b) B_\pm-ab A_\pm.
$$

Zero mass requires zero missing moments. The lower bound is nonnegative variance. The upper bound follows by integrating $(x-a)(b-x)\ge0$, equivalently the [Bhatia–Davis inequality](https://doi.org/10.1080/00029890.2000.12005203). Both endpoints are attainable for a nonnegative measure with the specified mass, mean and support, by concentrating at the mean or splitting between endpoints. Physical spectra can impose further constraints. Intersect the two intervals in $\eta$ with $|\eta|\le2\min(f,1-f)$.

**No frequency window supplied.** Retain just the two lower bounds. They constrain $\eta$ in opposite directions. Before the composition constraint the width is $2/|g|$ times the sum of the two missing masses times their respective variances in $x$. A single missing frequency has zero variance in both measures. The interval then reduces to one point even if the algorithm receives neither its location nor the number of missing lines.

**One omitted frequency, unknown composition.** If the single-frequency assumption is supplied instead, put $d_p=\sum_{\rm obs}(W_{j,+}-W_{j,-})x_j^p$. The two vanishing full moments imply $g\eta=d_2-d_1^2/d_0$ when $d_0\ne0$. For $d_0=0$ the missing signed mass vanishes and $g\eta=d_2$. This shortcut is sensitive to small denominators.

### Numerical attempts to break the inverse

* A second implementation places Bloch phases only on bonds crossing a $3\times3\times5$ repeat boundary and solves $K u=\lambda M u$ directly. At two wavevectors, 32 assignments and their twins per wavevector agree with the known order within $2.6\times10^{-12}$. At $q_\ast$ omitting line 152 at 32.866091 THz removes only 0.037871% of the three-component coherent trace. The uncorrected estimate changes from $+1/45$ to $-0.0162981$. Removing each line separately, the maximum endpoint error over all 270 omissions was $1.24\times10^{-11}$.
* On the [direct carbon blocks](../data/carbon/README.md), 256 assignments for each of NC, PAW and the PAW solver repeat give maximum order error below $1.5\times10^{-13}$. The interval for a missing 32–33 THz band contained the true order to numerical tolerance in every case.
* On the [1,024-atom exchange example](isotope-order.md#how-one-exchange-gives-the-wrong-sign), the full circular result is $+0.00390625$. Withhold all modes in each band in turn. The table shows selected rows. The reported intervals use floating-point evaluation of the mathematical bounds, rounded outwards for display. They are conditional on the stated inputs and do not include measurement noise.

| Band removed (THz) | Modes removed | Direct truncated sum divided by gain | Interval for $\eta$ |
| --- | ---: | ---: | ---: |
| 1–25 | 1,023 | −0.052415 | [−0.015052, +0.009220] |
| 20–25 | 498 | −0.030900 | [+0.003836, +0.003941] |
| 25–30 | 476 | −0.314394 | [−0.556877, +0.564731] |
| 32–37 | 1,162 | +0.376295 | [−0.006267, +0.030495] |
| 35–40 | 850 | +0.727004 | [+0.003622, +0.004519] |

The interval permits both signs for several bands. Losing 498 modes at 20–25 THz leaves the sign identifiable here, while losing 476 at 25–30 THz does not resolve it by this test. The mode count alone cannot describe the information loss.

## Relation to previous work and open questions

The identity before primitive projection is the **generalised flexibility matrix** of structural dynamics. See [Li et al. (2010)](https://doi.org/10.1016/j.jsv.2010.05.024) and [Sun et al. (2022), equations 30–32](https://doi.org/10.3390/aerospace9060295). The frequency-moment framework has a longer history, including [Cowley (1997)](https://doi.org/10.1088/0953-8984/9/8/005). [Bosak and Chernyshov (2008)](https://doi.org/10.1107/S0108767308020060) discuss information lost in kinematic thermal diffuse scattering. The extra inverse moment here uses frequency resolution.

[Spalt et al. (1988)](https://doi.org/10.1103/PhysRevLett.60.1868) used coherently coupled X-ray beams to obtain phonon phase information in silicon. Their [erratum](https://doi.org/10.1103/PhysRevLett.61.2819) corrects a phase convention in the comparison with the bond-charge model. [Wang et al. (2026)](https://doi.org/10.1103/nmdy-9tkl) discuss neutron signatures of phonon polarization. [Grimes et al. (2026)](https://doi.org/10.1038/s41563-026-02737-w) report circular dichroism in ferroelectric BaTiO₃. None of these citations supplies a transfer function for the two equal-modulus displacement channels in diamond. Deriving and testing such a probe model is open.

The specific research questions here are the projection onto sublattice mass contrast, the three-phase inverse with its two-phase obstruction, and recovery under missing spectral weight. We found no exact match in the papers checked under *generalized flexibility matrix*, *phonon inverse moments*, *thermal diffuse scattering reconstruction*, *phonon eigenvector phases*, *mass disorder* and *circular dichroism*. A literature search cannot establish priority. The reconstruction was developed after the [frozen carbon test](texture-prediction.md) and uses simulated spectra. Its stringent [sensitivity to circular errors](self-calibration.md#the-signed-measurement-and-its-sensitivity) is a practical limitation.

## Reproduce

Install the [carbon dependencies](../data/carbon/README.md). The optional dense solve and figure need more resources than the routine checks. The figure also requires Matplotlib.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python research/zone_directions.py
python research/self_calibration.py
python research/two_phases.py
python research/diamond_lift.py
python research/twins.py
python research/polarimetry.py
python research/polarimetry.py --dense
python research/circular_figure.py
```
