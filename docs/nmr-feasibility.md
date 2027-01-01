# Can seven NMR measurements resolve the predicted effect?

[OffPath](../README.md) · [Spin model](dipolar.md) · [Clustering bound](pair-nmr.md) · [Calculation](../research/nmr_feasibility.py) · [Tests](../tests/test_nmr_feasibility.py)

The proposed test separates the **predictions** of independent half occupation and the perfect two-and-two rule. It cannot certify the rule. Other textures can have [exactly the same entire angular curve](domains.md). Here we ask whether the predicted separation itself survives experimental errors.

Two combinations of the same seven line variances address different uncertainties. One cancels a common extra variance. The other tolerates an arbitrarily misregistered but rigid frame. **If enrichment and extra variance are both free, even an exact continuous rotation scan has an ambiguity.**

## An external check in diamond

[Lefmann et al.](https://doi.org/10.1103/PhysRevB.50.15623) measured pure ¹³C diamond. [Jensen, Sec. III B and Table III](https://arxiv.org/pdf/cond-mat/9501039#page=20), [published in 1995](https://doi.org/10.1103/PhysRevB.52.9611), reports their experimental second moments alongside rigid-lattice predictions. The entries below are **rms widths** $\sqrt{M_2}$ in kHz. The reported 8.5 kHz [111] peak separation is a different observable.

| Pure ¹³C | [100] | [110] | [111] |
| --- | ---: | ---: | ---: |
| Experimental values in Table III | 2.1 | 4.5 | 5.0 |
| Theory in Table III | 1.3710 | 3.4294 | 3.8800 |
| Independent lattice sum with Jensen's inputs | 1.37101 | 3.42933 | 3.87992 |

Take $a=3.5666$ Å and $|\gamma|=6726.1$ rad s⁻¹ Oe⁻¹ in the source convention, or $6.7261\times10^7$ rad s⁻¹ T⁻¹. The calculation uses the [ordered-pair factor $9/16$](dipolar.md#what-the-second-moment-counts), dividing angular frequencies by $2\pi$ before squaring. The theoretical widths agree within 0.003% at the finite-sum centres. This tests the spin normalization, SI conversion and lattice geometry.

**The experimental discrepancy survives arbitrary angular misregistration and any common convolution of finite variance.** In a pure cubic crystal the dipolar second moment lies between its [100] and [111] values for every field direction. Even allowing ±0.05 kHz per displayed experimental width, the measured span is at least $4.95^2-2.15^2=19.88$ kHz². The model span including the lattice tail is below 13.18 kHz². A common convolution adds the same variance to both lines. The unexplained difference exceeds **6.70 kHz²**. The rounding allowance is not an experimental confidence interval.

Jensen discussed impurities and repetition rate. [Schaumburg et al.](https://doi.org/10.1006/jmra.1995.1029) also measured orientation-dependent line shapes in enriched diamond. The [hyperpolarized spectra of Parker et al., p. 2](https://ciqm.harvard.edu/uploads/2/3/3/4/23349210/parker2019.pdf#page=2) give an rms estimate of $8.26\pm0.09$ kHz for the 100% sample and caution about other broadening at lower enrichments. Hyperpolarization and nonuniform detection can change spin weights. None of these comparisons establishes the necessary accuracy for a calibrated half-enriched specimen. The historical residual is a warning, not a universal noise floor.

## Two ways to use the same seven directions

Compute the second central moment in ordinary frequency units separately for each complete, area-normalized absorption line. Let $A$ be the average over the three axes of an orthonormal frame and $B$ the average over its four unoriented body diagonals. In the crystal frame use

$$
G=B-A,\qquad I=\frac{2A+3B}{5}.
$$

With the [nominal carbon inputs](dipolar.md#scale-check-and-experimental-limits) $a=3.567$ Å and $|\gamma|/(2\pi)=10.705$ MHz/T, let subscript zero denote independent half occupation. The bounds use the infinite lattice and all perfect textures.

| Statistic | Reference in kHz² | Fractional reduction for the rule | Insensitive to |
| --- | ---: | ---: | --- |
| $G$ | 6.58283 | 2.24% to 3.34% | A common additive variance |
| $I$ | 4.88893 | 3.52% to 3.69% | A common rotation of the seven directions |

The second row applies the [absolute Fourier coefficient bound](dipolar.md#why-no-stacking-sequence-can-escape-the-intervals) to $B+(2/3)A$ and multiplies by $3/5$. The reference and physical unit conversions are approximate. The fractional inequalities use rational bounds.

### A registration-independent average

For any unit bond vector $u$, the two direction families have mean $(\mathbf n\cdot u)^2=1/3$. Put $z=\sum_j u_j^4$ in the measurement frame. Their means of $(\mathbf n\cdot u)^4$ are respectively $z/3$ and $(3-2z)/9$. The weighted average in $I$ is exactly $1/5$. Each squared dipolar factor therefore contributes $1-6/3+9/5=4/5$, whatever the bond orientation. This is the degree-five [14-node Lebedev rule](https://people.math.sc.edu/Burkardt/datasets/sphere_lebedev_rule/lebedev_005.txt) with antipodal directions identified.

Consequently $I$ equals the spherical mean for **any** isotope texture, even a single anisotropic domain. It tolerates a common rotation of the whole frame. Independent errors in its seven positions can still bias it. An independent convolution of variance $v$ shifts $I$ by $v$.

### What misalignment does to the difference

For a cubic response, including a cubic domain average, the [quartic formula](dipolar.md#why-the-entire-averaged-curve-agrees) gives for a rigid frame rotation $R$

$$
G_R=f(R)G,\qquad f(R)=\frac{5\sum_{ij}R_{ij}^4-9}{6}.
$$

Indeed $A_R=B+(A-B)(\sum_{ij}R_{ij}^4-1)/2$ and $I_R=I$. For rotation angle $\delta$ in radians,

$$
0\le 1-f(R)\le\frac{20}{3}(1-\cos\delta)\le\frac{10}{3}\delta^2 .
$$

Use $\sum R_{ij}^4\le3$ and $3-\sum R_{ij}^4\le\sum_i(1-R_{ii}^4)\le4(3-\mathrm{tr}\,R)$. An axial rotation gives $1-f=(5/6)\sin^2(2\delta)$, attaining the leading quadratic coefficient. This bound on $G$ requires a cubic response. The invariant $I$ does not.

## An exact calibration ambiguity

Consider any cubic average of a perfect texture at 50% ¹³C. Let $g=1-G/G_0$ and $i=1-I/I_0$. Independent occupation at fraction $p$ scales both ideal moments by $2p$ relative to half occupation. Choose

$$
p=\frac{1-g}{2},\qquad v=(i-g)I_0.
$$

The independent model at $p$ has the **same entire angular second moment** as the perfect target with an added common variance $v$. Both $G$ and $I$ agree, and these determine the cubic curve. The table guarantees $0.4833<p<0.4888$ and $v>0$. This comparison keeps the lattice constant fixed. A change in known $a$ rescales the independent reference through $a^{-6}$.

For the [X texture](dipolar.md#a-smaller-periodic-example) averaged over the cubic group, the required independent fraction is about **48.336%** and the extra rms width on the perfect side is about **97 Hz**. No equality of the complete lines or their higher moments is implied.

## A reproducible error budget

The following numbers are **design assumptions**. Suppose the ideal variance scale in either hypothesis has a relative error bounded by $s$. For the independent reference, uncertainty of ±0.001 in fraction alone accounts for $s=0.002$ near half occupation. Include lattice and frequency calibration separately if uncertain. The perfect hypothesis itself requires exactly half occupation.

Let $e_A,e_B$ bound absolute errors in the separately averaged family variances after background processing. Allow a residual family-dependent broadening difference of magnitude at most $u_G$ for $G$, or an error at most $u_I$ in the subtracted weighted variance for $I$. All are in kHz². Define

$$
E_G=e_A+e_B+u_G,\qquad
E_I=0.4e_A+0.6e_B+u_I.
$$

Write $X_0^-,X_0^+$ for lower and upper lattice bounds on the nominal reference. Put $d_G=0.0224$, $d_I=0.0352$, $\ell_G=10\delta^2/3$, $\ell_I=0$. A sufficient separation margin in kHz² is

$$
m_X=X_0^-(1-s)(1-\ell_X)-X_0^+(1+s)(1-d_X)-2E_X .
$$

It compares the smallest allowed independent observation with the largest allowed perfect one. For $G$ assume cubic responses and $\ell_G<1$. A positive margin separates the two hypotheses under the specified bounds. A negative margin leaves this check inconclusive. The errors are deterministic bounds, with no assumption that repeated measurements average them away.

| Statistic | Frame rotation at most | Residual variance allowance | Margin in kHz² |
| --- | ---: | ---: | ---: |
| $G$ | 0° | $u_G=0.020$ | +0.0412 |
| $G$ | 2° | $u_G=0.020$ | +0.0145 |
| $G$ | 3° | $u_G=0.020$ | −0.0188 |
| $I$ | Arbitrary rigid rotation | $u_I=0.060$ | +0.0128 |

Each row takes $s=0.002$ and $e_A=e_B=0.010$ kHz². Near the independent reference these family errors correspond to about 5 Hz and 2 Hz in rms width. As a sensitivity check, a spurious symmetric pair of lines at ±20 kHz carrying just $3\times10^{-5}$ of total area shifts a 7.5 kHz² variance by about 0.0118 kHz². Acquisition-window convergence, baseline uncertainty, incomplete excitation, dead time and satellite assignment all matter. A fitted FWHM alone gives no such bound.

**If the seven positions drift separately**, let $\eta$ be their largest angular error in radians after removing a common rotation. For any texture, the powder statistic can change by at most $(35/4)I\eta$. The absolute angular derivative of a single squared dipolar factor is $12\sqrt{t(1-t)}|1-3t|$ with $t=\cos^2\alpha$ for bond angle $\alpha$. Its maximum is below 7, by checking $t=(11\pm\sqrt{73})/24$ and the endpoints. All physical pair weights are nonnegative and their sum is $5I/4$. Already at $\eta=0.02^\circ$ the conservative bound reaches about 0.015 kHz² near the independent reference. If that uncertainty is additional to the table, the last row no longer guarantees separation.

## A false positive for the clustering test

The [pair-correlation inequality](pair-nmr.md) gives a **necessary** increase of $D=A-0.04065B$ when the nearest fcc sign correlation $\rho$ is large. At half occupation the increase exceeds $(12\rho-5.96)C/2$. Write $c=0.04065$. Even in an independent crystal a common variance adds $(1-c)v$ and a rigid frame error adds $(3+2c)(1-f)G_0/5$. The two columns below give separate errors that reach the numerical floor of the inequality. Slightly larger errors cross it.

| Assumed lower bound on $\rho$ | Floor in kHz² | Common extra rms width alone | Rotation about [100] alone |
| ---: | ---: | ---: | ---: |
| 0.50 | 0.00252 | 51 Hz | 0.78° |
| 0.55 | 0.04031 | 205 Hz | 3.13° |
| 0.60 | 0.07810 | 285 Hz | 4.37° |

A large $D$ alone cannot infer clustering. An independently established lower bound on $\rho$ can instead predict a minimum $D$ to check against calibrated bulk data.

Run `python research/nmr_feasibility.py` and `python -m pytest -q tests/test_nmr_feasibility.py`. The tests evaluate all seven directions directly for noncubic bond sets, rotated cubic responses and both sources of false positives.
