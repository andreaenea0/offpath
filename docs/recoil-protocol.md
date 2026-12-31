# Prospective numerical test of a thermal isotope-order bound

This protocol precedes the new site-covariance calculations. It is an internal prediction on existing carbon force fields. The [earlier exchange example](isotope-order.md#how-one-exchange-gives-the-wrong-sign) fixes both the sample and its ground truth. The test is neither blind nor a measurement.

## Observable chosen after checking prior work

Coherent phonon interference was measured by [Spalt et al.](https://doi.org/10.1103/PhysRevLett.60.1868) ([erratum](https://doi.org/10.1103/PhysRevLett.61.2819)). [Schülke](https://doi.org/10.1088/0022-3719/16/29/016) derived a related electronic off-diagonal sum rule. Here the input is the Fourier transform of the **inverse-mass-weighted ionic probability density**, normalised to unit total. The ideal mixed ionic recoil sum would give these coefficients. This test generates the coefficients directly from the nuclear position distribution. It does not test electronic scattering or an instrument.

Write $t=2\pi r/a$, $C=\prod_i\cos t_i$, $S=\prod_i\sin t_i$, $p=C-S$ and $D=1-C^2-S^2$. For $d=2,3$ evaluate the following polynomials by averaging their Fourier expansions over the input measure.

$$
P_d=p\sum_{j=0}^{d-1}\frac{\binom{2j}{j}}{4^j}(1-p^2)^j,
\qquad V_d=(4D/3)^d .
$$

Report the interval centred at the expectation of $P_d$, with radius the expectation of $V_d$ plus two allowances.

* Budget $10^{-6}$ absolute error in each nonconstant complex coefficient of the **normalised input density**. Multiply by the sum of absolute nonconstant Fourier coefficients of both polynomials. This is a stress test chosen in advance, not an instrument precision estimate.
* Bound reassignment between sites by twice the largest single-site Gaussian union bound for any Cartesian displacement exceeding $a/8$ in magnitude.

Divide both endpoints by $(1-\rho)/(1+\rho)$, with $\rho=12/13.00335483507$, to report the light-fraction difference at fixed 50:50 bulk composition.

## Fixed inputs and decision

Use `exchanged(8)`, 1,024 atoms, $\eta=+1/256$. Apply the repository's `sum_rule` to the PBE `gp8` and Phonix `mp-66` fields. Use their respective lattice constants. In the periodic repeat at Γ remove the three translations and compute the full quantum harmonic displacement covariance on every site, including zero point motion. Use 300 K and 1,200 K with the same harmonic fields. The hotter calculation is a stress test. Reject extra zero modes or unstable modes as inconclusive.

For **each** field predict that

1. At 300 K the $d=3$ interval contains the true order, excludes zero and has lower endpoint above $+0.001$.
2. At 300 K the $d=2$ interval contains zero.
3. At 1,200 K the $d=3$ interval contains zero.
4. Reflecting the distribution through the bond midpoint negates the interval. A 50:50 mixture of the distribution and its reflection gives an interval containing zero.

Count every miss, with no change of thresholds after calculation. Selection used the known isotope contrast and the scale of the [published diamond displacement parameter](https://doi.org/10.1107/S2053273313026600). The conditional sign test, rather than a prediction of the isotope labels, is the object of this check.
