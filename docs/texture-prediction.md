# Prospective test · polarization with equal isotope fractions on both sites

**Freeze before the new folded-point calculations.** Assign the isotope at A by the sign of $\cos(2\pi R_y/a)$ and at B by $\cos(2\pi R_z/a)$, using the same fcc cell origin $R$ for both. Take positive as ¹²C, negative as ¹³C. This is a periodic eight-atom texture. Both sublattices are exactly 50:50, yet their pair correlations differ. The comparison exchanges the two modulation axes. The control uses the same $y$ modulation on both sites.

Use $q_\ast=(0,8,15)/16$ in conventional units of $2\pi/a$. Fold the chemical force field at $q_\ast$, $q_\ast-Y$, $q_\ast-Z$ and $q_\ast-Y-Z$, with $Y=(0,1,0)$ and $Z=(0,0,1)$. Weight by the site masses 12 and 13.00335483507 u in real space. Project each unit, mass-weighted eigenvector onto the original $q_\ast$ sector, **without renormalising**. Write $l_j$ for the $y$ component of the sum of $\operatorname{Im}(e_s^\ast\times e_s)$ over the two projected sites. Use all 24 modes.

## Quantities and decision

For **each** calculation require

* $0.080 < \sum_j \nu_j^2 l_j < 0.125$ THz².
* The maximum of $B$ exceeds 0.15 and its minimum is below −0.18, with the positive maximum at a lower frequency than the negative minimum. Here $B(f)=\sum_j l_j\exp[-(f-\nu_j)^2/(2s^2)]$ with $s=0.25$ THz, unit peak height, tested at $f=32+0.005i$ THz for integers $0\le i\le1000$.
* As separate symmetry checks, exchanging the modulation axes must negate the curve and the common-axis control must vanish to within $10^{-6}$ at every grid point.

Use direct Quantum ESPRESSO DFPT at 3.576324 Å, unshifted grids, `tr2_ph=1d-12`, with two PBE representations.

| Carbon potential | Electronic grid | Wave / density cutoff (Ry) |
| --- | ---: | ---: |
| `C.pbe-mt_gipaw.UPF` | 8³ | 80 / 320 |
| `C.pbe-n-kjpaw_psl.0.1.UPF` | 6³ | 55 / 440 |

**Selection and dependence.** Five previously explored finite fields suggested these intervals. The norm-conserving $q_\ast$ block already exists as `tp`. By symmetry its mirror partner carries related information. The other three norm-conserving requests and all four PAW requests are new. No fitted interpolation enters this test. Count both outcomes, including failures. A nonconvergent response is inconclusive. The two calculations share a code and functional. The smoothing width is a numerical resolution test. There is no physical linewidth or claim that this texture has been grown.
