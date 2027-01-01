# Can microwave saturation explain the first harmonic?

[OffPath](../README.md) · [Measured spectra](odmr.md) · [Response ambiguity](joint-harmonics.md) · [Calculation](../research/saturation.py) · [Tests](../tests/test_saturation.py)

The [two-harmonic construction](joint-harmonics.md) can explain the nominal 50% traces with unequal detected areas per centre. Could ordinary power broadening produce the discrepancy by itself? In an independent-transition model with shared relaxation rates, the normalized first Fourier magnitude stays below **0.126 at any microwave power**. Both plotted acquisitions give at least **0.224**. A separate [three-power test](#a-prediction-at-a-third-power) lets an experimenter check the saturation law without assuming isotope statistics or resolving the lines.

This is a retrospective test of a particular rate model. The empirical comparison treats each baseline-corrected, finite scan as a complete normalized spectrum. It gives no evidence by itself for isotope order.

## Peak heights and areas

[Simanovskaia et al.](https://doi.org/10.1103/PhysRevB.87.224106) measured the microwave dependence of the central resonance and nearest-neighbour ¹³C satellites in natural diamond at zero field. Their Table I gives saturation Rabi frequencies of 0.039(7) and 0.03(1) MHz respectively. In sample W5 a satellite-to-central **peak contrast** ratio of 3.0(3)% exceeded their population estimate of 1.65%. They discuss strain broadening. Neither the peak ratio nor the saturation frequencies calibrate **integrated** areas at 472 mT in enriched material.

[Jensen et al.](https://doi.org/10.1103/PhysRevB.87.014115) derive a pumped two-level Lorentzian ([Appendix A, Eqs. A2–A4](https://arxiv.org/pdf/1210.5574#page=9)). Extend this law independently to each transition of the [spin calculation](nv-parity.md#a-detuning-resistant-statistic). Let $m=|\langle f|S_+/\sqrt2|i\rangle|^2$ and let $s\ge0$ denote the saturation parameter for unit strength, proportional to microwave power at fixed pumping. Up to common factors we have

$$
\text{height}=\frac{s m}{1+s m},\qquad
\text{HWHM}=\gamma\sqrt{1+s m},\qquad
\text{area}\propto\frac{s m}{\sqrt{1+s m}} .
$$

Here $\gamma$ is the homogeneous half-width at zero power. The area formula follows by integrating the Lorentzian. The model uses equal initial populations within each first-shell count $K$, common rates and frequency-independent drive. It omits redistribution among transitions that share a level. At strong drive or for overlapping transitions this independent-line approximation may fail.

## A bound over the entire power range

Put $u=s/(1+s)$, $x=2\pi\gamma\sqrt{1+s}/A$, $A=131.14$ MHz and

$$
d(u,m)=\sqrt{1-u+u m},\qquad Q(u,m)=m/d(u,m).
$$

The quantity $Q$ is the line area relative to a unit-strength line. For the zero-power limit use the ratio of the two linear-response slopes. If $p_j$ is the probability of the initial state for line $j$, including its shell probability, and $z_j$ its unit phasor at $1/A$, then

$$
C_1=
\frac{\sum_j p_j z_j Q(u,m_j)\exp[-x d(u,m_j)]}
     {\sum_j p_j Q(u,m_j)} .
$$

The exponential is the Lorentzian Fourier transform. Any further common additive frequency kernel multiplies this expression by a number of modulus at most one. A convex mixture of spectra preserves a uniform upper bound, since the normalized mixture reweights each component by its total area. This permits spatial variations in power and width provided the specified isotope and spin mixture holds within each component.

**Physical strengths.** [The spin code](../research/nv_parity.py) returns $w_{fi}=m_{fi}/r_i$, where $r_i$ sums the strengths from $i$ into the upper band. We allow $0.97w_{fi}\le m_{fi}\le w_{fi}$ independently. To justify this range, treat the electron Zeeman and zero-field terms as the unperturbed operator. In MHz the remaining operator has norm at most

$$
v=\tfrac32(|A_{xx}|+|A_{yy}|+|A_{zz}|+2|A_{xz}|+\gamma_C B)<900 .
$$

Each spin-half component has norm $1/2$ and there are at most three nuclei. The distances from the middle and upper unperturbed bands to their nearest other bands exceed 10,350 and 16,090 MHz respectively. By the eigenvalue perturbation bound, a normalized middle eigenstate has norm outside its bare band at most $a=900/(10350-900)$, by projecting its eigenvalue equation onto the other bare bands. Similarly a bare upper vector of unit norm has projection outside the perturbed upper band at most $b=900/(16090-900)$, by projecting onto the other perturbed bands. Equal rank gives the same leakage in the reverse direction, since the overlap matrix and its adjoint have identical singular values. The normalized raising operator maps the bare middle band isometrically into the bare upper one, and maps its complement into the upper band's orthogonal complement. Thus

$$
1\ge r_i\ge\left(\sqrt{1-a^2}\sqrt{1-b^2}-ab\right)^2>0.976 .
$$

**Covering the continuum.** On $u\in[l,h]$, $x\in[c,e]$, write $\rho=0.97$. For $m\in[\rho w,w]$ the Fourier amplitude lies in

$$
\left[\rho Q(l,w)e^{-e d(l,w)},\quad Q(h,w)e^{-c\sqrt\rho\,d(h,w)}\right].
$$

Indeed $Q$ increases with both arguments, $d$ decreases with $u$ and increases with $m$, and $d(u,\rho w)\ge\sqrt\rho\,d(u,w)$. The denominator uses the lower area $\rho Q(l,w)$. Zero strengths can be removed. The numerator is bounded by the modulus of the sum at the amplitude midpoints plus the sum of the half-ranges, all with the corresponding $p_j$ weights. The replay uses 24 intervals in $u$, 48 in $x$ up to 20, and a final interval to infinity with lower Fourier amplitude zero. The enclosure covers points between the grid boundaries. Eigensolves and arithmetic use floating point without explicit roundoff enclosure.

**Occupancy uncertainty.** In addition to equiprobable isotopes, let each of the three sites independently contain ¹³C with any probability from 0.4 to 0.6. For fixed count $K$, all choices of occupied sites are equivalent by the axial threefold symmetry. The count law is affine separately in each probability, so it is a convex combination of the corner laws. Only four distinct corners remain after permutation. This range is a sensitivity assumption, not a reported composition error.

## Comparison with the archived coefficients

For each field we use the [324 tensor scenarios](joint-harmonics.md#what-changes-when-the-tensor-varies) and the minimum over four [baseline reductions](odmr.md#extraction-and-reproduction). The field values for Fig. 3 are sensitivity endpoints. No interpolation in field or tensor is asserted. The tabulated ceilings are rounded up and observed minima down.

| Parker et al., preprint | Field (mT) | Observed minimum | Ceiling at 50% | Ceiling at 40–60% | Required lost area |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fig. 2(b) | 472.0 | 0.23284 | 0.10556 | 0.12557 | ≥8.70% |
| Fig. 3 | 472.1 | 0.22439 | 0.10555 | 0.12556 | ≥8.07% |
| Fig. 3 | 473.0 | 0.22439 | 0.10547 | 0.12547 | ≥8.08% |

If the only remaining discrepancy is arbitrary loss of nonnegative spectral area, an observed modulus $c$ and the wider ceiling $U$ require a lost fraction of at least $(c-U)/(1+c)$. This follows from $c(1-\delta)\le U+\delta$. The scans have limited frequency windows and signed baseline residuals. The final column is a conditional requirement, not a measurement of missing area. Other mechanisms include optical selection, nonuniform nuclear populations, interactions between transitions, other spins and shell-dependent broadening.

## A prediction at a third power

The following test allows **arbitrary fixed response weights**, isotope correlations, and different saturation scales. At fixed optical conditions measure the unnormalized, full integrated contrast $I(P)$ in common units. The independent Lorentzian model implies

$$
F(P)=I(P)/P=\sum_j a_j(1+b_jP)^{-1/2},\qquad a_j>0,\quad b_j\ge0.
$$

Choose three powers $0<P_1<P_2<P_3$ and withhold the middle scan. Define

$$
\lambda=\frac{P_3-P_2}{P_3-P_1},\quad
h(t)=\frac{t}{\sqrt{\lambda t^2+1-\lambda}},\quad
t_0=\sqrt{P_1/P_3},\quad T=\frac{F(P_3)}{F(P_1)} .
$$

Then $t_0\le T\le1$ and

$$
h(t_0)+\frac{T-t_0}{1-t_0}\left[1-h(t_0)\right]
\le\frac{F(P_2)}{F(P_1)}\le h(T).
$$

Weight the lines by their fractional contribution at $P_1$. The endpoints give the mean of $t_j=\sqrt{(1+b_jP_1)/(1+b_jP_3)}$. The middle ratio is the mean of $h(t_j)$. The chord and tangent bounds for concave $h$ give the interval. One saturation scale attains the upper endpoint. A mixture of the limiting scales zero and infinity approaches the lower endpoint.

For example, **hypothetical** areas 1 and 4.5 at powers 1 and 9 force the area at power 4 into $[2.5,2.744]$ after outward rounding. The [function](../research/saturation.py) `held_out_area` takes linear powers, not dBm. Fix scan windows, gain, collection geometry, field and optical intensity, include the wings and assess measurement uncertainty before interpreting a violation. The two published figures lack the three calibrated absolute areas needed for this test.

```sh
python research/saturation.py
python -m pytest -q tests/test_saturation.py
```
