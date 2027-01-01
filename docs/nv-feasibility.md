# Can one NV count an intact tetrahedron?

[Geometry](probe-radius.md) · [Limits of symmetry counts](shell-access.md) · [Spin calculation](../research/nv_feasibility.py) · [Independent checks](../tests/test_nv_feasibility.py)

**A conditional result for a dilute neighbourhood.** Four integrated RF transition strengths recover the heavy count on one tetrahedron in all 672 configurations below, even allowing independent Lorentzian linewidths up to 20 kHz. A second spectator or a 2% change of a single tensor can reverse a verdict. The required strengths have yet to be demonstrated on such a cluster. The calculation does not establish a measurement of bulk isotope order.

## Choose a tetrahedron that tolerates a degeneracy

In the [45-site ball](probe-radius.md#the-first-complete-tetrahedron) around a vacancy, choose the tetrahedron centred at $(1,3,3)$. Use the cubic coordinates of that enumeration, with nitrogen at the origin and the vacancy at $(1,1,1)$. The following three groups are subsets of the classes A, B and C of the [count estimator](shell-access.md). Here they are measured jointly on **one** probe.

| Channel | Carbon sites in units of $a/4$ | $d^2$ from vacancy | Count |
| --- | --- | ---: | --- |
| $X$ | $(0,2,2)$ | 3 | 0 or 1 |
| $Y$ | $(0,4,4)$ | 19 | 0 or 1 |
| $Z$ | $(2,2,4)$ and $(2,4,2)$ | 11 | 0, 1 or 2 |

An axial field leaves single-carbon frequencies equivalent under permutations. Even the full joint law of the twelve corresponding counts [can miss the target](shell-access.md). Tilt the field in the mirror plane exchanging the second and third cubic coordinates. The two $Z$ sites remain interchangeable, exactly as needed. For the other example in the geometry note this mirror exchanges the wanted $(-2,2,4)$ with the unwanted $(-2,4,2)$. The choice of tetrahedron matters. The symmetry here acts on axial spins and field by reflection combined with time reversal. The RF operator normal to the mirror changes sign, preserving its squared matrix elements.

### Which couplings belong at 3.89 Å?

The geometric radius is a poor proxy for hyperfine strength. Compare [Smeltzer, Childress and Gali, Table 1 and Fig. 4](references.md#Smeltzer2011), [Dréau et al., Table I](references.md#Dreau2012) and the [Takács and Ivády](references.md#Takacs2024) NV-2 calculation. Experimental entries are low-field electronic hyperfine splittings in MHz. The last column is the norm of the axial row of the averaged calculated tensor, a proxy for that splitting. All permutations belong to a row.

| Representative | $d^2$ | NV-2 indices | Smeltzer below 50 G | Dréau at 20 G | $\lVert A_{z:}\rVert$ (MHz) |
| --- | ---: | --- | ---: | ---: | ---: |
| $(-2,2,4)$ | 19 | 38–40, 42, 44–45 | 13.72(3) | 13.78(9) | 13.476 |
| $(0,4,4)$ | 19 | 41, 43, 46 | 12.78(1) | 12.8(1) | 12.762 |
| $(-2,0,2)$ | 11 | 17, 19–20, 22–24 | 4.2(1) combined | 4.12(8) combined | 4.475 |
| $(2,2,4)$ | 11 | 18, 26, 28 | same group | same group | 4.340 |
| $(0,0,4)$ | 11 | 21, 25, 27 | — | — | 1.065 |
| $(0,2,2)$ | 3 | 2–4 | — | — | 120.715 |

Assignments use theory and multiplicity. Neither experiment separated the two candidate families near 4 MHz in those tables. Assigning the 13.7 MHz family to the six $d^2=11$ sites would put it on the wrong shell. The first-shell scale also needs calibration. The first tensor in [Rao and Suter, Table I](references.md#Rao2016) gives an axial row norm of about 131 MHz. A mean short-range percentage error of about 3.8% in the [theory benchmark](references.md#Takacs2024) gives no sitewise guarantee.

**Registration.** Take $a=3.567$ Å. The rows of the transformation from cubic to NV coordinates are $(0,1,-1)/\sqrt2$, $(2,-1,-1)/\sqrt6$, $(-1,-1,-1)/\sqrt3$. This fixes the transverse convention by putting site $(0,2,2)$ on the negative $y$ side as in row 4 of [NV-2](https://ivadygroup.elte.hu/hyperfine/nv/index.html). Match ideal vectors to columns 3–5 of the relaxed coordinate file. Each closest row is within 0.23 Å and each runner-up beyond 1.33 Å. The matches use exactly rows 2–46. Row 1 is nitrogen. A radius cut on the entire file would also include row 2798 near the nominal vacancy. There is no surviving lattice site to register there. Use neither that row nor the tabulated distance column to construct the ball.

Read columns 6–11 as $xx,yy,zz,xy,xz,yz$. Rotate each tensor back to its representative, average over the six coordinate permutations, round to $10^{-6}$ MHz and restore symmetry. Repeating the 20 kHz displacement test directly on the 45 unaveraged tensors gives minimum slack 0.18987. Both versions use the same electronic structure calculation.

## A finite spectroscopy test

Include a spin-one NV⁻ electron, a spin-half ¹⁵N host, any subset of the four targets and at most one ¹³C among the 41 other sites. This gives $2^4(1+41)=672$ cases. Omit the remote bath. In MHz and mT, with spin matrices dimensionless, diagonalize

$$
H/h = 2870 S_z^2 + g_e \mathbf B\cdot\mathbf S
-\sum_i g_i\mathbf B\cdot\mathbf I_i
+\sum_i \mathbf S^\mathsf T A_i\mathbf I_i
+\sum_{i<j}\mathbf I_i^\mathsf T D_{ij}\mathbf I_j.
$$

Use $\mathbf B=(0,3,40)$ in the NV frame, $g_e=28.02495$, $g_C=0.010705$, $g_N=-0.004316$ and $A_N=\mathrm{diag}(3.65,3.65,3.03)$ MHz ([Qiu et al.](references.md#Qiu2021)). Use the direct nuclear dipole tensor $\mu_0 h g_i g_j(1-3\hat r\hat r^\mathsf T)/(4\pi r^3)$ with ideal positions and conversion to SI before returning to MHz. Electron-mediated mixing is included by diagonalization.

Take the middle $d$ levels, where $d$ is the nuclear Hilbert space dimension. The code checks at least 93% weight in the bare $m_s=-1$ manifold for each state. For positive frequency differences within this band, use the symmetrized off-diagonal spectral weight

$$
w_{ij}=\frac{2}{d}|\langle i|\partial_{B_x}(H/h)|j\rangle|^2,\qquad i<j.
$$

This includes electronic enhancement of nuclear transitions. Equal populations would give **zero net absorption**. These weights describe a fluctuation spectrum. Obtaining them from spin-resolved drive experiments would require calibrated transition probabilities, state preparation and readout. Optical dip depths cannot be substituted.

For one target carbon plus the host, the minimum spacings from the two in-window lines to **any** of the transitions of each of the 41 single spectator alternatives are 1.802, 0.286 and 0.102 MHz for $X,Y,Z$. Multi-carbon spectra need a separate check. Sum every line in each window and divide by the indicated isolated-site integral. The guard reuses $X$ and overlaps its main window. The calculation uses unrounded normalizers.

| Window | Centre (MHz) | Half-width (MHz) | Normalizer (MHz/mT)² |
| --- | ---: | ---: | ---: |
| $X$ | 112.350 | 2.000 | 0.839742 |
| $Y$ | 12.943 | 0.140 | 0.00766137 |
| $Z$ | 4.696 | 0.071 | 0.000574217 |
| Guard | 115.000 | 25.000 | 0.840124 |

For normalized areas $x,y,z,g$, return

$$
J=\mathbf1\{x>0.5\ \text{or}\ g>2.5\}+\mathbf1\{y>0.5\}+\operatorname{round}(z).
$$

For example, $X$ together with $(2,0,2)$ gives $x=0.000135$ but $g=2.969$. The narrow window alone would miss $X$. Field, windows and decision rule were chosen using these synthetic cases. The enumeration checks this finite model on that same set.

### How much error fits inside the decision margins?

Two **separate** perturbation models conserve each line's area. For arbitrary redistribution within $\pm\delta$ of its frequency, shrink and expand each integration window by $\delta$ to bound the integral. For an unshifted Lorentzian of half-width $b$, offset $u$ from a window of half-width $r$, the captured fraction is

$$
\pi^{-1}\operatorname{atan2}(2rb,u^2-r^2+b^2).
$$

It decreases with $b$ inside the window. Outside, it peaks at $\sqrt{u^2-r^2}$. Include zero width and all widths up to the stated maximum independently for each line. Sum the extrema to bound each channel. Taking the two opposite corners suffices by monotonicity of the first two decisions and the interval test for the third. For $X$ the signed score before multiplying by the true sign is $\max(x-0.5,g-2.5)$.

| Perturbation | Minimum slack for $X$ | $Y$ | $Z$ | Cases without guarantee |
| --- | ---: | ---: | ---: | ---: |
| None | 0.462 | 0.471 | 0.430 | 0 |
| Displacement ≤20 kHz | 0.462 | 0.190 | 0.430 | 0 |
| Displacement ≤30 kHz | 0.462 | 0.006 | −0.316 | 7 |
| Lorentzian FWHM ≤20 kHz | 0.462 | 0.381 | 0.221 | 0 |
| Lorentzian FWHM ≤50 kHz | 0.462 | 0.270 | −0.052 | 88 |

Thus either 20 kHz model separately tolerates additional absolute errors below **0.18 per normalized channel**. For $Z$ this requires errors below $1.04\times10^{-4}$ (MHz/mT)², about one part in 8,000 of the isolated $X$ signal. This is a demand on calibrated strength recovery. It says nothing about the photon budget. Nonpositive slack means a bound failed. The following controls actually change the count.

## Conditions that defeat the test

* **Two spectators.** Put ¹³C only at $(2,2,4),(2,0,2),(2,2,0)$. The true count is one. The rule returns two even for infinitely narrow lines.
* **Tensor calibration.** Occupy $(0,4,4)$ and $(2,2,4)$. Increasing just the first of these tensors by 2% changes the answer from two to one with the same windows. This tests a systematic calibration error, distinct from line broadening.
* **Probe selection.** Under independent filling $p$, the probability of at most one spectator is $(1-p)^{41}+41p(1-p)^{40}$. It is 92.5% at 1.1%, $1.11\times10^{-4}$ at 25% and $1.91\times10^{-11}$ at 50%. Even at natural abundance the probability of all four targets being heavy is only $0.011^4$. Selection on spectators can bias the desired fraction in a correlated sample. This calculation gives no assurance that spectator count can itself be screened reliably.

## What should be measured next?

1. **Register the strongly coupled sites.** [Zopes et al.](references.md#Zopes2018) demonstrated localization with a switched transverse field of about 2.5 mT and addressed contact coupling. Here the atoms lie within 4 Å of the vacancy. A point-dipole position fit would be especially risky. Fit full tensors on independently assigned single-site controls, sweep both signs of the tilt and check transfer to a held-out azimuth. Freeze new windows before testing multi-carbon probes.
2. **Measure sensitivity on the right cluster.** [Smeltzer et al.](references.md#Smeltzer2011) report nuclear resonances of 14.202(6) and 13.289(2) MHz for their A and B families near 510 G. Their E/F entry 4.719(2) MHz used one centre. Those are different operating conditions. [Mizuochi et al., Fig. 2](references.md#Mizuochi2009) measured first-shell two-spin coherence times of 22.0 ± 3.0 and 13.3 ± 1.1 μs in 8.4% material. These are not the linewidths of the present transitions. Vary pulse power, verify weak-drive scaling, reconstruct the weights with population and contrast corrections and bound residual leakage from the outer bath. Repeat on independently identified pairs, including the guard and two-spectator controls.
3. **Account for missing probes.** The [27-spin](references.md#Abobeih2019) and [50-spin](references.md#VanDeStolpe2024) mapping studies selected against carbon couplings above roughly 500 kHz ([methods](https://arxiv.org/pdf/1905.02095#page=6), [follow-up](https://arxiv.org/pdf/2307.06939#page=7)). Every target here exceeds that scale. Report failures and unassignable probes in the denominator. Without a validated sampling model even perfect readout on the retained subset leaves the bulk question open.

## Reproduction

The twelve tensor representatives are included. The optional final command checks the [author file](https://ivadygroup.elte.hu/hyperfine/nv/nv-2.txt), revision of 30 December 2023, SHA-256 `1304466103f5ce960d6f3de94d68ca0ef096ba13f64148a2bdbd297bbda57e19`. The numerical margins use double precision.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python research/nv_feasibility.py
python -m pytest -q tests/test_nv_feasibility.py
nvdata=$(mktemp)
curl -fL https://ivadygroup.elte.hu/hyperfine/nv/nv-2.txt -o "$nvdata"
python research/nv_feasibility.py --dataset "$nvdata"
rm "$nvdata"
```
