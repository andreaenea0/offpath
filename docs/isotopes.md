# Which carbon site is heavier?

[OffPath](../README.md) · [Disorder and correlations](isotope-order.md) · [Bibliography](references.md) · [Prediction before the check](https://github.com/andreaenea0/offpath/blob/4a39a8b046eabfa76c3fe8ce0395dab5b52cfa65/docs/carbon-prediction.md) · [DFPT data and inputs](../data/carbon/README.md) · [Replay](../research/carbon.py) · [Proof code](../src/offpath/weyl_proof.py)

Imagine two perfectly ordered crystals. In one, every A site in diamond is ¹²C and every B site is ¹³C. In the other, exchange the two isotopes. Fix the same oriented axes in both. **Every phonon frequency is identical at every wavevector. The handed motion of an isolated mode reverses.** We find two families of Weyl crossings away from the standard path, with opposite charges in the two assignments at the same wavevector.

This is a harmonic prediction for an ideal structure. Only the two nuclear masses change. The force constants come from electronic-structure calculations with chemically identical sites. Perfect atomic isotope order is an assumption. The crossings have **positive** frequencies and say nothing about a new instability of diamond.

![A section through the first Brillouin zone, a frequency cut through both Weyl points and the reversed motion of the fourth branch at a separate test point.](figures/isotopes.png)

**a** Sixteen of the 48 verified points projected onto the $q_y,q_z$ plane, with $|q_x|<10^{-5}$. Horizontal is $q_y$. The line near W joins the two representatives. **b** The same cut through branches 2–4. A dispersive branch meets two nearly flat branches in succession. Panels a and b use the PBE $8^3$ phonon mesh. **c** A separate direct PBE calculation at the star. The curves are projections of the mass-weighted orbits onto the plane normal to the first assignment's angular momentum, at a common scale. The rows exchange isotope assignments. Colours denote charge in a–b and the sign of $L_y$ in c. [Figure source](../research/isotope_figure.py)

## A test on a new wavevector

We selected $q_\ast=(0,8,15)/16$ in units of $2\pi/a$ from three exploratory interpolations. The [frozen protocol](carbon-prediction.md) then specified the fourth branch, four inequalities and two electronic-structure setups. Both subsequent calculations used direct linear response at the selected point, $8^3$ electronic sampling and 80/320 Ry cutoffs. The nearest neighbouring branch limits the separation $\Delta$.

| Calculation | $\nu_4$ (THz) | $\Delta$ (THz) | $L_y/\hbar$ | $L_z/\hbar$ |
| --- | ---: | ---: | ---: | ---: |
| Required in each calculation | (29, 32) | > 0.8 | > 0.70 | < −0.20 |
| PBE | 29.7122 | 1.2317 | +0.8508 | −0.3596 |
| LDA | 30.6328 | 1.2915 | +0.8465 | −0.3428 |

For unit mass-weighted eigenvector $e$ and motion proportional to $\exp(-i\omega t)$, the angular momentum per added excitation is

$$
\mathbf L/\hbar=\operatorname{Im}\sum_s e_s^\ast\times e_s .
$$

The component along $x$ is below $10^{-6}$ in magnitude. Exchanging the masses reverses all three components. Giving both atoms mass 12 makes the signal vanish. The assignment reversal and the equal-mass control follow from symmetry. The magnitude, separation and frequency were the predictive tests. This is a within-workflow check at a selected point. It neither measures angular momentum experimentally nor determines the charge of a crossing from a single polarization.

## Why ordinary spectra cannot distinguish the assignments

Let $S$ exchange the two three-component blocks, $K$ denote complex conjugation and $H_0$ denote the equal-mass dynamical matrix in the periodic gauge. Inversion about the bond midpoint exchanges A and B and reverses the cell index. Real force constants give $H_0(-q)=H_0(q)^\ast$. Thus $S H_0(q)^\ast S=H_0(q)$. The replay checks this identity on the coefficients before introducing an isotope contrast.

Writing $R=\mathrm{diag}(1,1,1,\sqrt{\rho},\sqrt{\rho},\sqrt{\rho})$ with $\rho=m_{12}/m_{13}$ gives

$$
H_{AB}=R H_0 R,\qquad H_{BA}=S H_{AB}^\ast S .
$$

Consequently $e\mapsto Se^\ast$ at fixed $q$. All eigenvalues agree, while the Berry curvature of each isolated band or gapped subspace changes sign. There is no contradiction with time reversal in a single assignment. It maps $q$ to $-q$ and reverses the orientation of the enclosing sphere as well, so those two nodes have equal charges. The two isotope arrangements are related by spatial inversion. The signs compare them in a common frame. No physical switching protocol is assumed.

**Even scalar intensity can be blind.** Consider the coherent one-phonon amplitude for real site weights $b_s$ that follow the isotopes, including any mass factors, with $\tau_A=0$ and $\tau_B=\tau$.

$$
F(Q)=b_A Q\cdot e_A^\ast+b_B e^{i Q\cdot\tau} Q\cdot e_B^\ast .
$$

After the exchange $F'(Q)=e^{iQ\cdot\tau}F(Q)^\ast$, up to a common mode phase. Thus $|F|^2$ agrees at every reciprocal translation. At a degeneracy compare the sum over the multiplet. The replay checks this with unequal real weights for all six modes at $q_\ast$ and 35 reciprocal translations. The argument does not cover complex resonant weights or probes sensitive to circular polarization. A test of the **sign** needs an oriented sample and a polarization-sensitive observable. Matrix elements for such an experiment remain to be calculated.

## What permits the middle gap to close?

In the light-first convention write $H_0$ in blocks as

$$
H_0=\begin{pmatrix}A&B\\B^\dagger&A^\ast\end{pmatrix}.
$$

Let $a_1\le a_2\le a_3$ be the eigenvalues of $A$ at a fixed wavevector. Let $\lambda_i=\nu_i^2$ be the sorted eigenvalues after mass weighting. Cauchy interlacing applied to the two principal submatrices $A$ and $\rho A^\ast$ yields

$$
\lambda_3\le \rho a_3,\qquad \lambda_4\ge a_1,\qquad
\lambda_4-\lambda_3\ge a_1-\rho a_3.
$$

If $a_1>0$, a necessary condition for a 3–4 crossing is $a_3/a_1\ge m_{13}/m_{12}\simeq1.08361$. This bound is independent of the intersite block $B$. For a positive scalar onsite block and forces coupling only opposite sublattices, the middle gap must stay open. Changing the mass alone in such a reduced model cannot reproduce the second family.

At the computed 3–4 representatives the five ratios range from **1.456 to 1.466**. Replacing $A$ by its scalar trace average and $A^\ast$ likewise at each of those points would force a squared-frequency gap of **at least 72 THz²** even with arbitrary $B$. This is a pointwise diagnostic. It does not imply that anisotropy alone creates a Weyl point.

## What survives a change of calculation?

Coordinates below are conventional Cartesian fractions of $2\pi/a$. The first component of each representative is within $10^{-7}$ of zero. The charge is that of the subspace below the indicated gap for the light-first assignment. PBE and LDA are different electronic approximations. The PBE grids share a pseudopotential, so the five models are not five independent experiments.

| Force field | $(q_y,q_z)_{23}$ | THz | Tilt | $(q_y,q_z)_{34}$ | THz | Tilt |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| Phonix mp-66 | (0.55961, 0.85703) | 28.751 | 0.998 | (0.66083, 0.76310) | 30.023 | 0.979 |
| PBE $4^3$ electronic, $6^3$ phonon | (0.52827, 0.91229) | 28.506 | 0.921 | (0.62432, 0.82701) | 29.828 | 1.101 |
| LDA $4^3,6^3$ | (0.53431, 0.90173) | 29.334 | 1.019 | (0.63842, 0.80892) | 30.779 | 1.152 |
| PBE $4^3,8^3$ | (0.55966, 0.86835) | 28.668 | 1.082 | (0.64592, 0.79504) | 29.943 | 1.119 |
| PBE $6^3,6^3$ | (0.55328, 0.87457) | 28.463 | 1.089 | (0.65743, 0.78453) | 29.760 | 1.064 |

All five yield **−1 for 2–3** and **+1 for 3–4**. With the local doublet written $w\cdot p\, I + (V p)\cdot\sigma$, the tilt is $\|V^{-T}w\|$. Both sides of the type-I/type-II boundary at 1 occur in the table. The precise positions and cone types are sensitive to interpolation, sampling and functional. The small boxes used to certify a particular model are **not** uncertainties on crystal properties.

For each field we recompute and certify all 24 tetrahedral images of each representative separately. This avoids inferring exact point symmetry from decimal input. The boxes lie strictly inside the first fcc Brillouin zone. After undoing each signed permutation their coordinates satisfy $|x|<0.0001$, $0.50<y<0.71$, $0.71<z<0.95$ and $|x|+y+z<1.50$. The 24 signed permutations with sign product +1 give distinct sectors, since the positions and signs of the two larger components fix the operation. None lies on Γ–X–U or K–Γ–L–W–X or their cubic images. Each gap contributes 12 charges of each sign. These are **at least 48 distinct nodes per field**. The search does not exclude other nodes.

The uncorrected fields above reproduce their input meshes up to coefficient rounding. The largest isotropic translational residual at Γ is 6.36 THz². Subtracting the residual on both diagonal onsite blocks before mass weighting preserves the charge at both representatives in every field. This check is local. We make no global stability claim.

## Direct tests around the crossings

A second calculation can miss a node simply because its position moves. We therefore located small gaps adaptively and ran `ph.x` at the centre and each of six surrounding points. Only the matrices at the six vertices enter the flux. No Fourier interpolant is used for these fluxes. The LDA comparison uses an expanded cell under substantial tensile stress. The PBE tests use the PBE equilibrium lattice parameter.

| Gap, setup | Centre $(q_y,q_z)$ | Radius | Centre gap (THz) | Smallest vertex gap (THz) | Flux / $2\pi$ | Min link | Max face (rad) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2–3, LDA | (0.552224, 0.897418) | 0.010 | 0.00153 | 0.14047 | −1 | 0.469 | 1.098 |
| 3–4, LDA | (0.630284, 0.834475) | 0.010 | 0.00559 | 0.13592 | +1 | 0.461 | 1.159 |
| 2–3, PBE | (0.553400, 0.871500) | 0.012 | 0.00377 | 0.12444 | −1 | 0.447 | 1.142 |
| 3–4, PBE | (0.657000, 0.783000) | 0.014 | 0.02256 | 0.26363 | +1 | 0.157 | 1.399 |
| 3–4, PBE, rotated | (0.659227, 0.780923) | 0.005 | 0.01358 | 0.03587 | +1 | 0.618 | 0.979 |

Following the gauge-invariant links of [Fukui, Hatsugai and Suzuki](https://doi.org/10.1143/JPSJ.74.1674), for an outward triangle multiply the determinants of the three cyclic frame overlaps and take the **negative** principal phase. The link column gives the minimum singular value of any overlap between the lowest $j$ eigenvectors at adjacent vertices. Small values warn of poor sampling. The fourth row prompted a smaller octahedron rotated 45° about $x$. Every flux reverses with the isotope assignment and is zero for equal masses. Separate interpolant checks use 128 and 512 faces at radii 0.006 and 0.018 around each representative.

A closed discrete mesh can return an integer even if it undersamples the curvature. These direct calculations support the interpretation but cannot certify a zero gap between samples. The next discriminating numerical test is a dense direct surface at larger electronic cutoffs and a different pseudopotential family. Partial isotope order and anharmonic linewidths would require separate calculations.

## How the local proof works

[Locator and flux](../src/offpath/weyl.py) · [Interval verifier](../src/offpath/weyl_proof.py) · [Analytic tests](../tests/test_weyl.py)

The fixed-point test follows [Krawczyk](https://doi.org/10.1007/BF02234767) and uses [Arb ball arithmetic](https://doi.org/10.1109/TC.2017.2690633).

1. Use a floating-point doublet to choose two coordinates. For $D=H(t)-\lambda I$ let $C$ be the complementary principal block. Put the selected coordinates first. Stack $I_2$ above $-C^{-1}D_{21}$ to form $Z$. The Schur complement $Z^\dagger D Z$ vanishes exactly at a double eigenvalue in this chart. The inertia of $C$ fixes the band index. Successive leading minors determine the pivot signs. A two-dimensional pivot of negative determinant contributes one negative eigenvalue.
2. Take the four real components of the Schur complement in the order $\sigma_x,\sigma_y,\sigma_z,I$ to form $F$. Its derivative is the same projection of $Z^\dagger(\partial D)Z$ since the lower rows of $DZ$ vanish. All values and derivatives are enclosed with Arb at 112 bits using the stored binary64 coefficients as exact inputs.
3. For a centre $x_0=(t,\lambda)$ use radii $r=(10^{-8},10^{-8},10^{-8},10^{-5})$ with the last in THz². Let $B$ be an invertible, approximate inverse Jacobian at the centre and $J(X)$ an enclosure on the box. Verify for every row

$$
|(BF(x_0))_i|+\sum_j |(I-BJ(X))_{ij}|r_j<r_i.
$$

This makes $x\mapsto x-BF(x)$ a strict contraction of the box into itself in the weighted maximum norm. There is exactly one root in the box. The maximum row ratio over the 240 raw boxes is below 0.003.

4. At that root, changing from $Z$ to an orthonormal kernel frame preserves orientation on Hermitian two-by-two matrices. The change is an invertible complex congruence, continuously connected to identity. In the orthonormal frame the last Jacobian column is $(0,0,0,-1)^T$. Thus $-\operatorname{sign}\det J$ equals $\operatorname{sign}\det V$, the lower-subspace charge with the above phase convention. Spectator bands extend smoothly through the crossing.
5. The determinant of the projected linearized matrix at fixed $\lambda$ defines a real quadratic form in momentum. Its matrix in the orthonormal frame is $ww^T-V^TV$. Congruence scales the form by a positive constant. Its determinant is negative for type I and positive for type II. The interval test can return unresolved at the boundary.

## Scope of the literature check

The search covered combinations of *mechanical diamond*, *isotope ordered diamond*, *¹²C/¹³C sublattices*, *Weyl phonons*, *mass modulation*, *carbon allotropes*, *zinc blende*, *twinning*, *polarization reversal* and *angular momentum*. The closest matches separate into several questions.

| Prior work | What it already establishes |
| --- | --- |
| [Weyl points of mechanical diamond, PRB 99, 024102](https://doi.org/10.1103/PhysRevB.99.024102) · [open text](https://arxiv.org/abs/1801.06784) | A spring model with further-neighbour couplings and sublattice mass modulation gives Weyl points. Its 24-fold multiplication and charge balance are established symmetry results. |
| [Weyl phonons in CdTe](https://doi.org/10.1103/PhysRevLett.123.065501) · [Carbon allotropes](https://doi.org/10.1016/j.mtphys.2022.100694) | First-principles topological phonons and related tetrahedral or carbon systems have precedents. |
| [Quartz twins](https://doi.org/10.1021/acsmaterialslett.3c00846) · [Ferroelectric switching](https://doi.org/10.1103/mrls-4v3d) | Reversal of Weyl charges across related structures has precedents. Quartz twins and polar switching are physically different mechanisms. |
| [Isotopic diamond multilayers](https://doi.org/10.1557/PROC-1203-J13-04) · [Phonon propagation in diamond superlattices](https://doi.org/10.1103/PhysRevB.104.054112) | Isotope-engineered diamond layers exist. These experiments do not establish perfect occupation of the two interpenetrating fcc sublattices. |
| [Angular momentum and chirality](https://doi.org/10.1038/s41567-025-03001-9) · [Polarization-sensitive x-ray work in quartz](https://doi.org/10.1038/s41586-023-06016-5) | Angular momentum, structural chirality and topological charge are different quantities. A successful probe in quartz does not validate a technique for diamond. |

We did not identify a report of these **specific two gaps, isotope masses and quantitative polarization target** in ideal ordered diamond. This is a targeted comparison, not an exhaustive priority determination. The numerical prediction, raw inputs and local certificates are the contributions that can be checked here.
