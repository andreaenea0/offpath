# Can an NV centre test a tetrahedral isotope rule after two atoms are gone?

[OffPath](../README.md) · [Isotope texture](isotope-order.md) · [Calculation](../research/nv_parity.py) · [Tests](../tests/test_nv_parity.py) · [Unresolved spectra](shell-spectrum.md) · [Experimental check](odmr.md)

A nitrogen–vacancy centre replaces one carbon by nitrogen and removes a second. What survives of the original carbon arrangement? **One fixed, directed defect orientation suffices to test the two-heavy, two-light rule** on a periodic sublattice. Counts among three first neighbours and six more distant sites bound the fraction of violating tetrahedra, even without knowing the composition. With all four directions sampled uniformly, the first shell alone measures the mean squared violation. Neither test needs the isotope that nitrogen replaced.

The distinction between counting sites and measuring a spectrum matters. The six outer sites supply extra information if resolved. If they act as unresolved broadening, the same six can reverse the sign of a first-shell spectral statistic. We give both calculations below. These are predictions for counterfactual, dilute probes of a fixed texture. No observed crystal is assumed to obey this rule.

The [geometric threshold](probe-radius.md) addresses a different question. A perfect-rule test can succeed even when estimating the violation fraction for arbitrary fields requires more sites. See also the [nine-site counterexamples](tetra-parity.md).

![Local shell geometry, unresolved spectral test and initial optical comparison](figures/shells.png)

Panel **b** uses a hypothetical outer splitting. Panel **c** compares only the first-shell response to published data. The [site assignment and tensor check](nv-feasibility.md) explains why one cannot read panel **b** as a prediction for these particular atoms.

## The geometry

Use the [diamond convention](isotope-order.md) with A at the origin and B at $a(1,1,1)/4$. Register the cubic axes and let $d=V-N$ point **from nitrogen to vacancy**. A positive product $d_xd_yd_z$ places N on A, a negative product on B. An undirected axis loses this information. [Michl et al.](https://doi.org/10.1063/1.4868128) measured a preferential polarity in (111) growth, distinct from alignment along the axis.

Let $h(R)$ be the pre-substitution indicator of ¹³C on the nitrogen sublattice. With N at $R$, let $K(R)$ count the heavy carbons among the three remaining neighbours of V. Let $L(R)$ count the heavy carbons in the six-site orbit at third-neighbour distance. In units of $a/4$ this orbit has $r=C-V$, $r^2=11$, $r\cdot(-d)=3$. It excludes the two other three-site orbits at that radius. The count theorem below fixes these sites by their coordinates alone.

**Spectroscopic correction.** The earlier illustration associated the six-site geometry of the [historic EPR assignment](references.md#Felton2009) with an outer splitting near 14 MHz. [Smeltzer et al., Table 1](references.md#Smeltzer2011) place the six and three sites with 13.72 and 12.78 MHz splittings around 3.89 and 3.90 Å. Their unresolved E/F groups near 2.93 and 2.96 Å have a splitting around 4.2 MHz. The [independent tensor check](nv-feasibility.md) gives the same separation of scales. The strong groups lie at squared radius **19**, whereas $L$ is at **11**. They require a [different count theorem](strong-shells.md).

For $d=(1,1,1)$ the three remaining first neighbours relative to N are at the primitive translations $u_1,u_2,u_3$ given by permutations of $(0,2,2)$. The six outer sites are at $u_i-u_j$ for $i\ne j$. The other directed choices give equivalent primitive bases. All nine positions lie on the N sublattice.

## A local test with an exact converse

[Pham Phu et al., Sec. II](https://doi.org/10.1103/PhysRevE.79.061106) describe the two-and-two constraint and the freedom to stack ordered planes in the nearest-neighbour FCC Ising antiferromagnet. We use the geometry of this constraint without assuming a magnetic interaction between isotopes.

Write $U_i h(R)=h(R+u_i)$, $T=I+\sum_i U_i$ and $t(R)=(Th)(R)$. The number $t$ includes the now missing isotope at N. Direct multiplication gives

$$
K=(T-I)h,\qquad L=\big[(T-I)^\dagger(T-I)-3I\big]h,\qquad
G=L-2K=(T^\dagger T-3T-T^\dagger)h .
$$

**Claim.** On a finite periodic crystal, $G$ vanishes everywhere if and only if $t$ is constant. That constant must be $4\langle h\rangle$, hence two at half filling.

**Proof.** Each Fourier character diagonalizes $T$ with eigenvalue $z=1+\sum_i e^{iq\cdot u_i}$. The symbol of $G$ is $|z|^2-3z-\bar z$. Its imaginary part vanishes only for real $z$, leaving $z(z-4)=0$. The case $z=4$ forces all three phases to equal one. Since the $u_i$ form a primitive basis, this is the constant character. Thus every nonconstant mode of $h$ must be killed by $T$, precisely the condition that $Th$ be constant. The same argument gives $T^\dagger h=Th$ in this case.

One nonzero $G$ rules out the exact rule in a noiseless count. Without a known composition, a uniform material and a one-heavy-per-tetrahedron pattern can also pass this test. Moreover, $\langle G^2\rangle$ depends only on the autocorrelation of $h$, by expanding the square of a linear combination of shifts. Thus patterns on the same sublattice with identical autocorrelation, called homometric by [Grimm and Baake](https://doi.org/10.1524/zkri.2008.1043), must agree on whether $G$ vanishes everywhere.

### How many tetrahedra can violate the rule?

**Why a second check matters.** Even at half filling, the fraction of sites with $G\ne0$ can tend to zero while **every tetrahedron violates the rule**. In the primitive coordinates above, take $h(i,j,k)=h_i$ equal to one for $0\le i<n/2$ and zero otherwise, with even period $n$. Then $t=3h_i+h_{i+1}$ never equals two, but $G=2(h_{i-1}-h_i)$ is nonzero only at two interfaces, a fraction $2/n$.

For one fixed direction, flag a site if **$K=0$ or $K=3$ or $G\ne0$**. With probabilities over uniform probe positions on one sublattice, let $p$ be the flag probability and $p_{\rm ext}=\Pr(K\in\{0,3\})$. For every binary texture, at any composition,

$$
p_{\rm ext}\le\Pr(t\ne2)\le 4p .
$$

To prove the bound, define $\mathcal D=\langle(t-2)^2\rangle$, $x=h-1/2$ and $S=T-I$. Use the spatial mean for the inner product. Since $Sx=K-3/2$ and $G=(S^\dagger S-3I-2S)x$, the cross terms cancel in

$$
\mathcal D+\langle xG\rangle
=\|(I+S)x\|^2+\langle xG\rangle
=2\|Sx\|^2-2\|x\|^2=4p_{\rm ext}.
$$

This already places $\mathcal D$ within $\langle |G|\rangle/2$ of $4p_{\rm ext}$. To count violations, subtract $3\Pr(t\in\{0,4\})$ from $\mathcal D$. At $K=1,2$ the contribution to the resulting mean is $-xG\le |G|/2\le2$, zero at unflagged sites. At $K=0,3$ the missing isotope either completes a monochromatic tetrahedron or leaves a three-to-one split. The respective contributions are $1+|G|/2$ and $4-|G|/2$, both at most four. Each extreme $K$ forces a violation, proving the lower bound.

Thus zero flags in a complete census are equivalent to the two-and-two rule. For $m$ independent uniform probes with perfect classification and **zero observed flags**, the one-sided 95% upper confidence bound for the violating fraction is $\min\{1,4(1-0.05^{1/m})\}$, by inverting the probability $(1-p)^m$. With 1,200 such probes the upper bound falls below 1%.

### When four directions replace the outer shell

Sample positions uniformly and choose each of the four directed orientations on the same N sublattice with probability $1/4$, independently. This amounts to erasing a uniform vertex of a uniform tetrahedron. For $t=0,1,2,3,4$ the probabilities of an extreme $K$ are $1,1/4,0,1/4,1$. Hence

$$
\mathcal D=4\Pr_{\mathrm{uniform}}(K\in\{0,3\}).
$$

This shortcut requires the orientation weights. For example, with $h_i=i\bmod 2$ and one fixed direction as above, $K=1+h_i$ never reaches an extreme even though $t=1+2h_i$ always violates the rule. The outer shell flags every site in this case.

### A single exchanged pair

Start with **any** two-heavy background on each sublattice, then exchange one heavy A isotope with a light B isotope. Let $M=n^3$ primitive cells with even $n\ge4$, so the nine positions are distinct modulo the period. For each fixed directed orientation, a heavy deletion on A lowers $K$ at three probe locations and $L$ at six disjoint locations. Adding a heavy isotope on B reverses these changes. Initially $K=2-h$. The three N sites where $K$ drops have one heavy among them because $(T^\dagger-I)h=2-h$ at the removed heavy site. Exactly one of the three now has $K=0$. The reverse process on B produces one $K=3$.

| N sublattice | $K=0,1,2,3$ counts at $M=512$ | $G=-2$ | $G=-1$ | $G=0$ | $G=1$ | $G=2$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| A | 1, 257, 254, 0 | 0 | 6 | 503 | 0 | 3 |
| B | 0, 254, 257, 1 | 3 | 0 | 503 | 6 | 0 |

Under inversion the rows exchange. With these two candidate patterns, an unambiguous event occurs with probability $1/M$ using $K$ alone and $9/M$ using $(K,L)$. For independent uniform probe locations and perfect classification, the smallest sample giving a 95% chance of at least one such event is $\lceil\log(0.05)/\log(1-p)\rceil$. At $M=512$ this falls from **1,533 to 169 centres**. This is an exposure calculation conditional on the candidates. Repeated optical shots at one centre contribute only one location. False assignments or additional disorder destroy the zero-probability argument.

## What a first-shell spectrum can say

[Single-centre spectra](https://doi.org/10.1103/PhysRevB.80.041201) and [ensemble spectra up to 100% enrichment](https://doi.org/10.1103/PhysRevB.100.041203) show first-shell hyperfine structure. [Jarmola et al., Fig. 2](https://doi.org/10.1103/PhysRevB.94.094108) also simulated three first neighbours plus six 13.7 MHz and two 12.8 MHz nuclei. These results leave the joint $(K,L)$ counts above unresolved.

In an ideal secular model with a common splitting $a_1$, each frequency offset from the carrier is $\Delta\nu=(a_1/2)\sum_{j=1}^K s_j$, with $s_j=\pm1$. Independently of nuclear spin populations or correlations,

$$
\cos(2\pi\Delta\nu/a_1)=(-1)^K .
$$

Thus one real Fourier coefficient of the area-normalized spectrum measures the mean parity $C$. A shared independent symmetric convolution multiplies it by the real transfer factor at $1/a_1$. For a uniform choice of the erased vertex on a tetrahedron, $\mathbb E[(-1)^K\mid t]=(-1)^t(1-t/2)$. Averaging over all four directions and positions gives

$$
C=2\langle h\rangle-1 + 2[\Pr(t=0)-\Pr(t=4)] .
$$

If neither sublattice contains a monochromatic tetrahedron, $C_B-C_A=2\eta$, where $\eta$ is the light fraction on A minus that on B. The exchanged case has $C_A=-2/M$ and $C_B=2/M$ even with a single direction. A typical one-centre parity has variance near one, so resolving this small mean by sampling costs order $M^2$ observations. The rare-event calculation instead assumes a per-centre shell classification.

### A detuning-resistant statistic

Set $x=2\pi\Delta\nu/a_1$. Replacing $\cos x$ by

$$
F(x)=\frac{9\cos x-\cos(3x)}8=\frac{3\cos x-\cos^3x}{2}
$$

keeps $|F|\le1$ and each ideal parity value. The detuning error near an integer multiple of $\pi$ is at most $3\epsilon^4/8$ because $1-F(\epsilon)=(1-\cos\epsilon)^2(2+\cos\epsilon)/2$. The extra harmonic cancels the quadratic error, but is more sensitive to line broadening.

We diagonalize the entire $3\cdot2^K$ first-shell spin Hamiltonian for the high-frequency branch of NV⁻ in an axial field $B=0.472$ T,

$$
H/h_{\rm P}=D S_z^2+\gamma_e B S_z-\gamma_C B\sum_j I_{jz}
+\sum_j \mathbf S^\mathsf{T} A_j\mathbf I_j .
$$

Here $h_{\rm P}$ is Planck's constant. The nominal inputs are $D=2870$ MHz, $\gamma_e=28024.95$ and $\gamma_C=10.705$ MHz/T, with $S=1$ and $I_j=1/2$. We use all four central tensor assignments of [K. Rama Koteswara Rao and D. Suter, Table I](https://doi.org/10.1103/PhysRevB.94.060101), rotating successive sites by $120^\circ$ about the axis. Reversing the common $xz$ sign amounts to an axial half-turn. The statistic uses a single reference $a_1=131.14$ MHz close to $\sqrt{A_{zz}^2+A_{xz}^2}$ and carrier $D+\gamma_e B=16097.7764$ MHz. We do not optimize either against a measured spectrum.

For each initial state in the middle energy band we normalize $|\langle f|S_+|i\rangle|^2$ over final states in the upper band. For a known count $K$ the score is linear in the detected mixture of initial eigenstates. The sharp endpoints are therefore the smallest and largest conditional scores. We combine them using the table's fixed $K$ fractions and take the worst tensor. An independent Gaussian convolution with standard deviation $\sigma$ multiplies harmonic $m$ by $\exp[-2\pi^2m^2\sigma^2/a_1^2]$.

| Statistic | $\sigma$ (MHz) | Largest A | Smallest B | Opposite signs guaranteed in this model |
| --- | ---: | ---: | ---: | --- |
| $\cos x$ | 0 | −0.00154508 | −0.00541556 | No |
| $F(x)$ | 0 | −0.00380586 | +0.00314092 | Yes |
| $F(x)$ | 5 | −0.00328610 | +0.00121174 | Yes |
| $F(x)$ | 10 | −0.00228568 | −0.00214535 | No |

The intervals allow arbitrary incoherent populations at fixed detected shell fractions. They do not cover uncertainty within each tensor fit, nitrogen hyperfine splitting, coherent preparation, misalignment, optical pumping kinetics, missing frequency windows or drift. A continuous-wave fluorescence trace needs its own response calibration.

## Two ways to get the wrong sign

**Correlated outer shells.** In a synthetic secular control, assign the $L$ independent unpolarized spins a common 14 MHz splitting to stress the response. This scale is motivated by [Mizuochi et al., Figs. 1 and 3](https://doi.org/10.1103/PhysRevB.80.041201). Their linewidth model includes nine outer sites. Here we retain just the six-site orbit to isolate a correlation. Conditional on $K,L$ the fundamental becomes

$$
(-1)^K\cos^L(\pi\,14/131.14).
$$

Averaging over the exchanged $Y/Z$ texture gives **−0.05086397 on A and −0.04422100 on B**. Both signs are negative. The difference still has the expected sign in this example. Even the clean background has $L=2K$, so broadening depends on $K$ and cannot be removed by one shared factor.

**Selection at the missing site.** Suppose a hypothetical heavy carbon at N makes an A probe $r$ times as likely to enter the sample as a light one. The parity numerator becomes $(1-r)M/2+3r-5$ with positive denominator $M/2+1+r(M/2-1)$. At $M=512$, $r=0.99$ flips the A sign. All A probes with $K=0$ replace a heavy atom, and all B probes with $K=3$ replace a light atom. Positive reweighting preserves the ideal support but changes the exposure. With equal stratum sizes, symmetric independent polarity mistakes at rate $e$ attenuate the difference by $1-2e$.

In an experiment one must separate creation and detection biases from isotope statistics. [Charge conversion under illumination](https://doi.org/10.1088/1367-2630/15/1/013064) can change the detected NV⁻ population. [Optically induced first-shell polarization](https://doi.org/10.1038/ncomms2930) motivates testing nonuniform spin weights. Both effects require measurement on the chosen samples. Earlier [AlGaAs](https://doi.org/10.1103/PhysRevB.69.193303) and [InGaP₂](https://doi.org/10.1039/C5CP04593B) NMR studies already used local coordination statistics to probe order. The specific question here is what a pair of shells can identify when the central isotope is missing.

## Reproduce

~~~sh
python research/nv_parity.py
python -m pytest -q tests/test_nv_parity.py
~~~

The script uses NumPy. The tests reconstruct the two orbits from Cartesian distances, exhaust a small periodic cell, verify the bounds for nonuniform compositions and layered counterexamples, and retain the selection and spin-model failures as regression checks.
