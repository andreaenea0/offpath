# Counting light isotopes with asymmetric thermal motion

[OffPath](../README.md) · [Ionic observable](recoil.md) · [Four-order ambiguity](two-orders.md#is-444-sufficient) · [Site symmetry](tetrahedral.md) · [Estimator](../src/offpath/thermal.py) · [Proof and replay](../research/thermal_bound.py)

**What distinguishes 257 light atoms on A from 256?** In a 1,024-site diamond cell with 512 light atoms, the difference between those assignments is one exchange. A balanced alternative can reproduce [four complex coefficients](two-orders.md#is-444-sufficient) along one direction, even with both projected variances fixed. Here we buy more reciprocal space and impose a bound on a higher displacement moment. This gives a guarantee for **every** assignment at fixed composition, including exact balance.

| Highest order | Orders along each of four directions | Raw moment cap | Error per complex coefficient | Guaranteed cell size |
| --- | --- | ---: | ---: | ---: |
| 777 | 1, 3, 4, 5, 7 | $M_8\le 0.0002688$ | $3.32\times10^{-5}$ | 432 |
| 888 | 1, 3, 4, 5, 7, 8 | $M_{10}\le 0.000096768$ | $1.83\times10^{-5}$ | 1,024 |

The conclusion is unique light-isotope **counts** on the two sublattices. Positions within each sublattice remain unknown. Both the finite site count and a single 50:50 population are essential to this rounding step. A macroscopic sample with unknown domain fractions generally gives a continuous contrast. The interval below applies to that contrast too.

The input is a set of calibrated, normalized, complex [ionic Fourier coefficients](recoil.md#from-interference-to-ionic-fourier-data) with a known phase origin. Ordinary diffraction intensities do not provide these numbers. The table gives sufficient theoretical tolerances. No experimental precision is assumed to have been attained.

## Four directions remove the linear displacement

Take an atom with probability proportional to inverse mass. Its assigned sublattice label is $s=+1$ on A or $-1$ on B. Its displacement $u$ is measured from that registered site. Independently sample a uniform direction from

$$
\mathcal D=\{(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)\}.
$$

Write $\xi=(2\pi/a)e\cdot u$ for $e\in\mathcal D$ and $M_p=\mathbb E|\xi|^p$. This is an **unwrapped raw moment**, averaged over directions, atoms and the displacement law. The sole distributional requirement in the table is the indicated moment cap. It allows arbitrary correlations, skewness, nonzero site means and unequal spreads. A measured variance by itself cannot certify this cap.

Each direction has coordinate sum $3\bmod 4$. For order $n$ the equilibrium phases are therefore 1 on A and $(-i)^n$ on B. Average the four positive-phase coefficients $F_{ne}$ to obtain $f_n$. Define

$$
J_n=\begin{cases}
\operatorname{Re}f_n+(-1)^{(n-1)/2}\operatorname{Im} f_n & n\text{ odd},\\
\operatorname{Im} f_n & n=4,8 .
\end{cases}
$$

Then $J_n=\mathbb E j_n(s,\xi)$, where the odd-order integrand is $s\cos(n\xi)+(-1)^{(n-1)/2}\sin(n\xi)$ and the even-order integrand is $\sin(n\xi)$. In particular 444 and 888 sense skew motion through their **imaginary** parts.

The [two sets of rational weights](../src/offpath/thermal.py) satisfy the pointwise inequality

$$
\left|s-\sum_n a_n j_n(s,x)-Lx\right|\le A+B|x|^p
\qquad(s=\pm1,\ x\in\mathbb R).
$$

For each displacement separately, $\sum_{e\in\mathcal D}e\cdot u=0$. Thus $L\xi$ integrates to zero without any symmetry of the crystal state. Four copies of the 111 measurement would generally give a spurious linear signal. The [drift test](../tests/test_thermal.py) constructs such an error for a balanced sample.

If every measured complex number lies within $\epsilon$ in modulus of its true value, define $Q=\sum_n a_n J_n$ using those measurements. The triangle inequality gives

$$
|Q-b|\le R=A+B M_p+\epsilon
\left(\sqrt 2\sum_{n\ \mathrm{odd}}|a_n|+\sum_{n\ \mathrm{even}}|a_n|\right),
\qquad b=\mathbb E s.
$$

Errors may be correlated. The noise term follows from the Euclidean norms of the two real linear forms acting on the complex plane. With $\epsilon=10^{-5}$ and the listed moment caps, the radii in $b$ are below $1.32737\times10^{-4}$ and $5.7947\times10^{-5}$ respectively.

## From contrast to an integer

For $N$ sites split equally between A and B, write $k$ for the number of light atoms on A. At 50:50 composition there are $N/2-k$ light atoms on B. With the nominal masses in atomic mass units,

$$
b=\gamma\eta,\qquad
\gamma=\frac{13.00335483507-12}{13.00335483507+12},\qquad
\eta=\frac{4k}{N}-1 .
$$

Adjacent counts differ by $4\gamma/N$ in $b$. Whenever $2R<4\gamma/N$, at most one count is consistent with $[Q-R,Q+R]$. The true count is in the interval under the hypotheses. The [verifier](../research/thermal_bound.py) checks this strict inequality in rational arithmetic for both rows of the table. The guarantee includes worst-case noise and worst-case displacement bias simultaneously. For continuous populations, $|b|>2R$ guarantees an interval strictly on the correct side of zero.

```python
from offpath.thermal import EIGHT

# F has shape (6, 4) and follows EIGHT.transfers, with positive Fourier phase.
gamma = (13.00335483507 - 12) / (13.00335483507 + 12)
moment = EIGHT.moment_cap(0.04)  # Requires independent justification below.
lo, hi = EIGHT.interval(F, moment=moment, error=1e-5)
counts = EIGHT.counts(F, moment=moment, error=1e-5, sites=1024, gain=gamma)
```

`counts` returns `None` for multiple candidate counts and raises `ValueError` for an empty count set. A unique candidate under this necessary inequality does not validate the physical model. The numerical API uses floating point and excludes roundoff from the error budget.

### How the weights were obtained and verified

An exploratory linear program minimized the displayed radius over a grid of $|x|$ from 0 to 3.8, using both signs of $x$ and $s$. We rounded the weights, $L,A,B$ to multiples of $10^{-7}$ and left slack. No optimality claim enters the proof.

For $|x|\ge2$ the verifier checks $1+2\sum |a_n|+|Lx|<B|x|^p$ at 2 in absolute value. The right side then grows faster than both terms on the left. On the compact interval it is enough to check the lower inequality at $s=\pm1$ and $x=\pm t$ because simultaneous sign reversal negates the residual. With $0\le t\le2$, Taylor expansion of every sine and cosine to degree 60 costs less than one unit of $10^{-7}$ in total, by the sum of the bounds $2|a_n|(2n)^{61}/61!$. Deduct that unit and clear denominators by $10^7\,60!$.

On each of 128 subintervals use $t=(j+(j+1)z)/(64(1+z))$ with $z\ge0$. Multiplying by the positive denominator to power 60 gives a polynomial with nonnegative integer coefficients. The right endpoint follows by continuity. The check covers $4\times128\times61=31{,}232$ coefficient signs per rule, with no numerical root search.

## When can a shared quantum potential justify the cap?

We study a confined crystal with labelled, distinguishable nuclei and a fixed isotope arrangement. The fixed-centre calculation below controls equilibrium positions. Constraining the centre of mass also changes the kinetic operator in a dynamical calculation. A [second model with collective pinning](#one-hamiltonian-for-the-moment-cap-and-the-ionic-sum-rule) lets the centre fluctuate and gives both the moment cap and the ionic sum rule for the same Hamiltonian. Experimental access to that response remains [open](recoil.md#attempts-to-break-the-measurement-model).

Let $S$ be the space of displacements $y$ with zero arithmetic mean. Write $M$ for the diagonal mass matrix with three copies of each mass. Restore mass centring by $u_i=(L_m y)_i=y_i-\sum_j m_jy_j/\sum_j m_j$. The kinetic mass on $S$ satisfies

$$
y^\top M_{\rm eff}y=y^\top L_m^\top M L_m y
=\min_c\sum_i m_i |y_i+c|^2\ge m_{\rm light}\|y\|^2.
$$

Fix one positive stiffness $K$ on $S$ and one potential for **all** isotope arrangements. Assume

$$
V(y)=\tfrac12 y^\top K_0 y+W(y),\qquad K_0=0.95K,
$$

where $W$ is continuous, convex and bounded below. This is a global curvature floor on the internal space. It permits coupled anharmonic terms. We will also use a bound $|d|\le0.03$ rad on the mean of each projected phase. It is needed only for this route to the moment cap.

**Gaussian comparison.** Let $v$ be the harmonic variance of a given phase with stiffness $K_0$ and mass $M_{\rm eff}$. By the Feynman–Kac representation, the quantum position law is a time slice of the harmonic Gaussian loop law tilted by $\exp[-\int_0^\beta W(y(t))\,dt]$, with $\beta=1/(k_B T)$ and imaginary time scaled by $\hbar$. For a Riemann sum this tilt is log-concave relative to the joint Gaussian at the sample times, including time zero. By [Hargé, Theorem 1.1](https://doi.org/10.1007/s00440-004-0365-8) the centred tilted projection is dominated in convex order by $Z\sim\mathcal N(0,v)$. Continuous paths, the lower bound on $W$ and finite Gaussian moments allow passage to the integral by dominated convergence, including the centring. See also [Brascamp and Lieb](https://doi.org/10.1007/978-3-642-55925-9_34) for Gaussian comparison in functional integrals.

Applying the comparison to $x\mapsto |x+d|^p$ yields

$$
\mathbb E|\xi|^p\le \mathbb E|Z+d|^p
\le (p-1)!!(v+d^2)^{p/2}.
$$

For even $p$, the last inequality follows by replacing $d$ by an independent centred Gaussian of variance $d^2$ in the binomial expansion. Each even power increases weakly and the odd terms already vanish. Consequently $v<0.039$ and $|d|\le0.03$ suffice for the table, since $0.039+0.03^2<0.04$. The two caps equal $(p-1)!!(0.04)^{p/2}$.

**Ways to control the mean.** Even $W$ gives $d=0$ by inversion of all displacement coordinates. A sufficient condition also allowing skew is available for smooth $W$ with bounded gradient. Put $z(y)=K_0^{-1}\nabla W(y)$ on $S$. Equilibrium force balance gives $\langle y\rangle=-\langle z\rangle$, equivalently by differentiating the thermal trace under a constant translation in $S$. If

$$
\sup_{y\in S,\, i,j,\, e\in\mathcal D}
\frac{2\pi}{a}|e\cdot(z_i(y)-z_j(y))|\le0.03
$$

where $i,j$ range over atom indices, mass centring takes convex combinations of these differences, so the bound holds for every arrangement. For example, $W(y)=c\log(1+\exp(h^\top y))$ with $h\in S$ and $c>0$ has $z$ on the segment from zero to $cK_0^{-1}h$. Testing one endpoint suffices. This gives an explicit class of asymmetric potentials independent of isotope placement.

### Uniform harmonic bound for the archived finite cells

At $T>0$ diagonalizing the mass-normalized stiffness and using the partial fractions of $\coth$ gives the equal-time covariance on $S$,

$$
\Sigma=k_BT\sum_{j\in\mathbb Z}
\left(K_0+(2\pi j k_BT/\hbar)^2M_{\rm eff}\right)^{-1}.
$$

Inverse order gives an upper bound by replacing $M_{\rm eff}$ with $m_{\rm light}I$. For this fixed mass, each mode's variance increases with temperature by the harmonic $\coth$ formula. At $T_\ast=1200$ K retain the static term and bound nonzero terms by dropping $K_0$. Since $\sum_{j\ne0}j^{-2}=\pi^2/3$, for every $0<T\le T_\ast$,

$$
\Sigma\preceq H=k_BT_\ast K_0^{-1}
+\frac{\hbar^2}{12m_{\rm light}k_BT_\ast} I_S .
$$

Extend $H$ by zero on translations. Let $v_0$ be the largest $(2\pi/a)^2e^\top H_{ii}e$ and $\lambda$ the largest trace of a Fourier block of $H$, an upper bound on its operator norm. For equal isotope numbers the Euclidean norm of the difference between the mass fractions and uniform weights is $\gamma/\sqrt N$. The standard deviation of the removed mass centre in the projected phase is thus at most $(2\pi/a)\gamma\sqrt{3\lambda/N}$. The triangle inequality gives

$$
v\le\left(\sqrt{v_0}+\frac{2\pi}{a}\gamma\sqrt{3\lambda/N}\right)^2 .
$$

### One Hamiltonian for the moment cap and the ionic sum rule

Give the crystal a finite restoring force against a common displacement. Let $P$ project onto translations, so $(Pu)_i=\bar u=N^{-1}\sum_j u_j$, and put $y=(I-P)u$. Use the **arithmetic** mean so that swapping isotopes leaves the potential unchanged. On the full Cartesian space take

$$
\mathcal H_{\rm pin}=\sum_{i=1}^N\frac{|p_i|^2}{2m_i}
+\tfrac12 y^\top K_0 y+W(y)
+\tfrac12 N m_{\rm light}\Omega^2 |\bar u|^2,
\qquad \Omega=2\pi\,(8\times10^{12}\,\mathrm{s}^{-1}).
$$

This collective spring is a model assumption. Its frequency is specified in the equal-light-mass comparison. With mixed masses the kinetic energy generally couples translations and internal displacements in these coordinates.

**Static bound.** Extend $K_0$ by zero on translations. The full quadratic stiffness is $K_{\rm pin}=K_0+m_{\rm light}\Omega^2P>0$. The Gaussian comparison above applies directly to the full space because $W((I-P)u)$ is still convex and bounded below. For smooth $W$ with bounded gradient, equilibrium force balance now gives $\langle\bar u\rangle=0$ and $\langle y\rangle=-\langle z\rangle$. Since $z\in S$, each $z_i$ is the arithmetic average of the differences $z_i-z_j$. The same mean bound therefore suffices. Even $W$ again gives zero mean.

In the harmonic comparison replace $M$ by $m_{\rm light}I$ in the full covariance sum **before** separating the two spaces. Applying the same temperature and nonzero-frequency estimates gives

$$
\Sigma_{\rm pin}\preceq H+\tau P,
\qquad
\tau=\frac{k_BT_\ast}{m_{\rm light}\Omega^2}
+\frac{\hbar^2}{12m_{\rm light}k_BT_\ast}.
$$

Here $H$ is the internal bound extended by zero as above. Since $P_{ii}=I_3/N$ and $\|e\|^2=3$, the full phase variance satisfies

$$
v_{\rm pin}\le v_0+\frac{3}{N}\left(\frac{2\pi}{a}\right)^2\tau .
$$

Use consistent length units for $a$ and $\sqrt\tau$. There is no further mass-centring correction. The verifier also inverts the pinned six-dimensional block at $\Gamma$ and checks the resulting translation term against this projector formula.

**Dynamical identity.** With $r_i=R_i+u_i$ for the assigned sites $R_i$, every potential term commutes with $A_Q=\sum_j e^{i Q\cdot r_j}$. The unrestricted kinetic energy gives

$$
[A_{Q_2}^\dagger,[\mathcal H_{\rm pin},A_{Q_1}]]
=\hbar^2(Q_1\cdot Q_2)\sum_j\frac{e^{i(Q_1-Q_2)\cdot r_j}}{m_j}.
$$

Thus the [complete interference moment](recoil.md#from-interference-to-ionic-fourier-data) in the canonical state returns precisely the ionic coefficients whose displacement moments were bounded above. With the stated mean and measurement-error bounds the count guarantee follows for this one model. It concerns a hypothetical equal-amplitude ionic response, with all vibrational contributions included. The calculation supplies neither a measured pinning frequency for diamond nor an electronic scattering calibration.

### Finite-cell checks

| Parent | Sites | Fixed-centre $v$ bound (rad²) | Pinned $v$ bound (rad²) | Through 777, $\eta$ at 1,200 K | Through 888, $\eta$ at 1,200 K |
| --- | ---: | ---: | ---: | ---: | ---: |
| PBE `gp6` | 432 | 0.037867 | 0.037965 | [0.005951, 0.012567] | [0.007815, 0.010704] |
| LDA `gl` | 432 | 0.036160 | 0.036311 | [0.005951, 0.012567] | [0.007815, 0.010704] |
| PBE `gp8` | 1,024 | 0.037219 | 0.037048 | [0.000598, 0.007214] | [0.002462, 0.005351] |
| `mp-66` | 1,024 | 0.038813 | 0.038599 | [0.000598, 0.007214] | [0.002462, 0.005351] |

Both variance columns use 128-bit ball arithmetic and apply to **all** equal-composition patterns in each finite cell for the harmonic comparison. They use different upper bounds, so their ordering does not compare the actual fluctuations. The input is the [archived parent](../research/carbon.py) after rounding to eight decimal places, interpreted exactly. The trace-based isotropic sum correction is rational. The corrected blocks in THz² are multiplied by $m_{\rm light}(2\pi\times10^{12}\,\mathrm{s}^{-1})^2$ to give $K$ in SI units. The verifier projects off translations at $\Gamma$ before inserting masses, checks Hermitian block pairing and certifies positive leading minors at every finite-cell wavevector, using identity on translations for inversion. It uses $1.66053\times10^{-27}$ kg as a conservative lower mass unit and the model lattice constants as given.

The interval columns are a separate fixed-centre floating-point replay of the [one-exchange calculations](../research/recoil_carbon.py) with $\epsilon=10^{-5}$ and observation centred on the model prediction, rounded outwards. Those calculations project the tiny residual translations after mass scaling. The replay checks their actual site variances independently and repeats the test at 300 K. All eight nominal cases give positive intervals even through 777. The universal guarantee at 1,024 sites uses 888.

The finite-grid proof gives no continuum or thermodynamic-limit bound. The archived harmonic data alone establish neither the global curvature floor nor the displacement means of anharmonic diamond. Melting, diffusion and exchange of assigned sites can invalidate the confined model. A candidate potential requires an independent check of these assumptions or a direct bound on $M_p$.

## Aperture and reproduction

At the illustrative $a=3.566606$ Å, the open Bragg range requires $E>\pi\sqrt3\,n\hbar c/a$. The [elastic geometry](../research/recoil_geometry.py) admits 777 at 21.747 keV with matched-transfer parameter 0.65 and geometric factor 0.184. The 888 threshold is about 24.0842 keV, above that incident energy. Both rules exceed the [earlier aperture](recoil-aperture.md). A kinematically open geometry gives no count rate or calibration guarantee.

Run the scalar proof and tests with the package installed. The last command also requires the [research dependencies](recoil.md#reproduction).

```sh
python research/thermal_bound.py
python -m pytest -q tests/test_thermal.py
python research/thermal_bound.py --carbon
```
