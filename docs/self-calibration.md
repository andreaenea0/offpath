# Can the spectrum supply its own calibration?

[OffPath](../README.md) · [Circular sum rule](circular.md) · [Reciprocal geometry](circular.md#eighteen-directions) · [Why two phases can fail](two-phases.md) · [Implementation](../research/self_calibration.py) · [References](references.md)

The [circular inverse moment](circular.md) needs the parent force matrix at one wavevector. For a class of inversion-symmetric parents, the same sample can supply that calibration. At one reduced wavevector, **18 ideal longitudinal spectra determine the local parent response under a rank condition**. One additional circular difference then determines which sublattice is richer in the light isotope. Neither the isotope map nor the parent force matrix enters the inverse.

This is an identifiability result. It assumes absolutely normalised displacement weights, a known mass ratio and basis geometry, complete spectra and a strictly positive twisted force matrix, including all folded sectors. It uses the harmonic mass-only model. The reconstruction gives a single $6\times6$ matrix at the observed $q$. It leaves the spatial isotope pattern and the force field at other wavevectors undetermined.

## What the real measurements determine

Let $H=K(q)^{-1}$ in the cell-periodic gauge. The two sites are exchanged by inversion. Hermiticity and inversion combined with time reversal give

$$
H=\begin{pmatrix} A&B\\ \bar B&\bar A\end{pmatrix},
\qquad A=R+iC,\qquad R^T=R,\qquad C^T=-C,\qquad B^T=B.
$$

Here $R,C$ are real and a bar means complex conjugation. Write $T_z=[I, zI]$ with $|z|=1$, and $w_j=T_z P S v_j$ for the coherent displacement amplitude. The real symmetric tensors

$$
M_p(z)=\operatorname{Re}\sum_j \frac{w_j w_j^\dagger}{\nu_j^{2p}}
$$

are accessible in the idealised problem through the quadratic forms $d^T M_p(z)d$ for real unit vectors $d$. In diamond, use [six independent longitudinal projections per phase](circular.md#eighteen-directions) at $z,-z,iz$, with $z=\exp[-2\pi i(q_x+q_y+q_z)/4]$ in conventional reciprocal units. Each projection supplies both $p=1$ and $p=2$ by reweighting the same spectrum.

Let $f$ be the overall light-isotope fraction, $\rho=m_L/m_H$ and $\tau=f+(1-f)/\rho$. The [projected moment identities](circular.md) give

$$
M_0=2[f+(1-f)\rho]I,\qquad
M_1=T_z H T_z^\dagger,\qquad
M_2=\tau T_z H^2 T_z^\dagger.
$$

The first equation supplies $f$ from any one normalised longitudinal spectrum. The last two right-hand sides are real. In the full complex second inverse moment, the term proportional to the imbalance $\eta$ is imaginary and antisymmetric, so it drops out here.

For any block matrix of the form of $H$, its contraction is $2R+2\operatorname{Re}(\bar z B)$. Call the three observed matrices at $z,-z,iz$ respectively $W,X,Y$. Then

$$
R=\frac{W+X}{4},\qquad
B=z\left[\frac{W-X}{4}+\frac{i}{2}(Y-2R)\right].
$$

Apply this inversion first to $M_1$ and then to $M_2/\tau$. The second pass yields two more matrices,

$$
D=\operatorname{Re}(H^2)_{AA}=R^2-C^2+\operatorname{Re}(BB^\dagger),
\qquad F=(H^2)_{AB}=RB+BR+i[C,B].
$$

The first pass alone loses $C$, the imaginary part of the same-site response. [Bosak and Chernyshov (2008)](https://doi.org/10.1107/S0108767308020060) identified information loss in kinematic one-phonon thermal diffuse scattering for a multi-atom basis. Here an additional inverse moment requires frequency-resolved input. A single thermal diffuse scattering image does not supply these data.

## Recovering the missing skew matrix

A sufficient condition is that the real linear map $C\mapsto[C,B]$ on three-dimensional skew matrices has rank three. Fit the real and imaginary parts of $(F-RB-BR)/i$ together. This gives $C$ and hence all of $H$. The measured $D$ provides a consistency check.

**A stronger criterion in three dimensions.** The equation for $D$ already determines $C^2$. Writing $Cv=c\times v$ gives

$$
cc^T=C^2-\tfrac12\operatorname{tr}(C^2)I.
$$

If the right-hand side vanishes, then $C=0$ in exact arithmetic. Otherwise a rank-one positive matrix determines $c$ up to its sign. The measured $F$ selects the correct sign whenever $[C,B]\ne0$, even if the linear map has a null direction. When the commutator vanishes, retain only positive-definite candidates. If both remain, linear calibration is ambiguous. The implementation uses the linear inverse when well resolved and tests both signs in the singular branch. It declines to assign a direction to a numerically unresolved axis in that branch.

Two dimensionless tests separate rank loss from genuine ambiguity. Let $E_y v=\hat y\times v$ and $R=I$.

* For $B=\operatorname{diag}(0.15,0.15,0.30)$ the map has rank two. Its null space is rotation about $z$. With $C=0.12 E_y$ the second moment selects one sign.
* For $B=0.15 I$, compare $(C,\eta)=(0.12 E_y,1)$ and $(-0.12 E_y,-1)$. Both parents are positive definite. The real moments are identical, and reversing $C$ reverses the circular calibration. Even the measured nonzero circular difference is identical. These are two different admissible parents at one wavevector. The example concerns the listed moments and makes no claim about the full line spectra or the actual carbon parent.

## The signed measurement and its sensitivity

With $J=\operatorname{diag}(-I,I)$, $r_+=(\hat z^T-i\hat x^T)/\sqrt2$, $r_-=\bar r_+$ and $h=H T_z^\dagger r_+^\dagger$, define

$$
b_\pm=\sum_j \frac{|r_\pm w_j|^2}{\nu_j^4},\qquad
g=(1/\rho-1)h^\dagger J h,\qquad
\eta=\frac{b_+-b_-}{g}.
$$

This last step requires $g\ne0$ and a known circular convention and site origin. Real intensities alone remain invariant under inversion of the isotope pattern. Reconstructing the parent cannot break this ambiguity without a signed observation.

For exact calibration and relative errors at most $\epsilon$ on each $b_\pm$, the sharp worst-case absolute error in $\eta$ is

$$
\epsilon\,\frac{b_++b_-}{|g|}=\epsilon\,\frac{2\tau\lVert h\rVert^2}{|g|}.
$$

Opposite relative errors attain this bound. At half composition the multiplier ranges from 107.8 to 118.7 across the carbon inputs below. For an imbalance of $1/256$, a relative error below **32 parts per million** on each circular moment suffices for the sign across these inputs, assuming a positive twisted sector and exact calibration. This is a stringent worst-case requirement. It excludes errors in the longitudinal data, absolute scale, line positions and force model. The commutator condition number alone does not quantify those errors. Low-frequency contamination is especially consequential because of the inverse fourth power.

## Numerical check

At $q_\ast=(0,8,15)/16$, we used each of the [eight sets of parent blocks](isotope-order.md) to generate spectra for all 256 isotope assignments on the eight-site repeat. A generalised Hermitian eigenproblem gives displacement vectors normalised in the mass metric. The inverse receives only the longitudinal projections reduced to moments and one circular difference. Across **2,048 reconstructions** the maximum relative Frobenius error in $H$ was below $1.2\times10^{-14}$, the maximum absolute error in $f$ below $2.5\times10^{-14}$ and that in $\eta$ below $1.4\times10^{-13}$ in the recorded run. These are floating-point consistency checks on simulated spectra. Several parent inputs share electronic-structure data.

| Parent | Commutator condition number | Circular error multiplier at $f=1/2$ |
| --- | ---: | ---: |
| Direct NC | 1.595 | 115.0 |
| Direct PAW | 1.600 | 113.7 |
| PAW solver repeat | 1.600 | 113.7 |
| Phonix mp-66 | 1.599 | 118.7 |
| PBE 4³ / 6³ | 1.588 | 107.8 |
| LDA 4³ / 6³ | 1.587 | 108.1 |
| PBE 4³ / 8³ | 1.592 | 112.4 |
| PBE 6³ / 6³ | 1.595 | 113.4 |

Run with the [carbon dependencies](../data/carbon/README.md). The first command checks the geometry. The second runs the two rank controls and all assignments.

```sh
python research/zone_directions.py
python research/self_calibration.py
```
