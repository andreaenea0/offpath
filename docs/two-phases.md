# Two phases can miss the sign even with every spectral line

[Self-calibration](self-calibration.md) · [Circular displacement spectra](circular.md) · [Numerical check](../research/two_phases.py)

**For every fixed pair of phases**, two admissible parents can give exactly the same frequencies and coherent displacement tensors at every line, with opposite isotope order. This happens even with a nonzero circular signal and a full-rank commutator in both parents. A third distinct phase distinguishes this pair.

The claim concerns universal recovery at a single reduced wavevector with an **unknown** positive, inversion-symmetric two-site parent. We allow all complex entries of the spectral tensor at each phase separately, so the equality includes every linear and circular intensity. Cross correlations *between* the two phases are outside the data model.

## Construction

Let the phases be $\theta_1=\phi+\delta$ and $\theta_2=\phi-\delta$, and put $c=\cos\delta$. Write $T_\theta=[I,e^{i\theta} I]$ and $J=\operatorname{diag}(-I,I)$, with $I$ the three-dimensional identity. For a light-to-heavy mass ratio $0<\rho<1$ define

$$
r=\frac{1-\rho}{1+\rho},\qquad \tau=\frac{1+1/\rho}{2},\qquad
p=\frac{1-r}{8},\qquad a=\sqrt{r^2+p^2\sin^2\delta}.
$$

In arbitrary compliance units set

$$
P=p\operatorname{diag}(1,0,-1),\qquad
A=a\begin{pmatrix}0&0&1\\0&0&0\\-1&0&0\end{pmatrix},
\qquad
L=\begin{pmatrix}
-c P+i A & e^{i\phi}P\\
e^{-i\phi}P & -c P-i A
\end{pmatrix}.
$$

For $s=\pm1$ take the compliance $H_s=I_6+sL$ and the parent matrix $K_s=H_s^{-1}$. These are Hermitian and invariant under site exchange followed by complex conjugation. Both are positive definite since

$$
\lVert L\rVert_2\le (1+|c|)p+a\le 3p+r<1 .
$$

The intersite block of $H_s$ is a scalar multiple of a diagonal matrix with distinct entries. Its commutator with a real skew matrix vanishes only for the zero matrix. The three-phase linear inversion is therefore of full rank.

Put the light isotope on A for $s=+1$ and on B for $s=-1$. Both samples have bulk light fraction $1/2$ and $\eta=s$. In light-mass units the mass matrix is $M_s=\tau(I_6+srJ)$.

## The first two inverse moments

For displacement eigenvectors $K_s u_j=\nu_j^2 M_s u_j$ with $u_j^\dagger M_s u_k=\delta_{jk}$, write

$$
W_n(\theta,s)=\sum_j \frac{(T_\theta u_j)(T_\theta u_j)^\dagger}{\nu_j^{2n}} .
$$

By spectral resolution, suppressing the subscript on $T$,

$$
W_0=(1+\rho)I,\qquad
W_1=T H_s T^\dagger,\qquad
W_2=T H_s M_s H_s T^\dagger .
$$

At the two chosen phases

$$
T L T^\dagger=2[\cos(\theta-\phi)-c]P=0 .
$$

Thus $W_1=2I$ and $T H_s^2 T^\dagger=2I+T L^2 T^\dagger$ are independent of $s$. For the mass difference use $AP+PA=0$. Multiplying the blocks gives

$$
L J L=\operatorname{diag}(D,-D),\qquad D=(1-c^2)P^2+A^2 .
$$

Consequently $T J T^\dagger=T L J L T^\dagger=0$ at **all** phases. The remaining cross term gives $T(LJ+JL)T^\dagger=-4iA$, hence

$$
W_2(\theta,s)=\tau T H_s^2 T^\dagger - 4i\tau r A .
$$

The first term is real at every phase by conjugate site-exchange symmetry. In the $y$ convention the signed difference is $\operatorname{Im}[(W_2)_{xz}-(W_2)_{zx}]=-4(1/\rho-1)a$. This nonzero signal agrees for both signs of the order at *any* phase. At a third phase distinct modulo $2\pi$ from the selected pair, the cosine factor above differs from $c$, so $W_1$ alone separates the two candidates.

## Why the whole spectrum agrees

Fix either selected $\theta$. In the unitary basis with block rows $T_\theta/\sqrt2$ and $sT_{\theta+\pi}/\sqrt2$, the compliance and mass matrices become

$$
H'_s=\begin{pmatrix}I & B\\ B^\dagger & I-2scP\end{pmatrix},
\qquad B=i(A+tP),\qquad t=\sin(\theta-\phi),
\qquad M'=\tau\begin{pmatrix}I&-rI\\-rI&I\end{pmatrix}.
$$

Set $d=\sqrt{1-r^2}$ and factor $M'=F^\dagger F$ using
$F=\sqrt{\tau}\begin{pmatrix}dI&0\\-rI&I\end{pmatrix}$.
For an eigenvector $u'_j$ in this basis, $F u'_j$ is a unit eigenvector of $F H'_s F^\dagger$ with eigenvalue $\nu_j^{-2}$. Its first three entries are $\sqrt{\tau/2}\,d\, T_\theta u_j$. Thus the upper block of the resolvent gives the measured residues up to a known common scale.

Explicitly,

$$
\frac{F H'_s F^\dagger}{\tau}
=\begin{pmatrix} d^2 I & d C\\ d C^\dagger & G_s\end{pmatrix},
\quad C=B-rI,\quad G_s=(1+r^2)I-2ir A-2scP .
$$

The $y$ direction decouples and is independent of $s$. On the $xz$ plane, $P^2=p^2 I$ and $A^2=-a^2 I$. Anticommutation gives

$$
[G_s-(1+r^2)I]^2=4(r^2a^2+c^2p^2)I,
\qquad
C P C^\dagger=(r^2+t^2p^2-a^2)P=0 .
$$

The final equality uses the chosen $a$ and $t^2=\sin^2\delta$. The traceless part of $G_s$ on this plane has the same squared magnitude for both signs. The lower-block determinant $\det(xI-G_s)$ is therefore the same. In the sandwich $C(xI-G_s)^{-1}C^\dagger$ the only sign-dependent numerator is proportional to $CPC^\dagger$, which vanishes. The Schur complement

$$
(x-d^2)I-d^2 C(xI-G_s)^{-1}C^\dagger
$$

is identical as a rational matrix for both parents. Its determinant times the lower-block determinant gives the full characteristic polynomial. Its inverse is the upper resolvent block. Hence all frequencies agree, including any modes invisible to the projection, and the projected residue at every distinct frequency agrees. At a degeneracy the residue sums over the full eigenspace.

## Scope and reproducibility

The pair depends on the selected phases. This is a worst-case lower bound for fixed phase choices under the hypotheses of the [three-phase reconstruction](self-calibration.md). Further constraints on the parent, cross-phase interference data or an independently known calibration change the inverse problem. The [finite-range extension](diamond-lift.md) realises both targets at one wavevector in stable lattices with diamond symmetry. These are constructed models. The proof does not identify their interactions with those of real carbon.

Run `python research/two_phases.py`. The script compares direct generalized eigensums for all six pairs of the four diamond phase classes and one pair outside that set. It checks frequencies, matrix residues, three moments, circular contrast, separation at a third phase and recovery of both parents by the three-phase procedure. The algebra covers arbitrary fixed phase pairs.
