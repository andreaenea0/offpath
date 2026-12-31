# Which part of a phonon calculation is identifiable?

Take a *fitted*, mass-weighted, periodized Hessian and hold it fixed. The question is whether every finite Fourier model with those periodized blocks must dip below a specified threshold. It is different from asking which model best predicts new forces.

[Conventions](method.md) · [Grid and perturbation code](../src/offpath/aliasing.py) · [Proof replay](../research/identify.py) · [Numerical records](../data/identifiability.json)

## Exactly what the cell constrains

Use the primitive periodic gauge. Write the supercell basis as $S$ times the primitive basis, both with row lattice vectors. For $M=|\det S|$, there are exactly $M$ wavevectors

$$
Q=\{k\bmod\mathbb Z^3 : S k\in\mathbb Z^3\}.
$$

Real-space coefficients at translations $R$ and $R+S^\mathsf{T}n$ have identical phases on $Q$. The discrete Fourier transform identifies their sums over each coset with the **full complex matrices** $D(k)$ on $Q$. Fixing just the eigenvalues would be weaker. The equality here concerns the symmetrized coefficients after a force fit. No assumption of exact underlying forces is required.

For a rational witness $m/n$, the CLI tests $Sm=0\bmod n$ with integers. The source index by itself cannot decide membership. A pinned wavevector can still be sensitive to the force fit.

## A sharp worst-case result without a range constraint

Take representatives $T$ of $\mathbb Z^3/S^\mathsf{T}\mathbb Z^3$. For any $q$ set

$$
w_k(q)=\left|\frac{1}{M}\sum_{t\in T}e^{2\pi i(q-k)\cdot t}\right|^2,\qquad
D_*(q)=\sum_{k\in Q}w_k(q)D(k).
$$

The weights are nonnegative. Expanding the square and summing over $k$ kills every term except $t=t'$ by character orthogonality. Hence the weights sum to one. The same identity gives $w_k(k')=\delta_{kk'}$ on the source grid. The Fourier support lies in $T-T$ and pairing $k$ with $-k$ gives real coefficients. This preserves $D(0)$, including any error already present in the acoustic sum rule.

Every Rayleigh quotient of $D_*(q)$ is bounded below by the smallest eigenvalue on the grid. Conversely any compatible continuation must attain that grid value somewhere. Thus, over finite Hermitian Fourier series with real coefficients and fixed periodized blocks,

$$
\max_{\widetilde D:\ \widetilde D|_Q=D|_Q}\quad
\min_q\lambda_{\min}(\widetilde D(q))
=\min_{k\in Q}\lambda_{\min}(D(k)).
$$

This construction may change the range, space-group covariance, slopes near Γ and the path. It gives an existence proof. It makes no prediction about how force constants decay in a material.

| `--prove-grid` result | Guaranteed statement about the fixed periodization |
| --- | --- |
| `forced_hit` | A negative Rayleigh quotient below $-\tau^2$ at a source point forces a hit in every continuation. |
| `clear_extension` | All source matrices strictly clear the threshold. At least one continuation clears it everywhere. |
| `unresolved` | An interval test was inconclusive, including possible equality. |

Without the flag, `numerical_hit` and `no_sample_hit` describe floating-point evaluations. With a verified hit in the original model and a clear extension, `opposite_global_verdict_proved` records the disagreement. Printed frequencies are estimates. The proof uses interval arithmetic on the exact binary64 matrices and the analytic identity above.

## Can one also keep the conventional band plot?

Here the target is to **raise the minimum cell index**. The second construction need not remove every instability. Write $q_n=(1,1,-2)/n$, with $n$ the original minimum at 0.5 THz. In the archived primitive axes take

$$
A=\{(0,0,2),(1,1,0),(1,0,1),(0,1,1)\}.
$$

For each $a\in A$ let $d_a$ be the reduced denominator of $a\cdot q_n$. Define

$$
g(q)=\prod_{a\in A}\left(1-
\left|\frac1{d_a}\sum_{j=0}^{d_a-1}e^{2\pi i j a\cdot q}\right|^2\right),
\qquad D_\delta(q)=D(q)+\delta g(q)I .
$$

* $0\le g\le1$ and $g(q_n)=1$. Thus the maximum operator norm of the change is exactly $\delta$ for $\delta>0$.
* Any integer $a\cdot q$ makes the product vanish. Every source point passes this test. Each ideal path segment lies on one such plane. For the actual stored endpoints the verifier bounds $\delta g$ by $10^{-26}$ THz² along the full segments. It uses exact fractions and $1-\cos x\le x^2/2$, giving a factor bound of $\pi^2(d_a^2-1)e^2/3$ for distance at most $e$ from an integer along a segment.
* This finite perturbation is $O(\|q\|^8)$ near Γ, preserves time reversal and commutes with unitary basis changes. The rotations of each input permute the factors up to signs, checked using spglib. Any existing space-group covariance is retained. The change can extend beyond the shortest-image support.

### How large a change is necessary?

Let $r$ be the infimum of the uniform operator norm needed to make the minimum index strictly larger. The lower bound even applies to changes unconstrained by the grid or symmetry. If a single normalized vector at $q_n$ has Rayleigh quotient below $-\tau^2-L$, every Hermitian perturbation of norm at most $L$ leaves a hit there.

For the upper bound we construct $D_U$. Positive shifts keep all lower orders clear. At order $n$ the verifier encloses the scalar gain at every rational point up to time reversal and proves strict positive definiteness after adding $\tau^2 I$. A negative Rayleigh quotient at $q_{n+1}$ fixes the new minimum exactly.

| Model | Lower bound $L$ | Constructed $U$ | Minimum index | New frequency at $q_{n+1}$ |
| --- | ---: | ---: | ---: | ---: |
| LiAlSi₂O₆ | 0.658436 | 0.658437 | 7 → 8 | −0.721 THz |
| CdGeO₃ | 0.047493 | 0.047494 | 8 → 9 | −0.519 THz |
| BiSbO₄ | 0.064522 | 0.064523 | 7 → 8 | −0.564 THz |

The bracket $L\le r\le U$ is in THz². Its width measures how precisely we located a change of verdict in model space. It gives no estimate of the actual DFT error. For LiAlSi₂O₆ we also check the order-eight witness at 0.8 THz², so monotonicity covers every integer micro-THz² setting of the [interactive section](https://offpath.ableoasis34.chatgpt.site/#experiment).

## When a pinned mode is fragile

[CsAuSe₃, mp-567913](https://mdr.nims.go.jp/concern/datasets/73666b29z) has a 120-atom source cell with rows $(3,3,0)$, $(-1,1,0)$ and $(0,0,2)$. The point $(1,1,0)/3$ folds to Γ of that cell. At the original 0.5 THz cutoff the path already has a hit. For this follow-up we chose a deeper threshold interval after inspecting the calculations.

The short-range proofs give a minimum index of three and exclude the full path for every threshold from 1.41 to 2.30 THz for the traditional fit and from 1.41 to 1.56 THz for symfc. They apply to each distinct fit.

| Fit | No NAC | Gonze | Wang | Mode at $(1,1,0)/3$ in all three |
| --- | ---: | ---: | ---: | ---: |
| Traditional | −1.395 | −1.398 | −1.397 | −2.338 |
| symfc | −0.799 | −0.807 | −0.799 | −1.570 |

The three middle columns are sampled path minima in THz, 101 points per segment with no specified Γ direction. The electrostatic checks are numerical only. Reconstructing the full real-space matrix with the traditional fit reproduces its 360 folded eigenvalues within $10^{-8}$ THz². The residual of the normalized, phase-expanded compact mode is below the same tolerance. Full and compact symmetrization differ elsewhere by up to 0.000312 THz². These checks reuse the same data.

### A falsification test with the original force pairs

For each exactly opposite displacement on the same atom, compute the even and odd force fields

$$
B_i=\tfrac12(F_i^++F_i^-),\qquad A_i=\tfrac12(F_i^+-F_i^-).
$$

A common residual force cancels from $A_i$. In a harmonic expansion about a possibly unrelaxed geometry $B_i=F(0)+O(\|u_i\|^2)$. The six pairs here give $\|B\|_F/\|A\|_F=0.614$. Using the other five centers to predict each omitted one gives a relative Frobenius error of 0.141 against the stack of observed centers.

Subtracting their mean from **all 18** force snapshots tests sensitivity to a common offset. It changes no paired odd response. The lowest frequency at the same $q$ becomes +0.371 THz (traditional) or +0.749 THz (symfc). Omitting each pair from the offset estimate in turn gives −0.566 to +0.732 THz and +0.731 to +0.750 THz respectively. Every refit still uses all forces. None of those twelve trials crosses −1.41 THz.

The offset may absorb even anharmonic terms. These are sensitivity tests, with no inference about the true sign or the reliability of the original data. A force calculation at the undisplaced geometry with identical electronic settings and a displacement-amplitude study would discriminate between explanations.

[Force diagnostic](../src/offpath/forces.py) · [Six electrostatic and fit checks](../research/pinned.py) · [Full results](../data/pinned.json)
