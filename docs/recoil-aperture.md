# The shortest Fourier radius for a sixth-order contrast

[Recoil sum rule](recoil.md) · [Exact verifier](../research/recoil_aperture.py) · [OffPath](../README.md)

The pointwise bound used to distinguish two sublattices can be retained while shortening the largest reciprocal vector in the **contrast**. This question is separate from the bandwidth of the positive error bound, the number of transfers, and whether a probe can realise them.

Write $t=2\pi r/a$, $C=\prod_i\cos t_i$, $S=\prod_i\sin t_i$, $p=C-S$ and $D=1-C^2-S^2$. The reference label is $\operatorname{sgn} p$, positive at the origin and negative at $\tau=(\pi/2,\pi/2,\pi/2)$. It labels the instantaneous position. Inferring which site an atom belonged to before it moved requires separate control over crossings.

**Theorem.** Among real trigonometric polynomials $Q(t)$ with integer frequencies and

$$
|\operatorname{sgn} p-Q(t)|\le cD(t)^3
$$

everywhere for some finite $c$, the least possible squared Fourier radius $\max_g |g|^2$ is **43** in units of $(2\pi/a)^2$. That radius also attains the best possible constant $c=64/27$. The radius statement concerns linear combinations of Fourier coefficients under this global error requirement. It does not bound arbitrary nonlinear inference using a restricted family of position distributions.

The constant has a short independent proof of necessity. At $t=(\pi/4,\pi/4,\pi/4)$ the sign changes and $D=3/4$. Approaching from both sides, the larger limiting error of any continuous approximant is at least one. Our construction allows either label, or zero, on the separating surface.

## The contrast

Let $F_g(t)$ be the mean of $\exp(i g'\cdot t)$ over the orbit of $g$ under coordinate permutations and sign changes of an even number of coordinates. Repetitions from stabilisers are harmless. Define

$$
Q(t)=\sum_g w_g\big(\operatorname{Re}F_g(t)+\operatorname{Im}F_g(t)\big).
$$

| Representative $g$ | $\lVert g\rVert^2$ | $2048w_g$ |
| --- | ---: | ---: |
| $(1,1,1)$ | 3 | 2808 |
| $(3,1,-1)$ | 11 | −405 |
| $(3,3,1)$ | 19 | −576 |
| $(5,1,1)$ | 27 | 81 |
| $(3,3,-3)$ | 27 | 77 |
| $(5,3,-1)$ | 35 | 0 |
| $(5,3,3)$ | 43 | 63 |

Only six orbits contribute. Every index is odd and $\sum_i g_i=3\pmod4$, so each site phase at $\tau$ is $-i$. For a positive measure $\mu$, integration gives the error bound $(64/27)\int D^3\,d\mu$. The linear contrast side has worst-case coefficient amplification $4010/2048$ for equal absolute errors per orbit contrast. For complex input errors the corresponding norm is 2.76904. Direct expansion of $D^3$ reaches squared radius 72. The [compact witness](recoil-limit.md) reduces this to 48 with a total norm of 6.01905 rounded up.

## Why no shorter contrast works

Suppose any real finite Fourier polynomial meets the bound. The following averages preserve the bound by convexity and never enlarge its radius.

1. For each coordinate replace the polynomial by half its difference from its translate by $\pi e_i$. The label changes sign and $D$ stays fixed. Only modes odd in all three indices survive.
2. Average over the 24 permutations and even sign flips. Both the label and $D$ are invariant. After pairing each orbit with its complex conjugate choose $\sum_i g_i=3\pmod4$.
3. Retain the antisymmetric part under $t\mapsto\tau-t$. This interchanges $C$ and $S$. Since $F_g(\tau-t)=-i\overline{F_g(t)}$, only the real-plus-imaginary combinations in the table survive.

Now $D=O(|t|^2)$ at the origin. Every Taylor term of $Q-1$ through degree five must vanish there. Sign averaging leaves monomials with exponents all even or all odd. Permutation averaging identifies the six exponent classes $000,002,004,022,111,113$. After removing common nonzero factors the necessary equations are $\sum_g w_g j(g)=(1,0,0,0,0,0)^T$, where

$$
j(g)=\left(1,\ |g|^2,\ \sum_i g_i^4,\ \sum_{i<j}g_i^2g_j^2,\
g_1 g_2 g_3,\ g_1g_2g_3|g|^2\right)^T.
$$

The first six orbits exhaust all possibilities below 43. The vector $(189,-46,1,6,-84,4)$ annihilates each of their columns and has nonzero first entry. The displayed weights at 43 satisfy all six equations exactly. This proves necessity. Local Taylor cancellation alone would leave the global constant unproved.

**Why these weights?** The jet system has rank six. Deleting the $(5,3,-1)$ column leaves a minor of absolute determinant 19,327,352,832. Every solution in the integer-scaled convention of the table is the displayed vector plus a multiple of $(-1,2,0,-1,-1,1,0)$. At most one entry can vanish at a time. Including conjugates, the orbit sizes are 8, 24, 24, 24, 8, 48, 24. Omitting the largest orbit uniquely minimises the number of transfers in this symmetrised class. This does not minimise noise amplification or prove sparsity among nonsymmetric designs.

## Global inequality

Put $u_i=\cos(2t_i)$ and let $s_1,s_2,s_3$ be their elementary symmetric polynomials. Write $V=(4D/3)^3=(1-s_2/3)^3$. We give the algebra for one region and a finite exact positivity certificate for the rest.

### Opposite signs on the two largest absolute coordinates

Order the $u_i$ by decreasing absolute value. If the first two have opposite signs we may use the site interchange and write $u=(a,-b,z)$ with $1\ge a\ge b\ge |z|$. Then $s_2=-ab+z(a-b)\le-b^2\le-|s_3|$, so $V\ge 1-s_2\ge1$.

Expanding the orbit sum gives $Q=pE+(C+S)O$, with

$$
128 E=151+12s_1^2+21s_1s_3-86s_2,
\qquad
256 O=(80-21s_2)(s_1+s_3)+(21s_2-3)s_3 .
$$

Indeed $\cos(nt)/\cos t$ for $n=1,3,5$ has polynomial forms $1,2u-1,4u^2-2u-1$ in $u=\cos(2t)$. The average cosine product is $C(E+O)$. The corresponding sine product is $S(E-O)$ because each orbit has $\sum_i g_i=3\pmod4$ and $\sin(nt)=(-1)^{(n-1)/2}\cos(n(\pi/2-t))$ for signed odd $n$. The verifier checks the polynomial coefficients directly.

Here $E>0$ since $|s_1|\le3$, $|s_3|\le1$ and $s_2\le0$. Also $s_1+s_3=4p(C+S)$, $s_2\ge-1$ by $D\le1$, and $|C|+|S|\le1$ by Cauchy–Schwarz. For $p\ne0$ these identities imply

$$
\operatorname{sgn}(p)Q \ge -24|s_3|/256 \ge s_2 \ge 1-V.
$$

Each orbit contrast is a mean of differences of cosine and sine products, bounded in absolute value by one by the same Cauchy–Schwarz inequality. Hence $|Q|\le4010/2048<2\le1+V$. At $p=0$ the term containing $s_1+s_3$ vanishes and $|Q|\le24|s_3|/256\le V-1$.

### Equal signs on the two largest absolute coordinates

Use site interchange to make both of these $u_i$ nonnegative. Reduce the three angles to the first quadrant, retaining the original signs of the cosine and sine products. A common reversal of both signs negates both $Q$ and the label, so it suffices to take $C\ge0$ and allow the two relative signs for $S$. This reduction is exact because only odd spatial frequencies enter.

The angles in this quadrant can then be written as $\alpha,\beta,\gamma$ or $\alpha,\beta,\pi/2-\gamma$ with $0\le \alpha,\beta\le\gamma\le\pi/4$. In both cases $C\ge|S|$ by monotonicity of the tangent on the first quadrant. For the reflected third angle, $\tan\alpha\tan\beta\le\tan^2\gamma\le\tan\gamma$. If $p=0$, both products vanish or $C=S$ at the common midpoint. In either case $Q=0$ and $V\ge1$. For $p>0$, including $C=-S>0$, the desired bounds are precisely $V\pm(1-Q)\ge0$.

Set $r=\sqrt2-1$ and parametrise the region by the unit cube

$$
x=\tan(\alpha/2)=rXZ,\qquad y=\tan(\beta/2)=rYZ,\qquad z=\tan(\gamma/2)=rZ .
$$

For each choice of reflection and relative sign the script forms both polynomials $V\pm(1-Q)$ after multiplication by the positive denominator

$$
27\cdot6\cdot2048\,[(1+x^2)(1+y^2)(1+z^2)]^6.
$$

The univariate substitution is $e^{in\alpha}=(1+ix)^{2n}/(1+x^2)^n$. After the cube substitution, the degrees in $(X,Y,Z)$ are at most $(12,12,36)$. Expand every power $X^i$ in the nonnegative basis $X^j(1-X)^{d-j}$ by multiplying by $(X+1-X)^{d-i}$. Apply the same transform in $Y$ and $Z$.

All $8\cdot13^2\cdot37=50{,}024$ coefficients are nonnegative. Each is a pair of integers representing $a+b\sqrt2$. Opposite signs reduce to comparing $a^2$ and $2b^2$. No floating-point tolerance or sampling enters this check. Nonnegativity throughout the unit cube proves the claimed global bound.

## Reproduction

Run from the repository root with Python and NumPy.

```sh
python research/recoil_aperture.py
```

The [verifier](../research/recoil_aperture.py) constructs every integer polynomial from the orbit list, checks the lower-bound witness and the expansion for the first region, and performs the exact Bernstein transforms for the second.
