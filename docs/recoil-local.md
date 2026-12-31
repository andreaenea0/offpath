# How knowing the occupied sites changes the answer

[OffPath](../README.md) · [Observable and data](recoil.md) · [Unrestricted theorem](recoil-limit.md) · [Local verifier](../research/recoil_local.py) · [Whole-cell verifier](../research/recoil_physical.py)

Two loss functions can agree to leading order at every atom of a perfect diamond lattice and give different information limits. The difference comes from the **empty** sites.

Write $t=2\pi r/a$, $C=\prod_i\cos t_i$, $S=\prod_i\sin t_i$, $s=\operatorname{sgn}(C-S)$ and $\tau=(\pi/2,\pi/2,\pi/2)$. In the conventional cell the two sublattices are

$$
A=\{\pi n:\ n_i\in\{0,1\},\ \sum n_i\text{ even}\},\qquad B=A+\tau .
$$

At these eight sites $C+S=1$. At the other eight points obtained by taking the sum odd, $C+S=-1$. Compare

$$
E=\tfrac43(1-C^2-S^2),\qquad D_8=1-C-S .
$$

At displacement $h$ from an occupied site, both $E$ and $8D_8/3$ equal $4|h|^2/3+O(|h|^3)$. Yet $E$ vanishes at **all sixteen** points and $D_8$ only at the eight physical sites. Indeed $|C|+|S|\le1$ by Cauchy–Schwarz, with equality only if the first two coordinates have cosine squares both zero or both one and the third matches them.

## Three experiments with exact Fourier data

As in the [general result](recoil-limit.md), take arbitrary probability measures and complex Fourier data in a ball $|g|^2\le R$. Seek an estimate with error at most $K L$, an interval computed from the data of length at most $K L$, or a sign rule that never errs and decides when $|b|>K L$. Here $b=\int s\,d\mu$, $K$ is finite and uniform and $L$ is unknown. All lower bounds apply to nonlinear estimators.

| Support and loss | Measured indices | Minimum $R$ for a number | Minimum $R$ for interval or sign |
| --- | --- | ---: | ---: |
| Whole cell, $L=\int E^3\,d\mu$ | All or diamond allowed | 43 | 48 |
| Eight site cubes, $L=\int E^3\,d\mu$ | All | 20 | 24 |
| Eight site cubes, $L=\int E^3\,d\mu$ | Diamond allowed | 27 | 27 |
| Whole cell, $L=\int D_8^3\,d\mu$ | All | 20 | 24 |
| Whole cell, $L=\int D_8^3\,d\mu$ | Diamond allowed | 27 | 27 |

The cubes have $|h_i|<\pi/4$, corresponding to Cartesian displacements below $a/8$ from an assigned site. The same cutoffs hold for any smaller, fixed, positive cube size. The allowed set consists of all-odd indices and all-even indices with sum divisible by four. This is the selection rule for an ideal diamond basis with equal form factors. The all-index designs require Fourier components at systematic absences, including 200. No experimental accessibility follows from the indexing.

The first row has [sharp constants](recoil-limit.md). For the other rows we prove sharp radii. The local polynomials work with a known allowance for excursions [in the thermal test](recoil.md#thermal-test-on-carbon). A Gaussian law is never strictly confined to a cube.

## Explicit reconstruction

Let $F_g(t)$ be the mean of $e^{ig'\cdot t}$ over permutations and even sign flips of $g$. For odd representatives choose the sign so that $\sum g_i=3\bmod 4$. For each column take the indicated combination of the real and imaginary parts. This comes from projecting onto the two parities of site exchange $t\mapsto\tau-t$.

| Indices | Contrast $Q$ | Radius $W$ |
| --- | --- | --- |
| Odd | $\operatorname{Re}F_g+\operatorname{Im}F_g$ | $\operatorname{Re}F_g-\operatorname{Im}F_g$ |
| Even, sum $0\bmod4$ | $\operatorname{Im}F_g$ | $\operatorname{Re}F_g$ |
| Even, sum $2\bmod4$ | $\operatorname{Re}F_g$ | $\operatorname{Im}F_g$ |

Use these integer weights, then divide by the number in each heading. Columns headed 20 and 24 go together. Columns headed 27 use the same six nonconstant orbits for both tasks.

| $g$ | $4Q_{20}$ | $8W_{24}$ | $512Q_{27}$ | $70W_{27}$ |
| --- | ---: | ---: | ---: | ---: |
| 000 | 0 | 999 | 0 | 1264 |
| 111 | −108 | −2016 | 639 | −1863 |
| 200 | 141 | 0 | 0 | 0 |
| 220 | 0 | 1269 | 0 | 0 |
| $(3,1,-1)$ | −72 | 0 | 135 | 405 |
| 222 | 40 | −576 | 0 | 0 |
| 400 | 0 | −63 | 0 | 0 |
| 331 | −12 | −288 | −459 | 891 |
| 420 | 15 | 0 | 0 | 0 |
| 422 | 0 | 99 | 504 | −1008 |
| $(3,3,-3)$ | 0 | 0 | 161 | 203 |
| 511 | 0 | 0 | 36 | 108 |

On the eight open cubes,

$$
|s-Q_{20}|\le W_{24}\le63E^3,\qquad
|s-Q_{27}|\le W_{27}\le19E^3 .
$$

Integrate to obtain the centre and radius. The allowed design uses 56 complex conjugate pairs. Its sensitivity to a uniform coefficient error is substantially greater than that of the 93-pair general design.

**Finite check.** Translate to the origin and use site exchange if necessary. Here $s=1$ since $|\tan h_i|<1$. Sort the absolute half-angle tangents with the largest last. They are $(\sqrt2-1)(XZ,YZ,Z)$ on the unit cube. Keep the two signs of the product of the three sines. The [local verifier](../research/recoil_local.py) expands $W\pm(1-Q)$ and $kE^3-W$, clears the positive denominator and uses the [same Bernstein transform](recoil-aperture.md#equal-signs-on-the-two-largest-absolute-coordinates). There are $6\cdot13^2\cdot37=37{,}518$ exact sign checks per design.

## Why these radii are necessary

The [separation argument](recoil-limit.md#why-nonlinear-point-estimates-also-need-43) supplies a polynomial with the desired pointwise accuracy for any successful point estimator. The proof on a smaller open set uses a finite injective evaluation set in that set, which exists by analyticity. Average over fcc translations, permutations and even sign flips, and take the odd part under site exchange. This preserves the bound. Translation averaging leaves just all-even and all-odd triples. The single-coordinate shifts by $\pi$ used in the sixteen-zero problem would move a physical site to a vacancy and cannot be used here.

A sixth-order error forces the Taylor coefficients through degree five at the origin. Write $a_g,b_g$ for the multipliers of $\operatorname{Re}F_g,\operatorname{Im}F_g$ in the parity table, $r=\sum g_i^2$ and $q=g_1g_2g_3$. Up to nonzero row factors the six entries are

$$
\left(a_g,\ a_g r,\ a_g\sum g_i^4,\ a_g\sum_{i<j}g_i^2g_j^2,\ b_g q,\ b_g q r\right).
$$

For a contrast these must combine to $(1,0,0,0,0,0)$. Below 20 for all data, and below 27 for allowed data, appending this target increases the rank by one. The verifier enumerates the orbits and checks both ranks over the integers. This proves both point lower bounds and the allowed interval lower bound.

For all data with $R<24$, an interval or a sign decision would give a [one-sided polynomial](recoil-limit.md#the-price-of-a-confidence-guarantee) $s\le P\le s+KE^3$. Average it over the site-preserving symmetries. The symmetric part $H=(P(t)+P(\tau-t))/2$ then satisfies $0\le H\le KE^3$. Its first six Taylor entries must vanish. With all symmetric orbits below 24 the nullspace has dimension one. In the order $000,111,220,(3,1,-1),222,400,331$ a generator has weights

$$
(-8,-1,60,-66,28,12,3).
$$

Its leading terms on $t=(x,0,0)$ and $t=(x,x,x)$ are $-6x^6$ and $14x^6$. Neither sign of this generator can be nonnegative near the origin. Thus $H=0$, forcing $P=s$ on both types of open cube. A trigonometric polynomial equal to one on an open set is identically one. This contradiction proves the extra cost of certification.

## The same cutoffs without a hard displacement cap

For the alternative cost $D_8^3$, the local lower bounds still apply by restriction and the Taylor expansion. The [whole-cell verifier](../research/recoil_physical.py) proves

$$
\tfrac{171}{4}D_8^3\le W_{24}\le\tfrac{171}{2}D_8^3,\qquad
\tfrac{32}{35}D_8^3\le W_{27}\le\tfrac{2817}{70}D_8^3 .
$$

Reduce angles to the first quadrant with the two product signs retained independently. The sorted half-angle tangents are $(u,uv,uvw)$ in a unit cube. Clearing denominators and expanding in Bernstein form at degrees $(36,24,12)$ gives 96,200 integer sign checks for each pair of bounds.

On the complement of the open cubes $D_8$ has a strictly positive minimum by compactness, whereas $|s-Q|$ is bounded. Hence some finite multiple of the corresponding $W$ covers the error there. Inside the cubes the displayed local bound suffices. **The whole-cell existence result uses a rescaled radius.** The unscaled `local()` intervals require the support hypothesis or an explicit tail allowance. All claims concern the geometric label. Inferring the assigned site is a separate step.

```sh
python research/recoil_local.py
python research/recoil_physical.py
```
