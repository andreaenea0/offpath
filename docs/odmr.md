# Can we read isotope probabilities from the areas of diamond resonances?

[OffPath](../README.md) · [Decision record](https://github.com/andreaenea0/offpath/blob/a973f00174791e068da06d49a20a633310286248/docs/odmr-protocol.md) · [Reduced data](../data/carbon/odmr.csv) · [Extraction and replay](../research/odmr.py) · [Local order test](nv-parity.md)

**An intensity test fails at both microwave settings for the nominal 50% crystal.** In an ideal randomly substituted diamond the first Fourier coefficient defined below is zero at 50% enrichment. The published curves give magnitudes near 0.23. A common shift of the entire spectrum cannot produce the difference. Even allowing polarized nuclei and arbitrary loss of the three-spin component leaves a discrepancy under the stated model.

This tests an assumption one might make when converting a spectrum into isotope counts. [Parker et al.](references.md#Parker2019) studied dynamic nuclear polarization. Their interpretation of that mechanism does not require the equal-area model tested here. [Mindarava et al.](references.md#Mindarava2020) illustrate the related use of hyperfine satellites for estimating isotope enrichment. The measurements used below are plotted continuous-wave optically detected magnetic resonance (ODMR) contrast. Their relationship to transition probabilities is an experimental question.

## Frozen comparison

We inspected the paper and the appearance of the plots, then committed the [analysis choices](odmr-protocol.md) before extracting numerical peaks and integrals. These are retrospective tests. The primary data source is [Parker et al., arXiv:1708.00561v1, Fig. 2(b)](https://arxiv.org/pdf/1708.00561v1#page=6). Figure numbers here refer to that version.

### Line positions

The model uses [independently measured tensor components](references.md#Rao2016), assignment 1, for an axial field of 472 mT. See the [spin Hamiltonian](nv-parity.md#a-detuning-resistant-statistic) for normalization and constants. In the 100% trace, the plotted maxima within the four specified windows occur near 15.927, 16.055, 16.177 and 16.306 GHz.

| Successive gaps in MHz | Lower | Middle | Upper | Largest absolute discrepancy |
| --- | ---: | ---: | ---: | ---: |
| Digitized maxima | 128 | 122 | 129 | |
| Equal splitting | 131.14 | 131.14 | 131.14 | 9.14 |
| Transition-weighted centroids | 132.31 | 132.24 | 132.17 | 10.25 |

The equal-spacing calculation passes the 10 MHz rule. The spin calculation misses it on the middle gap. The excess over the cutoff is about 0.25 MHz, smaller than the typical spacing of adjacent vertices. Broad-line maxima and stick-spectrum centroids are different observables. This comparison cannot rank the Hamiltonians.

### Intensities

Put $A=131.14$ MHz, $\nu_0=16100$ MHz and let $I$ be the baseline-subtracted contrast. Compute

$$
C_m=\frac{\int I(\nu)\exp[2\pi i m(\nu-\nu_0)/A]\,d\nu}{\int I(\nu)\,d\nu}.
$$

In the secular model a centre with $K$ spinful neighbours contributes $(-1)^K$ to $C_1$ before broadening. If the three occupancies are independent with a common probability $p$ and each centre contributes the same area, $C_1=(1-2p)^3$. Convolution with *any* shared probability kernel multiplies the coefficient by a complex number of modulus at most one. A global shift only rotates it. The same modulus bound applies to the [finite spin calculation](../research/odmr.py) using its own unbroadened coefficient and equal initial populations.

| Nominal ¹³C | Primary $\lvert C_1\rvert$ | Four baselines | Secular ceiling | Tensor 1 ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 1.1% | 0.934 | 0.934–0.944 | 0.935 | 0.935 |
| 10% | 0.246 | 0.246–0.247 | 0.512 | 0.512 |
| 25% | 0.302 | 0.302–0.305 | 0.125 | 0.125 |
| 50% | 0.233 | 0.233–0.234 | 0 | <0.000001 |
| 100% | 0.351 | 0.351–0.368 | 1 | 0.997 |

At 50% the smallest excess is **59.6 times** the target signal $2/512$ of one polarity in the [one-exchange example](nv-parity.md#a-single-exchanged-pair). This compares scales. It is neither a signal-to-noise ratio nor a measurement of polarity. These data pool centres without the polarity labels required to separate sublattices.

## Stress tests added after the comparison

Two effects could plausibly matter. The narrow plots end near the outer satellites, and nuclear populations can depart from equilibrium. Here is a bound allowing both.

For each of the four tabulated tensors, let $u_{ki}$ be the complex first harmonic of the transition distribution from initial eigenstate $i$ at shell count $k$. With $p_k=\binom3k p^k(1-p)^{3-k}$, the modulus for any diagonal spin populations is bounded by

$$
B_{\rm full}=\max_{i_0,\dots,i_3}\left|\sum_k p_k u_{ki_k}\right|.
$$

Indeed every mixture is a convex combination of these 64 sums. We can further allow arbitrary censoring of the entire $K=3$ sector. Condition on a common additive frequency shift. Up to an irrelevant phase write $v=\sum_{k<3}p_k u_{ki_k}$. With a surviving mass $r\in[0,p_3]$ from $K=3$, its normalized contribution gives the point

$$
\frac{v+r z}{1-p_3+r},\qquad z\in\operatorname{conv}\{\exp(2\pi i\nu_{fi}/A)\}_{K=3}.
$$

Use a common origin for all transition frequencies $\nu_{fi}$ in this expression. The point lies on the segment between its two endpoint values in $r$. Consequently an upper bound $B$ follows by testing $|v|/(1-p_3)$ and $|v+p_3 z|$ for each individual three-spin transition phasor. Averaging over shifts reweights normalized spectra by their surviving areas and preserves the bound. This permits any common convolution, and even relaxes the relative probabilities of the surviving three-spin transitions.

If additional missing area $\delta$ from $K<3$ alone must account for an observed modulus $c>B$, the triangle inequality implies

$$
\delta\ \ge\ (1-p_3)\frac{c-B}{1+c}.
$$

Before the extra removal the area $m$ is at least $1-p_3$ and the Fourier numerator has modulus at most $mB$. Removing area $\delta$ gives $c(m-\delta)\le mB+\delta$.

| Source | ¹³C | Observed range | $B_{\rm full}$ | $B$ | Minimum extra loss as share of original area |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fig. 2(b) | 25% | 0.3023–0.3053 | 0.1448 | 0.1584 | 10.87% |
| Fig. 2(b) | 50% | 0.2328–0.2339 | 0.1378 | 0.1934 | 2.80% |
| Fig. 3 | 25% | 0.1432–0.1463 | 0.1449 | 0.1584 | 0 |
| Fig. 3 | 50% | 0.2244–0.2314 | 0.1380 | 0.1936 | 2.20% |

The follow-up uses the **black ODMR traces** of [Fig. 3](https://arxiv.org/pdf/1708.00561v1#page=7), acquired at a different microwave amplitude. The coloured points report NMR. These are the same samples. We selected the two discrepant enrichments after inspecting Fig. 2(b). For Fig. 3 we report the larger ceiling at the two stated field endpoints, 472.1 and 473.0 mT. This is a sensitivity check at two fields. It gives no interval guarantee between them. The 25% discrepancy does **not** survive both acquisitions. The 50% discrepancy does in this comparison.

**Limits of the inference.** The area inequalities assume a positive normalized transition measure, binomial occupancy at the nominal enrichment, equal total contrast per centre, the specified spin model, and a common additive kernel. Optical saturation, detection weights, spatially variable enrichment, correlations, imperfect alignment, other spins and baseline errors can all change the result. Negative residuals of the digitized trace were retained. Thus the loss bounds are conditional requirements on a proposed explanation, not measured missing areas. The extracted curves alone cannot reject random isotope occupancy or establish a failure of the original experiment. A discriminating replication would measure isotopic composition independently and collect wide, unsaturated scans at multiple powers with per-centre shell and polarity labels.

**Sensitivity to the hyperfine parameters.** The table above uses four central tensors. [Varying their entries](joint-harmonics.md) shows that the first harmonic alone can be explained in some scenarios. The third harmonic further restricts the allowed response. The same analysis constructs an alternative explanation involving only altered contrast weights and a common kernel at fixed binomial occupancy.

## Extraction and reproduction

The [CSV](../data/carbon/odmr.csv) stores two complex integrals and, only for the 100% trace, the four peak abscissae. Zeros in other peak columns mean unused. Extra digits support reproducibility. The tabulated ranges measure sensitivity to baseline choice only.

The extractor reads vector line segments on pages 6 and 7. It fits an affine horizontal scale to the vertical grid lines at 100 MHz intervals, joins the two paths of the 25% trace, and checks continuity and monotonicity. Fig. 3 uses its plotted offset axis as the frequency relative to $\nu_0$. An additive vertical offset and a constant scale cancel. We use frequency-weighted means on the two outside strips, then integrate each segment analytically. The [quadrature test](../tests/test_shell_spectrum.py) uses a separate Gauss–Legendre calculation. The archive contains neither the article nor digitized full spectra.

```sh
python research/odmr.py
python -m pip install PyMuPDF==1.26.6
curl -fL https://arxiv.org/pdf/1708.00561v1 -o parker.pdf
python research/odmr.py --pdf parker.pdf
```

The offline run uses NumPy and the reduced statistics. The last command requires the [pinned PDF digest](odmr-protocol.md). MuPDF may warn about a colour space on page 6. The extractor reads path coordinates and checks the resulting statistics against the archive. It does not use rendered colours.
