# Can detection weights explain the 50% spectrum?

[OffPath](../README.md) · [Data and primary test](odmr.md) · [Reduced measurements](../data/carbon/odmr.csv) · [Calculation](../research/joint_harmonics.py)

**How much would the response per centre have to vary to explain two Fourier coefficients without changing the isotope probabilities?** For the nominal 50% trace in Parker et al., [preprint Fig. 2(b)](https://arxiv.org/pdf/1708.00561v1#page=6), the threshold ratio of largest to smallest response lies between **1.665 and 1.70** in the model below. This is a conditional sensitivity result from two statistics, not an estimate of detector gain.

**Follow-up.** The [finite-window test](window.md) rejects the same response cap on a further statistic from each scan. The construction below remains a fit to two coefficients.

This analysis was developed **after** the [primary comparison](odmr-protocol.md). Both complex coefficients were saved before this analysis. We use the four baseline choices for each acquisition as separate reductions of the same trace. We temporarily treat each reduction as a complete normalized spectrum. The finite window is an important limitation.

## What changes when the tensor varies?

Write $P_m$ for the complex, centred Fourier coefficients of the discrete spin spectrum before broadening. For a common additive frequency kernel $H$, a probability distribution, the observed coefficients factor as $C_m=P_m H_m$. The kernel can be skew, shifted or multimodal.

For each of the four tensors in [Rao and Suter, Table I](references.md#Rao2016), vary each component independently over its central value and both endpoints of the reported ± range. This gives $4\cdot3^4=324$ discrete scenarios per field. The parameters of a tensor fit can be correlated. This grid is a sensitivity test, with no assertion of joint fit quality or coverage between points.

At each tensor keep binomial isotope statistics with $p=1/2$ and equal area per centre, allowing arbitrary initial populations diagonal in the energy basis at each $K$. With just the first harmonic, **nine scenarios per field escape exclusion**. For example, $(A_{xx},A_{yy},A_{zz},A_{xz})=(-165.4,-129.4,89.0,102.1)$ MHz permits a first magnitude of 0.24777 before convolution at 472 mT. Any smaller first magnitude and arbitrary phase are available by a common random shift. This invalidates an extrapolation of the [central-tensor ceiling](odmr.md#stress-tests-added-after-the-comparison) to the whole grid.

### Why the third harmonic helps

For $r=|H_1|$, the [Heathcote–Pitman inequality (18)](references.md#Heathcote1972) applied after centring the phase gives

$$
|H_3|\ge g(r),\qquad g(r)=\max(0,4r^3-3r).
$$

For completeness, rotate the random unit phasor until its expectation is $r$ and call its real part $X$. For $r\ge 1/2$, the cubic $4X^3-3X$ lies above its tangent at $r$ since the difference is $4(X-r)^2(X+2r)$. Take expectations and use the triple-angle identity. For smaller $r$ the bound is trivial. The function $g$ is nondecreasing on $[0,1]$.

Suppose a model gives $|P_1|\le U$ and $|P_3-\alpha P_1|\le D$ with $\alpha>0$. If $|C_1|\ge a>0$ then $U\ge a$ is necessary and

$$
|C_3|\ge \max(0,\alpha a-D)\,g(a/U).
$$

Indeed $|P_1|\ge a$ and $|H_1|\ge a/U$. This combines two restrictions on **the same** broadening distribution. For each tensor use $\alpha=3$ and compute $U,D$ as separate maxima over the 64 pure initial-state choices. Both quantities are convex in the mixture. The factor three tracks the leading phase error around either parity value when the binomial mean parity is zero.

| Source and field | Minimum observed first magnitude | Maximum observed third magnitude | Required third magnitude, at least |
| --- | ---: | ---: | ---: |
| Fig. 2(b), 472 mT | 0.232848 | 0.097227 | 0.28510 |
| Fig. 3, 472.1 mT | 0.224395 | 0.113165 | 0.13832 |
| Fig. 3, 473 mT | 0.224395 | 0.113165 | 0.13741 |

The last column takes the smallest bound over the surviving scenarios, using the unrounded observations. Thus none of the 324 scenarios at any of the three tested fields fits **both** coefficients under this complete-spectrum model. We require one tensor per scenario. The two measurements use different microwave amplitudes on the same crystal.

**How fragile is this exclusion?** If the only additional effect is arbitrary removal of a fraction $\delta$ of the total area *after* convolution, replace the measured lower bound $a$ by $\max(0,(1-\delta)a-\delta)$ and upper bound $b$ by $(1-\delta)b+\delta$. These follow from the triangle inequality. Bisection gives necessary losses of at least 0.861% for Fig. 2(b) and 0.122% for both field endpoints of Fig. 3. These are small lower bounds, with no converse. The earlier analysis allowed arbitrary loss from $K=3$ at the four central tensors. This one varies the tensors and charges every missing line to the loss budget.

## A constructive alternative with random occupancy

Now fix tensor 1 at its central values and restore equal weights for the separately area-normalized initial-state spectra. These are detected weights, which need not equal the physical spin populations. Give each centre of shell count $k$ a positive integrated contrast $d_k$. The underlying fractions remain $p_k=\binom3k/8$. The four sectors enter the signal with normalized weights $p_k d_k/\sum_j p_j d_j$. This describes both response and sampling biases that depend on $K$ alone.

**Lower limit.** If $\max d_k/\min d_k\le R$, rescale the gains to the box $[1,R]^4$. The normalized spectra are in the convex hull of those at its sixteen vertices. To see this, express the unnormalized areas as a convex combination and reweight each vertex by its positive total area before normalizing. Take $\alpha=1$ above and maximize $|P_1|$ and $|P_3-P_1|$ over the vertices. At $R=1.665$ this requires $|C_3|\ge0.10401$ in Fig. 2(b), above 0.09723 even on the most permissive baseline. The same exclusion applies to all smaller $R$.

**Upper limit.** Set $(d_0,d_1,d_2,d_3)=(1.70,1,1.70,1)$. For each reduction we construct one common smooth additive kernel for all $K$. Use five Gaussians of standard deviation 4 MHz with means

$$
\frac{A}{2\pi}\arg(C_1/P_1) + (-22,-8,0,8,22)\ \text{MHz},
\qquad A=131.14\ \text{MHz}.
$$

The returned centres act on the calculated offsets $\nu-\nu_{\rm carrier}(B)$ in MHz. They yield the plotted offsets about 16,100 MHz in Fig. 2(b) or about the plotted zero in Fig. 3. To add shifts to **absolute** theoretical frequencies for Fig. 2(b), first add $16100-\nu_{\rm carrier}(B)$ to the kernel centres. Fig. 3 supplies only relative frequencies. A translation of the kernel is free in the model.

With the frequency convention of the [primary test](odmr.md#intensities), solve five real linear equations for the mixture weights. Require total mass one and the real and imaginary parts of $H_1=C_1/P_1$ and $H_3=C_3/P_3$. The [replay](../research/joint_harmonics.py) checks positivity, normalization and both reconstructed complex values. Across all twelve reductions and field choices the smallest component exceeds 0.006 and the absolute residuals are below $10^{-12}$ for the archived numbers. This uses double precision. It does not imply experimental accuracy of twelve decimal places.

The gain pattern, offsets and width were selected to demonstrate feasibility. The kernel weights are fitted separately to each reduction. Nothing here establishes a parity-dependent optical mechanism or a fit to the complete line shape. The same nominal isotope distribution can produce both measured harmonics if the equal-area assumption is relaxed. An independent per-centre calibration of relative areas would directly constrain this explanation. A full-spectrum measurement with known window loss would test the constructed kernels.

```sh
python research/joint_harmonics.py
```
