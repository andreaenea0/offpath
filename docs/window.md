# Two Fourier coefficients pass. The line shape fails.

[OffPath](../README.md) · [Frozen choices](https://github.com/andreaenea0/offpath/blob/f2897c977f58eb77f72843e207b9298e6e5dfbe9/docs/window-protocol.md) · [Data](../data/carbon/window.csv) · [Replay](../research/line_window.py) · [Independent checks](../tests/test_line_window.py)

**The earlier response model fails its next prediction at both microwave settings.** With independent 50% substitution, gain ratio up to 1.70 and the four central hyperfine assignments, at most **39.96%** of the displayed area can lie in the prescribed central band. The two plotted curves put **50.13–50.28%** and **43.74–44.65%** there. The bound allows any shared distribution of additive frequency shifts and clips the model to each actual scan.

The [previous fit](joint-harmonics.md) matched two complex coefficients per curve. This test reuses the same plots from [Parker et al., preprint Figs. 2(b) and 3](https://arxiv.org/pdf/1708.00561v1#page=6). We knew their appearance and earlier coefficients. We fixed the new summaries before extracting them. These are retrospective constraints on an interpretation of the optical contrast. The original paper studies nuclear polarization and does not rely on this interpretation.

![An ideal stick model defines the central band. Measurements compared to their clipped ceilings and sensitivity to a restored flat pedestal.](figures/window.png)

**a** The illustration uses a secular independent model. The actual tests use the [coupled spin Hamiltonian](nv-parity.md#a-detuning-resistant-statistic). **b** Dots are the mean over four baseline choices, with vertical ranges often smaller than the markers. Labels refer to preprint figures. Lines are the largest ceilings over the four central tensors. **c** The post hoc baseline diagnostic restores a constant to the 50% traces. The dashed line marks 40%. The shaded ranges reflect baseline choices alone.

## Primary test on the displayed window

Let $A=131.14$ MHz. Within 40 MHz of the frequency reference take the largest plotted contrast as the centre. Integrate the baseline-subtracted piecewise linear curve within $A/6$ on either side. Divide by the signed area of the whole scan. Use the [same four baselines and calibration](odmr.md) throughout. The peaks for the 50% traces are at about +15 and −4.5 MHz relative to the reference. Each scan spans about 400 MHz.

Each initially populated eigenstate is assigned equal detected weight after separately normalizing its transitions. Let $K$ count ¹³C on the three retained first neighbours. The integrated response per centre is a positive factor $d_K$, with largest-to-smallest ratio $R$. In the primary model $K$ is binomial with three trials and the nominal probability $p$. In the relaxation only $\mathbb E K=3p$ is fixed.

| Nominal ¹³C | Display | Observed fraction | Binomial, tensor 1 | Binomial, four tensors | Mean only, equal gains | Mean only, $R\le1.70$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 25% | 2(b) | .49685–.50049 | .60888 | .60916 | .81250 | .86957 |
| 25% | 3 | .43989–.44402 | .60888 | .60916 | .81250 | .86957 |
| 50% | 2(b) | .50131–.50284 | .39813 | .39958 | .62500 | .68085 |
| 50% | 3 | .43744–.44652 | .39813 | .39958 | .62500 | .68085 |

All model columns are maxima. Both binomial columns allow $R\le1.70$. The last two columns maximize over the four tensors. Figure 2(b) uses 472 mT. Figure 3 takes the larger ceiling at 472.1 and 473.0 mT. An upper ceiling above an observed fraction does not establish a fit. The 25% control passes this scalar check. The mean-only relaxation passes it in both samples.


## Why a continuous unknown broadening reduces to a finite check

For a fixed shift $s$, let $C_k(s)$ and $T_k(s)$ be the fractions of model $k$ inside the central band and the full displayed interval. For a common shift probability $H$, the statistic is

$$
\frac{\int\sum_k P_k d_k C_k(s)\,dH(s)}
     {\int\sum_k P_k d_k T_k(s)\,dH(s)}.
$$

This ratio averages the fixed-shift ratios with weights proportional to the surviving mass. Shifts with zero surviving mass can be omitted. Therefore a single shift attains the maximum. Crucially, the denominator changes with the shift. Maximizing the numerator with a fixed uncut denominator could reject a correct model. The same proof works for a signed linear combination of bin areas.

For each theoretical line frequency $f$ and band or scan edge $e$, the membership of the shifted line changes only at $s=e-f$. Sorting these events exhausts the real axis. Bins are left-closed, right-open. The two exterior intervals are empty. This calculation allows the model to move independently of the empirical peak location. Enforcing a matching peak would only decrease the ceiling.

Rescale the responses to $[1,R]^4$. Any point of this box is a convex combination of the 16 corners. For fixed mass law the ratio argument applies again. For fixed gains it also applies to the count probabilities. With normalization and one mean constraint an extreme law uses at most two counts. Otherwise there is a nonzero signed variation on its support preserving both constraints and possible in both directions. Enumerating all bracketing count pairs suffices. For background see [Rogozin on concentration functions](references.md#Rogozin1961) and [Winkler on moment sets](references.md#Winkler1988).

## Additional complete-spectrum predictions

Keep tensor 1 and the five-Gaussian kernels from the earlier two-coefficient fit. Do not refit. At times $1/(2A)$ and $1/(4A)$ take the absolute value of the normalized Fourier transform. An arbitrary common probability convolution can only decrease each full-spectrum magnitude. Convexity reduces the gain search to corners.

| 50% trace | Time | Fitted kernel prediction | Any common kernel, upper bound | Digitized |
| --- | --- | ---: | ---: | ---: |
| 2(b) | $1/(2A)$ | .1498–.1500 | .1910 | .4696–.4723 |
| 2(b) | $1/(4A)$ | .6135–.6137 | .6583 | .8129–.8151 |
| 3 | $1/(2A)$ | .1483–.1496 | .1910 | .3519–.3674 |
| 3 | $1/(4A)$ | .6119–.6133 | .6583 | .7512–.7641 |

All 25% values are below their respective binomial ceilings. The fitted kernels exist only for the 50% traces. These Fourier comparisons assume the scan captures the complete spectrum. The preceding band test avoids this assumption.

## How much background would matter?

This diagnostic was added after the comparison. Setting negative parts to zero leaves the exclusions at 50% intact. If total negative mass divided by signed area is $n$, the positive-only central fraction is at least the signed fraction divided by $1+n$. Here $n$ is at most 0.00137 and 0.00842 in the two 50% scans.

Subtracting an unknown **positive** pedestal is more serious. To reduce a signed fraction $f$ to $c=0.400$ over a window of width $W$, add a constant with total area $(f-c)/(c-A/(3W))$ times the signed area. This takes 34.8–35.4% of the area of Fig. 2(b) and 12.9–16.0% of Fig. 3. Because the window is wide, the required heights are only **4.70–4.76%** and **1.82–2.22%** of their respective corrected peaks. Reaching 40% illustrates sensitivity. It does not construct a fit.

An actual inference needs an off-resonance reference, wider sweeps, a measurement of composition near the probe and calibrated response by $K$. Initial state polarization, transition-specific linewidths and selection of the sampled sites can all invalidate this model. The [exploratory profile tests](profile.md) use additional features of the same plots. A [microwave saturation calculation](saturation.md) addresses a different explanation.

## Reproduce

```sh
python research/line_window.py
python research/profile_bounds.py
python -m pip install PyMuPDF==1.26.6
curl -fL https://arxiv.org/pdf/1708.00561v1 -o parker.pdf
python research/line_window.py --pdf parker.pdf
python research/profile_bounds.py --pdf parker.pdf
```

Both offline runs require NumPy. The optional commands verify the PDF fingerprint, reconstruct the statistics and compare with the archived values. Add `--export out.csv` to either PDF command to regenerate its table. The [extraction notes](odmr.md) explain the harmless colour-space warning. [Figure source](../research/domain_figure.py)
