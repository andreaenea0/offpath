# Can an existing diamond spectrum support a parity measurement?

Decision record before extracting numerical peaks or Fourier integrals. The article,
plotted curves, axis labels, vector path bounds and reported qualitative interpretation
have been seen. This is a retrospective benchmark with a frozen analysis, not a blind
experiment. The reported compositions are inputs.

**Source.** Parker et al., [preprint v1](https://arxiv.org/pdf/1708.00561v1),
page 6, Fig. 2(b), all five traces. Use 1.1%, 10%, 25%, 50%, 100% as nominal
fractions of ¹³C. Keep Fig. 3 out of this comparison because the microwave
amplitude differs. PDF SHA-256
`cbaadfd13577073ae26a7f624581d77e96fa480450858564d4401f596fa604e9`.
The authors already identified the first-shell splitting.

**Spacing.** Test the quartet in the nominal 100% trace. Use the abscissa of
maximum contrast within ±40 MHz about 16.1 GHz plus each of
$(-3,-1,1,3)A/2$, $A=131.14$ MHz. Compare all three successive spacings with
(i) equal spacing $A$ and (ii) a spin-one NV with three spin-half nuclei,
472 mT on axis, tensor 1 in [Rao and Suter, Table I](https://doi.org/10.1103/PhysRevB.94.060101),
equal initial populations and a raising drive. Use transition-weighted centroids
in the corresponding windows around the theoretical carrier. Report maximum
absolute spacing errors for both. Set a coarse compatibility threshold of 10 MHz
for each gap, about 8% of the splitting. No field, linewidth or hyperfine fit.
Maxima of broad features and theoretical centroids need not coincide.

**Intensity.** For each trace calculate the complex normalized Fourier coefficients
at $1/A$ and $3/A$ relative to 16.1 GHz over the entire plotted support. Integrate
the polygonal curve, with the baseline given by the straight line joining the
mean points of the two outermost 5% frequency strips. Repeat with a constant
average of those two levels and with 10% strips. Retain negative residuals.
Use the modulus of the first coefficient as a shift-independent diagnostic.

For independent occupancies with probability $p$, equal splitting, equal integrated
weight per centre and a common normalized broadening kernel, that modulus cannot
exceed $|1-2p|^3$ for a complete spectrum. In particular it should vanish at
50%. Compare also with the unbroadened finite spin calculation under binomial
occupancy. At 50% report whether the residuals for both models stay below
$2/512$ across all baseline choices. This is the size of one polarity's
ideal parity in the one-pair texture, a demanding scale test, not a statistical
confidence threshold. Report the other four samples regardless of outcome.

A plotted lock-in trace has limited extent and may not integrate like a spin
transition probability. No uncertainties for its digitized ordinates are assumed.
The spectra pool defect polarities. A mismatch cannot establish correlations
or sublattice order, and agreement cannot validate a directional measurement.
