# Prospective comparison with two Fourier coefficients

The [earlier replay](https://github.com/andreaenea0/offpath/blob/369542c89b1345cbe25174429e73f1986d59c927/data/carbon/recoil.csv) used two known fields and 1,024 sites. This follow-up tests a stronger physical assumption on two other existing force fields. The hypothesis and thresholds here precede the two-coefficient calculation. The site labels are known. This is an internal test on simulations.

[Zegenhagen, Figs. 1–2](https://doi.org/10.7567/1347-4065/ab4dec) discusses 111 and 333 standing waves in diamond. We consider the [ideal inverse-mass ionic coefficients](recoil.md), which require a separate probe model. Suppose each site's displacement projected onto 111 is a centred Gaussian, with arbitrary site-dependent variance. Then 111 and 333 separate the two sublattices by phase. For each sublattice the two components are moments $x=\int z\,d\nu$ and $y=\int z^9\,d\nu$ of a positive attenuation measure, with $0<z\le1$. Jensen's inequality gives a lower bound $(x^9/y)^{1/8}$ on its total inverse-mass weight.

## Fixed inputs

Use `exchanged(6)`, 432 atoms, $\eta=+1/108$ and 50:50 bulk composition. Use `gp6` at 3.576324 Å and `gl` at 3.518980 Å, the same static covariance procedure as [before](recoil.md#thermal-test-on-carbon), and temperatures of 300 and 1,200 K. Use exactly the oriented indices $(1,1,1)$ and $(3,3,3)$. Set the absolute complex error budget to $10^{-5}$ per coefficient, ten times the earlier budget. Exclude no site. Record an inconclusive outcome if the translation or stability checks fail.

## Fixed tests

In **each** of the four cases predict the following.

1. With only 111, the interval from the attenuation upper bound of one includes both signs.
2. With 111 and 333, replace each $x$ by $x-10^{-5}$ and each $y$ by $y+10^{-5}$ in the lower bounds. Use unit total weight to obtain the opposite endpoints. The resulting interval for $\eta$ contains the known order, has lower endpoint above $+0.006$ and width below $0.003$.
3. Reflecting through the bond midpoint negates the interval. A 50:50 mixture with the reflection includes zero.

Report every case, including any missed threshold. The test addresses the gain from a restricted distribution class. A two-coefficient result would not improve the general theorem without that restriction.
