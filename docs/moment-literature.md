# What the angular NMR moment loses

[OffPath](../README.md) · [Dipolar model](dipolar.md) · [Finite domains](domains.md) · [References](references.md#dipolar-broadening-and-lattice-order)

**A single local pair statistic can certify the two-and-two rule even when the entire cubic-averaged angular second moment cannot.** This distinction locates the ambiguity in the measurement.

## The missing statistic

[Grimm and Baake](references.md#Grimm2008) discuss homometric structures with the same autocorrelation. [Jiao, Stillinger and Torquato](references.md#Jiao2010) construct different two-phase media with identical two-point statistics. Matching a perfect texture to a violating one in diamond requires a different mechanism.

In a stationary field, take the four neighbours of a site, averaging the two central sublattices equally. Write $s_i=\pm1$ for the isotope signs, $Q=\sum_i s_i$, $\theta=\Pr(Q\ne0)$ and $\rho$ for the [mean correlation of the six edges](pair-nmr.md). Since $Q^2$ takes values $0,4,16$,

$$
4\theta\ \le\ \mathbb E Q^2
=4+2\sum_{i<j}\mathbb E[s_i s_j]
=4+12\rho\ \le\ 16\theta.
$$

Every violating law therefore differs from the perfect value $\rho=-1/3$ by at least $\theta/3$. The full pair data separate them. Cubic averaging reduces the [angular second moment](dipolar.md#why-the-entire-averaged-curve-agrees) to two weighted sums across all shells, where changes at different separations can cancel.

## Physical precedents

[Van Vleck](references.md#VanVleck1948) gives the moment method. For diamond, [Sharma et al., Eq. (19)](references.md#Sharma2019) use the random-occupation lattice sum. [Ren et al., Eqs. (4)–(7)](references.md#Ren2023) also treat unlike spins and fourth moments. [Ajoy et al., Fig. 5](references.md#Ajoy2019) average local root-mean-square dipolar scales to model relaxation. The equality proved here concerns the high-field homonuclear second moment alone. Other observables can retain different information.

## Why finite domains matter

The random ordering identity is classical. [Broder, Theorem 1](references.md#Broder1997) gives the probability that two sets select the same minimum. Reversing the order gives the same intersection-to-union ratio for maxima. Matheron’s dead leaves model gives the spatial analogue for two points covered by one visible object, as reviewed by [Bordenave, Gousseau and Roueff, Section 4.1](references.md#Bordenave2006).

[Gousseau and Roueff, Eq. (3.3)](references.md#Gousseau2007) give the closely related two-point law for a tessellation with independent textures. Two sites sample either one common field or independent copies. For zero-mean marks this multiplies the original correlation by the probability of sharing a domain, exactly the factor used [at interfaces](domains.md#3-count-all-pairs-crossing-interfaces).

[Pivato, Theorem 16](references.md#Pivato2001) gives mixing extensions of interior finite marginal laws. [Galicza and Pete](references.md#Galicza2026) discuss weak approximation by factors of independent labels. Here the dipolar sums have infinite range and the target equalities are exact. The [construction](domains.md) uses only independent random labels within a fixed radius of each site, a block factor in the sense of [Holroyd and Liggett](references.md#Holroyd2016). The strict interior margin of the [stripe triangle](dipolar.md#a-sign-reversal-for-every-perfect-texture) lets the weights compensate for interfaces at finite domain size. This leaves room to prescribe any $0<\theta<1$ while preserving both sums in the thermodynamic limit.

## When all triples agree

The [tetrahedral parity theorem](tetra-parity.md) changes the reference to independent half occupation. Now $\rho=0$, so the inequality above permits $1/4\le\theta\le1$. The theorem realizes the entire open interval with finite dependence **even when every triple has the independent law**. Every pair then agrees at every separation, so the ideal NMR curves match without cubic averaging. Both endpoints require dependence at arbitrarily large distances.

[Baake and Ward](references.md#Baake2010) compare Ledrappier’s planar shift with independent signs. The diffraction agrees while certain triples differ. [Deng and Moody](references.md#Deng2009) give aperiodic examples sharing even their three-point correlations. [Peled’s row and column signs](https://www.math.tau.ac.il/~peledron/k_wise_percolation.html) give the planar version of the three-wise independent product construction. The plane flips also occur in the [cubic plaquette Ising model](references.md#Johnston2017).

The even-parity endpoint obeys precisely [Einsiedler and Ward’s four-dot equation](references.md#Einsiedler2005) in primitive coordinates. [Devakul et al.](references.md#Devakul2019) give its Sierpinski tetrahedron interaction. [Myerson-Jain et al.](references.md#MyersonJain2022) compute four-point correlations on tetrahedra of side $2^m$. Here the same parity propagation excludes both endpoints under finite dependence. The local random partition preserves all triple laws. Only tetrahedra whose four neighbours share a mark contribute to the mean four-spin product.

## Search scope

Targeted web and arXiv searches on 1 January 2027 included

- `"13C" "diamond" NMR "second moment" isotopically enriched single crystal orientation dipolar`
- `Jiao Stillinger Torquato pair statistics ambiguity exact degeneracy two phase media 2010`
- `dead leaves model autocorrelation overlap union texture covariance random tessellation Matheron`
- `"finite dependence" "factor of iid" prescribed local marginals stationary random fields lattice`
- `"four-dot" Ledrappier 3 mixing 4 mixing Z3 action tetrahedra`
- `"Sierpinski tetrahedron" "four-point" model Rydberg atoms correlations three dim FCC`

These checks identified the precedents above. They do not establish priority or experimental realization.
