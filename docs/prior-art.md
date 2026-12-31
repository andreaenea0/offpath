# Supercell design and related work

[All references](references.md) · [Isotope order](isotope-order.md#relation-to-earlier-work) · [Weyl phonons](isotopes.md#scope-of-the-literature-check)

[The single-cell question](diamond.md) · [Direct tests](silicon.md) · [Literature review updated 31 December 2026](#search-scope)

The concrete candidate is a **sharp volume and conditioning law** for a prescribed family of cubic grids in the diamond structure. Fix the number of periodic supercells at one. Permit the cell to contain only *representatives* of the target stars. Minimise its volume and then condition the measurement obtained by moving a single atom. The [derivation](diamond.md#proof-of-minimum-volume) and code can be checked independently of any claim of priority.

| Prior result | What to compare |
| --- | --- |
| [Lloyd-Williams and Monserrat, Phys. Rev. B 92, 184301 (2015)](https://doi.org/10.1103/PhysRevB.92.184301) | A nondiagonal cell can target a given rational point with a volume set by the least common multiple of its reduced denominators. OffPath uses this standard result for its individual probes. |
| [Fu et al., Phys. Rev. B 100, 014303 (2019)](https://doi.org/10.1103/PhysRevB.100.014303) | Irreducible derivatives, minimum supercell multiplicity for specified wavevectors, and single-cell and hierarchical bundling are precedents. In the present problem the set of measured points is itself variable. One intersection subgroup has to meet every star. |
| [Bandi and Marianetti, Phys. Rev. B 107, 174302 (2023)](https://doi.org/10.1103/PhysRevB.107.174302) | Condition-number optimisation for bundled irreducible derivatives is established. Here the norm weights every full complex matrix entry on every target point equally. The allowed input moves one atom in a minimum-volume cell. The numerical condition numbers answer different questions. |
| [Togo et al., J. Phys. Condens. Matter 35, 353001 (2023)](https://doi.org/10.1088/1361-648X/acd831) | Grid symmetries, irreducible points, star expansion and finite-displacement reconstruction are standard implementation tools. The inverse here includes the second site's lattice translation phase in a periodic gauge. |
| [Thomsen, *Frozen Phonons on Dense q-Grids Using Minimal Sets of Non-Diagonal Supercells* (2026), preprint](https://arxiv.org/abs/2611.34638) | A close comparison. This work minimises a collection of cells under direct commensurability coverage and explicitly discusses symmetry as a further reduction. The diamond result here fixes one cell, covers stars by symmetry and proves a volume lower bound for all integer repeat counts. It supplies no optimum for the cost of a collection. |

Moving one inequivalent atom in a **full** silicon cell is a familiar symmetry reduction. The meaningful baseline also uses one central difference. For $n=2$ both designs use two force evaluations. They use 64 and 32 atoms respectively. At matched primitive electronic sampling the latter needs two supercell k points instead of one. For $n=3$ the counts are 216 and 72 atoms, and three unfolded supercell k representatives reduce to two with electronic time reversal. Timings depend on the solver, parallelism and cell shape. Volume ratios alone are insufficient to predict wall time.

## Physical interpretation

The W selection rule has context in [*Phonon dispersion in GaAs* (1990)](https://doi.org/10.1088/0953-8984/2/6/006). The tetrahedral little group applies more broadly than sublattice exchange. The latter is essential to the single-displaced-site reconstruction developed here.

Local circular motion and cancelling angular momenta are established topics. See [Ptok et al. on CoSn](https://doi.org/10.1103/PhysRevB.104.054305), [the 2026 APS abstract on sublattice angular momentum](https://meetings-archive.aps.org/smt/2026/mar-g23/2/) and [*Chiral phonons*, Nature Physics (2025)](https://doi.org/10.1038/s41567-025-03001-9). OffPath computes dimensionless traces of local blocks of spectral projectors. These traces are insensitive to the basis of a degenerate subspace. They do not imply a net equilibrium angular momentum, geometrical chirality or a new phase.

## Search scope

Targeted searches of journal papers, preprints, conference records and software documentation covered nondiagonal supercells, commensurate sets, symmetry stars, single-supercell and hierarchical bundled derivatives, condition-number optimisation, diamond and zincblende W modes and sublattice angular momentum. The table identifies the closest formulations found. It is an initial comparison. An earlier equivalent result may exist under a different formulation or in the literature on lattice sampling. There has been no independent peer review of the minimum-volume proof or the numerical interpretation.

For an overlapping result, the useful comparison is the class of allowed supercells, the grid definition, the number of displacement directions, the observable and the error norm. Corrections with references are welcome.
