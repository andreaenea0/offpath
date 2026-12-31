# A two-force test in silicon

[Measured values and reconstruction](silicon.md)

This record fixes the comparison before calculating new Si forces. The reference values below were obtained from the [NIMS mp-149 file](../data/examples/149.yaml.xz) with OffPath's traditional short-range Phonopy fit. The choice of material and points follows inspection of that file. These are cross-code reference values, with no error bars assigned.

## Quantities to compare

Keep the archived primitive axes, atom order, coordinates and mass 28.0855 u. Use an eight-atom cell commensurate with $W=(1,2,-1)/4$. Move basis atom 0 in cell zero by $+0.010$ and $-0.010$ Å along Cartesian z. Take the central force difference and sum over its four images with phase $\exp(-2\pi i W\cdot R)$. In units of THz², compare

* $\operatorname{Im}D_{xz}=+7.125271$ and $\operatorname{Re}D_{zz}=116.963526$ on that atom.
* $\sqrt{\operatorname{Re}D_{zz}-\operatorname{Im}D_{xz}}=10.480375$ THz for the sublattice-polarised circular mode. The formula uses the site symmetry at W. It is not a full diagonalisation.

Repeat the z pair in a different eight-atom cell at $(0,1,-1)/4$. The second reference value of $\operatorname{Im}D_{xz}$ is $+3.030055$ THz². Test whether these two numbers reconstruct the odd same-site response across the **32 commensurate points**, including both basis sites. Report the relative norm error on that field and the two amplitudes separately. Use the same axis labels throughout.

## Settings and controls

Use CP2K 2025.1, PBE, DZVP-MOLOPT-SR-GTH-q4 with GTH-PBE-q4, grid cutoff 900 Ry and relative cutoff 40 Ry. Use the folded electronic mesh of the original 64-atom cell's translation group for both eight-atom cells. This defines a common 32-point primitive electronic quadrature for the test. The electronic sampling of the NIMS calculation is not assumed to be the same.

At W repeat the pair along x to check the reverse response, the second diagonal entry and leakage into the other sublattice for the circular combination. Report inconsistencies, including the relative force-sum residual. A small off-diagonal error need not imply accuracy in the diagonal or the frequency. An observation at W cannot establish the response elsewhere without symmetry information.

The single-sublattice character of W modes has precedent in the [GaAs literature](https://doi.org/10.1088/0953-8984/2/6/006). The test concerns how to use that selection rule to audit a force calculation. No priority claim is made.
