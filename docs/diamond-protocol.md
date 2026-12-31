# Can one displacement pair recover all 32 silicon matrices?

This follow-up was designed after examining the NIMS file and the two small-cell CP2K probes. It fixes a test before generating forces in the new 32-atom cell.

* Use primitive reciprocal coordinates with denominator four. The reference points have even numerator sum. Keep only the 16 with **even second numerator**. Displace a single site on sublattice A along Cartesian [111], normalised to 0.010 Å, in both signs. Use the same silicon structure and PBE settings as in the [small-cell test](silicon-protocol.md).
* Compare a 32-point primitive electronic mesh and its 256-point refinement. Use the same primitive quadrature as in the eight-atom probes at each resolution. Keep the two cell sizes separate when reconstructing.
* Infer the whole periodic-gauge 6 × 6 dynamical matrix at all 32 points using the tetrahedral operations, time reversal and sublattice exchange under inversion. Use Hermitian projection. Report the unprojected inconsistency. No fitted real-space cutoff, frequency shifts or calibration to the reference.
* Compare to all NIMS matrices in relative Frobenius norm. Separately report the error in the imaginary same-site blocks, which carry little of the total norm. Compare the reconstructed two scalar amplitudes with the separate eight-atom probes. Check the W doublet and the force sum. These estimates have different numerical errors and share the same electronic approximation.

A symmetry-reduced round trip on the reference file tests the algebra only. The force runs test whether the design is usable under finite displacements and electronic discretisation. None of the reference values are experimental.

## A direct check at missing points

Added while the 32-atom jobs were running, before the 64-atom jobs. In the full conventional 2 × 2 × 2 supercell, displace site A along **z** by ±0.010 Å with the same 32 primitive electronic points (supercell Γ). Compare the measured six-component column to the prediction of the [111] pair. Split the norm error between the 16 points present in the smaller cell and the 16 absent points. Also compare the latter with the result of setting the imaginary same-site blocks to zero. Do not feed any forces from the larger cell into the reconstruction.
