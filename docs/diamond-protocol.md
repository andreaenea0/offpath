# Can one displacement pair recover all 32 silicon matrices?

[Inverse and minimum proof](diamond.md) · [Measured values](silicon.md)

This follow-up was designed after examining the NIMS file and the two small-cell CP2K probes. It fixes a test before generating forces in the new 32-atom cell.

* Use primitive reciprocal coordinates with denominator four. The reference points have even numerator sum. Keep only the 16 with **even second numerator**. Displace a single site on sublattice A along Cartesian [111], normalised to 0.010 Å, in both signs. Use the same silicon structure and PBE settings as in the [small-cell test](silicon-protocol.md).
* Compare a 32-point primitive electronic mesh and its 256-point refinement. Use the same primitive quadrature as in the eight-atom probes at each resolution. Keep the two cell sizes separate when reconstructing.
* Infer the whole periodic-gauge 6 × 6 dynamical matrix at all 32 points using the tetrahedral operations, time reversal and sublattice exchange under inversion. Use Hermitian projection. Report the unprojected inconsistency. No fitted real-space cutoff, frequency shifts or calibration to the reference.
* Compare to all NIMS matrices in relative Frobenius norm. Separately report the error in the imaginary same-site blocks, which carry little of the total norm. Compare the reconstructed two scalar amplitudes with the separate eight-atom probes. Check the W doublet and the force sum. These estimates have different numerical errors and share the same electronic approximation.

A symmetry-reduced round trip on the reference file tests the algebra only. The force runs test whether the design is usable under finite displacements and electronic discretisation. None of the reference values are experimental.

## A direct check at missing points

Added while the 32-atom jobs were running, before the 64-atom jobs. In the full conventional 2 × 2 × 2 supercell, displace site A along **z** by ±0.010 Å with the same 32 primitive electronic points (supercell Γ). Compare the measured six-component column to the prediction of the [111] pair. Split the norm error between the 16 points present in the smaller cell and the 16 absent points. Also compare the latter with the result of setting the imaginary same-site blocks to zero. Do not feed any forces from the larger cell into the reconstruction.

## A test of the factor of three

This additional test follows inspection of the 64-atom holdout. It fixes a new point and both instruments before either force calculation for the new grid. In silicon use a conventional 3 × 3 × 3 target (216 atoms, 108 primitive q points). Use the same 108 points for primitive electronic quadrature. Employ the previous PBE settings and ±0.010 Å displacements.

1. Reconstruct from one displaced atom in 72 atoms, using the direction $(\sqrt{2},0,1)/\sqrt{3}$. Its commensurate points satisfy $x=y$ modulo three for conventional reciprocal coordinates $(x,y,z)/3$.
2. Hold out $q=(1,2,1)/3$ in primitive coordinates. This has conventional label $(2,0,2)$, outside the reduced cell, with the smallest fraction of its star directly covered. Measure the **entire 6 × 6 matrix** in a separate six-atom cell. Displace both sublattices separately along all three axes and keep the raw columns.
3. Compare the relative Frobenius error for the full matrix and the two imaginary same-site blocks together. Report the raw Hermiticity defect, force-sum defects and eigenfrequencies after Hermitian projection. The new forces must not be used to adjust the reconstruction. No external reference or real-space range assumption enters this comparison.
