# Prospective check · angular momentum in ordered carbon

Freeze this target before running the two direct calculations below. We consider an **ideal** two-site diamond crystal with a common Born–Oppenheimer force field. Put mass 12 at the origin and 13.00335483507 u at $(1,1,1)a/4$. Use conventional cubic Cartesian axes and the cell-periodic matrix as printed in the Quantum ESPRESSO `.dyn` file. Sort the six eigenvalues after mass weighting, lowest first.

**Target.** At $\mathbf q=(0,8,15)/16$ in units of $2\pi/a$, for the **fourth** branch, predict

$$
29 < \nu_4 < 32\ \mathrm{THz}, \qquad
\min(\nu_4-\nu_3,\nu_5-\nu_4)>0.8\ \mathrm{THz},
\qquad \ell_y>0.70,\quad \ell_z<-0.20 .
$$

Here $\boldsymbol\ell=\mathrm{Im}\sum_s e_s^\ast\times e_s$ in units of $\hbar$ per excitation, with unit, mass-weighted eigenvector $e$ and motion proportional to $\exp(-i\omega t)$. Interchanging isotope assignments must reverse the vector while keeping the frequencies. Equal masses must give zero angular momentum for a simple mode. These symmetry checks are separate from the quantitative prediction.

**Selection.** Exploratory interpolation on Phonix mp-66 and two $6^3$ phonon meshes (PBE and LDA, $4^3$ electronic sampling) suggested a large, isolated signal here. We inspected points $(0,j,k)/16$ with $0<j<k<16$, $j+k<24$ and looked for large mean polarization on branches 2–4 with gaps above 0.8 THz. This choice is data-dependent. Other direct wavevectors near two crossings have already been studied. The target is a test of transfer, not a random sample or a measurement.

**Decision.** Require *every* inequality in *both* direct `ph.x` calculations, without fitting or interpolating. Use unshifted $8^3$ electronic sampling, 80/320 Ry, `tr2_ph=1d-12`, with `C.pbe-mt_gipaw.UPF` at 3.576324 Å and `C.UPF` (LDA) at 3.518980 Å. Report both outcomes even if the test fails. An unconverged job is inconclusive. Keep the two outputs separate from the exploratory data.
