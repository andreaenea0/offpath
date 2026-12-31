# Can the same oxygen couple differently to its two periodic images?

[Forces and SCF traces](../data/cp2k) · [Input generator and analysis](../research/probe.py) · [Archived geometry](https://mdr.nims.go.jp/concern/datasets/8336h5937)

In the archived short-range model of CdGeO₃, each block linking an atom to its own images is symmetric. At every wavevector the imaginary part of that same-site block vanishes. Does this prediction survive a fresh electronic calculation at a point chosen to reveal odd couplings?

At $q=(1,1,1)/3$ the independent calculation gives **0.32179 THz²** for $\mathrm{Im}\,D_{zy}$ of oxygen 8, zero-based. Displacing along the other axis gives **−0.32175 THz²** for $\mathrm{Im}\,D_{yz}$. These are raw estimates from separate pairs of self-consistent calculations. No Hermitian symmetrization or acoustic sum-rule correction has been applied.

![Two off-diagonal imaginary entries versus grid cutoff alongside the translation diagnostic for each input direction.](figures/probe.png)

**a** Central differences at 0.010 Å. Both channels are zero in the archived model. **b** Norm of the sum of an unweighted force-derivative column divided by the Frobenius norm of the entire column over all 60 atoms, on a logarithmic scale. A perfectly translation-invariant Hessian gives zero. The low-cutoff calculations are poor for several components. Lines connect evaluated settings. [Plot code](../research/probe_figure.py)

**Follow-up.** The 600 Ry responses above were used to [predict an entry at a second wavevector](prediction.md#results) before running the four-cell calculation. The other entries provide a check on extending this result to a whole site block.

## What was selected?

The point maximizes the sensitivity to the analytic ambiguity left by the [source grid and ideal path](locality.md#how-large-a-change-matters). It is different from the quarter-layer point used to resolve [two-plane data](four.md). The source geometry is shared, but the forces are new. No archived force constant is used to calculate them.

Site 8 was selected from the earlier [adversarial construction](../data/compact.json) for its large axial coefficient. We first displaced along x and y. After seeing the response we added z displacements to check reciprocity and repeated the calculation at finer grid settings. The zy channel is highlighted after inspection. The much smaller xy channel is sensitive to numerical settings. All calculated columns are available.

| Grid cutoff (Ry) | Shift (Å) | Im D<sub>zy</sub> | −Im D<sub>yz</sub> | Im D<sub>zx</sub> | Relative force-sum defect for y |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 400 | 0.010 | 0.323806 | — | 0.134884 | 55.95% |
| 600 | 0.010 | 0.323860 | 0.322890 | 0.127025 | 19.26% |
| 600 | 0.005 | 0.323927 | — | 0.126940 | 21.27% |
| 900 | 0.010 | 0.321786 | 0.321751 | 0.129064 | 2.09% |

Matrix entries are in THz². A dash means no z displacement was run at that setting. The last digits are for replay. Between 600 and 900 Ry the zy estimate changes by about 0.64%. At 600 Ry, halving the displacement changes it by about 0.02%. These comparisons do not give a statistical error bar or a bound on basis and k-point errors.

For the complete 3 × 3 block, the relative Hermiticity defect $\lVert D-D^\dagger\rVert_F/\lVert D\rVert_F$ decreases from 0.637% at 600 Ry to 0.128% at 900 Ry. The real entries show much larger absolute grid dependence than the imaginary zy response. For example, the real zx entry moves from 149.27 through 63.86 to 79.93 THz² at the three cutoffs. The entire block cannot be described as converged.

## How to measure this entry

Use a non-diagonal three-cell supercell. Its integer row basis relative to the archived primitive axes is

$$
H=\begin{pmatrix}1&1&1\\-1&0&1\\0&-1&1\end{pmatrix}.
$$

The cosets are $0,e_3,2e_3$ in that order. Move oxygen 8 in cell zero by $\pm u$ along $\beta$ and read out component $\alpha$ of the force on copies 9, 29 and 49 in CP2K's one-based numbering. At fixed geometry define

$$
K_{\alpha\beta}(R)=-\frac{F_{\alpha}(R;+u_\beta)-F_\alpha(R;-u_\beta)}{2u}.
$$

The force readout is at $R$ while the displaced atom is at zero. In the periodic gauge this probes the coefficient at $-R$. Thus the local response is

$$
D_{\alpha\beta}(q)=\frac{\nu_0^2}{m_\mathrm{O}}
\sum_R K_{\alpha\beta}(R)e^{-2\pi i q\cdot R}.
$$

The imaginary part is proportional to the difference between the two noncentral copies. This cancels the real on-site term. The script converts forces with 51.4220675 eV Å⁻¹ per Hartree/bohr, uses the archived oxygen mass 15.9994 u and Phonopy's VASP conversion factor. A nonzero imaginary off-diagonal element is compatible with a Hermitian matrix and real frequencies in a stable system.

## Calculation and replay

**Electronic settings.** [CP2K Quickstep](https://doi.org/10.1063/5.0007045) 2025.1, GPW, PBE, periodic boundaries, neutral closed shell, Γ-only electronic sampling of the 60-atom cell. No ionic or lattice relaxation. GTH-PBE potentials and DZVP-MOLOPT-SR-GTH basis sets with O q6, Ge q4 and Cd q12. Relative cutoff 40 Ry, `EPS_DEFAULT=1e-10`, `EPS_SCF=1e-8`, Broyden mixing. See the [grid convergence guide](https://manual.cp2k.org/cp2k-2025_1-branch/methods/dft/cutoff.html). The finest grid at 900 Ry is 192 × 180 × 180. No external non-analytic correction was added.

**Replay without CP2K.** From a clean checkout, run

```sh
python -m pip install -c research/constraints.txt -e ".[phonopy,proof]"
python research/probe.py
```

**Recompute forces.** Install CP2K separately with `BASIS_MOLOPT` and `GTH_POTENTIALS` available. The following runs 20 energy-and-force jobs sequentially in a fresh directory. Omitting `--run cp2k.psmp` writes inputs only.

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python research/probe.py --inputs out/probe --run cp2k.psmp
python research/probe.py --replay out/probe
```

The archived calculations used Debian amd64 `cp2k` and `cp2k-data` version `2025.1-1.1`. Runs used two to eight OpenMP threads. Wavefunctions from earlier iterations and nearby displacements were used as starting guesses, including unfinished orbital-transformation trials. Only converged diagonalization runs enter the tables. The starting wavefunctions are not distributed. A clean rerun starts from an atomic guess where a restart is unavailable. Expect SCF trajectories and last digits to differ. The exact coordinates, input hashes, final force tables and SCF traces permit comparison.

| CP2K file | SHA-256 |
| --- | --- |
| BASIS_MOLOPT | `686dd72e7601ee41d4a173e4c7c3946f1e750f03095090f44d3821c180a81a61` |
| GTH_POTENTIALS | `5a9bfbc3b37a55917ade4fb704b80546d210d843759b94e3915e74acfc3fafb2` |

## What survives this test?

A same-site imaginary response that the archived interpolation cannot represent appears in a separate electronic calculation and survives the numerical checks shown. The test probes one oxygen block at one wavevector. Differences in electronic sampling, potentials, basis, geometry relaxation and long-range treatment could affect the comparison. Even at 900 Ry the force-sum diagnostic is nonzero. We do not infer a corrected dispersion, the physical range of the interactions, a soft mode or a transition. Testing those claims would require further full matrices and matched electronic settings.
