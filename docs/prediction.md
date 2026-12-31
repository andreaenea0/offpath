# Prospective test of the one-stencil explanation

[Follow-up with matched electronic meshes](matched.md)

[Results and controls](#results) · [Three-page report](parity.pdf)

This protocol fixes the point, entries and comparison before the new four-cell force evaluations. The calibration data are [already public](https://github.com/andreaenea0/offpath/tree/91ae109f0e44ee9f0be9e60428d9e17a061f8dc6/data/cp2k).

## Question

The [path null space](locality.md#how-large-a-change-matters) leaves one scalar wavevector dependence per Cartesian component of a same-site block. With $(x,y,z)=2\pi q$ it is

$$
g(q)=\sin x+\sin y+2\sin z-\sin(x+z)-\sin(y+z).
$$

Suppose the *entire* observed imaginary zy response is proportional to this stencil. This is a strong, falsifiable assumption. The null-space theorem itself places no such requirement on a new electronic calculation.

## Prediction

Keep site 8 and the archived geometry of mp-2951. Go from $q_3=(1,1,1)/3$ to $q_4=(2,2,1)/4$. The new point is dictated by the [two-plane calculation](four.md). The ratio must be $4/(3\sqrt{3})$. At 600 Ry with 0.010 Å shifts, the three-cell estimates of $\mathrm{Im}\,D_{zy}$ and $-\mathrm{Im}\,D_{yz}$ are 0.323860 and 0.322890 THz². The corresponding four-cell predictions are **0.24931 and 0.24856 THz²**, respectively.

Run four independent CP2K single points with opposite y and z displacements at 600 Ry, retaining the [earlier electronic settings](probe.md#calculation-and-replay) including Γ sampling in the new supercell. Project all four images with phases $1,-i,-1,i$. Report both responses separately, relative deviations from their predictions, the difference between the two estimates and the summed force derivative for each column. No fitting to the four-cell calculation. No discretionary change of site, component or sign.

A discrepancy tests the model **at these settings**. The two supercells also change electronic sampling and grid shape. This experiment cannot isolate those effects, establish a range cutoff or prove that a phonon frequency is wrong. Agreement at two points would leave many possible stencils.

## Results

[Protocol committed before the new runs](https://github.com/andreaenea0/offpath/blob/270bb49d7007f18118368c6283f29ea8aed26c9c/docs/prediction.md) · [Raw force tables](../data/cp2k/quarter) · [Analysis](../research/prediction.py) · [Three-page report](parity.pdf)

The **specified component** transfers within 1.1% at the specified settings. Extending the same assumption to the **whole imaginary site block** fails. The latter test was prompted by the four-cell results. It was not part of the prospective protocol.

Here $q_3$ labels the three-cell probe. It is unrelated to the third point of the [four-matrix design](four.md).

### Raw estimates before any symmetrisation

| Cutoff | Entry | Three cells | Predicted | Four cells | Relative difference | Four-cell sum defect |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 600 Ry | Im D<sub>zy</sub> | 0.323860 | 0.249307 | 0.250974 | +0.67% | 27.16% |
| 600 Ry | −Im D<sub>yz</sub> | 0.322890 | 0.248561 | 0.251115 | +1.03% | 8.17% |
| 900 Ry | Im D<sub>zy</sub> | 0.321786 | 0.247711 | 0.251003 | +1.33% | 0.62% |
| 900 Ry | −Im D<sub>yz</sub> | 0.321751 | 0.247684 | 0.250998 | +1.34% | 1.40% |

The matrix entries are in THz². The two estimates at 600 Ry differ by −0.000141 THz². At 900 Ry the difference is +0.000006 THz². The opposite signs test reciprocity through separate input displacements. They probe one physical entry. No statistical independence is assumed. The last column is $\|\sum_i K_i\|_2/\|K\|_F$ for the unsymmetrised force derivative column. Subtracting a spatially uniform drift changes neither Fourier projection, since the nonzero characters sum to zero. A site-dependent error can survive.

The 900 Ry rows are follow-up calculations prompted by the large force-sum defect. Each uses the 900 Ry three-cell measurement for calibration. The original prediction remains the 600 Ry comparison.

### An exploratory test that fails

The y and z displacements also give x forces. At 600 Ry the same ratio predicts −0.001061 and −0.101977 THz² for the imaginary xy and xz entries. The actual values are **−0.113882 and −0.174791**. The first discrepancy is large even on the scale of the successful zy signal.

At 900 Ry the xy and xz estimates are −0.113609 and −0.171967 THz². We then added two x displacements to check the reverse entries. They give −0.113666 and −0.172043 THz² for $-\operatorname{Im}D_{yx}$ and $-\operatorname{Im}D_{zx}$. The relative summed derivative for x is 0.115%. The full local Hermiticity defect $\|D-D^\dagger\|_F/\|D\|_F$ is 0.128% in the three-cell and 0.129% in the four-cell calculation. These diagnostics do not bound electronic-structure errors.

![Scaling all entries of the imaginary site block fails. The two axial vectors are not collinear.](figures/response.png)

**a** The three independent entries of the imaginary skew part at 900 Ry. **b** The best common direction minimises the sum of squared perpendicular distances in the plane of the two measured vectors. The red segments are these distances. Both panels use the Hermitian projection only after the raw comparisons above. [Plot code](../research/response_figure.py)

### A lower bound in the space of the measurements

For each 900 Ry block write $A=(\operatorname{Im}D-\operatorname{Im}D^\mathsf{T})/2$. Let $u$ and $v$ be the axial vectors $(A_{zy},A_{xz},A_{yx})$ at $q_3$ and $q_4$. Stack them as the rows of $M$. A common scalar profile predicts a pair $(b,rb)$, with $r=4/(3\sqrt3)$ for the path stencil. Least squares gives $b=(u+rv)/(1+r^2)$. Even after refitting all three amplitudes to *both* points, the smallest fractional error is

$$
\min_b \frac{\sqrt{\|u-b\|^2+\|v-rb\|^2}}{\|M\|_F}
=\frac{\|v-ru\|}{\sqrt{1+r^2}\,\|M\|_F}.
$$

Now let the scalar function vary arbitrarily. Its two values and the common axial vector generate a matrix of rank at most one. The distance to the nearest such matrix is its smaller singular value $\sigma_2(M)$. These relative distances are identical in the skew-block Frobenius metric because the axial map changes both norms by the same factor. They are invariant under Cartesian basis rotations.

At 900 Ry we obtain $u=(0.321769,-0.129067,0.001371)$ and $v=(0.251001,-0.172005,0.113637)$ in THz². The angle between the two vectors is **23.7°**. The fixed-profile minimum is **22.36%** of $\|M\|_F$. Even an arbitrary common scalar function leaves **20.48%**. These percentages refer only to the two imaginary skew blocks, whose norm is small compared with the real part of the full Hessian.

At the 8.193 Å cutoff, [the integer null-space calculation](locality.pdf) restricts every correction preserving the source matrices and the nine ideal path segments to the specified profile on this site. The initial same-site imaginary block is zero. The measured pair therefore cannot be reproduced by such a correction. The bound is a distance between the reported matrices and a model class. It is **not an uncertainty bound on CdGeO₃**. Distinct electronic grids, basis errors, changes to the path constraints or longer-range terms could all affect the comparison. A matched electronic sampling study would be needed to separate these effects.

### Reproduce

After [installing the research dependencies](four.md#replay-the-argument), run

```sh
python research/prediction.py
python research/response_figure.py
python -m pip install reportlab==4.4.10
python research/letter.py
```

The analysis verifies the input digests, SCF convergence and force ordering. It also checks the four phases by a direct subtraction of the third and first translated images. To write fresh jobs, run `python research/prediction.py --inputs out/quarter`. Append `--run cp2k.psmp` to run them sequentially instead of only generating the inputs. The [CP2K data files and setup](probe.md#calculation-and-replay) are the same as in the original experiment. Keep `OMP_NUM_THREADS` appropriate to the machine.

The 80-atom runs at 600 Ry started without wavefunction restarts. Two jobs interrupted by memory pressure were rerun with the original inputs. Only complete converged runs enter the record. The finer y and z calculations started from their respective 600 Ry wavefunctions. The additional x calculations started from the 900 Ry y wavefunctions with the same displacement sign. The [ten transcripts](../data/cp2k/quarter) include the complete force vectors and SCF traces. The separate [20 three-cell calculations](probe.md) are unchanged.
