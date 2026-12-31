# OffPath

**What can a phonon calculation miss, even if you know every mode and eigenvector on two entire planes?**

On the CdGeO₃ lattice, **469 independent changes to the force constants** leave both planes exactly unchanged in a finite-range model. One well-chosen point detects every one of them with equal sensitivity.

[Read the proof · PDF](docs/four.pdf) · [Independent DFT test](docs/probe.md) · [17,364 supercells](docs/phonix.md) · [Audit a Phonopy file](#audit-your-calculation) · [Explore 149 structures](https://offpath.ableoasis34.chatgpt.site/#screen)

![Opposite changes to four image blocks cancel on two reciprocal planes. A single point at one half, one half, one quarter has the highest worst-case sensitivity.](docs/figures/planes.png)

**a** Change the interaction of a pair of atoms with four images in neighbouring cells. **b** The alternating signs cancel on $h=0$ and $k=0$. Sampling those planes more densely cannot reveal the change. **c** At $(1/2,1/2,1/4)$ the two possible layers enter the real and imaginary parts separately. Every invisible perturbation has exactly twice its coefficient norm in the measured matrix. [Figure code](research/plane_figure.py)

## How many matrices do you actually need?

**Four, even if you start without the planes.** In the primitive coordinates of [mp-2951](https://mdr.nims.go.jp/concern/datasets/8336h5937), measure

$$
(0,1,0)/3,\qquad(0,1,1)/3,\qquad(0,1,-1)/3,\qquad(2,2,1)/4.
$$

These four full complex matrices determine all 3,512 allowed ordered image blocks. Any three points leave at least 52 real degrees of freedom. [Construct a model difference invisible at your three points](research/blind.py) or [use the reconstruction API](docs/four.md#use-four-matrices).

The proof assumes a hard 8.193 Å cutoff, transpose reciprocity, ideal C2/c covariance, local translation and rotation sum rules and a fixed global second moment. The four-point minimum holds from 8.09998 to 8.24272 Å. The cutoff is a hypothesis. A full matrix may require many electronic calculations.

**Across seven geometries.** Once both planes are fixed, one sequence of additional measurements reaches the exact minimum on all seven archived structures. Under a common 8 Å cutoff and transpose reciprocity alone, LiAlSi₂O₆ needs two points while Si needs eleven. [Rank table and code](docs/transfer.md)

**What changes with the assumptions?** With only transpose reciprocity, [six points are necessary and sufficient](docs/locality.md) and a 3 × 3 × 3 grid misses an oxygen interaction. The glide and rotation constraints remove that ambiguity. The uniform grid then works too. [Derivation](docs/four.pdf)

**When the model is wrong.** Drop the outermost shell in the six-point CdGeO₃ fit. The relative matrix error at 128 held-out points is only 0.283%, yet the lowest signed frequency at $(1,1,-2)/8$ moves from −0.545 to −0.403 THz. A threshold of −0.5 THz now gives the opposite verdict there.

## What can a symmetry path miss?

Even with a fixed cutoff, agreeing on the full matrices along nine ideal symmetry segments and on the source grid leaves an ambiguity in both models. It is confined to skew couplings between *the same basis site in different cells*. One additional matrix at $(1,1,1)/3$ resolves this entire ambiguity with maximum signal. This assumes independent path data.

**A first-principles check at $(1,1,1)/3$.** The archived CdGeO₃ interpolation fixes the imaginary part of each same-site block to zero. At oxygen 8, fresh CP2K calculations give $\mathrm{Im}\,D_{zy}=+0.32179$ and $\mathrm{Im}\,D_{yz}=-0.32175$ THz² at 900 Ry. These estimates come from separate displacements. The test probes one local response with Γ-only electronic sampling. Some real entries remain sensitive to the grid. [Twenty force calculations, controls and limitations](docs/probe.md)

[How large a change matters?](docs/locality.md#how-large-a-change-matters) · [Replay the certificates](research/compact.py) · [Change a longer-range model in your browser](https://offpath.ableoasis34.chatgpt.site/#experiment)

The next figure asks a different question. Allow longer-range interactions while keeping the fitted periodic blocks fixed. In LiAlSi₂O₆ the smallest cell crossing −0.5 THz changes from **seven primitive cells to eight**. The two dynamical matrices differ by less than 10⁻²⁶ THz² along the nine stored line segments.

![LiAlSi₂O₆. The same data admit two reciprocal-space pockets. A small change at the edge excludes the order-seven point, leaving the order-eight point inside.](docs/figures/ambiguity.png)

**a–b** The lowest branch in the $(h,h,\ell)$ section. The rust contour marks −0.5 THz. **c** The dashed cut passes through $q_n=(1,1,-2)/n$. At $q_7$ the frequency moves from −0.953 to −0.329 THz. At $q_8$ it remains below the threshold. [Source data](https://mdr.nims.go.jp/concern/datasets/jd473248v) · [Figure code](research/ambiguity.py)

The original supercell contains only four primitive cells. It fixes four reciprocal-space matrices. Neither marked point is among them. By allowing longer-range interactions we can change the answer while preserving the original periodized blocks, point symmetry and long-wavelength expansion through second order. The alternative is a controlled counterexample. A larger calculation would be needed to decide which description is closer to the material.

## Can you change the cell instead of adding atoms?

In [Phonix v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full), 8,912 of 17,364 checkable supercells identify **every periodic image with its opposite**. No displacement in those cells can distinguish the odd part of a same-site coupling. The count measures sampling geometry. A material may have no appreciable odd response.

At indices four and eight, **4,459 of 4,721** such calculations admit a cell with the same atom count, at least one distinct pair of opposite wavevectors and no loss of minimum image distance. The trade can cost point symmetry and old measurements. [Methods, data and all 262 exceptions](docs/phonix.md)

![Fixed-size alternatives in Phonix and the gain of a selected force response in the 35 index-four cells of CdGeO₃.](docs/figures/design.png)

**a** The median increase in shortest image distance is 16.4%. **b** For CdGeO₃, maximising this distance alone leaves the specific path ambiguity untouched. The arrow shows how to measure it at unchanged separation. Symbol area counts designs. [Figure code](research/design_figure.py)

```sh
offpath data/examples/2951.yaml.xz --short-range --design-cell --include-q 2 2 1 4
```

The proposed 80-atom cell contains $(2,2,1)/4$ and retains two of the four original points. To retain all four and add that point in a single cell, the smallest choice has 160 atoms. Both matrices are returned in the [design report](docs/phonix.md#choose-a-cell-before-calculating-forces).

## Audit your calculation

OffPath reads a self-contained VASP Phonopy YAML and returns a rational wavevector, a minimum-index supercell and opposite frozen displacements. It checks where interpolation enters and whether a shared force offset could change the result.

![Workflow. Inspect opposite force pairs, find the source grid, prove a threshold crossing and export both signs of a frozen displacement.](docs/figures/workflow.png)

[Schematic in TikZ](research/workflow.tex) · Python 3.11+ · Runs offline after installation

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e ".[phonopy,proof]"
offpath data/examples/6340.yaml.xz --short-range --threshold 0.5 \
  --cell out/li --prove-grid --audit-forces
```

Read `out/li/mode.json` alongside `POSCAR.reference`, `POSCAR.plus` and `POSCAR.minus`. The maximum atomic shift is 0.05 Å by default. Choose a fresh directory for each run.

| In the JSON | What to check | LiAlSi₂O₆ |
| --- | --- | --- |
| `cell` | How many atoms would a follow-up need? | 140 atoms in 7 primitive cells |
| `source.point.pinned` | Does this exact wavevector fold into the input supercell? | `false` |
| `source.parity.odd_channel_blind` | Does the cell merge every pair of opposite images? | `true` |
| `source.grid_status` | Do all compatible finite models have a hit? | `clear_extension` &nbsp; One model clears the threshold everywhere |
| `forces` | What if the mean center of opposite force pairs were subtracted? | −0.953 → −0.923 THz |

Use `--prove-cell --prove-path` as well to verify the minimum index and every point along the continuous path. For a new calculation replace the example with your `phonopy_params.yaml` or `.yaml.xz`. The flag `--short-range` explicitly omits non-analytic corrections (NAC). Negative frequencies denote imaginary modes. A clear path at this threshold may contain smaller imaginary modes.

## What if the wavevector *is* fixed?

In [CsAuSe₃](https://mdr.nims.go.jp/concern/datasets/73666b29z), $(1,1,0)/3$ is one of twelve points fixed by the fitted source cell. Two force-constant solvers and three treatments of electrostatics all put this mode below −1.41 THz. None of their sampled symmetry paths reaches that depth.

Then we went back to the forces. The six pairs of opposite displacements share a substantial even component. Subtracting their mean center before refitting leaves every paired force difference intact.

| Lowest signed frequency at the same point | Original forces | After subtraction | Omit one pair from the estimate |
| --- | ---: | ---: | ---: |
| Traditional | −2.338 | +0.371 | −0.566 to +0.732 |
| symfc | −1.570 | +0.749 | +0.731 to +0.750 |

All values in THz with NAC off. The sign is sensitive to how we estimate the offset. **The next useful calculation is the force at zero displacement.** The subtraction is a diagnostic because the even component may include anharmonicity. The deeper threshold was chosen after inspection. At 0.5 THz the path already shows an instability.

```sh
offpath data/examples/567913.yaml.xz --short-range --threshold 1.5 \
  --cell out/cs --prove-grid --audit-forces
python research/pinned.py
```

[Force-pair analysis](docs/aliasing.md#when-a-pinned-mode-is-fragile) · [360-dimensional Hessian check and all refits](data/pinned.json)

## Replay the result

```sh
python research/replay.py --case 6340
python research/identify.py --case 6340
```

The first command verifies the original model and excludes **202 lower-order wavevectors** up to time reversal. The second constructs the alternative and checks all **171 order-seven points** as well. Omit `--case 6340` to replay all three examples.

| Model | Input cells | Minimum index before → after | Perturbation bracket (THz²) |
| --- | ---: | ---: | ---: |
| [LiAlSi₂O₆](data/proofs/6340.json) | 4 | 7 → 8 | 0.658436 – 0.658437 |
| [CdGeO₃](data/proofs/2951.json) | 4 | 8 → 9 | 0.047493 – 0.047494 |
| [BiSbO₄](data/proofs/23018.json) | 12 | 7 → 8 | 0.064522 – 0.064523 |

The bracket measures the smallest uniform change in the dynamical matrix that can **increase** the index. The lower bound holds for arbitrary Hermitian perturbations. The upper bound comes from a finite, symmetry-preserving construction. The opening figure uses 0.8 THz² to make the separation visible. [Derivation](docs/aliasing.md) · [Proof records](data/identifiability.json)

![The original LiAlSi₂O₆ model along the nine path segments, at increasing supercell indices and in a wider reciprocal-space section.](docs/figures/lithium.png)

In the original model the entire path clears −0.5 THz. The dot on the right is the order-eight grid point. A full 3D search finds a deeper mode near −1.084 THz. Finding the deepest mode and finding the cheapest cell are different optimization problems.

## Does the choice of threshold decide the result?

For LiAlSi₂O₆, **seven cells remain necessary and sufficient from 0.48 to 0.95 THz**. The same wavevector crosses every threshold in this interval and every point on the path clears it. We chose the intervals after inspecting the models. The endpoints are conservative.

![Seven translational phases in a lattice section and verified threshold intervals. LiAlSi₂O₆ has index 7 from 0.48 to 0.95 THz, CdGeO₃ has index 8 from 0.48 to 0.54 THz, and BiSbO₄ has index 7 from 0.36 to 0.56 THz.](docs/figures/order.png)

**a** For $q=(1,1,-2)/7$, each integer labels a phase in sevenths of a turn. The outlined cell repeats the phase at its four corners. **b** The interval bars give a sufficient range for each minimum index $N$. The dashed line marks the screen's original threshold. [TikZ source](research/order.tex)

```sh
python research/replay.py --case 6340 --window 0.48 0.95
```

The proof checks the lower endpoint for path clearance and smaller cells, then checks the upper endpoint for the negative mode. [Why the endpoints suffice](docs/method.md#threshold-intervals)

## A controlled counterexample

![Two scalar square-lattice models. The second has eight isolated negative regions. Their curves on Γ–X–M–Γ coincide.](docs/figures/twins.png)

Write $u=\cos(2\pi h)$ and $v=\cos(2\pi k)$. Consider two scalar optical branches in squared-frequency units,

$$
A=1+\frac{(u+v)^2}{4},\qquad B=A-2(1-u^2)(1-v^2)(u-v)^2.
$$

On Γ–X, $v=1$. On X–M, $u=-1$. On M–Γ, $u=v$. The extra term vanishes everywhere on the path, even with arbitrarily dense sampling. At $(1/3,1/6)$ the two values are $1$ and $-1/8$.

```sh
offpath square --prove-path
offpath control --prove-volume
```

The first command verifies an off-path witness and a clear path. The second encloses the whole reciprocal torus for the control. This example needs only `pip install -e ".[proof]"`.

## What changes in a larger screen?

In a [convenience sample of 149 structures](data/screen.csv), six cross the threshold on the 8³ grid alone, three on the path alone, 41 on both and 99 on neither. Four of the six grid-only cases have NAC data. **All four lose the discrepancy with NAC enabled.** The two remaining cases have unknown corrected behavior. The selection and threshold are exploratory. [LiAlSi₂O₆ and CdGeO₃ lack NAC inputs](data/README.md). BiSbO₄ loses the sampled discrepancy with NAC. None of the model proofs establishes a phase transition.

The [atlas](https://offpath.ableoasis34.chatgpt.site) lets you rotate both spaces, sweep the displacement, export a POSCAR and compare the screens. For local use, open [docs/index.html](docs/index.html) with the adjacent files intact.

## Use the Python API

```python
from offpath import from_phonopy, load_phonopy, path_scan, search
from offpath.cell import smallest_cell
from offpath.proof import verify_witness

model = from_phonopy(load_phonopy("data/examples/6340.yaml.xz"))
print(path_scan(model, tol=0.5))
hit = search(model, tol=0.5, budget=4096)
if hit.status == "witness":
    print(verify_witness(model, hit.q, tol=0.5))
    cell = smallest_cell(model, tol=0.5, max_index=10)
    if cell is not None:
        print(cell.index, cell.matrix)
```

A scan can return `unresolved`. A floating-point bound has its own status, `bounded_float`. Only a successful interval check returns `certified`. See the [method, guarantees and limitations](docs/method.md).

## Reproducibility and credit

[Rebuild the data and figures](data/README.md) · [Contributing](CONTRIBUTING.md) · [Software citation](CITATION.cff) · [MIT license](LICENSE)

The original calculations are by Atsushi Togo, [MDR phonon calculation database](https://doi.org/10.48505/nims.4197), NIMS, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OffPath derives new spectra, sections, displacement fields and proof inputs. Cite the source records, [Phonopy](https://phonopy.github.io/phonopy/citation.html), [SeeK-path](https://doi.org/10.1016/j.commatsci.2016.10.015) and [spglib](https://doi.org/10.1080/27660400.2024.2384822) when using these results.
