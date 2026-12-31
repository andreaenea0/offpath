# OffPath

**How much of a phonon calculation can you recover from one displaced atom?**

In silicon, move one atom along $[111]$ in a **32-atom** supercell and calculate the forces for both signs. Those two force tables determine all **32 complex dynamical matrices** of the conventional **64-atom** calculation in the harmonic limit. Half the wavevectors are absent from the smaller cell.

[Read the proof · PDF](docs/diamond.pdf) · [Use your own forces](docs/diamond.md#run-it-with-your-own-forces) · [Inspect the CP2K measurements](docs/silicon.md) · [Audit a Phonopy file](#audit-your-calculation) · [Prior work](docs/prior-art.md)

![A 32-atom silicon prism, the sampled reciprocal layers and a direct test of the predicted response at all 16 missing wavevectors.](docs/figures/diamond.png)

**a** The smaller cell contains one representative of each coloured site. **b** Its two sampled layers contain a representative of every symmetry orbit. **c** A separate 64-atom calculation measured the response to a z displacement. On the 16 missing points the relative error was **0.0162%**. Remove the local imaginary blocks and it rises to **3.09%**. Each row represents a pair of opposite points. [Protocol recorded before the check](https://github.com/andreaenea0/offpath/blob/cdee04a3f2de296f4eb7008523b844b930d43210/docs/diamond-protocol.md) · [Figure code](research/diamond_figure.py)

## How small can the cell be?

For an ideal diamond crystal with $n$ repeats of the conventional cell in each direction, the minimum volume of a **single periodic supercell** is one third of the original when $3$ divides $n$, and one half otherwise. The proof allows unlimited displacements in the competing cell. The construction needs one atom and one direction. No interaction cutoff enters.

| Target grid | Full cell | Minimum cell | Independent test in Si |
| --- | ---: | ---: | --- |
| 32 matrices | 64 atoms | **32 atoms** | One column at 16 absent points · **0.0162%** error |
| 108 matrices | 216 atoms | **72 atoms** | [36 entries at one absent point](docs/silicon.md#a-complete-off-cell-matrix) · **0.0114%** error |

Volume and computer time are different quantities. The reduced cells require more electronic k points for matched sampling. The theorem assumes ideal symmetry and exact harmonic response. The numerical tests compare finite displacements on matched electronic meshes and track changes under mesh refinement.

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e ".[phonopy,proof]"
python research/diamond.py
python research/silicon.py --export out/si
```

This replays the archived forces offline and checks every complex matrix after export. The Phonopy models are also available directly for [32 points](data/cp2k/silicon/phonopy_params.yaml) and [108 points](data/cp2k/silicon/108/phonopy_params.yaml). They use 864 and 108 primitive electronic k points respectively. [How to run CP2K from scratch](docs/silicon.md#reproduce) · [Which symmetries are essential?](docs/diamond.md#constructive-inverse-and-optimal-direction)

## What can two entire reciprocal planes miss?

On the CdGeO₃ lattice, **469 independent changes to the force constants** leave both planes exactly unchanged in a finite-range model. One well-chosen point detects every one of them with equal sensitivity. OffPath finds such gaps in reciprocal-space sampling and designs the supercells needed to test them.

[Read the proof · PDF](docs/four.pdf) · [New force measurements · PDF](docs/parity.pdf) · [17,364 supercells](docs/phonix.md) · [Audit a Phonopy file](#audit-your-calculation) · [Explore 149 structures](https://offpath.ableoasis34.chatgpt.site/#screen)

![Opposite changes to four image blocks cancel on two reciprocal planes. A single point at one half, one half, one quarter has the highest worst-case sensitivity.](docs/figures/planes.png)

**a** Change the interaction of a pair of atoms with four images in neighbouring cells. **b** The alternating signs cancel on $h=0$ and $k=0$. Sampling those planes more densely cannot reveal the change. **c** At $(1/2,1/2,1/4)$ the two possible layers enter the real and imaginary parts separately. Every invisible perturbation has exactly twice its coefficient norm in the measured matrix. [Figure code](research/plane_figure.py)

## How many matrices do you need?

**Four, even if you start without the planes.** In the primitive coordinates of [mp-2951](https://mdr.nims.go.jp/concern/datasets/8336h5937), measure

$$
(0,1,0)/3,\qquad(0,1,1)/3,\qquad(0,1,-1)/3,\qquad(2,2,1)/4.
$$

These four full complex matrices determine all 3,512 allowed ordered image blocks. Any three points leave at least 52 real degrees of freedom. [Construct a model difference invisible at your three points](research/blind.py) or [use the reconstruction API](docs/four.md#use-four-matrices).

The proof assumes a hard 8.193 Å cutoff, transpose reciprocity, ideal C2/c covariance, local translation and rotation sum rules and a fixed global second moment. The four-point minimum holds from 8.09998 to 8.24272 Å. The cutoff is a hypothesis. A full matrix may require many electronic calculations.

**Across seven geometries.** Once both planes are fixed, one sequence of additional measurements reaches the exact minimum on all seven archived structures. Under a common 8 Å cutoff and transpose reciprocity alone, LiAlSi₂O₆ needs two points while Si needs eleven. [Rank table and code](docs/transfer.md)

**What changes with the assumptions?** With only transpose reciprocity, [six points are necessary and sufficient](docs/locality.md) and a 3 × 3 × 3 grid misses an oxygen interaction. The glide and rotation constraints remove that ambiguity. The uniform grid then works too. [Derivation](docs/four.pdf)

**When the model is wrong.** Drop the outermost shell in the six-point CdGeO₃ fit. The relative matrix error at 128 held-out points is only 0.283%, yet the lowest signed frequency at $(1,1,-2)/8$ moves from −0.545 to −0.403 THz. A threshold of −0.5 THz now gives the opposite verdict there.

## Can the missing interaction predict a new measurement?

On CdGeO₃ a different constraint gives a simple test. Fix the source grid and nine ideal symmetry segments. At 8.193 Å the only remaining change couples each atom to its own images with [one known wavevector dependence](docs/locality.md#how-large-a-change-matters). The original interpolation sets this imaginary response to zero.

At $(1,1,1)/3$ we [measured a nonzero response](docs/probe.md) on oxygen 8 with CP2K. If that one function explains the signal, it must scale by $4/(3\sqrt{3})$ at $(2,2,1)/4$. We [committed the prediction](https://github.com/andreaenea0/offpath/blob/270bb49d7007f18118368c6283f29ea8aed26c9c/docs/prediction.md) before running the new 80-atom calculation.

| 600 Ry, THz² | Predicted | Measured | Difference |
| --- | ---: | ---: | ---: |
| Im D<sub>zy</sub> | 0.24931 | 0.25097 | +0.67% |
| −Im D<sub>yz</sub> | 0.24856 | 0.25111 | +1.03% |

**The agreement depends on which entry you test.** At 900 Ry the two independent estimates agree to within 0.000006 THz². Yet even if we let the scalar function take *any* values, a common tensor direction leaves a minimum relative error of **20.48%** across the two imaginary skew blocks.

![The selected entry agrees, while the other two components break the prediction. The best common direction leaves a residual.](docs/figures/response.png)

**Does this survive a change of electronic sampling?** The [original measurements](docs/prediction.md#results) above used supercell Γ, so the two cells had different electronic meshes. [Twelve further calculations](docs/matched.md#results) match the same 12 primitive k points. The discrepancy on zy rises from 1.33% to 6.87% at 900 Ry. The best common direction still misses **19.976%** of the two-block signal. The full-block test was exploratory. The common mesh lies in a plane, so three-dimensional convergence remains open. [Figure code](research/response_figure.py)

## Can a local response keep a fixed axis?

In a [second set of Phonix force constants](docs/replication.md#results), **60 of 112** eligible calculations contain a site where even the best fixed direction misses at least 20% of the imaginary same-site signal. That signal must amount to at least 1% of the whole same-site response to count. The two thresholds were [fixed before inspecting these forces](https://github.com/andreaenea0/offpath/blob/c216b730ae22a3808e15d254e3a3131f6e68bd88/docs/replication.md). This tests the direction of a local response across wavevectors, independently of the direction of the input displacement. Try `offpath data/examples/149.yaml.xz --short-range --audit-axes`.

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

## What else can you check?

| Question | Reproducible case |
| --- | --- |
| Can identical input forces imply different minimum cell sizes? | [LiAlSi₂O₆ needs seven or eight cells, depending on interpolation](docs/cases.md#how-much-does-interpolation-matter) |
| Does the answer change with the chosen threshold? | [Three intervals verified over continuous symmetry paths](docs/cases.md#does-the-choice-of-threshold-decide-the-result) |
| Can a mode change sign at a point the cell measures directly? | [Displacement-pair offsets in CsAuSe₃](docs/cases.md#what-if-the-wavevector-is-fixed) |
| What changes with long-range electrostatics? | [Four discrepancies disappear when non-analytic corrections are enabled](docs/cases.md#what-changes-in-a-larger-screen) |
| Can I run a minimal example without a crystal file? | [Two square lattices with identical paths](docs/cases.md#a-controlled-counterexample) |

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

The original Phonopy inputs are by Atsushi Togo, [MDR phonon calculation database](https://doi.org/10.48505/nims.4197), NIMS, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OffPath derives new spectra, sections, displacement fields and proof inputs. Cite the source records, [Phonopy](https://phonopy.github.io/phonopy/citation.html), [SeeK-path](https://doi.org/10.1016/j.commatsci.2016.10.015) and [spglib](https://doi.org/10.1080/27660400.2024.2384822) when using these results.

The supercell survey uses [Phonix v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full) by [Ohnishi et al.](https://doi.org/10.1038/s41524-026-02033-w), CC BY 4.0. The independent [CP2K](https://doi.org/10.1063/5.0007045) calculations were performed for OffPath. See [data provenance and licences](data/README.md).
