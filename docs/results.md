# Sampling, reconstruction and force tests

[OffPath](../README.md) · [Fourier limits](recoil-local.md) · [Thermal test](recoil.md) · [Circular spectra](circular.md) · [Two versus three phases](two-phases.md) · [Order and correlations](isotope-order.md) · [Weyl phonons](isotopes.md) · [Path screen](replication.md#where-the-instability-search-came-up-empty) · [Stability and invisible interactions](stability.md)

**How much of a phonon calculation can you recover from one displaced atom?**

In silicon, move one atom along $[111]$ in a **32-atom** supercell and calculate the forces for both signs. Those two force tables determine all **32 complex dynamical matrices** of the conventional **64-atom** calculation in the harmonic limit. Half the wavevectors are absent from the smaller cell.

[Read the proof · PDF](diamond.pdf) · [Use your own forces](diamond.md#run-it-with-your-own-forces) · [Inspect the CP2K measurements](silicon.md) · [Audit a Phonopy file](../README.md#audit-your-calculation) · [Prior work](prior-art.md)

![A 32-atom silicon prism, the sampled reciprocal layers and a direct test of the predicted response at all 16 missing wavevectors.](figures/diamond.png)

**a** The smaller cell contains one representative of each coloured site. **b** Its two sampled layers contain a representative of every symmetry orbit. **c** A separate 64-atom calculation measured the response to a z displacement. On the 16 missing points the relative error was **0.0162%**. Remove the local imaginary blocks and it rises to **3.09%**. Each row represents a pair of opposite points. [Protocol recorded before the check](https://github.com/andreaenea0/offpath/blob/cdee04a3f2de296f4eb7008523b844b930d43210/docs/diamond-protocol.md) · [Figure code](../research/diamond_figure.py)

## How small can the cell be?

For an ideal diamond crystal with $n$ repeats of the conventional cell in each direction, the minimum volume of a **single periodic supercell** is one third of the original when $3$ divides $n$, and one half otherwise. The proof allows unlimited displacements in the competing cell. The construction needs one atom and one direction. No interaction cutoff enters.

| Target grid | Full cell | Minimum cell | Independent test in Si |
| --- | ---: | ---: | --- |
| 32 matrices | 64 atoms | **32 atoms** | One column at 16 absent points · **0.0162%** error |
| 108 matrices | 216 atoms | **72 atoms** | [36 entries at one absent point](silicon.md#a-complete-off-cell-matrix) · **0.0114%** error |

Volume and computer time are different quantities. The reduced cells require more electronic k points for matched sampling. The theorem assumes ideal symmetry and exact harmonic response. The numerical tests compare finite displacements on matched electronic meshes and track changes under mesh refinement.

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e ".[phonopy,proof]"
python research/diamond.py
python research/silicon.py --export out/si
```

This replays the archived forces offline and checks every complex matrix after export. The Phonopy models are also available directly for [32 points](../data/cp2k/silicon/phonopy_params.yaml) and [108 points](../data/cp2k/silicon/108/phonopy_params.yaml). They use 864 and 108 primitive electronic k points respectively. [How to run CP2K from scratch](silicon.md#reproduce) · [Which symmetries are essential?](diamond.md#constructive-inverse-and-optimal-direction)

## What can two entire reciprocal planes miss?

On the CdGeO₃ lattice, **469 independent changes to the force constants** leave both planes exactly unchanged in a finite-range model. One well-chosen point detects every one of them with equal sensitivity. OffPath finds such gaps in reciprocal-space sampling and designs the supercells needed to test them.

[Read the proof · PDF](four.pdf) · [New force measurements · PDF](parity.pdf) · [17,364 supercells](phonix.md) · [Audit a Phonopy file](../README.md#audit-your-calculation) · [Explore 149 structures](https://offpath.ableoasis34.chatgpt.site/#screen)

![Opposite changes to four image blocks cancel on two reciprocal planes. A single point at one half, one half, one quarter has the highest worst-case sensitivity.](figures/planes.png)

**a** Change the interaction of a pair of atoms with four images in neighbouring cells. **b** The alternating signs cancel on $h=0$ and $k=0$. Sampling those planes more densely cannot reveal the change. **c** At $(1/2,1/2,1/4)$ the two possible layers enter the real and imaginary parts separately. Every invisible perturbation has exactly twice its coefficient norm in the measured matrix. [Figure code](../research/plane_figure.py)

## How many matrices do you need?

**Four, even if you start without the planes.** In the primitive coordinates of [mp-2951](https://mdr.nims.go.jp/concern/datasets/8336h5937), measure

$$
(0,1,0)/3,\qquad(0,1,1)/3,\qquad(0,1,-1)/3,\qquad(2,2,1)/4.
$$

These four full complex matrices determine all 3,512 allowed ordered image blocks. Any three points leave at least 52 real degrees of freedom. [Construct a model difference invisible at your three points](../research/blind.py) or [use the reconstruction API](four.md#use-four-matrices).

The proof assumes a hard 8.193 Å cutoff, transpose reciprocity, ideal C2/c covariance, local translation and rotation sum rules and a fixed global second moment. The four-point minimum holds from 8.09998 to 8.24272 Å. The cutoff is a hypothesis. A full matrix may require many electronic calculations.

**Across seven geometries.** Once both planes are fixed, one sequence of additional measurements reaches the exact minimum on all seven archived structures. Under a common 8 Å cutoff and transpose reciprocity alone, LiAlSi₂O₆ needs two points while Si needs eleven. [Rank table and code](transfer.md)

**What changes with the assumptions?** With only transpose reciprocity, [six points are necessary and sufficient](locality.md) and a 3 × 3 × 3 grid misses an oxygen interaction. The glide and rotation constraints remove that ambiguity. The uniform grid then works too. [Derivation](four.pdf)

**When the model is wrong.** Drop the outermost shell in the six-point CdGeO₃ fit. The relative matrix error at 128 held-out points is only 0.283%, yet the lowest signed frequency at $(1,1,-2)/8$ moves from −0.545 to −0.403 THz. A threshold of −0.5 THz now gives the opposite verdict there.

## Can the missing interaction predict a new measurement?

On CdGeO₃ a different constraint gives a simple test. Fix the source grid and nine ideal symmetry segments. At 8.193 Å the only remaining change couples each atom to its own images with [one known wavevector dependence](locality.md#how-large-a-change-matters). The original interpolation sets this imaginary response to zero.

At $(1,1,1)/3$ we [measured a nonzero response](probe.md) on oxygen 8 with CP2K. If that one function explains the signal, it must scale by $4/(3\sqrt{3})$ at $(2,2,1)/4$. We [committed the prediction](https://github.com/andreaenea0/offpath/blob/270bb49d7007f18118368c6283f29ea8aed26c9c/docs/prediction.md) before running the new 80-atom calculation.

| 600 Ry, THz² | Predicted | Measured | Difference |
| --- | ---: | ---: | ---: |
| Im D<sub>zy</sub> | 0.24931 | 0.25097 | +0.67% |
| −Im D<sub>yz</sub> | 0.24856 | 0.25111 | +1.03% |

**The agreement depends on which entry you test.** At 900 Ry the two independent estimates agree to within 0.000006 THz². Yet even if we let the scalar function take *any* values, a common tensor direction leaves a minimum relative error of **20.48%** across the two imaginary skew blocks.

![The selected entry agrees, while the other two components break the prediction. The best common direction leaves a residual.](figures/response.png)

**Does this survive a change of electronic sampling?** The [original measurements](prediction.md#results) above used supercell Γ, so the two cells had different electronic meshes. [Twelve further calculations](matched.md#results) match the same 12 primitive k points. The discrepancy on zy rises from 1.33% to 6.87% at 900 Ry. The best common direction still misses **19.976%** of the two-block signal. The full-block test was exploratory. The common mesh lies in a plane, so three-dimensional convergence remains open. [Figure code](../research/response_figure.py)

## Can a local response keep a fixed axis?

In a [second set of Phonix force constants](replication.md#results), **60 of 112** eligible calculations contain a site where even the best fixed direction misses at least 20% of the imaginary same-site signal. That signal must amount to at least 1% of the whole same-site response to count. The two thresholds were [fixed before inspecting these forces](https://github.com/andreaenea0/offpath/blob/c216b730ae22a3808e15d254e3a3131f6e68bd88/docs/replication.md). This tests the direction of a local response across wavevectors, independently of the direction of the input displacement. Try `offpath data/examples/149.yaml.xz --short-range --audit-axes`.

## Can you change the cell instead of adding atoms?

In [Phonix v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full), 8,912 of 17,364 checkable supercells identify **every periodic image with its opposite**. No displacement in those cells can distinguish the odd part of a same-site coupling. The count measures sampling geometry. A material may have no appreciable odd response.

At indices four and eight, **4,459 of 4,721** such calculations admit a cell with the same atom count, at least one distinct pair of opposite wavevectors and no loss of minimum image distance. The trade can cost point symmetry and old measurements. [Methods, data and all 262 exceptions](phonix.md)

![Fixed-size alternatives in Phonix and the gain of a selected force response in the 35 index-four cells of CdGeO₃.](figures/design.png)

**a** The median increase in shortest image distance is 16.4%. **b** For CdGeO₃, maximising this distance alone leaves the specific path ambiguity untouched. The arrow shows how to measure it at unchanged separation. Symbol area counts designs. [Figure code](../research/design_figure.py)

```sh
offpath data/examples/2951.yaml.xz --short-range --design-cell --include-q 2 2 1 4
```

The proposed 80-atom cell contains $(2,2,1)/4$ and retains two of the four original points. To retain all four and add that point in a single cell, the smallest choice has 160 atoms. Both matrices are returned in the [design report](phonix.md#choose-a-cell-before-calculating-forces).
