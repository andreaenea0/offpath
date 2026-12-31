# Off-path modes and minimum supercells

[CLI setup](../README.md#audit-your-calculation) · [Interactive experiment](https://offpath.ableoasis34.chatgpt.site/#experiment) · [Threshold certificates](method.md#threshold-intervals)

## How much does interpolation matter?

Allow longer-range interactions while keeping the fitted periodic blocks fixed. In LiAlSi₂O₆ the smallest cell crossing −0.5 THz changes from **seven primitive cells to eight**. The two dynamical matrices differ by less than 10⁻²⁶ THz² along the nine stored line segments.

![LiAlSi₂O₆. The same data admit two reciprocal-space pockets. A small change at the edge excludes the order-seven point, leaving the order-eight point inside.](figures/ambiguity.png)

**a–b** The lowest branch in the $(h,h,\ell)$ section. The rust contour marks −0.5 THz. **c** The dashed cut passes through $q_n=(1,1,-2)/n$. At $q_7$ the frequency moves from −0.953 to −0.329 THz. At $q_8$ it remains below the threshold. [Source data](https://mdr.nims.go.jp/concern/datasets/jd473248v) · [Figure code](../research/ambiguity.py)

The original supercell contains only four primitive cells. It fixes four reciprocal-space matrices. Neither marked point is among them. By allowing longer-range interactions we can change the answer while preserving the original periodized blocks, point symmetry and long-wavelength expansion through second order. The alternative is a controlled counterexample. A larger calculation would be needed to decide which description is closer to the material.

## Replay the result

```sh
python research/replay.py --case 6340
python research/identify.py --case 6340
```

The first command verifies the original model and excludes **202 lower-order wavevectors** up to time reversal. The second constructs the alternative and checks all **171 order-seven points** as well. Omit `--case 6340` to replay all three examples.

| Model | Input cells | Minimum index before → after | Perturbation bracket (THz²) |
| --- | ---: | ---: | ---: |
| [LiAlSi₂O₆](../data/proofs/6340.json) | 4 | 7 → 8 | 0.658436 – 0.658437 |
| [CdGeO₃](../data/proofs/2951.json) | 4 | 8 → 9 | 0.047493 – 0.047494 |
| [BiSbO₄](../data/proofs/23018.json) | 12 | 7 → 8 | 0.064522 – 0.064523 |

The bracket measures the smallest uniform change in the dynamical matrix that can **increase** the index. The lower bound holds for arbitrary Hermitian perturbations. The upper bound comes from a finite, symmetry-preserving construction. The opening figure uses 0.8 THz² to make the separation visible. [Derivation](aliasing.md) · [Proof records](../data/identifiability.json)

![The original LiAlSi₂O₆ model along the nine path segments, at increasing supercell indices and in a wider reciprocal-space section.](figures/lithium.png)

In the original model the entire path clears −0.5 THz. The dot on the right is the order-eight grid point. A full 3D search finds a deeper mode near −1.084 THz. Finding the deepest mode and finding the cheapest cell are different optimization problems.

## Does the choice of threshold decide the result?

For LiAlSi₂O₆, **seven cells remain necessary and sufficient from 0.48 to 0.95 THz**. The same wavevector crosses every threshold in this interval and every point on the path clears it. We chose the intervals after inspecting the models. The endpoints are conservative.

![Seven translational phases in a lattice section and verified threshold intervals. LiAlSi₂O₆ has index 7 from 0.48 to 0.95 THz, CdGeO₃ has index 8 from 0.48 to 0.54 THz, and BiSbO₄ has index 7 from 0.36 to 0.56 THz.](figures/order.png)

**a** For $q=(1,1,-2)/7$, each integer labels a phase in sevenths of a turn. The outlined cell repeats the phase at its four corners. **b** The interval bars give a sufficient range for each minimum index $N$. The dashed line marks the screen's original threshold. [TikZ source](../research/order.tex)

```sh
python research/replay.py --case 6340 --window 0.48 0.95
```

The proof checks the lower endpoint for path clearance and smaller cells, then checks the upper endpoint for the negative mode. [Why the endpoints suffice](method.md#threshold-intervals)

## A controlled counterexample

![Two scalar square-lattice models. The second has eight isolated negative regions. Their curves on Γ–X–M–Γ coincide.](figures/twins.png)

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

[Force-pair analysis](aliasing.md#when-a-pinned-mode-is-fragile) · [360-dimensional Hessian check and all refits](../data/pinned.json)

## What changes in a larger screen?

In a [convenience sample of 149 structures](../data/screen.csv), six cross the threshold on the 8³ grid alone, three on the path alone, 41 on both and 99 on neither. Four of the six grid-only cases have NAC data. **All four lose the discrepancy with NAC enabled.** The two remaining cases have unknown corrected behavior. The selection and threshold are exploratory. [LiAlSi₂O₆ and CdGeO₃ lack NAC inputs](../data/README.md). BiSbO₄ loses the sampled discrepancy with NAC. None of the model proofs establishes a phase transition.

The [atlas](https://offpath.ableoasis34.chatgpt.site) lets you rotate both spaces, sweep the displacement, export a POSCAR and compare the screens. For local use, open [docs/index.html](index.html) with the adjacent files intact.
