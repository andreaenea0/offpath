# OffPath

**How small a supercell can reveal a phonon instability missed by an entire symmetry path?**

For one published LiAlSi₂O₆ force-constant model the answer is **seven primitive cells**. Every point on the nine prescribed line segments stays above −0.5 THz. Move to $\mathbf q=(1,1,-2)/7$ and the lowest signed frequency reaches **−0.953 THz**. The first six supercell indices can be ruled out.

[Explore the 3D atlas](https://offpath.ableoasis34.chatgpt.site) · [Replay the proof](#replay-the-result) · [Read the mathematics](docs/method.md) · [Inspect the data](data/README.md)

![LiAlSi₂O₆. The lowest branch clears the threshold along all nine segments. Order seven is the first supercell index below it. A section through reciprocal space shows two pockets either side of the path.](docs/figures/lithium.png)

*PhononDB [mp-6340](https://mdr.nims.go.jp/concern/datasets/jd473248v).* **a** Equal horizontal space per segment. Faint curves show the next two branches. **b** Lowest frequency among wavevectors of each exact order. **c** A section in primitive reciprocal coordinates. Dashes mark selected path segments and the dot marks the 8³ grid witness. The order-seven mode lies in the same pocket.

OffPath turns a self-contained Phonopy calculation into a wavevector, a displacement pattern and a pair of structures for follow-up calculations. You can independently check the threshold crossing, the entire continuous path and the smallest commensurate cell using interval arithmetic.

> [!IMPORTANT]
> The proofs apply to specific finite harmonic models. The source for LiAlSi₂O₆ lacks the inputs for a non-analytic correction (NAC). In another example, BiSbO₄, including that correction removes the sampled discrepancy. **A model witness alone cannot establish a phase transition.**

## Run a calculation

Use Python 3.11 or newer. After installation, the examples and proofs run offline.

```sh
git clone https://github.com/andreaenea0/offpath.git
cd offpath
python -m pip install -e ".[phonopy,proof]"
offpath data/examples/6340.yaml.xz --short-range --threshold 0.5 --cell out/li
```

The JSON separates three questions.

| Question | LiAlSi₂O₆ result | Meaning |
| --- | ---: | --- |
| What does the path sample see? | −0.3405 THz | 101 evaluations per segment |
| How deep a mode can a 3D search find? | −1.0841 THz | A local witness, with no global optimality claim |
| What is the smallest cell crossing the threshold? | −0.9531 THz | 7 primitive cells, 140 atoms |

Open `out/li/POSCAR.reference`, `POSCAR.plus` and `POSCAR.minus`. The two distortions have opposite signs and a maximum shift of 0.05 Å. The accompanying `mode.json` records the chosen wavevector, integer cell matrix, input digest and frequency. Use a new directory for each run.

For a new material, substitute a self-contained VASP `phonopy_params.yaml` or `.yaml.xz`. The `--short-range` flag explicitly excludes NAC. Check the original calculation with its electrostatic terms before interpreting any soft mode.

## Replay the result

The three archived cases can be checked with NumPy and python-flint alone. The input matrices, path endpoints and witness vectors are in [data/proofs](data/proofs).

```sh
python research/replay.py --case 6340
```

The verifier covers nine continuous segments in **805 interval boxes** including parent boxes. It checks a negative Rayleigh quotient at the rational witness and excludes **202 lower-order wavevectors** up to time reversal. These computations use the stored binary64 coefficients as exact inputs.

| Model | Path sample | 8³ grid | Smallest index | NAC inputs |
| --- | ---: | ---: | ---: | --- |
| [LiAlSi₂O₆](data/proofs/6340.json) | −0.340 | −1.061 | 7 | Absent |
| [CdGeO₃](data/proofs/2951.json) | −0.268 | −0.545 | 8 | Absent |
| [BiSbO₄](data/proofs/23018.json) | ≈ 0 | −0.614 | 7 | Present |

Values in THz with NAC off. Run `python research/replay.py` for all three cases. To verify a new input, add `--prove-path --prove-cell` to the calculation above. The proof can take substantially longer than the scan.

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

In a [convenience sample of 149 structures](data/screen.csv), six cross the threshold on the 8³ grid alone, three on the path alone, 41 on both and 99 on neither. Four of the six grid-only cases have NAC data. **All four lose the discrepancy with NAC enabled.** The two remaining cases have unknown corrected behavior. The selection and threshold are exploratory.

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
