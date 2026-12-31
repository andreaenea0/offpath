# Replication plan for the Phonix force constants

[Phonix Group, v2026.03.28](https://huggingface.co/datasets/phonix-db/phonix-full/tree/a2a9dfc422a088003b05a9dfd45396d0b233a872) · [Ohnishi et al.](https://doi.org/10.1038/s41524-026-02033-w)

We inspected the 2001–3000 shard while studying mp-2951. Here we fix the comparison for **IDs 1–1000** before inspecting those harmonic blocks. The unit is a calculation with matching metadata, including relaxed variants. Report deduplicated base IDs separately. The two shards have disjoint IDs, but share a calculation pipeline. Neither is a random sample. The earlier geometry survey used the metadata of both shards.

## Selection and endpoint

For each basis site recover the sequence of real periodised 3 × 3 blocks linking that site to all its images. Sum every ALAMODE HARMONIC term by supercell atom, without any real-space image partition. Stack the axial vectors of the skew parts as rows of a matrix $B$. Two dimensionless quantities suffice.

1. Signal fraction $a=\sqrt{2}\|B\|_F/\|C\|_F$, where $C$ includes the entire same-site sequence including zero displacement.
2. Minimum relative error $e$ of any common direction, given by the root sum of squares of all singular values after the largest divided by $\|B\|_F$. Set $e=0$ for an identically zero signal.

Among all records with at least two distinct opposite pairs, count records with **at least one site satisfying both** $a\ge 0.01$ and $e\ge 0.20$. The exploratory count was 45 out of 89. These cutoffs were chosen after inspection. Our transfer criterion is at least one third of the eligible records in the second shard. Include all zero signals in the denominator. This is a descriptive target for another shard, with no hypothesis test or inference to a material population. Report sensitivity to thresholds of 0.001, 0.01 and 0.05 in amplitude and 0.1, 0.2 and 0.4 in residual.

## Checks

All-self-inverse grids must have zero response. One distinct pair must have rank at most one. For each file check the cell metric up to rigid rotation, translation classes, reciprocity, the equality of the real- and reciprocal-space Gram matrices up to the Fourier normalisation and the atom count. Report missing records and failures separately. A common direction is a test of separability of these same-site blocks. A high residual does not measure frequency error.

## Results

[Plan before opening the second shard](https://github.com/andreaenea0/offpath/blob/c216b730ae22a3808e15d254e3a3131f6e68bd88/docs/replication.md) · [4,606 sites](../data/phonix/sites.csv) · [Counts](../data/phonix/replication.json) · [Analysis](../research/replication.py)

The second shard meets the stated criterion. **60 of 112** eligible calculations have at least one site over both cutoffs. The two percentages are descriptive. A shared electronic-structure workflow may reproduce systematic errors across both sets.

| Calculation records | 2001–3000, exploratory | 1–1000, held out |
| --- | ---: | ---: |
| Tar members without matching metadata | 63 | 52 |
| Joined and checked | 154 | 174 |
| All points self-inverse | 56 | 54 |
| One opposite pair | 9 | 8 |
| Eligible with two or more pairs | 89 | 112 |
| Meet both cutoffs | 45 (50.6%) | 60 (53.6%) |
| Base IDs with at least one hit / eligible IDs | 38 / 73 | 46 / 84 |

All matched records passed. No metadata record in the two intervals lacked a corresponding XML file. The 115 extra members have no matching entry in the metadata cohort and do not enter either denominator. Nine and eight single-pair records respectively passed the rank-one control. The largest relative cell Gram error was below 2.17 × 10⁻⁷. The implementation uses a relative Frobenius tolerance of 10⁻⁶ after an initial entrywise comparison failed on round-off in mp-2072. It does not rescale any force constant.

### Sensitivity

Each entry gives the count in the first shard (out of 89), then the second (out of 112). A single site must meet both thresholds simultaneously.

| Minimum skew fraction | Error ≥ 10% | Error ≥ 20% | Error ≥ 40% |
| ---: | ---: | ---: | ---: |
| 0.1% | 70 / 96 | 62 / 89 | 49 / 72 |
| 1% | 51 / 64 | **45 / 60** | 37 / 52 |
| 5% | 20 / 20 | 18 / 18 | 18 / 18 |

Increasing the amplitude requirement to 5% drops the second count from 60 to 18. The distinction matters when comparing to a model for the entire force response. The residual is normalised by the skew component alone. Site counts are not independent samples.

### Use the same test

```sh
offpath data/examples/149.yaml.xz --short-range --audit-axes
python research/replication.py
```

The CLI reports each site's signal fraction, one- and two-axis residuals and the reciprocity defect before projecting opposite blocks onto transpose reciprocity. Residuals are null below the numerical floor. In the threshold counts such records contribute no positives. For XML inputs the script checks reciprocity directly and retains the original sums.

For a real periodised sequence, opposite axial vectors have opposite signs. The discrete Fourier transform is purely imaginary, and dividing its Gram matrix by the number of translations gives exactly the real-space Gram matrix. This is Parseval applied to each pair of components. Thus both singular-value ratios are invariant under Fourier transformation, a change of orthonormal Cartesian axes and a permutation of the images. A two-fold grid that has already added opposite interactions together cannot undo that addition.

To regenerate from the original release, download [IDs 1–1000](https://huggingface.co/datasets/phonix-db/phonix-full/resolve/a2a9dfc422a088003b05a9dfd45396d0b233a872/subset_tar/data_0000001-0001000.tar.gz) and [IDs 2001–3000](https://huggingface.co/datasets/phonix-db/phonix-full/resolve/a2a9dfc422a088003b05a9dfd45396d0b233a872/subset_tar/data_0002001-0003000.tar.gz) into one directory. Run `python research/replication.py --cache /path/to/archives` to verify the two SHA-256 digests, rebuild the projections and compare them to the distributed copies. Add `--write` to regenerate the data files. [Provenance](../data/README.md#phonix)

## Where the instability search came up empty

We returned to the 328 matched calculations above for a separate, exploratory comparison. For each archived calculation we compared the minimum over the stored ALAMODE path with the minimum over **every mode of every point** in the harmonic eigenvector file. The number of points times the number of branches equals three times the supercell atom count in every record. In a separate metadata comparison the archived path minimum agreed with the tabulated minimum in all 328 cases.

| Cutoff (cm⁻¹) | Neither below | Path only | Eigenvector list only | Both below |
| ---: | ---: | ---: | ---: | ---: |
| −5 | 237 | 61 | 0 | 30 |
| −10 | 254 | 48 | 0 | 26 |
| −15 | 265 | 40 | 0 | 23 |
| −20 | 272 | 36 | 0 | 20 |
| −30 | 280 | 32 | 0 | 16 |

At −15 cm⁻¹ none of the 265 records above threshold on the path fell below it on the stored points. The converse occurred 40 times. The lists are different finite samplings. Neither is a continuous stability certificate. This check provides no evidence for relabelling a material as unstable. The two-shard selection limits any inference about prevalence. The constructed [silicon example](stability.md) answers a separate identifiability question.

[All minima](../data/phonix/path-screen.csv) · [Source reader](../research/path_screen.py). The reader takes the signed square root of the eigenvalue and multiplies by 109737.3157 cm⁻¹. With the two source archives listed above, run the second command to reconstruct every row from the inner archives. The first runs offline on the saved table.

```sh
python research/path_screen.py
python research/path_screen.py --sources /path/to/phonix-shards
```
