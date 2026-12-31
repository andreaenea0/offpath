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
