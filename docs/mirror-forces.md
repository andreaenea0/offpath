# Force controls for the hidden interaction

[The two filters](stability.md#what-can-all-the-mirrors-miss) · [Raw force tables](../data/cp2k/matched) · [CP2K inputs](../research/matched.py) · [Analysis](../research/mirrors.py)

The construction answers what measurements can exclude. We also tested a stronger physical hypothesis. If a missing scalar interaction explains the interpolation error, the difference between the observed and predicted columns must be a scalar multiple of the corresponding columns of the identity. How much of the difference survives even the best such fit?

### Design

Each of the three cyclic supercells supplies all multiples of a generator $q$. We displace site A along each of x, y and z by ±0.010 Å, using CP2K 2025.1 at 900 Ry. Each row below uses the three **directly measured** complex columns, without projecting their values. All six displacements per cell converged. The comparison model is recovered from one [111] pair in a different 32-atom cell and interpolated between its 32 target points. For each comparison we fold exactly the same primitive electronic mesh into both supercells. The interpolation here precedes the small on-site correction used in the proofs.

| Cell | Primitive generator | Role of the generator | Control on the original grid | Primitive electronic mesh size |
| --- | --- | --- | --- | ---: |
| [12 atoms](../data/cp2k/matched/mirror864) | (1,2,4)/6 | W–L, sensitive to $\Phi$ | $3q$ | 864 |
| [16 atoms](../data/cp2k/matched/mirror256) | (5,4,3)/8 | Second W–L point | $2q,4q$ | 256 |
| [24 atoms](../data/cp2k/matched/path864) | (6,5,3)/12 | Off the path, sensitive to $\Psi$ | $3q,6q$ | 864 |

The 24-atom cell keeps matched electronic sampling with the existing calculation. It measures a different point from the minimum 14-atom detector. A seventh-order character does not belong to the 864-point mesh. The listed controls cost no extra forces. They are correlated checks, not independent samples.

### Results

Let $Y$ denote the six-by-three response and $R=Y-D_{\rm interp}[:,A]$. The relative error is $\|R\|_F/\|Y\|_F$. The least-squares scalar is $c=\operatorname{Re}\operatorname{tr}R_{AA}/3$. The last column reports $\|R-cI_{6\times3}\|_F/\|R\|_F$. This gives the scalar hypothesis every advantage by allowing any sign and an independent value at each point.

| Atoms | Error at generator | Error at listed controls | Best scalar (THz²) | Residual norm left |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 2.1654% | 0.01658% | −0.18082 | 99.809% |
| 16 | 2.9336% | 0.01756%, 0.01655% | −0.59073 | 98.941% |
| 24 | 2.0462% | 0.01891%, 0.01759% | −0.69462 | 97.025% |

**The best scalar shifts the lowest branch in the wrong direction at all three generators.** In the 24-atom test the uncorrected interpolation gives 18.46365 THz². The fitted scalar lowers this to 17.76904 THz², while the force-based estimate is **19.22866 THz²**. The first two comparisons change from 25.76155 to 26.47567 and from 19.74446 to 20.84576 THz². The observed deviations are much smaller than the artificial coupling used to exhibit a negative mode.

For those eigenvalues only, inversion about the bond centre supplies the second three columns by conjugating the first three and swapping their site rows. We take the Hermitian part of that completed matrix. The spectral norms of the discarded anti-Hermitian parts are 0.00015, 0.00018 and 0.00034 THz² respectively. That check measures internal consistency. It cannot bound all systematic error. Neither the finite displacement nor the electronic mesh has been extrapolated here.

The result falsifies a scalar-only explanation of these residuals within this protocol. It does not identify a unique missing tensor or imply that CP2K has an unstable mode. The experiment is exploratory. The 12- and 16-atom points measure the same symmetry line at different positions and electronic resolutions. Additional multiples on one orbit do not count as independent confirmation.

### Replay

Run from the root of a checkout with the Phonopy extra. No CP2K executable is needed to replay the archive.

```sh
python research/matched.py --cases mirror864 mirror256 path864
python research/mirrors.py
```

[Input generator](../research/matched.py) · [Raw-to-matrix analysis](../research/mirrors.py) · [CP2K settings](silicon.md#reproduce)

For new calculations use the CP2K data directory described in the silicon instructions and a fresh output directory. Each case uses three opposite displacement pairs. The archived 24-atom runs started each positive displacement with an atomic guess and reused the matching positive restart for the negative partner. The new runs can reuse a restart across axes. The input parameters and convergence criterion are the same.

```sh
python research/matched.py --inputs out/new-probes --run cp2k.psmp \
  --cases mirror864 mirror256 path864
```
