# Can a phonon spectrum give the wrong sign of isotope order?

[OffPath](../README.md) · [Frozen test](https://github.com/andreaenea0/offpath/blob/5f523899bd577e31a9f00dde4453633bdfa43de3/docs/texture-prediction.md) · [Data](../data/carbon/README.md) · [Theory and code](../src/offpath/isotope.py) · [Bibliography](references.md)

In a periodic sample of diamond, let $\eta$ be the fraction of light carbon on sublattice A minus the fraction on B. The two perfectly ordered crystals have $\eta=\pm1$. A 50:50 mixture on each site has $\eta=0$. Knowing $\eta$ leaves open a different question. Which sites tend to have the same isotope as their neighbours?

In a harmonic mass-only model we can separate these two effects. **One spectral moment measures the site imbalance exactly. A second also contains the difference of the two sublattices' pair correlations.** With a particular arrangement of isotopes, treating the second of these moments as a measure of imbalance gives the wrong sign even with complete spectra and exact force constants.

![Equal 12C and 13C fractions on A and B, opposite signed spectra on exchanging the modulation axes and a sign error after exchanging one isotope pair.](figures/isotope-order.png)

**a** View along $x$. Circles denote A, squares B. Colour gives the isotope. Light lines connect equal-isotope rows in projection, with $y$ horizontal and $z$ vertical. **b** NC-PBE response at $q_\ast$. Exchanging the axes of modulation on A and B reverses the signed spectrum. A common modulation gives zero. **c** Start from the first arrangement and exchange one heavy A with one light B per periodic repeat. The dots are allowed even repeats, the curves give the analytic dependence on inverse size. At 1,024 atoms the estimates have opposite signs. [Regenerate the figure](../research/order_figure.py)

This is a statement about **projected eigenvectors**, not a claim that a conventional intensity measurement determines the isotope pattern. The exact first-moment channel below uses a displacement–momentum cross correlation. A [separate inverse-frequency identity](circular.md) needs only coherent circular displacement spectra when the folded force matrix is positive definite. It requires more information than the ordinary mass-weighted spectral projection. The calculation does not establish that the ordered crystal's Weyl points survive random disorder.

## A prospective test with no sublattice imbalance

Use a primitive fcc cell at $R$ with A at its origin and B displaced by $a(1,1,1)/4$. Alternate the mass on A according to $Y=(0,1,0)$ and on B according to $Z=(0,0,1)$, in units of $2\pi/a$. Explicitly $\sigma_A(R)=\cos(2\pi R_y/a)$ and $\sigma_B(R)=\cos(2\pi R_z/a)$, with +1 for ¹²C and −1 for ¹³C. This is an eight-atom periodic texture. It has equal isotope populations on both sites. It is not a random alloy.

The [protocol fixed before the new calculations](texture-prediction.md) used the same $q_\ast=(0,8,15)/16$ as the [perfect-order test](carbon-prediction.md). The prediction concerns a **different crystal and observable**. We specified the first moment in squared frequency, two extrema of a smoothed spectrum, their ordering, and two symmetry controls. The exploratory force fields informed the choice.

| PBE calculation | $M_{\rm ang,y}$ (THz²) | Positive peak | THz | Negative peak | THz |
| --- | ---: | ---: | ---: | ---: | ---: |
| Required | (0.080, 0.125) | > +0.15 | lower | < −0.18 | higher |
| Norm-conserving, $8^3$ | 0.095462 | +0.2332 | 33.460 | −0.3030 | 34.105 |
| PAW, $6^3$ | 0.095042 | +0.2461 | 33.265 | −0.3123 | 33.890 |
| PAW, solver repeat | 0.095037 | +0.2461 | 33.265 | −0.3123 | 33.890 |

The spectrum in this table is $\sum_j l_{j,y}\exp[-(f-\nu_j)^2/(2s^2)]$ with $s=0.25$ THz, unit peak height and no per-mode renormalisation. Frequencies run from 32 to 37 THz in 0.005 THz steps. This width tests numerical resolution. It does not estimate an anharmonic lifetime. All moments use the unsmoothed **complete** 24-mode spectrum.

Four primitive responses at $q_\ast$, $q_\ast-Y$, $q_\ast-Z$ and $q_\ast-Y-Z$ determine this eight-atom problem exactly under the shared-force assumption. We used the original NC block at $q_\ast$ and seven new direct DFPT requests. The two calculations use the same code and exchange-correlation functional, with different potentials, electronic grids and cutoffs. The lattice constant was held fixed. Neither table row is an experimental measurement.

* Exchanging the modulation axes negates the curve. A common $Y$ modulation on both sites gives zero. The maximum discrepancies were below $10^{-6}$ as required. Inversion exchanges the two sites and changes $R$ to $-R$. The cosine signs are even. Time reversal then relates the projected spectra at the same $q$.
* The original PAW ground-state solver reported unconverged eigenvalues during iteration 34, then converged at iteration 43. The response calculations converged. Repeating all four PAW requests with conjugate-gradient electronic diagonalisation also passed. The largest matrix-entry change was 0.080 THz² rounded up.
* Reflecting $y$ relates two pairs of requests. Their largest relative matrix mismatch was $1.34\times10^{-4}$. Averaging symmetry partners in a common periodic gauge gave moments 0.095430 and 0.095031 THz² for NC and PAW and retained both peak tests. The table uses the raw matrices.

## Three spectral moments

**Assumptions.** The harmonic parent has two inversion-related sites, real force constants independent of isotope occupation, and primitive translation symmetry before mass weighting. Isotopes may form *any* finite periodic pattern. No spatial averaging over configurations, perturbative scattering expansion or assumption of uncorrelated masses enters the identities.

Use ordinary squared frequencies $\lambda_j=\nu_j^2$ in THz². Write $K$ for the force matrix divided by the light mass in the twisted cell basis of the [implementation](../src/offpath/isotope.py). The twist absorbs the plane-wave phase at the observed $q$. Put $S_{rs}=\sqrt{m_L/m_{rs}}$ on the diagonal, repeated over Cartesian components. The mass-weighted dynamical matrix is $D=SKS$. Let $v_j$ be its orthonormal eigenvectors and $P$ the projection onto the observed primitive sector, a sum over $N$ primitive cells divided by $\sqrt N$ separately for each site and direction.

The three projected amplitudes are

$$
e_j=Pv_j,\qquad u_j=PSv_j,\qquad p_j=PS^{-1}v_j .
$$

Here $u_j,p_j$ denote the mass scalings of displacement and conjugate momentum. The common oscillator factors have been removed. For three-component site vectors define $L(a,b)=\operatorname{Im}\sum_s a_s^\ast\times b_s$. With motion proportional to $\exp(-i\omega t)$, the signed weights and first moments are

| Channel | Weight at mode $j$ | First moment |
| --- | --- | --- |
| Mass-weighted angular projection | $l_j=L(e_j,e_j)$ | $M_{\rm ang}=\sum_j\lambda_j l_j$ |
| Displacement–momentum projection | $L(u_j,p_j)$ | $M_{\rm can}=\sum_j\lambda_j L(u_j,p_j)$ |
| Displacement projection | $L(u_j,u_j)$ | $M_{\rm disp}=\sum_j\lambda_j L(u_j,u_j)$ |

No projected amplitude is divided by its norm. Each expression is invariant under a common phase. At degeneracy use the whole multiplet. Summing the angular or the displacement–momentum weight over all folded wavevectors recovers the total angular momentum per excitation in units of $\hbar$ because the projections resolve the identity and $S$ commutes with site rotations. Individual sector weights need not agree. At a fixed $q$ all three zeroth moments vanish by completeness.

### Identities

Set $\rho=m_L/m_H$ and $\beta=\sqrt\rho$. For one Cartesian component define $g$ as the imaginary axial contraction of the A–A parent block at $q$. For $y$ this means $g=\operatorname{Im}(K_{Ax,Az}-K_{Az,Ax})$. Its real-space decomposition and the isotope autocorrelations are

$$
b_R=(K_{Ax,Az}(R)-K_{Az,Ax}(R))\sin(2\pi q\cdot R),\qquad
g=\sum_R b_R,\qquad C_s(R)=N^{-1}\sum_r \sigma_s(r)\sigma_s(r+R).
$$

Here $q$ and $R$ are dual primitive coordinates. Define $\Xi=\sum_R b_R[C_A(R)-C_B(R)]$. The same equations apply cyclically to $x,z$. Then

$$
\boxed{M_{\rm can}=(1-\rho)\eta g}
$$

$$
\boxed{M_{\rm ang}=(1-\rho)\eta g+\frac{(1-\beta)^2}{4}\Xi}
$$

$$
\boxed{M_{\rm disp}=(1-\rho^2)\eta g+\frac{(1-\rho)^2}{4}\Xi}.
$$

**Proof.** Write $\mathcal A$ for the sum of the two site axial contractions. Spectral resolution gives $\sum_j\lambda_j v_jv_j^\dagger=D$. In the mixed channel it gives $\mathcal A(PS^{-1}DS P^\dagger)=\mathcal A(PKS^2P^\dagger)$. One end of every bond has lost its mass factor. The cell sum replaces the other end by its mean inverse-mass factor. The B–B block is the transpose of the A–A block at the same translation, so the two contributions enter with opposite signs. The difference of mean inverse-mass factors is $(1-\rho)\eta$.

For the other channels the corresponding projected matrices are $PSKSP^\dagger$ and $PS^2KS^2P^\dagger$. Both endpoints have a factor $w=c+d\sigma$, with $c=(1+t)/2$, $d=(1-t)/2$ and $t=\beta$ or $\rho$. The difference of the A and B averages of $w(r)w(r+R)$ is $4cd\eta+d^2[C_A(R)-C_B(R)]$. Contract with $b_R$ and sum. This also explains why the intersublattice force block affects the individual lines but drops out of all three complete moments.

**Interpretation.** If $g\ne0$, the mixed moment recovers $\eta$ exactly. The angular moment alone cannot separate order from correlations. When the isotope map is known in a simulation the order can already be counted. The identity is useful for explaining a spectrum, checking an unfolding algorithm and identifying the missing information in an inverse problem. A scalar frequency list or ordinary intensity spectrum does not supply these vector cross correlations. None of these moments is a topological charge.

### A bound for any arrangement

Define the angular estimate $\widehat\eta=M_{\rm ang}/[(1-\rho)g]$. Since $|C_A-C_B|\le2$,

$$
|\widehat\eta-\eta|\le
\frac{1-\beta}{2(1+\beta)}
\frac{\sum_R |b_R|}{|g|}.
$$

Replacing $\beta$ by $\rho$ gives the bound for $M_{\rm disp}/[(1-\rho^2)g]$. The factor 2 is attainable for a single active bond with alternating A labels and constant B labels along that bond, even at equal composition. [Exact example](../tests/test_isotope.py)

For $q_\ast$ the primitive fractions are $(23,15,8)/32$. The [128-bit ball calculation](../research/contrast_bound.py) verifies the following bounds for every periodic texture, conditional on the five stored finite fields and the central isotope masses. Rounded table entries are for orientation. The outward bounds common to all five fields are **0.01181** for the angular estimate and **0.02361** for the displacement estimate. They do not include measurement noise, changes of force constants or missing spectral weight.

| Parent | $g_y$ (THz²) | $\sum \lvert b_R\rvert/\lvert g\rvert$ | Angular bound | Displacement bound |
| --- | ---: | ---: | ---: | ---: |
| Phonix mp-66 | −248.726 | 1.0000 | 0.010036 | 0.020064 |
| PBE 4³ / 6³ | −261.183 | 1.0189 | 0.010226 | 0.020445 |
| LDA 4³ / 6³ | −278.978 | 1.0198 | 0.010235 | 0.020462 |
| PBE 4³ / 8³ | −248.975 | 1.1762 | 0.011804 | 0.023599 |
| PBE 6³ / 6³ | −247.702 | 1.0430 | 0.010468 | 0.020927 |

## How one exchange gives the wrong sign

In an even $n\times n\times n$ primitive repeat let $N=n^3$. Begin with the $Y,Z$ pattern and exchange **one** heavy A with **one** light B in every repeat. The true order is now $2/N$. For each nontrivial translation, flipping one spin reverses precisely two terms of that site's autocorrelation. Therefore each pure cosine autocorrelation is multiplied by $1-4/N$. At translations equivalent to zero the difference was zero already. The result is independent of which eligible pair is exchanged.

Since both modulations have order two, multiplication by the cosine shifts the Fourier argument. Only three parent responses enter the integrated angular estimate. The equation below uses conventional reciprocal coordinates.

$$
\widehat\eta = \frac{2}{N}
+\left(1-\frac{4}{N}\right)
\frac{1-\beta}{4(1+\beta)}
\frac{g(q_\ast-Y)-g(q_\ast-Z)}{g(q_\ast)}.
$$

This reduction concerns the **integral**. It does not reconstruct thousands of individual frequencies from three matrices. The one-pair analysis was developed after the frozen spectral test.

| Calculation, $n=8$ | True $\eta$ | Angular estimate | Mixed estimate |
| --- | ---: | ---: | ---: |
| Direct NC inputs | +0.00390625 | −0.00111193 | +0.00390625 |
| Direct PAW inputs | +0.00390625 | −0.00110793 | +0.00390625 |
| PAW solver repeat | +0.00390625 | −0.00110766 | +0.00390625 |
| PBE 4³ / 8³, full 3,072-dimensional solve | +0.00390625 | −0.00112948 | +0.00390625 |

The [sign verifier](../research/one_pair.py) encloses each of the three axial inputs independently within ±19 THz² of its computed value. The sign still reverses for all five interpolants and all three direct data sets. The radius is a **post hoc tolerance** on these three scalar inputs. It does not estimate electronic-structure error. The dense solve has a maximum absolute discrepancy of $1.36\times10^{-12}$ THz² from the correlation formula across the nine moment components.

### Finite cells and random checks

We diagonalised all $2^{16}=65{,}536$ assignments on a 16-site cell of the PBE 4³ / 8³ field. Isotope fractions were unrestricted. The maximum absolute discrepancy from the three vector formulas was $4.45\times10^{-12}$ THz². Among the 12,870 assignments with equal fractions on A and B the maximum apparent angular order was 0.0050754.

We also computed exact pair sums by FFT for 64 independent fixed-count permutations at each size and each $\eta$, using seed 20261231. The table gives root-mean-square angular estimation errors in this sample. No large-cell eigensolve is implied by these rows.

| Atoms | $\eta=0$ | $\eta=0.5$ |
| ---: | ---: | ---: |
| 128 | 0.000412 | 0.000251 |
| 1,024 | 0.000165 | 0.000102 |
| 8,192 | 0.000053 | 0.000043 |
| 65,536 | 0.000022 | 0.000013 |

The error decreases in these random samples. By contrast, the single-exchange construction approaches a nonzero correlation offset as $N$ increases. A large simulation cell alone does not remove systematic spatial correlations.

## Relation to earlier work

[Complete references and BibTeX keys](references.md) · [Ordered-crystal results](isotopes.md)

* **Angular momentum.** [Zhang and Niu](https://doi.org/10.1103/PhysRevLett.112.085503) provide the phonon angular-momentum framework. [Coh](https://doi.org/10.1103/PhysRevB.108.134307) relates it to microscopic force constants. [Juraschek et al.](https://doi.org/10.1038/s41567-025-03001-9) distinguish angular momentum and chirality. We use signed polarization, without designating every polarized mode as chiral.
* **Moment methods.** Spectral completeness and frequency moments have a long history, including [Cowley](https://doi.org/10.1088/0953-8984/9/8/005). Here the relevant contraction is site-diagonal and antisymmetric, and the two ends of the kernel carry different mass factors.
* **Disorder and unfolding.** [Hass et al.](https://doi.org/10.1103/PhysRevB.44.12046) studied isotope disorder in diamond. [Boykin et al.](https://doi.org/10.1103/PhysRevB.90.205214) and [Mu et al.](https://doi.org/10.1038/s41524-020-0271-3) developed and applied unfolding. [Thébaud et al.](https://doi.org/10.1103/PhysRevB.102.094206) and [Zhang, Cheng and Marianetti](https://arxiv.org/abs/2612.02933) compare disorder approximations with numerical spectra. Our deterministic identities avoid a configurational average and do not determine lifetimes.
* **What we checked.** Searches combined these works with *phonon angular momentum sum rule*, *frequency moments of one-phonon spectra*, *displacement and momentum unfolding*, *binary isotope disorder*, *pair correlations* and *hidden phonon polarization*. We did not locate the same three-channel decomposition and carbon example in the sources examined. This comparison does not establish priority. The mass-only assumption, periodic boundary conditions and need for complete projected amplitudes limit the inference.

## Replay

Install as in the [carbon data guide](../data/carbon/README.md). The first four commands are the routine checks. The final two numerical checks repeat the exhaustive and large dense solves, which are kept outside the default CI job.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python research/carbon_check.py
python research/isotope_order.py --random
python research/contrast_bound.py
python research/one_pair.py
python research/isotope_order.py --all
python research/one_pair.py --dense
python research/order_figure.py
```
