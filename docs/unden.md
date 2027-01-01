# Predicting the outer shell from three neighbours

[OffPath](../README.md) · [Local geometry](nv-parity.md#the-geometry) · [Input](../data/carbon/unden.csv) · [Calculation](../research/unden.py) · [Tests](../tests/test_unden.py)

**How many more ¹³C atoms should we find on the six outer sites when all three first neighbours are heavy than when all three are light?** A published single-centre survey supplies the first counts. We derive a prediction for the second count and a way to test selection bias.

Let $K$ and $L$ be the inner and outer ¹³C counts on the [three-site and six-site orbits](nv-parity.md#the-geometry). Define $\Delta=\mathbb E[L\mid K=3]-\mathbb E[L\mid K=0]$. Three models can give the same four observed frequencies.

| Model before detection | Selection in the point fit | Predicted $\Delta$, in atoms |
| --- | --- | ---: |
| Fixed independent sites, outer shell independent of $K$ | Largest to smallest ratio 6.85735 | 0 |
| Nine exchangeable sites, arbitrary total count | Equal | 3.60275 to 5.13686 |
| Independent sites sharing a random local concentration | Equal | 4.00575 to 4.88499 |

The intervals are sharp for the printed percentages taken exactly. They describe a **local** joint probability law. Extending such a law to overlapping neighbourhoods of a particular crystal may impose further constraints. [Sampling and rounding](#sampling-and-rounding) widen the uncertainty considerably.

## What was measured

[Unden et al. (2018), Table 1 and Fig. 2](https://www.nature.com/articles/s41534-018-0089-8.pdf#page=2) classified individual nitrogen–vacancy centres using zero-field spectra. Sample A has a deliberately enriched thin layer inside ¹²C-rich material. The [archived row](../data/carbon/unden.csv) gives **73.4%, 13.7%, 7.2%, 5.7%** for $K=0,1,2,3$ respectively. The row is transcribed from the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) article, with groups 1 through 4 relabelled by their shell counts. Sample B has separate implantation strata and is excluded here.

Unden et al. already inferred heterogeneity and fitted a growth model. Their Fig. 3 also shows the dependence of linewidth on the first-shell count. A linewidth does not directly give $L$. Our calculation uses no outer counts. It asks which outer counts would distinguish explanations of sample A without adopting a depth profile. This is a different sample and a different observable from the [ensemble intensity comparison](joint-harmonics.md).

## How much selection could mimic heterogeneity?

Let $r_k$ denote the true probabilities and $q_k=d_k r_k/\sum_i d_i r_i$ the detected probabilities, with positive relative selection factors $d_k$. Write $R=\max d_k/\min d_k$. We assume accurate classification and selection depending only on $K$. Conditioning on $K$ therefore removes selection from the conditional law of $L$.

Allow even three **different** independent inner-site probabilities, fixed across centres. With odds $o_i$ we have $r_1/r_0=\sum_i o_i$ and $r_3/r_0=\prod_i o_i$. The arithmetic–geometric mean inequality applied to the odds and their reciprocals gives

$$
R\ \ge\ \max\left\{1,\frac{3(q_0^2 q_3)^{1/3}}{q_1},
\frac{3(q_0 q_3^2)^{1/3}}{q_2}\right\}.
$$

At the printed frequencies the first nontrivial term is 6.85735. This bound is attained here. Choose one common probability with odds $(q_3/q_0)^{1/3}$, giving $p=0.29905137$. Divide each observed frequency by its binomial probability and rescale to minimum one. The factors are approximately $(6.85735,1,1.23183,6.85735)$. These are relative inclusion rates for classified centres. They cannot be identified with the optical area per centre in an ensemble scan.

## Two models with equal selection

Exchangeability means that permutations of all nine isotope labels preserve their joint distribution. It is an assumption on composition across the two shells, **stronger than the crystallographic symmetry**. A depth gradient could violate it. For context see [Diaconis and Freedman](https://doi.org/10.1214/aop/1176994663) on finite exchangeability, [Wood](https://doi.org/10.1214/aos/1017939148) on binomial mixtures and [Lasserre](https://doi.org/10.1090/S0002-9939-2011-10865-7) on support bounds from moments.

For equal selection $q=r$. The probabilities that one, two or three specified sites are all heavy follow from the inner counts,

$$
a=(q_1+2q_2+3q_3)/3,\qquad b=q_2/3+q_3,\qquad c=q_3.
$$

Let $u$ be the analogous four-site probability. By exchangeability and inclusion–exclusion,

$$
\Delta=6\left(\frac{u}{q_3}-\frac{a-3b+3c-u}{q_0}\right).
$$

The expression increases with $u$. This reduces prediction of a conditional contrast involving nine sites to bounding one missing probability.

### Nine exchangeable sites

Conditional on total $T=K+L$, all placements are equally likely. The expectations of $\binom{T}{j}$ for $j=0,1,2,3$ are $1,9a,36b,84c$. The fourth is $126u$. On integer totals $0,\ldots,9$,

$$
T(T-1)(T-6)(T-7)\ge 0,\qquad
T(T-3)(T-4)(T-9)\le 0.
$$

Subtracting each quartic divided by $24$ from $\binom{T}{4}$ leaves a cubic of known expectation. The two inequalities at the printed frequencies give $131/3500\le u\le107/2100$. Each endpoint is attained by placing the total on the four roots of the corresponding polynomial. The [replay](../research/unden.py) computes rational weights by cubic interpolation, checks positivity and reconstructs every marginal exactly. The [tests](../tests/test_unden.py) independently enumerate all 210 four-total supports.

### A shared local concentration

Suppose instead that conditional on a local variable $P\in[0,1]$ all nine sites are independent with the same heavy probability $P$. Now $(a,b,c,u)$ are the first four raw moments of $P$. Put

$$
s=\frac{c-ab}{b-a^2},\qquad h=\frac{ac-b^2}{b-a^2},\qquad
z=\frac{b-c}{a-b}.
$$

Taking expectations of $(P^2-sP+h)^2$ and $P(1-P)(P-z)^2$ yields

$$
sc-hb \le u\le c-\frac{(b-c)^2}{a-b}.
$$

The lower endpoint uses the roots of $P^2-sP+h$. They are approximately 0.04828 and 0.72009 with respective weights 0.84760 and 0.15240. The upper endpoint uses $0,z,1$. Both give the observed histogram. Mixing these laws fills the interval. Consequently the two reported concentrations are one exact representation among many.

There is also a sharp constraint on enrichment. Any upper bound $M$ on $P$ must reach the larger root, about 72.01%. Write the smaller root as $p_-$. The expectation of $(M-P)(P-p_-)^2$ must be nonnegative and depends only on the first three moments. Evaluating it in the two-root representation proves the claim. In a thin film the model lets the local concentration vary between probe locations while treating all nine sites around each probe alike.

## Sampling and rounding

The article reports over 483 centres for A. We use 483 solely as a conservative lower bound on the number underlying the row. We do not infer integer counts. We condition on a fixed sample size, with independent classifications drawn from one detected population. First take the rounding endpoints adverse to each bound, subtracting 0.0005 from the two extreme frequencies and adding it to the two interior frequencies. For those four $x_k$ solve

$$
483\,D(x_k\Vert\theta_k)=\log(4/0.05)
$$

using binary relative entropy with natural logarithms. Use the lower solution for $k=0,3$ and the upper one for $k=1,2$. By the [binomial tail inequality](https://doi.org/10.1080/01621459.1963.10500830) and a union bound, these four one-sided limits cover the detected probabilities simultaneously with at least 95% confidence. They need not sum to one. The resulting **lower bound on $R$ for fixed independent sites** is 6.809 with rounding alone and 3.825 with sampling included. If classifications are correlated, weighted, misassigned or adaptively stopped, this confidence interpretation need not hold.

For the other models suppose an independent calibration gives $R\le R_*$ and define

$$
v_H=\frac{3q_3}{3q_3+R_* q_2},\qquad
v_L=\frac{3q_0}{3q_0+R_* q_1}.
$$

These bound below the chance of a third heavy site given two heavy sites, and the light counterpart, before selection. Indeed the former is $3r_3/(3r_3+r_2)$. Substitute the adverse frequency bounds to obtain conservative values.

In the shared-concentration model another success can only increase the conditional success probability by nonnegative posterior variance. Thus $\Delta\ge6(v_H+v_L-1)$. For finite exchangeability, given two successes let $J$ count successes among the remaining seven. Its mean is at least $7v$. Given a third success the mean count on the six remaining sites becomes $\mathbb E[J(J-1)]/\mathbb E[J]$. Since $(J-i)(J-i-1)\ge0$ for integer $J$, this ratio is at least

$$
f(v)=\max_{i=0,\ldots,6}\left(2i-\frac{i(i+1)}{7v}\right).
$$

Apply this to each isotope. Then $\Delta\ge f(v_H)+f(v_L)-6$. The following lower bounds include sampling and rounding. The ratios are sensitivity scenarios with no claim of experimental calibration.

| Assumed upper limit on $R$ | Nine exchangeable sites | Shared concentration |
| ---: | ---: | ---: |
| 1 | 1.624 | 2.183 |
| 1.7 | 0.404 | 1.123 |
| 2 | −0.045 | 0.794 |

## What a matched survey would settle

Measure $L$ on the **same centres** as $K$, retaining the sampling frame. The difference of the outer means for $K=3$ and $K=0$ estimates $\Delta$. Under exchangeability all four conditional means would also allow recovery of the selection ratios. Let $y_k=\mathbb E[L\mid K=k]/6$. For an inner triangle and one specified outer site, configurations containing $k+1$ heavy labels are equiprobable. Thus, for strictly interior means,

$$
\frac{r_{k+1}}{r_k}=\frac{3-k}{k+1}\frac{y_k}{1-y_{k+1}},\qquad
d_k\propto q_k/r_k.
$$

The [calibration function](../research/unden.py) inverts this recurrence and normalizes $r$. Its result is conditional on the model. Further constraints on the full joint histogram can test exchangeability. For example, at a fixed total $t$ the detected cells divided by $d_k\binom3k\binom6{t-k}$ must be constant wherever defined.

A survey would need independent validation of shell classification and of any dependence of detection on the outer environment. Without a physical link between shells the observed inner histogram is compatible with an arbitrary independent outer population. The original paper supplies no measured $\Delta$ against which to check the prediction.

```sh
python research/unden.py
python -m pytest -q tests/test_unden.py
```
