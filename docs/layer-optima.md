# Which isotope sequence maximizes the NMR signal?

[OffPath](../README.md) · [Spin model and experiment](layer-nmr.md) · [Nine directions](layer-control.md) · [Integer proof](../research/layer_optima.py) · [Independent checks](../tests/test_layer_nmr.py)

For a [100] diamond stack, give each plane one of two ¹³C probabilities and use equal proportions of the two plane types. Conditional on the profile, isotopes at distinct sites are independent. Compare the second moment along the growth direction with the mean of the two in-plane values. Which stacking sequence gives the most positive difference? Which gives the most negative?

**Two planes per isotope maximize the difference. Five minimize it.** This includes arbitrary stationary binary sequences, with no restriction on the period or on the arrangement of interfaces. The two optima are unique up to translation. The same input sequences remain optimal after one or two passes of partial mixing between adjacent planes.

| Optimal input | Sharp | One equal average | Two equal averages |
| --- | ---: | ---: | ---: |
| Two high, two low | +6.335395 | +3.167697 | +1.583849 |
| Five high, five low | −1.272890 | −1.663555 | −1.681665 |

Values are dimensionless, each enclosed within 0.000142. Multiply by [the known spin and composition factor](layer-nmr.md#the-lattice-sum). Two equal averages give weights $(1,2,1)/4$. **Mixing can increase the negative contrast by over 32%** compared with *every* sharp binary stack at this composition. It reduces the positive optimum.

The optimization concerns the observable. The model says nothing about whether a particular sequence is easy to grow. One plane is only 0.089 nm thick. The [finite-film estimates](layer-nmr.md#an-experiment-at-larger-thickness) use much thicker layers.

## A quantitative statement

Let $f_i$ be a stationary sign process for the input planes, $C_j=\mathbb E[f_0 f_j]$ and $H=\sum_{j\ge0}a_j C_j$ with the [axial coefficients](layer-nmr.md#the-lattice-sum). Let $H_n$ denote the value on the periodic equal-width stack, whose correlation is $c_j=1-2d_n(j)/n$ with $d_n(j)$ the distance to $2n\mathbb Z$. Let $P_n$ be the probability that a window of $n$ consecutive bonds contains **other than one** change of sign. The calculation proves

$$
H_2-H\ \ge\ 0.1P_2,\qquad
H-H_5\ \ge\ 0.003P_5.
$$

These bounds apply to **every** stationary sign law. For $P_n=0$, shifting every window by one shows that the change indicators are periodic with period $n$ and exactly one change per period. Stationarity gives the uniform phase of the optimal stack. A deterministic stack may also contain a zero-density set of faults without changing its limiting averages.

**Normalization matters.** For $p_i=p_0+\delta f_i$ the measured per-spin difference is proportional to $\delta^2 H/\mathbb E p_i$. Equal duty fixes the denominator to $p_0$. With concentrations zero and one, the repeating sequence 100 beats 1100 in the *per-spin* positive direction. The test suite checks this counterexample. For nonergodic laws the formula divides the ensemble pair density by the ensemble spin density. A single sample needs the corresponding spatial frequencies.

The upper bound extends to any stationary $-1\le f_i\le1$ at the same mean. Independently round each value to a sign with that conditional mean. All $C_j$ for $j>0$ survive. The functional increases by $a_0\mathbb E(1-f_i^2)$ with $a_0>2.23$. Equality therefore needs binary inputs. The negative optimum for unrestricted real profiles remains open.

## From infinitely many lags to a finite inequality

Minimize $s(H-H_n)$ for $(n,s)=(2,-1)$ or $(5,+1)$. Write $\Delta_j=C_j-c_j$. The target has $c_{j+n}=-c_j$. For $j\ge n$,

$$
|\Delta_j+\Delta_{j-n}|
=|\mathbb E[f_0(f_j+f_{j-n})]|
\le 1+C_n.
$$

The last step uses binary signs. Iterating gives $|\Delta_j|\le\lfloor j/n\rfloor(1+C_n)+\max_{0<i<n}|\Delta_i|$. If the absolute coefficient errors and their first absolute moment sum to at most $E_0,E_1$, the loss in the signed gap is at most

$$
(E_1/n)(1+C_n)+E_0\max_{0<i<n}|\Delta_i|.
$$

The first term adjusts coefficient $n$ since $1+C_n=\Delta_n$. The second is handled by checking each choice of index and both signs. The error now vanishes on the target, as needed for a **sharp** inequality. We use radius 224, 5,884,008 displacements and [the disjoint-ball bounds](layer-nmr.md#bounding-the-infinite-crystal). Coefficients rounded down at scale $10^{18}$ are rounded down again after applying $s$ at scale $10^{12}$. Both errors are included.

For known coefficients above memory $r$ use the stronger identity, valid for $j\ge 2n$,

$$
|\Delta_j+2\Delta_{j-n}+\Delta_{j-2n}|
=|\mathbb E[(f_0+f_n)(f_j+f_{j-n})]|
\le 2(1+C_n)
$$

by Cauchy–Schwarz. Descending in $j$, replace coefficient $b_j$ by increments $-2b_j,-b_j,-2|b_j|$ at $j-n,j-2n,n$, respectively. This gives a lower bound with no omitted known lags. The procedure works because the optimal candidate reverses its sign after $n$ steps.

## Checking all sequences

Each binary word of length $r+1$ is a directed edge from its prefix to its suffix, both of length $r$. Its cost is

$$
L=\sum_{j=1}^r b_j(f_r f_{r-j}-c_j)-\lambda\,\mathbf 1\{\text{last }n\text{ bonds violate the window condition}\}
$$

with $\lambda=0.1$ or $0.003$. The [script](../research/layer_optima.py) finds integer potentials on the vertices by repeated relaxation after scaling costs by $n\,10^{12}$. For **each edge** it checks $v(\mathrm{prefix})\le L+v(\mathrm{suffix})$ in common units. The expected potential difference vanishes by stationarity. Every branch therefore has nonnegative expected cost, proving the bounds. All arithmetic affecting these decisions is integer or rational, with an explicit overflow check.

| Target | Memory | Vertices | Branches per kernel | Largest relaxation count |
| --- | ---: | ---: | ---: | ---: |
| Width two | 10 | 1,024 | 2 | 6 |
| Width five | 16 | 65,536 | 8 | 19 |

### A continuum of interface profiles

A mixing pass replaces $f_i$ by $(1-t)f_i+t f_{i-1}$, $0\le t\le1$. The Fourier power multiplier is a convex combination of 1 and $u=(1+\cos q)/2$ with weight $4t(1-t)$ on $u$. Two passes, even with different fractions, give a convex combination of $1,u,u^2$. The same bounds on the **input** faults hold for all three kernels separately. The table at the top follows. The best negative signal within this family needs two half averages. This mixing acts on the conditional probabilities. Moving actual atoms between planes can introduce pair correlations outside the model.

Multiplication by $u$ sends each cosine coefficient half to itself and a quarter to each adjacent index, folding negative indices back to positive ones. Hence the zeroth absolute error cannot increase before rounding, and the first absolute error grows by at most the old zeroth error. The verifier adds the new fixed-point errors at each pass.

## What the proof adds to earlier approaches

[Giuliani, Lebowitz and Lieb](references.md#Giuliani2006) proved periodic order for a related one-dimensional Ising problem with competing interactions. Their energy uses a different kernel. [Goldstein et al.](references.md#Goldstein2017) treat translation-invariant marginals. [Bochi and Zhang, ``3–4](https://arxiv.org/pdf/1501.00961#page=11) use de Bruijn graphs and a sufficient gap condition to lift a finite optimization to an infinite one.

There is a concrete obstruction to using that condition directly here. For the one-sided function $-\sum_j a_j f_0f_j$, the maximum absolute Haar coefficient at length $j\ge1$ is $2|a_j|$ in [their normalization](https://arxiv.org/pdf/1501.00961#page=5). At block length 17 their Lemma 4.1 requires a gap larger than $2\sum_{j\ge17}(j-16)|a_j|$. Already lags 17 to 24 give a lower bound **above 0.0654** after tail errors. If width five is the finite optimum, width six supplies another simple cycle, bounding that gap **below 0.0156**. If width five is not the finite optimum, the criterion cannot transfer it either. This comparison concerns one representation and memory. It does not exclude other proofs. The target-dependent error estimate resolves this case.

Run `python research/layer_optima.py` and `python -m pytest -q tests/test_layer_nmr.py`. The tests construct edge costs a second way from all bit strings and the actual periodic targets.
