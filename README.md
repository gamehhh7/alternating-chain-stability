# An exact crystallization boundary and a long-wave instability in alternating chains

[中文论文 PDF](paper-zh.pdf) · [中文全文与证明](paper-zh.md) · [Reproducible certificates](verify.py)

**Research draft, 26 November 2026.** This note studies a one-dimensional periodic chain of strictly alternating species. Like particles attract, unlike particles repel, the mean spacing is fixed, and the cell may contain any positive even number of particles. We determine an all-density crystallization boundary for exponential-power potentials and an exact linear stability threshold for the Gaussian chain. All energy comparisons use the doubly counted per-particle normalization of the original paper.

## Results

1. For $f_\alpha(r)=\exp(-|r|^\alpha)$, with $\alpha>0$, the equidistant chain uniquely minimizes the energy at every density and every even period **if and only if** $0<\alpha\le1$. In the range $\alpha>1$, at each sufficiently high density some finite, strictly ordered periodic chain has lower energy. The positive direction is consistent with the prior exponential-mixture bound. The proof gives an exact nonnegative remainder for the exponential kernel.
2. For $f(r)=\exp(-ar^2)$, let $b=ah^2$, where $h$ is mean spacing. The equidistant chain has positive Hessian modulo translation at **every fixed even period** exactly for $b\ge b_s$, where $1.08182608<b_s<1.08182609$. Below $b_s$, a sufficiently long finite period admits a negative direction. At onset the soft mode is acoustic, with quartic dispersion. The first finite-cell threshold differs from $b_s$ by order $N^{-2}$.
3. For $b_s\le b<b_d$, with $2.47416700<b_d<2.47416702$, the uniform chain is a strict local minimizer at every fixed even period, but an admissible periodic chain has strictly lower energy. The upper endpoint is exact for the class of pair-insertion competitors used in the proof. The entire nonlinear ground-state diagram remains undetermined.

### A finite witness inside the locally stable interval

Set $a=3/2$ and $h=1$. The six-site cells below have period 6, the same order of species, and positive gaps.

| Sites | Energy per particle |
| --- | ---: |
| 0, 1, 2, 3, 4, 5 | 0.441305557786 |
| 0, 0.74, 0.76, 1.5, 3, 4.5 | 0.391612365072 |

The second configuration lowers the energy by more than 0.04969. The script certifies this strict bound using rational interval arithmetic, including the infinitely many image cells.

## Proof in outline

**Insertion of opposite-sign pairs.** Write $T_f(h)=\sum_{m\in\mathbb Z}(-1)^m f(|m|h)$, so the equidistant energy is $f(0)-T_f(h)$. If $0<h<t$ and $M/N=h/t$ with $M,N$ even, start with $M$ equally spaced sites of spacing $t$ in the length $Nh$. Insert $(N-M)/2$ almost coincident pairs. In the collision limit their signed masses cancel and the energy becomes $f(0)-(h/t)T_f(t)$. Strictly ordered chains approximate this limit. Approximating real ratios by even-integer ratios keeps $h$ fixed. Universal optimality therefore requires $T_f(h)/h$ to be nonincreasing.

**A flat-core obstruction.** If $f$ is continuous, $f(0)>0$, $|f(r)|=O((1+r)^{-1-\epsilon})$, its derivative is locally absolutely continuous up to zero, $f''\in L^1(0,\infty)$, and $f'(\infty)=0$, summation in successive second differences gives
$$\lim_{h\downarrow0}\frac{T_f(h)}h=-\tfrac12 f'(0+).$$
Indeed the second differences are integrals of $f''$ against a triangular wave of height $h$ and period $2h$. After division by $h$, the wave has mean $1/2$ and converges weakly against integrable functions to that mean. If $f'(0+)=0$, the limit is zero, but $T_f(t)>0$ for sufficiently large fixed $t$. Pair insertion then beats the uniform chain by at least $ch$ at every sufficiently small $h$. This applies to all $\alpha>1$.

**Exponential remainder.** For gaps $d_i$, set $q_i=e^{-\kappa d_i}$ and $t_i=(1-q_i)/(1+q_i)$. Define $p_i=1+2\sum_{m\ge1}(-1)^m\prod_{\ell=0}^{m-1}q_{i+\ell}$. The exponential energy is $1-\sum_i p_i/N$. The recurrence $p_i+q_i p_{i+1}=1-q_i$ implies, by telescoping the differences of squares,
$$\sum_i(t_i-p_i)=\tfrac14\sum_i t_i(p_i-p_{i+1})^2.$$
Strict concavity of $\tanh(\kappa d/2)$ yields uniqueness of equal spacing. Integrating in $\kappa$ proves the result for $0<\alpha\le1$, since $e^{-r^\alpha}$ is then a positive Laplace mixture in $r$.

**Gaussian Hessian.** The Fourier symbol up to a positive factor is
$$\Lambda_b(k)=\sum_{m\ge1}A_m(b)(1-\cos mk),\qquad A_m(b)=(-1)^{m+1}(2bm^2-1)e^{-bm^2}.$$
Write $D(b)=\sum_{m\ge1}m^2A_m(b)$. For $b\ge1$ the quotient $\Lambda_b(k)/(1-\cos k)$ strictly increases on $[0,\pi]$ after continuous extension at zero. To see this, differentiate the squared finite geometric-sum identity for $(1-\cos mk)/(1-\cos k)$ with respect to $x=\cos k$. The negative $m=2$ contribution has size at least $14be^{-4b}$, while the sum of the absolute derivatives of all $m\ge3$ terms is less than $2be^{-4b}$. Thus the sign at long wavelengths controls positivity of the whole spectrum in this range.

![Reduced phonon stiffness for three Gaussian scales](figures/dispersion.svg)

*From bottom to top: $b=1$, $b=b_s$, and $b=1.15$. The plotted interval is half of the Brillouin zone $[0,\pi]$. The bound in the proof covers the full zone.*

**Sign change and nonlinear competitors.** With $V(s)=\sum_{m\in\mathbb Z}(-1)^m e^{-s^2 m^2}$ one has $V''(s)=-4D(s^2)$. Gaussian Poisson summation gives $D<0$ on $(0,1]$. Direct estimates give $D'>0$ on $[1,1.1]$ and $D>0$ on $[1.1,\infty)$. Hence the acoustic threshold is the unique root $b_s$ of $D$. At the root the strictly positive derivative of the reduced stiffness with respect to $1-\cos k$ yields the quartic term and the finite-size correction. Finally, $sV'(s)-V(s)$ starts at zero, increases up to $\sqrt{b_s}$, then strictly decreases to $-1$. Its unique positive zero $\sqrt{b_d}$ maximizes $V(s)/s$. The insertion bound proves the stated local/global separation.

## Reproduce

Run **python verify.py** with Python 3.9 or later. The standard-library verifier proves the endpoint signs for both roots using rational exponential enclosures and infinite-series tail bounds. It also certifies the six-site energy difference, checks the exponential identity exactly on a nonuniform cell, and compares the Hessian against finite differences in real space. The analytic inequalities in the manuscript cover the intervening continuum of spacings and wave numbers. The source for the optional dispersion figure is [figures/plot.cjs](figures/plot.cjs).

## Relationship to prior work

- Bétermin, Knüpfer and Nolte, [Note on Crystallization for Alternating Particle Chains](https://doi.org/10.1007/s10955-020-02603-2), *Journal of Statistical Physics* 181 (2020), formulate Conjecture 2.7 for functions completely monotone in the squared distance. The exponential-power family belongs to that class for $0<\alpha\le2$.
- Codex and G. Jiang, [A Gaussian counterexample and a Riesz bound for alternating particle chains](https://github.com/xiujiang4/alternating-particle-chains/tree/a48fe4c2623a29dd45edd227410a07baba400250), give the earlier four-site Gaussian counterexample, a specified unstable direction, and a direct exponential-mixture bound.
- Buttà, Esposito, Giuliani and Marra, [Froth-like minimizers of a non-local free energy functional with competing interactions](https://doi.org/10.1007/s00220-013-1740-z), *Communications in Mathematical Physics* 322 (2013), provide related exponential-kernel block estimates.
- Schilling, Song and Vondraček, [Bernstein Functions](https://doi.org/10.1515/9783110269338), 2nd ed. (2012), Chapter 3, gives the standard Bernstein-function facts used for the Laplace mixture.

The high-density obstruction, its quantitative use for the exponent classification, the all-mode threshold and the interval of local/global separation are the results investigated here. Targeted public searches on 26 November 2026 did not identify a prior manuscript reporting this combination. Priority and peer review are open. This research draft and its accompanying program were prepared by OpenAI Codex.
