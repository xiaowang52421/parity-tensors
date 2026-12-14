# From finite fibres to arithmetic cancellation

Research note · 14 December 2026 · lemmas, limitations and open questions

The following questions distinguish a fixed arithmetic target from an average over targets. They are proposed directions for this project. No claim is made that every variant is open in the literature.

## 1. What must survive a change of variables?

For integer columns $P=(u,v)$ and $Q=(c,d)$ with $\gcd(u,v)=1$ and $\det(P,Q)=N\ne0$,

$$
N\mid\det(P,(x,y))\quad\Longleftrightarrow\quad(x,y)=aP+bQ
\text{ for unique integers }a,b.
$$

Take $b=\det(P,(x,y))/N$. The difference $(X,Y)=(x,y)-bQ$ is parallel to $P$, so for $su+tv=1$ the integer $sX+tY$ is the required $a$. Taking determinants gives the converse and uniqueness. A second such point with coordinates $(a',b')$ has determinant against the first equal to $N(ab'-ba')$ in that order. Keep the term $Nb$ in $uy=vx+Nb$.

Two pitfalls are concrete.

* Primitivity in the chart need not imply primitivity in the ambient lattice. For columns $(2,3),(0,1)$ the primitive coordinates $(1,-1)$ give $(2,2)$.
* With $\gcd(a,b)=1$, $a\ne0$, an integer $h$ with $N-u=ah$ and $N-v=bh$ exists exactly when $bu-av=N(b-a)$. Indeed $a\mid b(N-u)$ forces $a\mid N-u$, and cancellation gives the second equation. Congruence modulo $N$ alone loses the quotient. For $N=10$, $a=2$, $b=3$, $u=2$, $v=3$, the two sides are 0 and 10. Even with equality, range and positivity constraints on $h$ still need checking.

See [eleven Lean statements](../lean/Fibres.lean) and [finite checks](../experiments/lattice.py). These steps do not transport an analytic error estimate.

## 2. Uniformity and the absolute values

For real row sums $x_i$ and model values $b_i$,

$$
\left|\sum_i|x_i|-\sum_i|b_i|\right|\le\sum_i|x_i-b_i|
=\max_{|a_i|\le1}\sum_i a_i(x_i-b_i).
$$

The first step is the reverse triangle inequality and the second takes signs of the errors. The maximum can require an oscillating test even when the unweighted sum vanishes. For a test annihilating every model component, its pairing with the true sums is bounded by the same error budget. [RowEstimates.lean](../lean/RowEstimates.lean) gives this last implication and a quantitative Hilbert-space estimate for an almost saturated projection.

**Question.** In the notation of the [sparse matching paper](../papers/matching.pdf), what explicit arithmetic restrictions on the target suffice for the discrepancy between observed and modeled cell masses to be small in total variation at a single target? An estimate only against the constant test, or one in which the target-dependent row signs are chosen before the target is specified, does not meet this requirement.

For comparisons, see [Lü, Wang and Wu, v2](https://arxiv.org/abs/2610.20242v2), Theorem 1, and [Hughes, v1](https://arxiv.org/abs/2612.15815v1), Theorem 12. The first fixed shift and the constants allowed to depend on a fixed nonzero shift in the second result do not by themselves give a reflected estimate uniform in $N$. These preprints are background only. The average theorem in the matching paper does not require either one.

## 3. Conditioning on many local constraints

The [deterministic obstruction](reference-tensors.md) already shows why a mixed-row law from an ordinary average cannot hold for all even targets. Here is a specific alternative to test. Let $0<\eta<1$ be fixed, $y\to\infty$, $X=\exp(y^{1/\eta})$, $L=\log X$, $P=\prod_{p\le y}p$, $A_y=P/\varphi(P)$ and $W=N/(6L^2)$. Sample $N$ uniformly among multiples of $P$ in $(X,2X]$. Use the central interval $(N/3,N/2]$ with $N-r$ prime. Group hits by their prime divisor $q>\sqrt N$, placing the remaining hits in one more row. Let $I$ count singleton prime rows and $U$ sum absolute signed row totals, including the remaining row, for sign $(-1)^{\Omega(r)}$.

Define continuous $G,\rho$ to equal 1 on $[0,1]$ and to satisfy $uG'(u)=G(u-1)$, $u\rho'(u)=-\rho(u-1)$ for $u>1$. In particular $\rho$ is the Dickman function.

**Conjectural test, with no proof claimed here.** Does there exist a sequence of $y$ tending to infinity along which

$$
\mathbb E\left|\frac{I}{WA_y}-G(1/\eta)\right|
+\mathbb E\left|\frac{U}{WA_y}-G(1/\eta)-\rho(1/\eta)\right|\longrightarrow0\ ?
$$

A reason for the two functions is that a short multiplier $m$ in $r=mq$ must be free of prime factors up to $y$ whenever the reflected prime is larger than $y$. Positive and alternating reciprocal sums over such multipliers suggest different delay equations. For $1/2<\eta<1$ the displayed candidate for $U/(WA_y)$ equals 2 by direct integration. This is a prediction, not a consequence of the ordinary average.

The conditioning event has density of order $1/P$ and $P$ grows faster than every fixed power of $\log X$. A small ordinary exceptional set could contain the whole event. Two separate estimates requiring scrutiny are prime distribution on the restricted progression, including possible exceptional characters, and cancellation in the absolute sum over rows with long multipliers. Merely inserting an extra local factor into the [ordinary average](../papers/profile.pdf) would skip both issues.

## 4. A finite target for formalization

[Goldbach roadmap proposal #11014](https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/11014) concerns the fifth-root rough support in the larger interval $(N/3,2N/3)$. It is a different finite problem. In a prime row above the square root a prime complement is alone. Otherwise only products with two or three prime factors can meet the roughness condition. A triple forces the row prime below $N^{3/5}$. The proposal contains a paper proof and a Lean statement. Its full formal proof is outside this repository. The [finite test](../experiments/rough_rows.py) includes square factors and equality cases.

OpenAI Codex contributed to the deductions, literature checks, questions, writing and verification. These notes have no external referee certification.
