# A balanced reference tensor with an explicit capacity

Research note · 14 December 2026 · finite results with proofs

Can a sign imbalance be visible even when all the tensors have the same shape, raw height and finite-place capacities? Here is one family where it is. Throughout, capacity means the infimum of the norm over the product of three special linear groups. No identification with an adelic pressure functional is assumed.

## The construction and the orbit

Fix $d,U\ge1$ integral. In each of $d$ rows let $k_i\le U$ be the number of hits and $s_i$ the sum of their signs. Use an abstract basis $z,e_1,\ldots,e_d$ of the label space. Reserve $2U$ pairs of slots per row. Every positive hit takes a pair of labels $(e_i,e_i)$ and every negative hit a pair $(e_i+z,e_i+z)$. Fill each remaining pair with one of each label. Add $t=3U$ copies of $z$ shared by all rows. With $u_j,v_j$ the two standard slot bases set

$$
T=\sum_{j=1}^a u_j\otimes v_j\otimes w_j,\quad
a=(4d+3)U,\quad b=d+1,\quad c=a/b,\quad \Delta=4U-c=U/(d+1).
$$

The two row multiplicities are $p_i=2U+s_i$ and $q_i=2U-s_i$. Both lie in $[U,3U]$. The construction reads the individual signs, without first computing the signed sums.

For storage in orthonormal coordinates use the fixed unimodular transformation
$z\mapsto y_0+y_1$, $e_1\mapsto-y_1$ and $e_i\mapsto y_i-y_1$ for $i\ge2$.
Both row labels have squared length 1 in the first row and 2 in every other row. The shared label has squared length 2. Orthogonality in the slot factors gives $\|T\|_F^2=(8d+2)U$. At every prime the maximum coefficient norm is 1. Returning to abstract coordinates preserves the infima below since an isometric sign flip compensates for determinant $-1$.

**Proposition.** With fixed $d,U$, the orbit under invertible maps on the three factors over any field determines precisely the multiset of $|s_i|$.

Indeed, the determinant of the formal label contraction is
$x_0^{3U}\prod_i x_i^{p_i}(x_i+x_0)^{q_i}$.
By [the incidence argument for reference tensors](reference-tensors.md), its projective factors give the shared point and the unordered pairs in each row when $d\ge2$. For $d=1$ remove one factor of multiplicity $3U$ from the list of points, allowing ties. The remaining two multiplicities recover $|s_1|$. Conversely, one can permute rows and slots and interchange the two directions of any row by $e_i\mapsto-e_i-z$ and slot sign changes. This also works in characteristic two.

## Finite places

Use the maximum coefficient norm over the local field with its usual nonarchimedean absolute value. The special linear capacity equals 1 at every prime.

Here is an explicit probability distribution on unimodular bases of columns. With probability $t/c$ take one copy of $z$ and one direction per row. With probability $\Delta/c$ for each $i$ omit $z$ and use both directions in row $i$, one in each other row. These probabilities sum to one since $t+d\Delta=c$. Whenever a row contributes only one direction choose $e_i$ with probability $(p_i-\Delta)/(c-\Delta)$ and $e_i+z$ otherwise. Choose copies uniformly within each direction. All the indicated bases have determinant $\pm1$ by subtraction. Each individual slot has inclusion probability $1/c$.

For any determinant-one map $C$ on labels, the product of the maximum norms of its columns in each chosen basis is at least 1 by the determinant inequality. Averaging logarithms yields $\prod_j\|Cw_j\|\ge1$. The formal determinant after acting on all three factors still equals $\prod_j\langle x,Cw_j\rangle$, since both slot maps have determinant one. Its Gauss norm is the product of the column norms by multiplicativity. This follows by normalizing each factor and reducing modulo the maximal ideal, where nonzero polynomials have nonzero product. If the transformed tensor has maximum coefficient norm $h$, expansion of the determinant bounds that Gauss norm by $h^a$. Thus $h\ge1$ with equality at the original integral tensor.

## Complex capacity

Use the Frobenius norm over the complex numbers and write $L(x)=x\log x-(x-\Delta)\log(x-\Delta)$. Then

$$
2a\log\frac{\operatorname{cap}(T)}{\sqrt a}
=\sum_i\left[L(p_i)+L(q_i)+(c-\Delta)\log(c-\Delta)-c\log c-\Delta\log\Delta\right].
$$

**Proof.** In each row set $r_i=(q_i-\Delta)/(c-\Delta)$ and $\ell_i^2=c r_i(1-r_i)/\Delta$ with $\ell_i>0$. We have $0<r_i<1$ and $1-r_i=(p_i-\Delta)/(c-\Delta)$. Send $z$ to $x y_0$ and $e_i$ to $x(\ell_i y_i-r_i y_0)$ where $x=(\prod_i\ell_i)^{-1/b}$. This map has determinant one. A determinant-one diagonal map on the first slot now equalizes all column lengths to their geometric mean $G$.

Both slot marginals, obtained by contracting against the conjugate in the other two factors, are $G^2 I_a$. The label marginal divided by $G^2$ is the sum of the projectors onto the column directions. Suppress a row index. Since
$\ell^2+r^2=rp/\Delta$ and $\ell^2+(1-r)^2=(1-r)q/\Delta$, the off-diagonal entry is $\ell(-\Delta+\Delta)=0$. The $y_i$ entry is $c$ and the contribution to the $y_0$ entry is $\Delta$. Including the common copies gives $t+d\Delta=c$ there.

A tensor with all three marginals scalar minimizes its norm on this orbit. Indeed polar decomposition reduces the action to $\exp H$ where $H$ is the sum of three traceless Hermitian operators acting on separate factors. Scalar marginals give zero expectation of $H$, so $\exp(2H)\ge I+2H$ proves minimality. Consequently the capacity is $\sqrt a\,G$. In $2a\log G$ the contribution of each row is
$p\log(rp/\Delta)+q\log((1-r)q/\Delta)-c\log(cr(1-r)/\Delta)$.
Substituting $r$ gives the formula.

## What the capacity measures

Let $C_0$ denote the reference with all $s_i=0$ even when this is impossible for the given counts. Let $C_+$ use $s_i=k_i$. For $0\le v_i\le w_i\le U$ let $C(v),C(w)$ use those imbalances. Then

$$
\frac1{9d}\sum_i\frac{w_i^2-v_i^2}{U^2}
\le\frac{2a}{d\Delta}\log\frac{C(v)}{C(w)}
\le\frac2d\sum_i\frac{w_i^2-v_i^2}{U^2}.
$$

Indeed $\Delta/(9U^2)\le-L''(x)=\Delta/[x(x-\Delta)]\le2\Delta/U^2$ on $[U,3U]$. Integrate first over $[2U-s,2U+s]$ and then over $v_i\le s\le w_i$. This proves the bounds.

Taking $v_i=0,w_i=|s_i|$ measures mean square imbalance. Taking $v_i=|s_i|,w_i=k_i$ shows that capacity exceeds $C_+$ exactly when some row contains both signs. The latter test is silent about how often such pairs occur in an arithmetic table. Finite-place capacities and raw height are compatible with putting every hit on the positive side. An independent arithmetic bound would be needed even to prove a strict gain. The unamplified log gap here is at most $d\Delta/a$, which decays with $d$.

The minimum-norm principle is classical, see [Kempf and Ness, The length of vectors in representation spaces](https://doi.org/10.1007/BFb0066647). The explicit scaling above is proved directly. [Lean](../lean/Balance.lean) checks finite identities and the [rational calculation](../experiments/capacity.py) tests the scaling and log bounds on samples. Neither verifies the entire argument. OpenAI Codex assisted with derivation, writing and verification. No external review or priority claim.
