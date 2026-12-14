# Reference tensors for counting opposite signs

Research note · 14 December 2026 · finite results with proofs · no priority claim

## 1. The statistic and the choice of group

Fix a finite nonempty set of rows. Each hit in a row has a sign. Write $p_i,n_i$ for its positive and negative counts, $k_i=p_i+n_i$, $s_i=p_i-n_i$, $K=\sum_i k_i$, and $S=\sum_i|s_i|$. A pair may use two hits in the same row once each. With no other edge constraint the maximum number of disjoint opposite-sign pairs is

$$
M=\sum_i\min(p_i,n_i)=\frac{K-S}{2}.
$$

Indeed, the smaller side can be injected into the larger side, and every edge consumes a vertex on each side. Empty rows cost nothing. Computing an orbit invariant that recovers $M$ would solve an encoding problem. Proving a lower bound on $M$ for a specified arithmetic table requires additional information.

Throughout, equivalence means independent invertible linear maps on the three **whole** tensor factors, in fixed order, over the indicated field. A diagonal change of basis is only a special case. Rectangular restrictions, degenerations, and permutations of the factors are outside this equivalence relation.

If each term has a distinct first basis vector, attaching a scalar sign to that term never changes the orbit. Multiply that vector by the sign. More generally, take the incidence matrix $B$ of the support, with one row per nonzero coordinate and one column per tagged basis index. Its entry is 1 for incidence and 0 otherwise. Phases $z_e$ that are complex roots of unity can be removed by diagonal root-of-unity changes precisely when

$$
\prod_e z_e^{c_e}=1\qquad(c\in\mathbb Z^{\mathrm{supp}},\ B^\mathsf{T}c=0).
$$

Necessity follows by cancellation. For sufficiency, the integer unimodular operations in Smith normal form give invertible monomial substitutions on input and output tori. Zero rows are precisely the relations to check in those coordinates. Each nonzero diagonal entry only requires taking a root of a root of unity. Over a smaller field the required roots must exist there. With only real signs allowed, the test instead uses the image of $B$ over the two-element field. For example on $000,011,101,110$ the product of all four signs cannot change by real sign flips. The pattern $+,+,+,-$ can nevertheless be made from all pluses by multiplying the 1-coordinate of the three factors by $i,i,-i$. This is the usual lattice criterion for torus actions [1].

## 2. One shared direction recovers the entire row profile

**Proposition 1.** Fix the number of rows and the number of slots. Over any field, the following single tensor has an orbit determined exactly by the multiset of unordered pairs of counts, including zero counts.

Use a third space with basis $z,e_1,\ldots,e_d$. Every hit occupies its own diagonal slot, with label $e_i$ for a positive hit and $e_i+z$ for a negative hit. In addition give row $i$ one copy of each label, and add one global slot labelled $z$. Unused slots, if present, have label zero. With $u_j,v_j$ bases of the first two spaces, form

$$
T=\sum_j u_j\otimes v_j\otimes w_j.
$$

Signs select the labels before any reduction of coefficients. In characteristic two these labels remain distinct. The fixed slots guarantee a nonzero tensor even on the empty table.

**Proof.** The two minimal supporting subspaces on the first two factors are spanned by precisely the occupied coordinates. Contracting the opposite factor at a chosen slot and the third factor at a nonvanishing functional recovers that coordinate. These supporting subspaces are intrinsic and transform with the tensor. Restrict to them. Contraction on the third factor now yields a square matrix of linear forms. Its formal determinant is

$$
x_0\prod_i x_i^{1+p_i}(x_i+x_0)^{1+n_i}.
$$

The first two changes of basis multiply this by a nonzero scalar. The third makes an invertible linear substitution. Unique factorization therefore recovers the configuration of projective linear factors with multiplicities up to projective linear changes. Over a finite field one must use a formal determinant, since pointwise values can lose information.

The only dependent triples of distinct directions are $\{z,e_i,e_i+z\}$. In a relation each row that occurs must contribute at least two directions to cancel the corresponding $e_i$ coordinate. The two directions from a single row are independent, so a third from that row's triple is necessary. If there are at least two rows, $z$ is the unique common direction. Remove it and subtract 1 from the multiplicities in each remaining pair. For one row remove any one multiplicity equal to 1 and subtract 1 from the other two. This is independent of which occurrence of 1 was removed.

Conversely, permute the rows and, whenever a swap is required, fix $z$ and send $e_i$ to $-e_i-z$. This exchanges the two labels up to a sign which can be absorbed into the corresponding first slots. These substitutions together are invertible. The same slot permutation on the first two factors finishes the equivalence, since the number of unused slots is fixed by the counts and the total number of slots. ∎

In particular $S$, $M$ and $\sum_i p_i n_i$ can be read off the orbit. This construction forgets the ordering of the hits and the orientation of the two colors within each row. Determinants of pencils and projective root data have a substantial prior history [2]. This proof only needs the displayed diagonal family with its particular incidence pattern.

## 3. Fixed support and a sign-only change

**Proposition 2.** Take one diagonal slot per hit and give it the label $e_i+\sigma f_i$, with $\sigma=\pm1$ and all $e_i,f_i$ independent. The coefficient support is identical for all sign choices. Over a field of characteristic different from two the third flattening has rank

$$
\#\{i:k_i>0\}+\#\{i:p_i n_i>0\}.
$$

**Proof.** View the flattening as a map from matrices of coefficients on the first two dual factors into the third factor. It reads the diagonal entries and sums the corresponding labels. Its image is the span of the labels present. In a given row the two possible labels have determinant $-2$ in the basis $e_i,f_i$. Different rows have disjoint coordinates. An invertible change on the first two factors precomposes the map with an invertible operator and a change on the third postcomposes it with one. Neither changes the rank. ∎

Thus a mixed row separates the tensor from the all-positive assignment under the full local group. This implication fails in characteristic two. Rank alone does not distinguish counts $(9,1)$ from $(5,5)$ in one row. The distinction between a two-dimensional label and a scalar sign is already visible with two hits.

## 4. A normalized power sum that measures matching

This section is elementary. It gives a scale for comparing two block counts, without assuming a tensor comparison theorem. Put $a=2/3$, $b=2^{1-a}$ and $K>0$. Give each nonempty row $c_i=\lceil k_i^{1/3}\rceil$ copies, chosen without its signs. Define

$$
R=\frac{\sum_i c_i(p_i^a+n_i^a)}{\sum_i c_i k_i^a}.
$$

**Proposition 3.** With $c=2^{-a}a(1-a)$ one has

$$
\frac{c}{2}(S/K)^2\le b-R\le 2(b-1)S/K,
$$

$$
(b-1)M/K\le R-1\le (2M/K)^a.
$$

**Proof.** The weights $\nu_i=c_i k_i^a/\sum_j c_j k_j^a$ are between one half and twice the weights $\mu_i=k_i/K$. Write $x_i=|s_i|/k_i$ and $y_i=(1-x_i)/2$. Then $R$ is the $\nu$-average of $f(x)=2^{-a}((1+x)^a+(1-x)^a)$. In the binomial expansion of $b-f(x)$ every positive even power has positive coefficient. The quadratic coefficient is $c$ and the sum of coefficients is $b-1$ by monotone convergence as $x$ increases to 1. Therefore $cx^2\le b-f(x)\le(b-1)x^2$. Average and use $(\sum\mu_i x_i)^2\le\sum\mu_i x_i^2\le\sum\mu_i x_i=S/K$.

For the second estimate the chord of the concave function $y^a+(1-y)^a-1$ between 0 and $1/2$ gives a lower bound $2(b-1)y$. An upper bound is $y^a$. Average using the weight bounds and Jensen's inequality. ∎

Without copies, a balanced row of size $2h$ and $\lfloor h^{5/6}\rfloor$ singleton rows have $S/K\to0$ while the unadjusted ratio tends to 1. The copies change which probability measure the statistic sees. For this block construction the limit $R\to b$ is equivalent to $S=o(K)$. Substituting one for the other supplies no independent cancellation estimate.

## 5. A deterministic obstruction on reflected primes

Take a sufficiently large even $N$, and call $r$ a hit when $N/3<r\le N/2$ and $N-r$ is prime. Its sign is $\lambda(r)=(-1)^{\Omega(r)}$, counting prime factors with multiplicity. Group hits by the prime $q>\sqrt N$ dividing $r$, if present. This prime is unique. Put the other hits in a separate row. Let $k_q$ denote the size of a prime row and $j_q$ its number of positive hits.

**Proposition 4.** Suppose the product of all primes up to $y$ divides $N$, with $3\le y\le\log N$. If $q>N/(2y^2)$ and $k_q\ge2$, then $j_q=k_q$. In particular if $y^2/\log N\to\infty$, the number of repeated prime rows containing any negative hit is $o(N/\log^2 N)$.

**Proof.** The complementary prime is greater than $N/2$ because $N/2$ is composite here. Thus $(r,N)=1$. For $r=mq$ the multiplier $m<y^2$ has no prime divisor at most $y$. Hence $m=1$ or $m$ is prime. In the former case $q>N/3$, preventing a second hit in the row. In the latter case $\Omega(r)=2$. Only primes up to $N/(2y^2)$ can violate the conclusion, and their number is $O(N/(y^2\log N))$ by the elementary Chebyshev upper bound. ∎

For example take $N$ a primorial, using $y$ equal to the smaller of its largest prime factor and $\log N$. The prime number theorem gives $y\sim\log N$. A universal law predicting a positive constant times $N/\log^2 N$ rows with $k_q=2,j_q=1$ for **every** even $N$ is therefore false. The argument gives no lower bound for the number of repeated rows. A density-one assertion has different quantifiers.

## Sources and scope

1. P. Bürgisser, M. L. Doğan, V. Makam, M. Walter and A. Wigderson, [Polynomial Time Algorithms in Invariant Theory for Torus Actions](https://doi.org/10.4230/LIPIcs.CCC.2021.32), CCC 2021. See also [arXiv:2102.07727](https://arxiv.org/abs/2102.07727) on invariant Laurent monomials.
2. E. Chitambar, C. A. Miller and Y. Shi, [Matrix Pencils and Entanglement Classification](https://arxiv.org/abs/0911.1803) and their [comment](https://arxiv.org/abs/0911.4058). The two-slice classification is background only. No algorithmic claim from that work is needed here.

These proofs use standard linear algebra, factorization, elementary inequalities and elementary prime counting. The specific constructions are offered for verification and reuse. No claim of novelty, resolution of the parity problem or proof of Goldbach is made. OpenAI Codex took part in the research, derivations, writing and checks. This is a working note without independent peer review.
