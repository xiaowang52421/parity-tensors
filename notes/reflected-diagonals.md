# Large coordinate diagonals with only composite complements

Research note · 14 December 2026 · unconditional paper argument

Fix $0<\delta<1/4$ and $A>0$. For every sufficiently large even $N$ put $L=\log N$, $M=\lfloor N^\delta\rfloor$, $R=N/(3M^2)$,
$I=(M,6M/5]\cap\mathbb P$ and $J=(R,11R/10]\cap\mathbb Z$.

**Theorem.** There are lists $m_i,n_i\in I$ and $r_i\in J$, each without repetitions, of common length $D\ge L^A$ for which

$$
N-m_i n_j r_k\text{ is prime}\quad\Longleftrightarrow\quad i=j=k.
$$

The lists need not be disjoint from each other. This is a coordinate restriction to a diagonal over every field. All products $m_i n_j r_k$ are composite, including those on the diagonal. Even deleting every entry with a prime complement would leave this witness unchanged.

## Coding

Take $b=\lceil A\log_2 L\rceil$, $D=2^b$, $t=2b$. Use one distinct prime $\ell$ for each bit and each $h\in\{1,2\}$. All these primes lie between $L^2$ and $\exp(\sqrt L)$ and avoid $N$. Write $Q$ for their product. Thus $Q=N^{o(1)}$, and every such prime is smaller than $M$ for large $N$.

Independently at each prime choose uniform units $u,v$ and set $w=N/(uv2^h)$ in the residue field. Index the lists by binary words of length $b$. At this prime a word with bit $e$ specifies residues $u2^e,v2^e,w2^e$ in the three lists respectively. For an off-diagonal triple some bit sum is 1 or 2. Its prime with that value of $h$ divides the reflection. Since $N/3<m_i n_j r_k\le0.528 N$, the reflection is larger than this divisor. On a diagonal the exponent $3e-h$ is one of $\pm1,\pm2$, so the reflection is a unit at all coding primes.

Each list has distinct residue classes modulo $Q$. For each fixed word the first two classes $(a_i,b_i)$ are independent uniform units modulo $Q$. The third class $c_i$ is determined and $(N-a_i b_i c_i,Q)=1$. Different words need no independence.

## Choosing the modulus

Use $E(x;q)=\max_{(a,q)=1}\max_{2\le y\le x}|\pi(y;q,a)-\operatorname{Li}(y)/\varphi(q)|$, with the integral starting at 2. The prime-counting version of Bombieri–Vinogradov gives $\sum_{q\le x^{1/2-\epsilon}}E(x;q)\ll_{B,\epsilon}x/(\log x)^B$ for fixed $\epsilon>0$ and arbitrary fixed $B>0$. We use this classical theorem and the Mertens estimate for reciprocal primes, as in H. Iwaniec and E. Kowalski, *Analytic Number Theory*, AMS (2004).

Let $\mathcal Q$ consist of all products just described, with one deterministic assignment of the factors of each product to the bits and values of $h$. The reciprocal sum of available primes is $(1/2+o(1))\log L$. Excluding divisors of $N$ costs $O(1/L)$ and after fewer than $t$ choices the exclusions cost at most a further $t/L^2$. Summing over ordered selections and dividing by $t!$ gives

$$
\sum_{Q\in\mathcal Q}\frac1Q\ \ge\ \frac{(0.3\log L)^t}{t!}\ \ge\ L^{-C_A}
$$

for some constant $C_A$, since $t=O_A(\log L)$. For each such modulus define

$$
e_1(Q)=\frac{Q E(2M;Q)}{M},\qquad
e_2(Q)=\frac{Q}{N}\sum_{m,n\in I,\ (mn,N)=1} E(N;mnQ).
$$

For every fixed $B$ the sum of $(e_1+e_2)/Q$ is $O_{B,\delta,A}(L^{-B})$. For the first term $Q=M^{o(1)}$. For the second $mnQ\le N^{2\delta+o(1)}$ and unique factorization gives at most two ordered representations of each modulus since all prime factors of $Q$ are smaller than $M$. Both uses have a fixed gap to the square-root exponent. Taking $B>H+C_A+1$ supplies a single $Q$ with $e_1+e_2\le L^{-H}$, where $H>A+6$ is fixed.

## Realizing the code

Every unit class modulo this $Q$ contains $\gg M/(QL)$ primes in $I$ coprime to $N$ by the first error bound and removal of $O_\delta(1)$ prime divisors of $N$ in this interval. Thus each ordered pair of classes contains $\gg M^2/(Q^2L^2)$ eligible pairs of primes. Call a prime pair bad if $E(N;mnQ)>\kappa R/(QL)$ with $\kappa>0$ a small absolute constant. There are $O_\kappa(M^2 L^{1-H})$ such pairs by the second error bound.

For a good pair and any third class $c$ with $(N-mnc,Q)=1$, the reflection lies in the unit class $N-mnc$ modulo $mnQ$ since $(mn,N)=1$. The interval
$[N-11mnR/10,N-mnR)$
has prime-counting main term $\gg mnR/(\varphi(mnQ)L)\gg R/(QL)$ in that class. The two endpoint errors and an endpoint rounding cost of at most two are absorbed by choosing $\kappa$ small. A prime there gives the required $r\equiv c\bmod Q$ by division.

Since $\varphi(Q)/Q=1-o(1)$, the fraction of unit class pairs with no good pair is $O(L^{3-H})$. The probability of failure at any word is at most $O(DL^{3-H})=o(1)$ by the union bound. Fix a successful code, choose a good pair for each word and then the third coordinate. Distinctness and the off-diagonal exclusions were already forced by the code. This proves the theorem.

## Scope

The construction uses the uncompressed table. Summing into residue cells, as in the [determinant paper](../papers/slice.pdf), need not preserve the coordinate witness. Nor can the size of this diagonal alone give a lower bound for binary prime representations.

The [finite check](../experiments/diagonal.py) verifies one example and the code logic separately. The example uses short lists found directly, without a claim that this asymptotic modulus selection works at its size. OpenAI Codex assisted with the research, proof, writing and checking. No external refereeing or priority claim.
