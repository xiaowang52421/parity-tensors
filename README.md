# Parity tensors and reflected primes

How much information about signs survives a change of basis? The motivating table consists of integers $r$ for which $N-r$ is prime, grouped by an observable such as a large prime divisor. A hit has sign $(-1)^{\Omega(r)}$. All objects in the first note can also be built from an arbitrary finite signed table.

## Working papers

1. **Simultaneous slice-rank losses at several primes** · [PDF](papers/slice.pdf) · [LaTeX](papers/slice.tex). A characteristic-zero semistability argument gives an integral bound with varying congruence depths and tensor powers. It applies to a tensor of reflected prime counts for each sufficiently large even target. All complements in this tensor are composite. Sections 1–3 rely on classical invariant theory, and Section 4 uses classical prime distribution theorems. This is a paper proof with no unproved arithmetic hypothesis. It is not externally refereed.

2. **Large prime divisors of reflected primes** · [PDF](papers/profile.pdf) · [LaTeX](papers/profile.tex). A marked Poisson law and the cost of matching opposite signs. This working paper gives complete paper arguments using cited theorems. The first-order estimate in §3 uses classical prime distribution estimates. The critical law in §4 uses [Bienvenu, Theorem 1.3](https://arxiv.org/pdf/1607.06625) with growing coefficients. Sections 5–6 use that law. The errors are averaged over even targets. No prime-tuples conjecture, tensor comparison or individual-target asymptotic is assumed. This work has not been externally refereed.

3. **Three-site tensor comparisons from local rules** · [PDF](papers/comparison.pdf) · [LaTeX](papers/comparison.tex). This paper states its hypotheses explicitly. Sections 2–4 derive pointwise comparisons for collinear sites and for a specified family on triangles from local rules and the scalar product formula. A color defect at 2 can distinguish mixed rows, but the product inequality holds for every sign assignment in the family. Section 5 separately assumes the distributional comparison in [OpenAI, Theorem A.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf). This is conditional work. It does not verify existence of the functionals.

4. **Matching reflected primes by changing a minimal number of prime factors** · [PDF](papers/matching.pdf) · [LaTeX](papers/matching.tex). A paper proof for almost all even targets. After dividing by the gcd, an edge changes one prime to two distinct primes while preserving every valuation outside selected bands. It also preserves an interval cell and a residue class. The paper uses only Lemma 2.1 of the second working paper, independently of the marked Poisson law. Its proof for every prescribed target would require an additional estimate. Every prime complement in the single-row problem is isolated for large targets.

Build each paper from its directory with Tectonic 0.17 or XeLaTeX with the standard AMS and fontspec packages. Run XeLaTeX twice for references. All citations are included in the source.

## Results and status

* [Reference tensors for counting opposite signs](notes/reference-tensors.md) proves an orbit classification for a specific family, a fixed-support rank test, two-sided matching inequalities and a deterministic obstruction to uniformity on primorials. The proofs are elementary. The general methods are classical and no claim of priority is made.
* [A balanced reference tensor with an explicit capacity](notes/balanced-capacity.md) proves a complex minimum-norm formula, quantitative bounds and equal finite-place capacities. This capacity is defined by special linear transformations.
* [Large coordinate diagonals with only composite complements](notes/reflected-diagonals.md) uses a binary code and two averaged estimates over moduli. It gives an unconditional limitation on interpreting coordinate diagonals arithmetically.
* [From finite fibres to arithmetic cancellation](notes/open-problems.md) records exact integer lemmas, counterexamples, a conjectural test on multiples of primorials and a [finite roadmap proposal](https://github.com/CGandGameEngineLearner/goldbach-proofs/pull/11014). The proposed Lean proof remains separate from the results here.
* [Lean sources](lean/) contain 31 checked statements. Their scope is detailed below.
* [Finite tests](experiments/reference.py) check projective triples, profile decoding and reflected counts. They do not establish an asymptotic estimate.

The distinction among detecting a sign, measuring an imbalance, and independently proving cancellation is central. No solution of strong Goldbach or general sieve parity claim is offered.

## Reproduction

Run from the repository root with standard Python 3. The reference run used CPython 3.14.3 with assertions enabled.

~~~sh
python -B experiments/reference.py
~~~

There are 13,104 profile/field cases for 1–3 rows over the fields of orders 2, 3 and 5. Four invertible basis changes per dimension/field combination test the incidence pattern. One per combination is used for the full count grid. The arithmetic output columns are N followed by the following seven counts.

| N | hits | signed total | prime hits | optimal pairs | unpaired | repeated rows forced positive by the cutoff | mixed prime rows |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30,030 | 508 | −66 | 276 | 11 | 486 | 49 | 0 |
| 510,510 | 6,744 | −314 | 3,012 | 390 | 5,964 | 645 | 0 |
| 510,516 | 6,744 | −200 | 1,555 | 1,299 | 4,146 | 16 | 420 |

The cutoffs $y$ are respectively 13, 17 and 3. The final two rows have equal total counts but different matching capacities. Pairs include the class with no factor above $\sqrt N$.

For the determinant paper run the separate test below.

~~~sh
python -B experiments/determinants.py
~~~

It checks the valuation bound for the 4,896 small cubes on which the degree-four contraction is nonzero, evaluates a common-copy witness using the 576 Latin squares of order four, and checks 425,738 local character entries over 14 moduli. The last test concerns the finite residue model including principal characters, without estimating a prime distribution error.

### The prime-row experiments

The [integer table](experiments/profile-counts.csv) lists 15 targets. Run the [driver](experiments/profile.py) with Python and a C++17 compiler named g++ on PATH. The driver compiles the [segmented sieve](experiments/profile.cpp) in a temporary directory. The reference compiler was GCC 14.2.0.

~~~sh
python -B experiments/profile.py --small
python -B experiments/profile.py
~~~

The first command independently checks the two smallest tables with direct Python factorization. The second also recomputes the full integer table through $N=2^{31}$. In both runs the script verifies 104 odd-prime local factor identities and the random-walk recurrence through 512 steps in rational arithmetic. The table columns after N count all hits, the signed total, prime complements, the size and signed sum of row 1, prime singletons, unmatched entries, repeated prime rows and prime rows of size greater than eight. The program also reports histograms for sizes two through eight. The prime sum for the diagnostic approximation to $c(N)$ is cut off at $2^{20}$ before adjusting for prime factors of N. Decimal outputs are approximations. The fifteen targets were chosen explicitly, with powers of two and nearby targets overrepresented. They illustrate finite counting and give no statistical validation of an average theorem.

### Checking the local comparisons

~~~sh
python -B experiments/collinear.py
python -B experiments/pressure.py
~~~

The [matrix-space script](experiments/collinear.py) checks 1,245 nonzero subspaces over the field with five elements in shapes 2 by 2, 1 by 3 and 3 by 1. It also tests a skew-symmetric example and 164 multivariate coefficient extractions. The [label script](experiments/pressure.py) checks triangular projections on five block configurations, 17,576 pairs of equal-weight binary words and rational enclosures for the two-color inequality. These are checks of individual algebraic steps. No functional is numerically sampled.

### Checking sparse matches

~~~sh
python -B experiments/matching.py
python -B experiments/edits.py
~~~

The [weighted flow calculation](experiments/matching.py) uses rational arithmetic and cut certificates. It checks all 256 binary capacities on the three-dimensional cube, 245 product measures, 500 adjacent flows and 496 varying weights. The [prime graphs](experiments/edits.py) have 20 choices of target, finite prime mask, modulus and partition. The program verifies disjoint matched edges and an equally large vertex cover. The mask is for finite checking only. In particular unmatched entries can be composite.

### Supplementary checks

~~~sh
python -B experiments/capacity.py
python -B experiments/lattice.py
python -B experiments/diagonal.py
python -B experiments/rough_rows.py
~~~

The capacity calculation checks 1,176 exact balanced rows, 2,548 rational enclosures and 2,924 directed encodings. The lattice script checks chart coordinates, congruences, endpoint and weight calculations. The diagonal script checks 27 actual reflections and 512 word triples. The rough-row script includes 560,139 finite instances, 1,340 with positive cancellation and four with positive equality in the proposed upper bound. Use assertions throughout.

### Formal scope

In a prepared Mathlib checkout for Lean 4.36.0, run the following command using the absolute path to this repository. The script does not fetch or modify the dependency environment.

~~~sh
lake env python -B /path/to/parity-tensors/lean/verify.py
~~~

Alternatively provide an explicit Lean binary as the script's first argument with the Mathlib search path already configured. The compiler used was 4.36.0, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9. The Mathlib dependency manifest in the test environment had SHA-256 11887e45895bc6c521059db7957e78e9fd7aec1884e8c931db4a42be6c1af9b5.

* [Matching.lean](lean/Matching.lean) proves the per-row identity and its sum over a finite set with integer entries. Realizing pairs by an injection is explained in the note.
* [RankLock.lean](lean/RankLock.lean) proves label independence over the rationals, the exact rank of the diagonal-slot flattening indexed by present row/color labels, invariance under invertible pre- and postcomposition, and primality of a rough multiplier greater than one and at most the square of the cutoff.
* [Occupation.lean](lean/Occupation.lean) sums the slot bounds in the proof of Theorem 1.1 of the determinant paper. The invariant-theoretic input and the analytic application are not formalized.
* [Obstructions.lean](lean/Obstructions.lean) proves the rigidity of a type projection with strictly ordered scores, three order constraints for a multiplicative label and an obstruction to diagonal rescaling. It does not formalize the adelic comparison.
* [Balance.lean](lean/Balance.lean) proves five finite identities for balancing and row gaps.
* [Fibres.lean](lean/Fibres.lean) proves eleven integer statements about determinant coordinates, congruences and shared cofactors.
* [RowEstimates.lean](lean/RowEstimates.lean) proves three inequalities with explicit hypotheses. The hypotheses involving error size require separate estimates.

The verifier checks the printed dependency list of every named theorem against the standard Lean axioms of propositional extensionality, choice and quotient soundness. The full orbit classification, real inequalities and analytic implications are paper arguments.

## Attribution

This is an independent working research repository. OpenAI Codex contributed substantially to the mathematical exploration, derivations, drafting, Lean formalization and computational checks. Publication here is not peer review or endorsement by any institution. Please cite a specific repository revision and the relevant note title when discussing a result.
