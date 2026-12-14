# Parity tensors and reflected primes

How much information about signs survives a change of basis? The motivating table consists of integers $r$ for which $N-r$ is prime, grouped by an observable such as a large prime divisor. A hit has sign $(-1)^{\Omega(r)}$. All objects in the first note can also be built from an arbitrary finite signed table.

## Results and status

* [Reference tensors for counting opposite signs](notes/reference-tensors.md) proves an orbit classification for a specific family, a fixed-support rank test, two-sided matching inequalities and a deterministic obstruction to uniformity on primorials. The proofs are elementary. The general methods are classical and no claim of priority is made.
* [Lean sources](lean/) formalize six statements within this note, as detailed below.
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

### Formal scope

In a prepared Mathlib checkout for Lean 4.36.0, run the following command using the absolute path to this repository. The script does not fetch or modify the dependency environment.

~~~sh
lake env python -B /path/to/parity-tensors/lean/verify.py
~~~

Alternatively provide an explicit Lean binary as the script's first argument with the Mathlib search path already configured. The compiler used was 4.36.0, commit 611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9. The Mathlib dependency manifest in the test environment had SHA-256 11887e45895bc6c521059db7957e78e9fd7aec1884e8c931db4a42be6c1af9b5.

* [Matching.lean](lean/Matching.lean) proves the per-row identity and its sum over a finite set with integer entries. Realizing pairs by an injection is explained in the note.
* [RankLock.lean](lean/RankLock.lean) proves label independence over the rationals, the exact rank of the diagonal-slot flattening indexed by present row/color labels, invariance under invertible pre- and postcomposition, and primality of a rough multiplier greater than one and at most the square of the cutoff.
* The verifier checks the printed dependency list of every named theorem against the standard Lean axioms of propositional extensionality, choice and quotient soundness. The full orbit classification, real inequalities and analytic implications are paper arguments.

## Attribution

This is an independent working research repository. OpenAI Codex contributed substantially to the mathematical exploration, derivations, drafting, Lean formalization and computational checks. Publication here is not peer review or endorsement by any institution. Please cite a specific repository revision and the relevant note title when discussing a result.
