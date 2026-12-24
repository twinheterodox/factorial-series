# Factorial sums of totients with arbitrary prime signs

**twinheterodox** · [Hexagon 2612.00353v1](https://hexagonmath.org/2612.00353v1) · [Manuscript](../output/pdf/factorial-sums-of-totients.pdf) · [Lean statements](PrimeSignsChallenge.lean)

For each prime choose a sign $\varepsilon_p$ and put

$$
f_\varepsilon(n)=n\prod_{p\mid n}\left(1+\frac{\varepsilon_p}{p}\right),
\qquad S(f)=\sum_{n\ge 1}\frac{f(n)}{n!}.
$$

Write $\sigma(n)=\sum_{d\mid n}d$ for the sum of the positive divisors of $n$. For example, $\sigma(6)=1+2+3+6=12$.

Theorem 1 says that $1,e,S(\sigma)$ and all the numbers $S(f_\varepsilon)$ are linearly independent over the rationals. For an integer sequence $h(n)=o(n)$, adding $S(h)$ preserves independence exactly when $h$ is not eventually constant.

## What Lean proves

The project has ten unconditional [targets](comparator.json). The [definitions](PrimeSigns/Defs.lean) assign zero to the term at index zero. An assignment is an integer sequence constrained at primes. Independence is expressed for every finite list of assignments that differ pairwise on at least one prime.

| Paper | Declaration in PrimeSigns | Result |
| --- | --- | --- |
| Theorem 1 | [independent and adjoin](PrimeSigns/Independence.lean) | Independence and the exact criterion for adjoining $S(h)$. |
| Section 3 | [rational_relation](PrimeSigns/Combination.lean) | Characterization of rational values for combinations with integer coefficients. |
| Section 1 | [sigma_psi](PrimeSigns/Results.lean) | The difference $S(\sigma)-S(\psi)$ is irrational. |
| Theorem 3 | [rational_iff and irrational_F](PrimeSigns/Divisor.lean) | Full criterion with a sublinear perturbation, and irrationality for every nonzero sublinear sequence of divisor weights. |
| Theorem 3 | [collect and irrational_kernel](PrimeSigns/Kernels.lean) | Collection by divisors and irrationality of the resulting series in $K_d$. |
| Corollary 4 | [integer_parameters](PrimeSigns/Results.lean) | Independence for every finite list of distinct integer parameters. |
| Section 4 | [sharp](PrimeSigns/Threshold.lean) | For each $M\ge1$, weights with $M\lvert c_d\rvert\le d$ and $\lvert c_{Mp}\rvert=p$ for every prime $p$ give the rational sum $1/M!$. |

## Proof

The [tail estimate](PrimeSigns/Tail.lean) turns rationality into an integrality condition. Taking limits along [prime multiples](PrimeSigns/Primes.lean) recovers each normalized divisor sum. Strong induction recovers the individual weights. The [tail recurrence](PrimeSigns/Criterion.lean) then determines the perturbation in both directions.

The [product expansion](PrimeSigns/Expansion.lean) leaves only squarefree divisors. A large prime square detects the coefficient of $S(\sigma)$. At squarefree arguments a [finite sum over subsets](PrimeSigns/Orthogonal.lean) separates the remaining assignments. The [integer-parameter argument](PrimeSigns/Parameter.lean) uses a Vandermonde matrix instead. The historical discussion of algebraic coefficients and the numerical checks are outside the targets.

## Verification

Keep the [sibling library](../../periodic-factorial-sums/lean/README.md) in the same checkout. The proof uses [FactorialTail](../../periodic-factorial-sums/lean/FactorialTail.lean) for eventual integrality and [DivisorDensity](../../periodic-factorial-sums/lean/DivisorDensity.lean) to bound the divisor count. See the [historical attribution](../../periodic-factorial-sums/lean/NOTICE) and the [source record](formalization.yaml).

Run these commands here with Lean 4.36.0 and the committed Lake manifest.

~~~sh
lake exe cache get
lake build PrimeSigns PrimeSignsSolution
sh compare.sh
~~~

The last command requires LeanExport and Comparator. Only the independent [Challenge](PrimeSignsChallenge.lean) has statement placeholders. The [Solution](PrimeSignsSolution.lean) uses propositional extensionality, classical choice and quotient soundness.
