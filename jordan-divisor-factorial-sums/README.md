# The factorial sum of σ₂−J₂ is irrational

twinheterodox
Prepared with Codex

The series Σ_{n≥1} (σ₂(n) − J₂(n))/n! is irrational. Here σ₂(n) is
the sum of the squares of the positive divisors of n, and J₂(n) counts
ordered residue pairs (a,b) with gcd(a,b,n) = 1. The two functions
differ by exactly 2 at every prime. Theorem 1 proves that every nonzero
rational linear combination of their factorial sums is irrational.

The main theorem proves joint rational linear independence of 1, e, and
all factorial sums for σ_k (k ≥ 0) and J_k (k ≥ 1). At any one fixed
modulus, 1 and all individual residue-class factorial sums of the
constant function, the divisor sums, and the Jordan totients are jointly
independent. Refining classes to a common modulus describes all rational
relations across different moduli.

Corollary 2 gives a geometric consequence. Give each ordered k-tuple
of residues modulo n weight 1/n! and sum over n ≥ 1. If R_k is the
fraction of that weight carried by primitive tuples, then 1, R_1,
R_2, ... are linearly independent over the rationals. For pairs, the
total weight is 2e and the primitive weight is Σ_{n≥1} J₂(n)/n!.

The paper is [`output/pdf/jordan-divisor-factorial-sums.pdf`](output/pdf/jordan-divisor-factorial-sums.pdf). Its editable
source is [`paper/jordan-divisor-factorial-sums.tex`](paper/jordan-divisor-factorial-sums.tex). Run these commands
from the directory containing this README.

```sh
make  # Build the PDF with two passes of pdfLaTeX.
make -s check  # Run both exact checks and print their results.
```

The TeX dependencies appear in the manuscript preamble. The checks use
Python 3.9 or newer and SymPy. The first program can use GNU factor when
available. Compare the output with [`checks/expected.txt`](checks/expected.txt).

[`checks/check_grid_and_means.py`](checks/check_grid_and_means.py) constructs the 110-by-121 example from
the verification section, checks the three progressions at every grid
vertex, and computes 180 triples of exact finite divisor means. It also
counts primitive pairs directly for each modulus through 25.

[`checks/check_mixed_example.py`](checks/check_mixed_example.py) gives a four-function example with 34
equations and 35 unknowns. Its one-dimensional kernel isolates a final
shift and illustrates partial cancellation. At the second position it
omits seven line equations for each of σ₁ and J₁. All fourteen line sums
are nonzero for the primitive integer kernel vector. The 121-vertex
example imposes the degree-one equations at both positions and includes
the two degree-zero functions.

To reproduce the independent audit calculations, run

```sh
python3 checks/independent_checks.py
```

Compare the result with [`checks/independent_expected.txt`](checks/independent_expected.txt). The program
computes the fourteen line sums in the smaller example and reconstructs
the rank certificate for the six-function example. It also checks the
Bell factors through degree nine and the finite progression means.

[`review/scope.txt`](review/scope.txt) records the mathematical and exposition reviews.
[`paper/build-record.json`](paper/build-record.json) records the build and verification environment.

## Lean formalization

[Hexagon 2612.00511v1](https://hexagonmath.org/2612.00511v1) · [Proof guide and statements](https://github.com/twinheterodox/factorial-series/blob/8c1eadb0394c222f22e1230a198d4fca32238f0c/jordan-divisor-factorial-sums/lean/README.md)

Lean verifies the quadratic difference and the full independence theorems for divisor sums and Jordan totients. It also proves the fraction formula and independence in Corollary 2 using the Jordan product for the primitive count.

## License

Project-owned material in this repository, including the corresponding files
in earlier public versions and downloads, is available under the Apache
License, Version 2.0. The full text is in [`LICENSE`](LICENSE). Third-party material
retains its own terms. Existing license grants continue to apply.
