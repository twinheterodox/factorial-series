# Factorial sums of totients with arbitrary prime signs

twinheterodox
Prepared with Codex

Choose either sign independently at each prime in the product
f(n) = n ∏_{p|n} (1 ± 1/p). All the resulting factorial sums, together
with 1, e, and the factorial sum of the sum-of-divisors function σ(n),
are linearly independent over the rationals. Taking the minus sign at
every prime gives Euler's φ. Taking the plus sign at every prime gives
Dedekind's ψ.
For an integer sequence h(n) = o(n), adjoining its factorial sum
preserves independence exactly when h is not eventually constant.
One example is h(n) = ⌊√n⌋.
The paper also gives a short proof that the factorial
sum for σ−ψ is irrational and a sharp rationality criterion for
factorial sums with integer divisor weights.

Read [`output/pdf/factorial-sums-of-totients.pdf`](output/pdf/factorial-sums-of-totients.pdf). The editable source is
[`paper/factorial-sums-of-totients.tex`](paper/factorial-sums-of-totients.tex). Run the following commands in the
directory containing this README.

```sh
make  # Build the PDF with two passes of pdfLaTeX.
make check  # Run the exact arithmetic checks with Python 3.9 or later.
```

The TeX package dependencies are listed in the manuscript preamble.
Both verification programs use the Python standard library. Compare
the output of make check with [`checks/expected.txt`](checks/expected.txt). To reproduce the
independent audit calculations, run

```sh
python3 checks/independent_checks.py
```

Its reference output is [`checks/independent_expected.txt`](checks/independent_expected.txt). The scope of
the reviews is in [`review/scope.txt`](review/scope.txt).

## Lean formalization

[Hexagon 2612.00353v1](https://hexagonmath.org/2612.00353v1) · [Proof guide and statements](https://github.com/twinheterodox/factorial-series/blob/83446a4b5ad0be063d0b8ab43aea664a5bf3f716/factorial-sums-of-totients/lean/README.md)

Lean proves Theorems 1 and 3 and Corollary 4. It also verifies the example at the growth threshold, where infinitely many nonzero weights give the rational sum $1/M!$.

## License

Project-owned material in this repository, including the corresponding files
in earlier public versions and downloads, is available under the Apache
License, Version 2.0. The full text is in [`LICENSE`](LICENSE). Third-party material
retains its own terms. Existing license grants continue to apply.
