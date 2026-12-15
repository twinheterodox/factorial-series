# Factorial divisor sums in residue classes

**twinheterodox**<br>
Prepared with Codex

[Read the paper (PDF)](output/pdf/periodic-factorial-sums.pdf) · [LaTeX source](paper/periodic-factorial-sums.tex)

Let $E$ and $O$ be the even and odd parts of $\sum_{n\ge1}\sigma_5(n)/n!$, where $\sigma_k(n)=\sum_{d\mid n}d^k$. Earlier results establish that $E$, $O$, $E+O$ and $E-O$ are irrational. Could $E-2O$ be rational? We prove that $E-rO$ is irrational for every rational $r$.

For every fixed integer $k\ge0$ and modulus $m\ge1$, the $m$ residue-class sums of $\sigma_k(n)/n!$, together with $1$, are linearly independent over the rationals.

## Lean formalization

[Hexagon 2612.00147v1](https://hexagonmath.org/2612.00147v1) · [Proof guide and statements](https://github.com/twinheterodox/factorial-series/blob/83446a4b5ad0be063d0b8ab43aea664a5bf3f716/periodic-factorial-sums/lean/README.md)

Lean proves both formulations of Theorem 1 for every degree and every positive period, including the irrationality of $E-2O$. The proof guide explains how the starting points of the factorial tails are chosen to align the weights.

## Reproduction

Run `make` to build the five-page paper with pdfLaTeX. Run `make check` with Python 3.8 or later to reproduce both sets of exact arithmetic checks. They use only the standard library.

[Reproduction details](README.txt) · [Verification programs](checks/) · [Independent audit scope](review/scope.txt)

## Papers on factorial series

### Divisor sums in residue classes

- [Factorial divisor sums in residue classes](output/pdf/periodic-factorial-sums.pdf)
- [Linear independence of factorial divisor sums](https://github.com/twinheterodox/factorial-series/tree/main/mixed-factorial-divisor-sums)

### Totients and primitive tuples

- [Factorial sums of totients with arbitrary prime signs](https://github.com/twinheterodox/factorial-series/tree/main/factorial-sums-of-totients)
- [The factorial sum of σ₂−J₂ is irrational](https://github.com/twinheterodox/factorial-series/tree/main/jordan-divisor-factorial-sums)

## License

Project-owned material in this repository, including the corresponding files in earlier public versions and downloads, is available under the [Apache License, Version 2.0](LICENSE). Third-party material retains its own terms. Existing license grants continue to apply.
