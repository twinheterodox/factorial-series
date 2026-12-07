# Factorial series

Project-owned material is available under the [Apache License, Version 2.0](LICENSE). Earlier license grants and third-party notices continue to apply.

## Divisor sums and totients

- [Linear independence of factorial divisor sums](mixed-factorial-divisor-sums/output/pdf/mixed-factorial-divisor-sums.pdf) · [Source and checks](mixed-factorial-divisor-sums/)
- [The factorial sum of σ₂−J₂ is irrational](jordan-divisor-factorial-sums/output/pdf/jordan-divisor-factorial-sums.pdf) · [Source and checks](jordan-divisor-factorial-sums/)
- [Factorial sums of totients with arbitrary prime signs](factorial-sums-of-totients/output/pdf/factorial-sums-of-totients.pdf) · [Source and checks](factorial-sums-of-totients/)

## Factorial divisor sums in residue classes

**twinheterodox**<br>
Prepared with Codex

[Read the paper (PDF)](output/pdf/periodic-factorial-sums.pdf) · [LaTeX source](paper/periodic-factorial-sums.tex)

Let $E$ and $O$ be the even and odd parts of $\sum_{n\ge1}\sigma_5(n)/n!$, where $\sigma_k(n)=\sum_{d\mid n}d^k$. Earlier results establish that $E$, $O$, $E+O$ and $E-O$ are irrational. Could $E-2O$ be rational? We prove that $E-rO$ is irrational for every rational $r$.

For every fixed integer $k\ge0$ and modulus $m\ge1$, the $m$ residue-class sums of $\sigma_k(n)/n!$, together with $1$, are linearly independent over the rationals.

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
