# Factorial divisor sums in residue classes

**twinheterodox**<br>
Prepared with Codex

[Read the paper (PDF)](output/pdf/periodic-factorial-sums.pdf) · [LaTeX source](paper/periodic-factorial-sums.tex)

Let $E$ and $O$ be the even and odd parts of $\sum_{n\ge1}\sigma_5(n)/n!$, where $\sigma_k(n)=\sum_{d\mid n}d^k$. Earlier results establish that $E$, $O$, $E+O$ and $E-O$ are irrational. Could $E-2O$ be rational? We prove that $E-rO$ is irrational for every rational $r$.

For every fixed integer $k\ge0$ and modulus $m\ge1$, the $m$ residue-class sums of $\sigma_k(n)/n!$, together with $1$, are linearly independent over the rationals.

## Reproduction

Run `make` to build the five-page paper with pdfLaTeX. Run `make check` with Python 3.8 or later to reproduce both sets of exact arithmetic checks. They use only the standard library.

[Reproduction details](README.txt) · [Verification programs](checks/) · [Independent audit scope](review/scope.txt)
