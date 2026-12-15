# Linear independence of factorial divisor sums

**twinheterodox**<br>
Prepared with Codex

[Read the paper (PDF)](output/pdf/mixed-factorial-divisor-sums.pdf) · [LaTeX source](paper/mixed-factorial-divisor-sums.tex)

The sum

$$
\sum_{n\ge 1}\frac{\sigma_5(n)+\sigma_2(n)}{n!}
$$

is irrational. Here $\sigma_k(n)$ is the sum of the $k$th powers of the positive divisors of $n$. The individual sums of degrees two and five were already known to be irrational. The question was whether a rational relation could hold between them.

Writing $\alpha_k=\sum_{n\ge1}\sigma_k(n)/n!$, the paper proves unconditionally that $1,\alpha_0,\ldots,\alpha_r$ are linearly independent over the rationals for every $r\ge0$. Deajim and Siksek had proved independence for $1,\alpha_1,\ldots,\alpha_{50}$ under Schinzel’s hypothesis H. The result also answers Tokengrinder’s question for every nonzero polynomial with rational coefficients in the divisor.

For each fixed modulus, the independence persists when every sum is split into its residue classes. The paper also describes all rational relations across different moduli.

Run `make` to build the eight-page paper and `make check` to run the five exact-arithmetic programs. The [build instructions](README.txt) list the dependencies. The [recorded output](checks/expected.txt) and the [audit summary](review/scope.txt) document the finite calculations and the review of the proof.

## Lean formalization

[Hexagon 2612.00272v1](https://hexagonmath.org/2612.00272v1) · [Proof guide and statements](https://github.com/twinheterodox/factorial-series/blob/83446a4b5ad0be063d0b8ab43aea664a5bf3f716/mixed-factorial-divisor-sums/lean/README.md)

Lean proves Theorems 1 and 3 and Corollaries 2 and 6, including the exact criterion for relations between moduli. The proof guide describes how a single combination of factorial tails works in all degrees.

## License

Project-owned material in this repository, including the corresponding files in earlier public versions and downloads, is available under the [Apache License, Version 2.0](LICENSE). Third-party material retains its own terms. Existing license grants continue to apply.
