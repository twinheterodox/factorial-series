Linear independence of factorial divisor sums
twinheterodox
Prepared with Codex

For every r ≥ 0, the number 1 and the factorial divisor sums of degrees
0 through r are linearly independent over the rationals. In particular
the sum of (σ₅(n) + σ₂(n))/n! is irrational. The theorem remains true
when each series is split into all residue classes of a fixed modulus.
The manuscript includes a complete proof and a description of every
rational relation among the sums taken at different moduli.

Read output/pdf/mixed-factorial-divisor-sums.pdf. The editable source
is paper/mixed-factorial-divisor-sums.tex. Run make from this directory
with pdfLaTeX and the TeX packages named in the preamble. The Makefile
fixes the PDF timestamp.

Run make check from this directory with Python 3.10 or later and SymPy
1.14. The exact rational kernel computation uses SymPy. The other four
programs use the standard library, including the independent audit
of the matrix rank and progression means. The verification
section of the manuscript identifies the finite calculations and the
scope of the independent proof review.
