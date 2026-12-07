Factorial divisor sums in residue classes

For each fixed nonnegative integer k and positive modulus m, the m
residue-class sums of σ_k(n)/n!, together with 1, are linearly independent
over the rationals. In degree five and modulus two this includes every
rational linear combination of the even and odd sums whose two
coefficients are not both zero.

The editable proof is paper/periodic-factorial-sums.tex. The reader
edition is output/pdf/periodic-factorial-sums.pdf.

From this directory, run make to build the PDF with pdfLaTeX. Run
make check to execute both verification programs with Python 3.8 or
newer. Both programs use only the standard library.

checks/check_grid.py groups the degree-five grid by shift, checks all lower
coefficient moments and verifies that only the zero vertex attains the
minimum shift in the final row. It also reconstructs the period-three
example by the Chinese remainder theorem, tests its divisor-sum
identities, and counts divisibility on finite progressions.

checks/independent_checks.py reproduces all 72,030 cancellations using
binomial polynomials. It also checks 286 coefficients of the factorial
expansion, 4,992 divisibility counts, 144 identities for the progression
means with a finite divisor cutoff, and the period-three example.
The manuscript supplies the proof for all degrees and moduli.
