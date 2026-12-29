# The overlap prefactor for a displaced vacancy

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215) · [Proof](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Independent audit](audit.md) · [Selected technical excerpts](actions.jsonl)

We claim a full affirmative answer for the infinite half-filled chain at even displacement. Section 9 gives the limiting constant by a regularized Fredholm determinant of fixed operators. The proof is analytic and is offered for review.

## Diagnostics

Run the [script](run.sh) with assertions enabled from this directory and compare with [recorded output](output.txt). Tested with Python 3.12, mpmath 1.3.0, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0. Floating-point digits may differ across systems.

~~~sh
sh run.sh
~~~

- [Exact matrices](determinant.py) test the order in the determinant argument, including the loss of a coupling or a whole resonance. The six examples only test the algebra.
- [Inverse check](inverse.py) compares the mode expansion with a spatial image sum at 50 and 90 decimal digits. For the regular terms of Section 4 the inverse transforms used are $-2|x|/[\pi^2(e^{2|x|}-1)]$ and $-x/(\pi^2\sinh x)$ with their limits at zero. These follow by geometric expansion and the partial fractions of the hyperbolic cotangent. Wrong signs in the cross-end term are tested separately.
- [Independent checks](cross.py) test projector signs, determinant normalization, the regularized identity and the mode calculations.
- [Lattice tests](lattice.py) keep the full interval between vacancies and compress the exterior by discrete Gaussian quadrature on dyadic groups of each parity.
- [Larger grids](check.py) also compress the interior. Twenty finite boxes are checked directly against uncompressed sine kernels. The largest displacement tested numerically is 1,048,576. These are diagnostics. No error enclosure for the infinite determinant or numerical limit is claimed.

The [layout](layout.tex) requires TeX Live with newtx and Source Sans Pro. To build the PDF from the Markdown file with Pandoc use

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
