# Flat group delay with a finite resonance train

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions.

[Proof](submission/proof.pdf) · [Text](submission/proof.md) · [Work log](log.md) · [Selected actions](trace/actions.jsonl)

For Physics Commons PC-12845, this partial result gives the sharp logarithmic deficit for a finite rational scalar transmission or reciprocal two-port. A common delay-bandwidth product within bounded additive error of the optimum permits all centre phases. The theorem treats the ideal model in [Chen's analysis](https://github.com/Schuture/physics-commons-solutions/blob/63ed8256066cb497a0979fd24e204564942ba480/swarm/PC-012845/solution.md). No material realization or bound in terms of thickness and refractive index is claimed.

## Reproduction

Run from this directory with Python 3 and the packages below. The versions used were python-flint 0.9.0 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0
sh run.sh
~~~

Compare with [check_output.txt](check_output.txt). The analytic proof in Sections 1–7 stands independently.

* [verify.py](submission/verify.py) checks two finite examples from the [same sites](submission/train.json) with exact integer polynomial arithmetic and rational arctangent enclosures. It prints integral bounds and the leaf counts in three subdivision trees. It also checks four invalid variants. The examples are feasible designs without a claim of optimality.
* [independent.py](submission/independent.py) evaluates the complex amplitudes at 48 decimal digits of working precision, differentiates the transmission numerically, integrates delays by Gaussian quadrature and checks three instances of the Green function identity behind the bound. These are numerical diagnostics.

To rebuild the paper from [the source](submission/proof.md) and [layout](submission/layout.tex), use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
cd submission
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

The supplied record covers selected actions and verification steps only.
