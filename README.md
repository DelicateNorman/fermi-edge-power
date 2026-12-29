# The power of time in a Fermi-sea detection gap

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solution contributions.

[Supplementary proof](proof.pdf) · [Text](proof.md) · [Original note](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf) · [Development notes](log.md) · [Selected actions](actions.jsonl)

The note gives a proposed solution of [Physics Commons #14271](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271). In particular, Sections 2 and 4–6 of the original note supply the comparison of switched and stationary determinants, the smooth factorization and some elementary localization estimates. The proof of the limit does not require numerical assumptions.

## Checks

Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint numpy scipy mpmath
sh run.sh
~~~

Compare with [output.txt](output.txt).

* [verify.py](verify.py) uses python-flint and the standard library. Each [bound pair](bounds.json) gives a strict interval in units of 10 to the power minus 12. The entries cover the unscaled integral $I$ of Section 7, the interior and pure step coefficients and the final coefficient. The check uses an alternate transformation of the integral. It rejects eight shifted intervals.
* [audit.py](audit.py) uses finite circular ensembles of orders 2, 3, 5, 10 and 18. It checks the integration-by-parts identity, the rank of the residual multiplication by the cotangent and the variance bound at two quadrature orders. It tests a sign reversal in each case. It also computes the edge integral using reciprocal distance and checks three truncations of the interior logarithm and three Barnes evaluations at 55 decimal digits. These are numerical diagnostics.

For the integral in Section 7 let $\alpha=8/\pi$. Integrate to $\alpha$ analytically and put $t=\sqrt{1-\alpha/x}$ on the remaining interval. The result is
$$
 I=\alpha(1-\log\alpha+\tfrac14\log^2\alpha)
 -\alpha\int_0^1\frac{t\log(\alpha/(1-t^2))}{(1+t)^2}\,dt .
$$
The checker uses 160-bit ball quadrature up to $1-\epsilon$ with $\epsilon=2^{-78}$. The omitted absolute contribution is bounded by $\alpha\epsilon(\log(\alpha/\epsilon)+1)$ by comparison with $\alpha\log(\alpha/(1-t))$.

For an independent test of the interior term let $M=\log(2/r)$. Pairing distances on the logarithmic ramp and across the floor gives the energy of the model logarithm in Section 6 as
$$
 \frac4{\pi^2}\int_0^M y^2
 \left[\frac{(M-y)e^y}{(e^y-1)^2}+\frac1{e^y-1}\right]dy.
$$
Replacing the upper limit by infinity yields $4M/3-16\zeta(3)/\pi^2$ by geometric series. The numerical check compares these expressions at $M=45,80,130$.

## Rebuilding the note

Use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
