# A directional capillary cascade

[21-page proof](proof.pdf) · [Text](proof.md) · [Profile certificate](profile.json) · [Recorded run](verified.out) · [Research log](log.md)

A scale-invariant capillary-wave spectrum can pick a traveling direction. The question is whether an exact solution carrying energy to small scales can pick an axis while treating both directions along that axis equally. Our positive example lacks that symmetry. Adding its opposite does not work.

![Common radial scale for the directional solution and its nonstationary half-turn average](profiles.png)

The note gives a computer-assisted existence proof, small-contrast exclusions, and an obstruction to constructing a new nonconstant solution by equal-weight cyclic averaging. We use the continuum collision operator. None of these results gives time stability or proves convergence of a numerical simulation to an angular profile.

## Recompute

In this directory, with Python 3.12, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1 (versions used here), run:

```
python3 -B check.py
python3 -B linear.py
python3 -B fold.py
python3 -B reject.py
```

Use standard Python without optimization flags. No saved matrices, catalog data, or web access are required. The first command takes a few minutes on one CPU here. Progress numbers count quadrature nodes. A failed interval bound is inconclusive; it must not be treated as a pass.

- **check.py** accepts an optional path to a JSON list of exactly 60 integers. They are the positive-frequency complex Fourier coefficients multiplied by 2^85, with negative indices copied and constant one. No additional factor of two is used until writing a cosine series. The checker is for this particular branch, not a general-purpose criterion. It recomputes all columns for the existence theorem and even-mode bounds; see Sections 6–17.
- **linear.py** checks odd multipliers from 3 through 1599 by a separate direct cosine formula. The remaining frequencies use analytic estimates, including the tail above 1600. This check is needed for the exclusion without half-turn symmetry and for Section 19.
- **fold.py** tests the cyclic averages in Section 19 with a smaller integration budget sufficient for the polynomial residual. **reject.py** tests the format, coefficient requirements and a necessary residual bound; expect 16 rejections and the original to pass this partial screen.
- **geometry.py**, **gauss.py**, **matrix.py**, **variation.py** implement the triangle, Cauchy error estimate, interval matrix and infinite-frequency remainder constants. SciPy supplies a candidate finite matrix factor. Its outer products are checked by balls independently of the numerical algorithm.
- **seed.py** is optional: numerical search and Newton improvement. The low-end vertex approximation there is for initialization only. **plot.py** uses Matplotlib for the illustration.

The certificate is not a formalization of the analytic proof. In particular integration errors, translations, the two endpoint subtractions, the join between the finite and infinite blocks, the fixed point and the physical flux interpretation require the accompanying arguments. The note keeps margins for endpoint and variation terms from both omitted oscillatory tails.

To build the PDF with Pandoc, TeX Live and the packages in [layout.tex](layout.tex):

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, including guidance and computing resources. Tools included OpenAI Codex (gpt-6.3-astra xhigh); see [log](log.md).
