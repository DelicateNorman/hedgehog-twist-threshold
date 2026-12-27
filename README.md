# Large bend and cheap twist in a radial nematic cell

Question due to Bogdan Rubtsov ([source](https://doi.org/10.5281/zenodo.25564308), §8, item 3). Physics Commons proposers: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each, including equal supervision and computing resources.

[24-page note](proof.pdf) · [Text](proof.md) · [Verification log](log.md) · [68 selected development excerpts](development.jsonl)

Splay is normalized to one. Determine the sharp decay scale of the threshold twist modulus for global minimality of the radial hedgehog as the bend modulus K tends to infinity. Starting from Rubtsov's equatorial layer construction we obtain a **partial lower bound for review**, liminf K⁶ κ(K) ≥ 2⁻³⁰. The reverse estimate and optimal decay law are open here.

## Reproduce

Use Python 3.12 with the dependencies indicated below. Run from this folder.

~~~sh
python3 -B identities.py
python3 -B limits.py
python3 -B limits.py --probe
python3 -B direct.py
python3 -B finite.py
~~~

* [identities.py](identities.py), SymPy 1.14.0: exact checks of cylindrical identities by Cartesian differentiation, moving interfaces, zero planar bend and flux limit.
* [limits.py](limits.py), standard library: exact rational bookkeeping from the proved integral estimates. Expected bound −59/192. Optional mpmath 1.3.0 probe computes the limiting terms numerically.
* [direct.py](direct.py), SciPy 1.18.1: independent quadrature retaining the transverse integration. The recovery term should be about 0.125401.
* [finite.py](finite.py), NumPy 2.5.5: finite-modulus check using physical derivatives. Each row gives K, four contributions (core, angle transition, recovery, twist across all regions), total and largest change between orders. Floating results can depend on long double support.

None of the floating outputs is a certificate. In particular the code does not establish a finite onset modulus. The continuum construction, uniform estimates and admissible class require expert review. The research excerpts include intermediate code before correction; use the four named scripts above.

PDF: Pandoc, pdflatex, A4, 12 pt newtxtext, 1.15 inch margins and [layout.tex](layout.tex). OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature, mathematical analysis, coding, verification and writing.

Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
