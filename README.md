# A vanishing perimeter coefficient for center-neutral Wilson loops at weak coupling

Jinbo Zhang · University of California, Irvine

[Read the paper](submission/wilson_perimeter.pdf) · [LaTeX source](submission/wilson_perimeter.tex) · [Finite checks](check_output.txt) · [Work log](log.md)

Research manuscript for review on [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), roadmap node [YM-C7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C7/). This is a partial contribution to PC-141.

## Result

The action uses one copy of each plaquette and coefficient $b$ multiplying the real trace in a faithful unitary representation. For a compact connected Lie group in $d\ge3$ dimensions and any finite-dimensional unitary Wilson representation trivial on the center, the proposed bound on the normalized rectangular loop is

$$
\mathbb E W(R,T) \ge \exp[-C k_d(b)(R+T)].
$$

Here $k_d(b)=1+\log(1/b)$ for $0<b\le1$ and $k_d(b)=b^{-1/(d+2)}$ for $b\ge1$. The constant may depend on dimension, group and both representations. The defining SO(3) action and defining loop are included. For SU(n) the adjoint loop is covered with the defining action. The defining SU(n) loop for $n\ge 2$ has a nontrivial center action and falls outside the result.

The main comparison is [R. Nissim, revision 761039e](https://raw.githubusercontent.com/rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories/761039e3179793740c887f16e8b42b4b1579ce6b/paper/main.pdf), Theorem 1.9 and Remarks 1.10 and 2.26, with $b=2\beta$. We use the endpoint strategy and the two diagonal reflections in that paper. The new estimates give a coefficient tending to zero at weak coupling. The paper also constructs an infinite-volume state without a common-limit assumption.

## Which state is covered?

| Statement | Scope |
|---|---|
| Theorem 1.1, bare rectangles in every coordinate plane | The common elongated free-box limit of Nissim's Assumption 1.6 whenever it exists. Also, at each $b>0$, a state constructed as a finite mixture of diagonal-torus limits. |
| Theorem 1.1, one plane | Any translation-invariant Gibbs state with the two diagonal reflection inequalities for that plane. |
| Theorem 2.1 and Section 2.4 | Coordinate reflection positivity in temporal gauge and nonnegative rectangular expectations in every translation-invariant Gibbs state. |
| Theorem 1.2 and Corollary 1.3 | Straight one- and two-source correlations with local covariant endpoint fields in every translation-invariant Gibbs state. The two-source rate is uniform in the separation. |

The construction does not prove uniqueness, convergence of all free boxes or a bare-loop perimeter lower bound in every Gibbs state. It gives no continuum limit or continuum mass gap.

## Where to check the mathematics

1. Check Lemma 2.2 for the pressure inequality on disjoint patches. In the two-step case the exterior of the middle patches is held fixed before tensorizing the kernel comparisons. The cylinder length goes to infinity before the cross-section.
2. Check the last bond reduction in Section 2.3. The original joint conditional denominator stays in place. The crossing factor is removed in the numerator of the shallower observable by equation (2.7) in the manuscript.
3. Figure 1 and Proposition 3.1 specify the opposite diagonal cut. Coordinate positivity is used after passing to infinite volume.
4. Proposition 5.1 uses separate spatial patches. The direction of the variation of a column can be chosen perpendicular to the other columns, which use no varied links.
5. The relative sign in the differentiated crossing kernel in Lemma 6.1 and the orientation of the two backward links in Lemma 6.2 determine the estimate on one time step.
6. Check the regularized polar map, the tensor power and the treatment of short rectangles in Sections 7 and 8.

The proof is analytic. Independent mathematical review is needed. There is no claim of proof-assistant verification.

## Reproduction

Use Python 3.9 or later, standard library only, from the root directory. The checks are deterministic and use integer or rational arithmetic.

~~~sh
(
  set -e
  python3 -I submission/kernels.py
  python3 -I submission/geometry.py
  python3 -I submission/matrices.py
) > replay.txt
diff -u check_output.txt replay.txt
~~~

- [kernels.py](submission/kernels.py) checks a rational two-point model of the middle-slice integration and the last bond reduction. A negative control removes the crossing denominator.
- [geometry.py](submission/geometry.py) enumerates sample three-dimensional diagonal tori for periods 4 through 9, both signs and all offsets. It checks the two reflected paths, placement of the columns and signed sum at each spatial link.
- [matrices.py](submission/matrices.py) checks ordered matrix products, differentiation of parallel links, projection and transport, and the crossing derivative signs using rational SO(3) matrices and realified complex SU(3) matrices.

To rebuild the paper with a TeX Live installation including pdfLaTeX, Latin Modern, the AMS packages, geometry, microtype, PGF/TikZ, booktabs and hyperref, use

~~~sh
cd submission
pdflatex -no-shell-escape -halt-on-error wilson_perimeter.tex
pdflatex -no-shell-escape -halt-on-error wilson_perimeter.tex
pdflatex -no-shell-escape -halt-on-error wilson_perimeter.tex
~~~

## Sources and disclosure

The paper gives eight references with links. Principal background includes [Nissim's strong-coupling paper](https://arxiv.org/abs/2605.16162v2), the [pinned perimeter manuscript](https://github.com/rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories/tree/761039e3179793740c887f16e8b42b4b1579ce6b), [Fröhlich, Israel, Lieb and Simon](https://math.caltech.edu/SimonPapers/93.pdf), [Biskup, Section 5.4 and p. 51](https://www.math.ucla.edu/~biskup/PDFs/papers/Biskup-Prague-notes.pdf) and [Eriksson, Theorem 2.2](https://airr.science/papers/ARR-2026-5Y6VS2AD8T924BYJ/versions/v1/).

OpenAI GPT-6 in Codex developed the argument, drafted the manuscript and wrote the checks at the contributor's direction. The [log](log.md) and [timestamped events](trace/public-events.jsonl) document selected technical steps. They are a partial record.
