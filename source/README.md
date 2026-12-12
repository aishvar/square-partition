# The least perimeter of four equal-area regions in a square

The proposed sharp sum of perimeters on a unit square is
`4 + 2 sqrt(2) + 2 sqrt(1 + pi/3 - sqrt(3)) = 7.951185769563001...`.
The note covers arbitrary finite-perimeter partitions and analyzes equality.
It is an unrefereed proof, with no claim of publication priority.

## Reading the proof

- Page 1 constructs the partition.
- Page 2 proves the sharp estimate for the two opposite regions.
- Pages 3 and 4 control disconnected regions and force the corner arrangement.
- Page 5 extends the lower bound to arbitrary finite-perimeter partitions.
- Page 6 identifies the equality case.
- Page 7 contains a short proof of the polygonal Wulff inequality, coordinates,
  numerical checks and references.

The proof works on a square of side two. Its single-counted internal length
equals the combined perimeter on the original unit square minus four.

## Rebuilding

Run `tectonic square-partition.tex` in this directory. A conventional TeX Live
installation also works with two passes of `pdflatex square-partition.tex`.
The two vector figures are included. Rebuilding them is optional and requires
Python 3 with ReportLab. Run `python3 figures.py` for that step.

## Checking constants

Run `python3 verify.py` with Python 3.9 or later. It uses the standard library.
The script encloses pi via Machin's identity and the alternating series for
arctangent, bounds square roots with integer square roots and verifies the
inequalities with rational endpoints. It also checks the geometric formula for
the arc and segment lengths against the simplified value. This is a check
of the constants. The geometric proof is in the manuscript.


## Revision 3

The theorem, construction and constants are unchanged. This revision
includes the clarifications prompted by both reviews of the original draft.

- Pages 2–4 define all contacts using the edges of a triangulation and
  show why every corner retains a single label through merging.
- Page 5 proves the outer boundary contribution directly. It also explains
  the double counting of interior interfaces, polygonal approximation and
  the exact area transfers, including the case of zero surplus.
- Page 6 gives both bounds on the anisotropic perimeter of the reflected
  limit and derives the final one-dimensional profile using Fubini.
- Page 7 treats the empty set separately and gives explicit control at
  the endpoints of the edge strips in the Brunn–Minkowski argument.

For direct checks of the main outside results, see [Theorem 2.1](https://arxiv.org/pdf/2105.14530#page=4)
and [Corollary 2.5](https://arxiv.org/pdf/2105.14530#page=9) of Braides,
Conti and Garroni. The definition of a polyhedral set is on page 3 of that
manuscript. The [Wulff bound](https://people.math.ethz.ch/~afigalli/papers-pdf/A-mass-transportation-approach-to-quantitative-isoperimetric-inequalities.pdf#page=16)
and its [equality case](https://people.math.ethz.ch/~afigalli/papers-pdf/A-mass-transportation-approach-to-quantitative-isoperimetric-inequalities.pdf#page=31)
are Theorems 2.3 and A.1 of Figalli, Maggi and Pratelli.
