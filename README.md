# The least perimeter of four equal-area regions in a square

**[Read the seven-page proof (PDF)](square-partition.pdf)** · [LaTeX source](source/square-partition.tex) · [Reproduce the checks](#reproduce-the-checks) · [Other polygons and piece counts](regular-polygons/README.md)

How small can the sum of the four perimeters be when each region occupies a quarter of the unit square? The familiar two-by-two grid gives 8. This note proposes the sharp minimum

$$
4+2\sqrt{2}+2\sqrt{1+\frac{\pi}{3}-\sqrt{3}}
=7.951185769563\ldots
$$

Each shared boundary counts twice, once for each region it borders. The sides of the square count once.

![The intersection of four unit disks and the proposed minimizing partition. Two opposite corners contain scaled quarters of the intersection. A short diagonal segment separates the other two regions.](assets/construction.png)

Four circular arcs meet a short diagonal segment at two triple junctions. The arcs meet the walls at right angles. The note argues that this partition is unique up to square symmetries, relabeling and changes on sets of area zero. It allows disconnected regions and uses De Giorgi perimeter.

**Status.** Revision 3 is an AI-assisted research note. It has not undergone human peer review or formal verification. Corrections and counterexamples are welcome through [GitHub Issues](https://github.com/aishvar/square-partition/issues).

## Other polygons and piece counts

The [regular-polygons](regular-polygons/README.md) folder asks the same question for other regular polygons and numbers of pieces. Its notes prove the exact minimum for every regular polygon with two to eight pieces, for nine pieces in an equilateral triangle or a square, and for ten pieces in an equilateral triangle. It includes a table of the minima, the proofs and the finite checks they use. Those notes have the same status as this one.

## How the argument works

1. **Construct the partition.** Intersect four unit disks and scale two copies of one quadrant to fill the opposite corner regions. Reflection symmetry gives equal areas for the remaining two regions.
2. **Prove a sharp bound for the corner arrangement.** A constant vector field on each region accounts for part of the interface length. The Wulff inequality bounds the rest in terms of the areas of two opposite regions.
3. **Allow disconnected competitors.** The proof bounds the perimeter saved by merging smaller components in terms of their areas. For polygonal partitions close to the proposed minimum, this estimate and planar separation force the required corner arrangement after merging.
4. **Pass to general partitions and analyze equality.** Polygonal approximation with exact area correction extends the bound to sets of finite perimeter. Equality fixes the two curved corner regions and forces the remaining interface onto the diagonal.

The geometry appeared in earlier numerical work by [Cox and Flikkema (2010)](https://doi.org/10.37236/317). Their Table 1 uses a square of side two and counts shared interfaces once. The first page of the note relates the two conventions.

## Reproduce the checks

From the repository root, run the following commands with Python 3.10 or later. All three scripts use the standard library.

```sh
python3 source/verify.py
python3 checks/geometry_check.py
python3 checks/combinatorics_check.py
```

The first script checks the numerical inequalities with rational interval arithmetic. The [two additional experiments](checks/README.md) test polygonal approximations approaching equality and enumerate 77,000 equal-area labelings across five meshes. These finite tests can expose mistakes but cannot establish the theorem.

## Rebuild the paper

The two vector figures are included. With [Tectonic](https://tectonic-typesetting.github.io/) installed, run

```sh
cd source
tectonic square-partition.tex
```

The rebuilt PDF appears in `source/`. See the [source notes](source/README.md) for a page guide, alternative build instructions and links to the theorems used in the proof.
