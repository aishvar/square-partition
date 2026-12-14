# Equal areas in regular polygons: proven minima

Divide a regular polygon into equal-area regions. What is the least possible sum of their perimeters? This folder collects every case for which the notes prove the exact minimum. It extends the [four-piece square proof](../square-partition.pdf) at the top of this repository.

The regions may be disconnected and their boundaries may curve. The polygon's sides count once. Each shared interface counts twice, once for each region it borders. The notes use De Giorgi perimeter for measurable sets.

**Status.** These are AI-assisted research drafts. Separate AI reviews checked the arguments and the finite computations. The notes have not undergone human peer review or formal verification. Corrections and counterexamples are welcome through [GitHub Issues](https://github.com/aishvar/square-partition/issues).

Most of the minimizing layouts appeared earlier as numerical candidates in [Cox and Flikkema (2010)](https://doi.org/10.37236/317), who credit some of them to M. N. Bleicher. The notes add proofs that no partition does better. No priority claim is made.

Only cases with a complete optimality proof are included here. Piece counts with only upper and lower bounds are left out.

## The minima at side length one

For side length $s$, multiply by $s$. Bold marks the [four-piece square](../square-partition.pdf).

| Polygon | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Triangle | 4.346774 | 4.732051 | 5.610226 | 6.169119 | 6.464102 | 7.099786 | 7.589955 | 7.939712 | 8.196152 |
| Square | 6 | 7.246556 | **7.951186** | 9.004226 | 9.879893 | 10.561453 | 11.195686 | 11.801920 | |
| Pentagon | 7.862091 | 9.317433 | 10.667975 | 11.676631 | 12.483994 | 13.668237 | 14.647161 | | |
| Hexagon | 9.464102 | 11.196152 | 12.928203 | 14.619020 | 15.684258 | 16.392305 | 17.883463 | | |
| Heptagon | 11.229565 | 13.365650 | 15.335106 | 17.168722 | 18.527087 | 19.758291 | 20.776840 | | |
| Octagon | 12.828427 | 15.359450 | 17.539006 | 19.775171 | 21.311210 | 22.755490 | 24.333575 | | |

The decimals are rounded. The two- through eight-piece results hold for every regular polygon, not only those listed. For example, two pieces in a polygon with an even number $m$ of sides give $m+2\cot(\pi/m)$.

## Where each result is proved

"Unique" means the note also proves that the minimizing partition is unique up to symmetries, relabeling and sets of area zero. "Not claimed" means the note proves the minimum value only.

| Pieces | Polygon | Minimum at side one | Unique? | Proof |
| --- | --- | --- | --- | --- |
| 2 | Every regular polygon | $m+2\cot(\pi/m)$ for even $m$; a circular-arc formula for odd $m$ | Not claimed | [Equal areas in polygons, §1–2](pdf/polygon-partitions.pdf) |
| 3 | Side count divisible by 3 | $m+3\cot(\pi/m)$ | Not claimed | [Equal areas in polygons, §3–4](pdf/polygon-partitions.pdf) |
| 3 | Square | $4+4/3+\pi/3+\sqrt3/2$ | Yes | [Three and five in a square](pdf/square-extensions.pdf) |
| 3 | Other polygons with 5+ sides | Elementary closed form | Not claimed | [Three in a regular polygon](pdf/regular-thirds.pdf) |
| 4 | Triangle | Critical value of four variables | Not claimed | [Four in a triangle](pdf/triangle-four.pdf) |
| 4 | Square | $4+2\sqrt2+2\sqrt{1+\pi/3-\sqrt3}$ | Yes | [Four in a square](../square-partition.pdf) |
| 4 | 5+ sides | Elementary rule | Not claimed | [Four in regular polygons](pdf/regular-fourths.pdf) |
| 5 | Square | $8+4\sqrt{(1+\pi/3-\sqrt3)/5}$ | Yes | [Three and five in a square](pdf/square-extensions.pdf) |
| 5 | Triangle and 5–8 sides | Critical values | Not claimed | [Five, up to eight sides](pdf/five-leaves.pdf) |
| 5 | 9+ sides | Smallest of at most three tree values | Not claimed | [Five, nine or more sides](pdf/regular-fifths.pdf) |
| 6 | Triangle | $3+2\sqrt3$ | Yes | [Six in a triangle](pdf/triangle-six.pdf) |
| 6 | Square | Critical value | Yes | [Six in a square](pdf/square-six.pdf) |
| 6 | Pentagon | Closed form | Yes | [Six in a pentagon](pdf/pentagon-six.pdf) |
| 6 | Hexagon | Critical value | Yes | [Six in a hexagon](pdf/hexagon-six.pdf) |
| 6 | 7+ sides | Fifteen equations, with a closed form when 5 divides $m$ | Yes | [Six, seven or more sides](pdf/regular-sixths.pdf) |
| 7 | Triangle | Critical value | Yes | [Seven in a triangle](pdf/triangle-seven.pdf) |
| 7 | Square and pentagon | Critical values | Yes | [Seven in a square and a pentagon](pdf/small-seven.pdf) |
| 7 | Hexagon | $6+6\sqrt3$ | Yes | [Seven in a hexagon](pdf/hexagon-seven.pdf) |
| 7 | 7+ sides | Equations, with $m+6\cot(\pi/m)$ when 6 divides $m$ | Yes | [Seven, seven or more sides](pdf/regular-sevenths.pdf) |
| 8 | Triangle | Critical value | Yes | [Eight in a triangle](pdf/triangle-eight.pdf) |
| 8 | Square | Five equations | Yes | [Eight in a square](pdf/square-eight.pdf) |
| 8 | 5+ sides | Equations, with a closed form when 7 divides $m$ | Yes | [Eight, five or more sides](pdf/regular-eighths.pdf) and [the pentagon and hexagon](pdf/small-eight.pdf) |
| 9 | Triangle | Critical value | Yes | [Nine in a triangle](pdf/triangle-nine.pdf) |
| 9 | Square | Critical value | Yes | [Nine in a square](pdf/square-nine.pdf) |
| 10 | Triangle | $3+3\sqrt3$ | Yes | [Ten in a triangle](pdf/triangle-ten.pdf) |

The four- and five-piece notes for polygons with five or more sides also give the unit disk as a limit. Its minima are $14.174591\ldots$ for four pieces and $15.950879\ldots$ for five.

## Supporting lemmas

The proofs above cite these companion notes.

| Note | Role |
| --- | --- |
| [A perimeter cost for disconnected pieces](pdf/small-cells.pdf) | Charges perimeter for area outside the largest component of each region |
| [A finite honeycomb inequality](pdf/regular-wall.pdf) | Honeycomb lower bound with a boundary term, used by the component estimates |
| [Sharper wall estimates](pdf/wall-gain.pdf) | Larger boundary term in the honeycomb bound, allowing disconnected pieces |
| [A corner term for the triangle](pdf/triangle-corners.pdf) | Extra lower-bound term from the triangle's corners, for eight to ten pieces |
| [Five pieces: reduction](pdf/five-reduction.pdf) and [junction localization](pdf/five-stability.pdf) | Five pieces with nine or more sides |
| [Six pieces: reduction](pdf/six-reduction.pdf) and [contact spacing](pdf/six-angles.pdf) | Six pieces with seven or more sides |
| [Seven pieces: reduction](pdf/seven-reduction.pdf) and [contact spacing](pdf/seven-angles.pdf) | Seven pieces with seven or more sides; the reduction is also used for eight to ten pieces |
| [Eight pieces: reduction](pdf/eight-reduction.pdf) and [contact spacing](pdf/eight-angles.pdf) | Eight pieces with five or more sides |

## Reproduce the checks

From the repository root, run

```sh
python3 regular-polygons/verify.py --jobs 6
```

All 64 checks passed in about 30 minutes on a ten-core Mac. `--jobs` sets how many checks run at once.

To run part of the suite, name one or more groups: `square`, `thirds`, `fourths`, `fifths`, `many`, `six`, `seven`, `eight`, `nine`, `ten` or `lemmas`. Add `--verbose` to see each checker's output.

```sh
python3 regular-polygons/verify.py nine ten --verbose
```

The checks need Python 3.10 or later and use only the standard library. The `many`, `six`, `seven`, `eight` and `nine` groups also need a C++20 compiler with signed `__int128`, such as recent Clang or GCC. Set `CXX` to choose a compiler other than `c++`. The `square` group also runs the four-piece checker in [`source/verify.py`](../source/verify.py).

The JSON files in [`checks`](checks) are certificates. The checkers verify them from their coordinates and combinatorial data, so the original searches are not needed. Passing the checks verifies particular finite statements. The geometric reductions in the notes still have to be read and assessed.

## Rebuild a note

The PDFs and vector figures are included. With [Tectonic](https://tectonic-typesetting.github.io/) installed, run

```sh
cd regular-polygons/source
tectonic triangle-ten.tex
```

Every note reads `proofstyle.tex` and its figures from the same folder.
