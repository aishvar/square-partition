<h1 align="center">Least-perimeter equal-area partitions</h1>

<p align="center"><b>Proofs of the shortest way to cut a regular polygon into equal areas</b></p>

Cut a regular polygon into $n$ pieces of equal area. How small can the total perimeter of the pieces be? Each piece's whole boundary counts, so an internal edge counts twice and the polygon's own sides count once. The pieces may have curved edges and may even be disconnected.

This repository proves the exact answer for every case in the table below: any regular polygon with two to eight pieces, nine pieces in a triangle or a square, and ten pieces in a triangle. It started with [four pieces in a square](#where-it-started-four-pieces-in-a-square).

> [!NOTE]
> These proofs are AI-assisted research drafts. Separate AI reviews and the computer checks included here have tested them, but they have not had human peer review or formal verification. Corrections and counterexamples are welcome as [issues](https://github.com/aishvar/square-partition/issues).

## Results

Each picture shows an optimal partition. The number below it is the minimum total perimeter for side length 1. For side length $s$, multiply by $s$. Click a picture to open its proof.

<table>
<tr><th>Pieces</th><th>Triangle</th><th>Square</th><th>Pentagon</th><th>Hexagon</th><th>Heptagon</th><th>Octagon</th></tr>
<tr><th>2</th><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/3-2.svg" width="96" alt="Optimal partition of an equilateral triangle into 2 equal areas"></a><br><sub>4.346774</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/4-2.svg" width="96" alt="Optimal partition of a square into 2 equal areas"></a><br><sub>6.000000</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/5-2.svg" width="96" alt="Optimal partition of a regular pentagon into 2 equal areas"></a><br><sub>7.862091</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/6-2.svg" width="96" alt="Optimal partition of a regular hexagon into 2 equal areas"></a><br><sub>9.464102</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/7-2.svg" width="96" alt="Optimal partition of a regular heptagon into 2 equal areas"></a><br><sub>11.229565</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/8-2.svg" width="96" alt="Optimal partition of a regular octagon into 2 equal areas"></a><br><sub>12.828427</sub></td></tr>
<tr><th>3</th><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/3-3.svg" width="96" alt="Optimal partition of an equilateral triangle into 3 equal areas"></a><br><sub>4.732051</sub></td><td align="center"><a href="regular-polygons/pdf/square-extensions.pdf"><img src="assets/gallery/4-3.svg" width="96" alt="Optimal partition of a square into 3 equal areas"></a><br><sub>7.246556</sub></td><td align="center"><a href="regular-polygons/pdf/regular-thirds.pdf"><img src="assets/gallery/5-3.svg" width="96" alt="Optimal partition of a regular pentagon into 3 equal areas"></a><br><sub>9.317433</sub></td><td align="center"><a href="regular-polygons/pdf/polygon-partitions.pdf"><img src="assets/gallery/6-3.svg" width="96" alt="Optimal partition of a regular hexagon into 3 equal areas"></a><br><sub>11.196152</sub></td><td align="center"><a href="regular-polygons/pdf/regular-thirds.pdf"><img src="assets/gallery/7-3.svg" width="96" alt="Optimal partition of a regular heptagon into 3 equal areas"></a><br><sub>13.365650</sub></td><td align="center"><a href="regular-polygons/pdf/regular-thirds.pdf"><img src="assets/gallery/8-3.svg" width="96" alt="Optimal partition of a regular octagon into 3 equal areas"></a><br><sub>15.359450</sub></td></tr>
<tr><th>4</th><td align="center"><a href="regular-polygons/pdf/triangle-four.pdf"><img src="assets/gallery/3-4.svg" width="96" alt="Optimal partition of an equilateral triangle into 4 equal areas"></a><br><sub>5.610226</sub></td><td align="center"><a href="square-partition.pdf"><img src="assets/gallery/4-4.svg" width="96" alt="Optimal partition of a square into 4 equal areas"></a><br><sub><b>7.951186</b></sub></td><td align="center"><a href="regular-polygons/pdf/regular-fourths.pdf"><img src="assets/gallery/5-4.svg" width="96" alt="Optimal partition of a regular pentagon into 4 equal areas"></a><br><sub>10.667975</sub></td><td align="center"><a href="regular-polygons/pdf/regular-fourths.pdf"><img src="assets/gallery/6-4.svg" width="96" alt="Optimal partition of a regular hexagon into 4 equal areas"></a><br><sub>12.928203</sub></td><td align="center"><a href="regular-polygons/pdf/regular-fourths.pdf"><img src="assets/gallery/7-4.svg" width="96" alt="Optimal partition of a regular heptagon into 4 equal areas"></a><br><sub>15.335106</sub></td><td align="center"><a href="regular-polygons/pdf/regular-fourths.pdf"><img src="assets/gallery/8-4.svg" width="96" alt="Optimal partition of a regular octagon into 4 equal areas"></a><br><sub>17.539006</sub></td></tr>
<tr><th>5</th><td align="center"><a href="regular-polygons/pdf/five-leaves.pdf"><img src="assets/gallery/3-5.svg" width="96" alt="Optimal partition of an equilateral triangle into 5 equal areas"></a><br><sub>6.169119</sub></td><td align="center"><a href="regular-polygons/pdf/square-extensions.pdf"><img src="assets/gallery/4-5.svg" width="96" alt="Optimal partition of a square into 5 equal areas"></a><br><sub>9.004226</sub></td><td align="center"><a href="regular-polygons/pdf/five-leaves.pdf"><img src="assets/gallery/5-5.svg" width="96" alt="Optimal partition of a regular pentagon into 5 equal areas"></a><br><sub>11.676631</sub></td><td align="center"><a href="regular-polygons/pdf/five-leaves.pdf"><img src="assets/gallery/6-5.svg" width="96" alt="Optimal partition of a regular hexagon into 5 equal areas"></a><br><sub>14.619020</sub></td><td align="center"><a href="regular-polygons/pdf/five-leaves.pdf"><img src="assets/gallery/7-5.svg" width="96" alt="Optimal partition of a regular heptagon into 5 equal areas"></a><br><sub>17.168722</sub></td><td align="center"><a href="regular-polygons/pdf/five-leaves.pdf"><img src="assets/gallery/8-5.svg" width="96" alt="Optimal partition of a regular octagon into 5 equal areas"></a><br><sub>19.775171</sub></td></tr>
<tr><th>6</th><td align="center"><a href="regular-polygons/pdf/triangle-six.pdf"><img src="assets/gallery/3-6.svg" width="96" alt="Optimal partition of an equilateral triangle into 6 equal areas"></a><br><sub>6.464102</sub></td><td align="center"><a href="regular-polygons/pdf/square-six.pdf"><img src="assets/gallery/4-6.svg" width="96" alt="Optimal partition of a square into 6 equal areas"></a><br><sub>9.879893</sub></td><td align="center"><a href="regular-polygons/pdf/pentagon-six.pdf"><img src="assets/gallery/5-6.svg" width="96" alt="Optimal partition of a regular pentagon into 6 equal areas"></a><br><sub>12.483994</sub></td><td align="center"><a href="regular-polygons/pdf/hexagon-six.pdf"><img src="assets/gallery/6-6.svg" width="96" alt="Optimal partition of a regular hexagon into 6 equal areas"></a><br><sub>15.684258</sub></td><td align="center"><a href="regular-polygons/pdf/regular-sixths.pdf"><img src="assets/gallery/7-6.svg" width="96" alt="Optimal partition of a regular heptagon into 6 equal areas"></a><br><sub>18.527087</sub></td><td align="center"><a href="regular-polygons/pdf/regular-sixths.pdf"><img src="assets/gallery/8-6.svg" width="96" alt="Optimal partition of a regular octagon into 6 equal areas"></a><br><sub>21.311210</sub></td></tr>
<tr><th>7</th><td align="center"><a href="regular-polygons/pdf/triangle-seven.pdf"><img src="assets/gallery/3-7.svg" width="96" alt="Optimal partition of an equilateral triangle into 7 equal areas"></a><br><sub>7.099786</sub></td><td align="center"><a href="regular-polygons/pdf/small-seven.pdf"><img src="assets/gallery/4-7.svg" width="96" alt="Optimal partition of a square into 7 equal areas"></a><br><sub>10.561453</sub></td><td align="center"><a href="regular-polygons/pdf/small-seven.pdf"><img src="assets/gallery/5-7.svg" width="96" alt="Optimal partition of a regular pentagon into 7 equal areas"></a><br><sub>13.668237</sub></td><td align="center"><a href="regular-polygons/pdf/hexagon-seven.pdf"><img src="assets/gallery/6-7.svg" width="96" alt="Optimal partition of a regular hexagon into 7 equal areas"></a><br><sub>16.392305</sub></td><td align="center"><a href="regular-polygons/pdf/regular-sevenths.pdf"><img src="assets/gallery/7-7.svg" width="96" alt="Optimal partition of a regular heptagon into 7 equal areas"></a><br><sub>19.758291</sub></td><td align="center"><a href="regular-polygons/pdf/regular-sevenths.pdf"><img src="assets/gallery/8-7.svg" width="96" alt="Optimal partition of a regular octagon into 7 equal areas"></a><br><sub>22.755490</sub></td></tr>
<tr><th>8</th><td align="center"><a href="regular-polygons/pdf/triangle-eight.pdf"><img src="assets/gallery/3-8.svg" width="96" alt="Optimal partition of an equilateral triangle into 8 equal areas"></a><br><sub>7.589955</sub></td><td align="center"><a href="regular-polygons/pdf/square-eight.pdf"><img src="assets/gallery/4-8.svg" width="96" alt="Optimal partition of a square into 8 equal areas"></a><br><sub>11.195686</sub></td><td align="center"><a href="regular-polygons/pdf/small-eight.pdf"><img src="assets/gallery/5-8.svg" width="96" alt="Optimal partition of a regular pentagon into 8 equal areas"></a><br><sub>14.647161</sub></td><td align="center"><a href="regular-polygons/pdf/small-eight.pdf"><img src="assets/gallery/6-8.svg" width="96" alt="Optimal partition of a regular hexagon into 8 equal areas"></a><br><sub>17.883463</sub></td><td align="center"><a href="regular-polygons/pdf/regular-eighths.pdf"><img src="assets/gallery/7-8.svg" width="96" alt="Optimal partition of a regular heptagon into 8 equal areas"></a><br><sub>20.776840</sub></td><td align="center"><a href="regular-polygons/pdf/regular-eighths.pdf"><img src="assets/gallery/8-8.svg" width="96" alt="Optimal partition of a regular octagon into 8 equal areas"></a><br><sub>24.333575</sub></td></tr>
<tr><th>9</th><td align="center"><a href="regular-polygons/pdf/triangle-nine.pdf"><img src="assets/gallery/3-9.svg" width="96" alt="Optimal partition of an equilateral triangle into 9 equal areas"></a><br><sub>7.939712</sub></td><td align="center"><a href="regular-polygons/pdf/square-nine.pdf"><img src="assets/gallery/4-9.svg" width="96" alt="Optimal partition of a square into 9 equal areas"></a><br><sub>11.801920</sub></td><td></td><td></td><td></td><td></td></tr>
<tr><th>10</th><td align="center"><a href="regular-polygons/pdf/triangle-ten.pdf"><img src="assets/gallery/3-10.svg" width="96" alt="Optimal partition of an equilateral triangle into 10 equal areas"></a><br><sub>8.196152</sub></td><td></td><td></td><td></td><td></td><td></td></tr>
</table>

For six to ten pieces, and for three to five pieces in a square, the proofs also show that the pictured partition is the only optimal one, up to symmetry and relabeling.

### Every regular polygon

The results for two to eight pieces hold for every number of sides $m$, not just the six polygons pictured. With side length 1:

| Pieces | Minimum total perimeter |
| :---: | --- |
| 2 | $m+2\cot(\pi/m)$ when $m$ is even, and a circular-arc formula when $m$ is odd |
| 3 | $m+3\cot(\pi/m)$ when 3 divides $m$, and an elementary formula otherwise |
| 7 | $m+6\cot(\pi/m)$ when 6 divides $m$ |
| 4 to 8 | A short formula or a small system of equations for each $m$ |

Letting the number of sides grow gives the unit disk. Its minima are $14.174591\ldots$ for four pieces and $15.950879\ldots$ for five. See [where each result is proved](regular-polygons/README.md#where-each-result-is-proved) for the formulas and the supporting notes.

## Where it started: four pieces in a square

The familiar two-by-two grid has total perimeter 8. The optimum is

$$
4+2\sqrt{2}+2\sqrt{1+\frac{\pi}{3}-\sqrt{3}}=7.951185769563\ldots
$$

![The intersection of four unit disks and the minimizing partition. Two opposite corners contain scaled quarters of the intersection. A short diagonal segment separates the other two regions.](assets/construction.png)

Circular arcs cut off two opposite corners, and a short diagonal segment divides the rest. Read the [seven-page proof](square-partition.pdf) or a [summary of the argument](source/README.md#how-the-argument-works).

## Check the proofs

```sh
python3 source/verify.py                      # four pieces in a square, a few seconds
python3 regular-polygons/verify.py --jobs 6   # all other results, about 30 minutes
```

The checks need Python 3.10 or later. Some groups also need a C++20 compiler. They confirm specific finite statements, and the notes supply the geometric arguments. See the [regular-polygons guide](regular-polygons/README.md#reproduce-the-checks) for check groups and options. Two [extra experiments](checks/README.md) test the four-piece proof.

## What's here

| Path | Contents |
| --- | --- |
| [`square-partition.pdf`](square-partition.pdf) | The four-piece square proof |
| [`regular-polygons/`](regular-polygons/README.md) | All other proofs, their LaTeX sources and the 64 computer checks |
| [`source/`](source/README.md) | LaTeX source and constant checker for the four-piece proof |
| [`checks/`](checks/README.md) | Extra experiments on the four-piece proof |
| [`assets/`](assets) | The pictures on this page |

## Background

Most of these optimal layouts were first found by computer search in [Cox and Flikkema (2010)](https://doi.org/10.37236/317), who credit some of them to earlier conjectures of Tomonaga and Bleicher. These notes add proofs that no partition does better. No priority claim is made.
