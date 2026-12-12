# Additional checks on the square partition argument

These two small experiments supplement the mathematical reviews. The main
proof and its exact arithmetic checks are unchanged. These experiments use
floating point arithmetic and finite sets of examples. They can reveal
mistakes but cannot prove the theorem or its uniqueness statement.

## Run locally

Both scripts use only the Python standard library. Run them with Python 3.10
or newer, with assertions enabled.

```sh
python3 combinatorics_check.py
python3 geometry_check.py
```

## What the first test covers

The square has side length two. Each mesh divides it into 12 faces of the
same area. The five meshes are a four-by-three rectangular grid and four
triangulations of a three-by-two grid. In the latter, corner rectangles
have their diagonals chosen to leave each corner in just one triangle.
The two noncorner diagonals have four possible combinations.

The script enumerates every partition of 12 faces into four sets of three,
identifying permutations of the labels. This gives 15,400 labelings per
mesh and 77,000 cases counted across the five meshes. The meshes may have
symmetries, so some partitions are geometrically equivalent.

For every choice in a tie for largest piece or longest shared boundary, it
checks connectivity and the claimed saving in perimeter. Where the retained
areas are all at least 0.49, it also checks the consequences of a separating
region, cyclic boundary order, opposite-wall contact, or the two possible
diagonal contacts, as applicable. It does not assume each coarse grid can
get close to the claimed optimum.

## What the second test covers

Approximate each circular arc by a sequence of chords, rescale the corner
polygons to area one and connect the two junctions by a straight line.
The test calculates all four areas with the shoelace formula. It checks
the signed flux, the weighted perimeter obtained from the support function
of the four-disk intersection, and the total length from the edge coordinates.
It compares the excess perimeter of each model with the sum of its two
Wulff deficits. This family probes the behavior near equality.

The result files show a run with Python 3.13.5. Minor differences in the
final decimal places are normal on different machines.
