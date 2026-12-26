# Borsuk partitions of symmetric sets in four dimensions

Siyuan Li

The [paper](main.pdf) and its [LaTeX source](main.tex) prove that a bounded
set of positive diameter in four-dimensional Euclidean space admits a
partition into at most five parts of strictly smaller diameter under any
one of three hypotheses.

* Its Euclidean symmetries act transitively on the points.
* Its closure has infinitely many Euclidean symmetries.
* Its closure is invariant under a rotation of finite order at least three
  fixing a plane pointwise.

The fractional decrease can be chosen uniformly across all three classes.
The five vertices of a regular 4-simplex show that five parts can be
necessary in the first class.

Theorem 2 gives a further restriction on any counterexample to the general
five-part bound. Its closure would have at most an absolute number of
symmetries. After centering and scaling to diameter one, its Hausdorff
distance from its image under a small rotation would be bounded below
by a positive constant times the operator norm of the change from the
identity. The proof gives no numerical values for these constants.

Whether every bounded set of positive diameter in four dimensions can be
partitioned into five smaller parts remains unresolved here. The paper
makes no claim of priority.

## Proof

Sections 2–4 color finite orbits. The product of two circles leads to a
bipartite graph drawn on a torus. A group that interchanges the two
coordinate planes can move points between two different tori. That case
uses a lattice of angular translations and an explicit coloring in the
exceptional order-five case. Appendix A proves the group classification
needed for the reduction.

Sections 5–6 construct compact covers for rotations, including a circle
acting with angular speeds in the ratio 1 to 2. Compactness ensures that
the supremum of distances in each piece decreases strictly. Section 7
passes from almost symmetries to an exact one-parameter group in a limit
and proves the uniform bounds.

## Build

The proof is self-contained and requires no computational certificates.
To rebuild the PDF with Tectonic, run the following command in this directory.

~~~sh
tectonic -X compile --untrusted main.tex
~~~

The supplied PDF was built with Tectonic 0.17.0. A fresh build can have
different metadata.

## Disclosure

Siyuan Li set the research goals and acceptance criteria.
OpenAI Codex with GPT models developed the proofs, wrote the manuscript
and conducted the internal reviews. There has been no independent human
verification.
