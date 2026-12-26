# Borsuk partitions of symmetric sets in four dimensions

Siyuan Li

This repository contains two papers about bounded sets of positive
diameter $D$ in four-dimensional Euclidean space. A symmetry is an
ambient Euclidean isometry taking a set onto itself. The symmetry group
we count is that of the closure, including isometries that fix every
point.

## Order bounds

The [second paper](order.pdf) ([source](order.tex)) proves that **more
than 32 symmetries** suffice for a partition into at most five parts of
strictly smaller diameter. If the group contains an orientation-reversing
isometry, **more than 20** suffice. The decrease as a fraction of $D$
can be chosen uniformly. No numerical value is given for that fraction.

For a counterexample, the orientation-preserving subgroup would have to
be trivial, cyclic or dihedral. Each nonidentity element of this subgroup
would act in suitable Euclidean coordinates as

$$
(z,w)\longmapsto(\zeta z,\zeta^2 w),\qquad
2\leq \operatorname{ord}(\zeta)\leq16.
$$

The coordinates may depend on the element. No sharpness claim is made
for the order bounds. The proof works with arbitrarily many orbits.
It uses the first paper and the
[small-radius theorem and its verifier](https://github.com/SatoriYoukai/borsuk-small-radius/tree/80bb9a5aa82dc943baa8f1d7394f81b0e552c947).

## The first paper

The [first paper](main.pdf) ([source](main.tex)) proves a uniform
five-part bound under any one of three hypotheses.

* The symmetries of the set act transitively on its points.
* Its closure has infinitely many symmetries.
* Its closure is invariant under a rotation of finite order at least
  three fixing a plane pointwise.

Its Theorem 2 gives a further obstruction to approximate symmetries
near the identity in terms of Hausdorff distance. It also gives an
unspecified upper bound on the number of symmetries of a
counterexample. The second paper supplies the numerical bounds above.
The first paper is self-contained and uses no numerical verification.

## Verification and builds

Run the following command in this directory with Python 3.10 or later.
The [verifier](angles.py) uses only integer arithmetic and the standard
library. It checks closed intervals of angles, including their endpoints.

~~~sh
python -IBS angles.py
~~~

Compare the output with [angles.txt](angles.txt). The first line covers
all orders at least 33. The remaining sixteen lines cover the individual
orders from 32 down to 17. In each line the five counts correspond to
the five exclusions in the paper, numbered 0 through 4. Together they
count 89,146 boxes including parents of subdivided boxes.

To rebuild both papers with Tectonic, run these commands.

~~~sh
tectonic -X compile --untrusted main.tex
tectonic -X compile --untrusted order.tex
~~~

The PDF metadata can differ between builds. [SHA256SUMS](SHA256SUMS)
lists the digests of the distributed files.

## Scope and disclosure

The general four-dimensional Borsuk problem remains unresolved here.
No priority claim is made. Siyuan Li organized the research and set the
goals and acceptance criteria. OpenAI Codex with GPT models developed
the proofs, wrote the manuscripts and verifier, and carried out the
internal reviews. There has been no independent human verification.
