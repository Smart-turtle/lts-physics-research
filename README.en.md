# Physics research notes and reproducible certificates

[中文首页](README.md) · [Left to Solve physics problems](https://lefttosolve.com/physics)

These are partial results on nine questions. The notes and proofs are in Chinese. The links below lead to the assumptions, supporting calculations, and original problem statements. The programs check finite steps. The analytic arguments need independent review, and none of the nine full problems is claimed solved here.

## Which result is useful for my work?

| Research task | Result and scope |
|---|---|
| [Reduce a seven-body central-configuration search](seven-bodies/) | In a nonplanar Newtonian central configuration of seven equal masses with four bodies on a line, the other three must form an equilateral triangle centred on that line in a perpendicular plane. This leaves four axial coordinates and one radius to search. The number of solutions is still unknown. |
| [Test an equilibrium finder](mono-unstable/) | A 13-vertex solid has one strict radial maximum from a trial origin and 13 from its volume centroid over a continuous range of scales. A separate certificate rules out exactly one unstable vertex after independent changes of up to 0.001 in each original coordinate followed by any invertible affine map. It provides a regression test for centroid handling and a way to prune a whole family of shapes. |
| [Screen candidates with one stable face](monostable/) | The section argument gives at least two radial minima on each plane section through the volume centroid of a homogeneous convex polyhedron with at most 13 faces. Use it to test proposed sections and degenerating metrics. It leaves the unrestricted spatial problem open. |
| [Search for low stabilizer purity in two ququints](ququints/) | A support of size at most 15 forces purity at least 0.07841, above the target 0.0784. Additional estimates treat structured phases and perturbations near cubic-phase states. General dense states remain outside these results. |
| [Evaluate finite-block one-way BB84 schemes](bb84/) | For error rates from $`1-\sqrt{3}/2`$ to $`1/2`$, an admissible independent-error attack rules out a positive information difference for any classical preprocessing and public message on up to 38 raw bits in the specified model. The unrestricted threshold remains open. See [PR 301759](https://github.com/lefttosolve2/open-math-agents/pull/301759). |
| [Choose a perturbation or counterexample search for quantum entropy](quantum-entropy/) | The draft proves the four-party Zhang–Yeung inequality locally near direct sums of positive definite product blocks with a shared label and full-rank one-party marginals on A, C and D. The neighbourhood can be chosen independently of the dimension of B. It also treats rank changes, perfectly matched labels and limitations of three sufficient criteria. There is no global conclusion. |
| [Test square and triangular lattice cluster bounds](periodic-clusters/) | A 16-site witness prevents a translation sum of positive terms confined to four-by-four square windows from reaching a lower endpoint of −0.68. A separate 21-site witness treats triangular clusters of diameter at most four. Use both to test periodic bond counting. |
| [Decide whether to enlarge a triangular-lattice SDP](triangular-lattice/) | A 27-site quotient and an infinite-lattice moment functional separately limit two classes of lower-bound arguments. Both miss the requested width with the benchmark upper endpoint. Each witness applies to its specified class only. Its value cannot be used as a physical energy endpoint. |
| [Check if a random-cluster probability table could come from a graph](random-cluster/) | Two rational partition laws survive local four-arm splitting comparisons but violate an attachment-point bound for actual networks. Use them to identify missing realizability constraints. They do not produce negative correlation on a graph. |

The separate [cubic ice proposal](https://github.com/lefttosolve2/open-math-agents/pull/301246) gives an upper bound of 1.510215251 on the configuration constant per oxygen. It can be used to constrain residual entropy and compare counting methods. The [pinned proof and code](https://github.com/Smart-turtle/open-math-agents/tree/844e1943f417ac4603be728648aa51f93eeb09ed/evidence/physics/diamond-lattice-ice-residual-entropy/Smart-turtle-1) are kept with that proposal and are outside the nine checks below.

## Reproduce the checks

Run from the repository root with Python 3.12 or 3.13 and assertions enabled. The default command checks the hashes of the 14 data files and runs a standard-library subset spanning six topics. A directory name selects that topic's full checks.

~~~sh
python -B verify.py --data-only
python -B verify.py
python -B verify.py mono-unstable
~~~

For all nine topics, install NumPy 2 and have a C99 compiler such as GCC or Clang available. On Windows, `CC` may point to the compiler executable. The full section enumeration may take tens of minutes. The 27-site calculation uses roughly 0.6 GB of memory. The verification programs run offline. Some optional discovery scripts use SciPy.

~~~sh
python -m pip install "numpy>=2,<3"
python -B verify.py --full
~~~

For a first test, run `python -B verify.py mono-unstable`. The strict maximum count should change from 1 to 13 when the trial origin is replaced by the volume centroid in the specified range of scales. The subsequent checks cover 837 integer identities and a perturbation bound.

Prepared by Smart-turtle with OpenAI Codex (GPT-6). Please cite the specific result, its hypotheses and a pinned Git commit. Public availability does not imply LTS acceptance.
