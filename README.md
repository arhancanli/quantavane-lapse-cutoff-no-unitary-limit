# Cutting off the Lorentzian constraint of loop quantum gravity by the lapse: no unitary limit at vertices of valence three

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.tex`](paper/main.tex), [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
The symmetric Hamiltonian constraint of loop quantum gravity, in the form that **Thomas Thiemann** gave it in 1996 ([gr-qc/9606089](https://arxiv.org/abs/gr-qc/9606089), [gr-qc/9606090](https://arxiv.org/abs/gr-qc/9606090)), has infinitely many self-adjoint extensions at vertices with three edges and linearly independent tangents. This was shown in an [earlier preprint](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness). The spins can become infinite in finite time, and the operator does not say how they come back. Does a cut-off decide?

The cut-off studied here is the lapse. Let the lapse be one up to total spin R at the vertex and fall off like s^(-k) beyond, with one factor on each side of the constraint: C_R = ω(s/R) C ω(s/R).

## The results
- **Theorem 1.** On graphs whose vertices all have at most three edges, for k ≥ 5/8, each regulated operator has exactly one unitary group, and for R → ∞ the resolvents converge strongly along no sequence and at no non-real point. So there is no self-adjoint limit. At fixed arcs with class angle near 1.6 the same holds for k ≥ 3/8, whatever self-adjoint extension is taken for each R.
- **Corollary 2.** In every weak limit of the unitary groups norm is lost, at some positive and at some negative times. At fixed arcs it goes to infinite spin.
- **Theorem 3.** A lapse (1+s)^(-k) that is not removed again: infinitely many extensions for -1/8 < k < 3/8. For k ≥ 5/8 and valences at most three there is exactly one ([known](https://github.com/arhancanli/quantavane-lorentzian-constraint-extensions)). For 3/8 ≤ k < 5/8 the question is open.
- **Theorems 4 to 6.** What the symmetries leave: at fixed arcs with class angle near 1.6 both deficiency indices are infinite in every sector of the conserved charge and the cyclic relabelling, and there are continuum many extensions with these symmetries, an exchange of two edges and complex conjugation; and there are continuum many with all symmetries of both lists of the earlier preprint.

A solvable model shows the mechanism: the lapse slows the motion down and never turns it around, and in the limit everything has gone to infinity.

## What is not shown
- It is not shown that loop quantum gravity has no unitary dynamics. Self-adjoint extensions exist, and there are many.
- It is not shown that every cut-off fails. Other cut-offs can have a unitary limit, and the limit depends on the cut-off (Proposition 13).
- Only the operator of 1996 is treated, with the volume of Ashtekar and Lewandowski, one fixed arc for each pair of edges, triples of edges with dependent tangents left out, and the order lapse, constraint, lapse.
- Nothing follows for other forms of the constraint, for solutions of the constraint, for physical time, or for the semiclassical limit. Many regard vertices with three edges as degenerate, since their volume is zero on gauge invariant states.

## Whose ideas these are
- The operators and the question of self-adjointness: T. Thiemann.
- Limits of regulated operators that have many extensions: **F. Fischer, D. Burgarth, D. Lonigro** ([arXiv:2605.21355](https://arxiv.org/abs/2605.21355)) prove for Jacobi operators whose diagonal is multiplied by a coupling λ → 0 that every sequence has a subsequence with a self-adjoint limit, and that every extension occurs. For the lapse the outcome is the opposite one. **S. Ashhab, F. Fischer, D. Lonigro, D. Braak, D. Burgarth** ([arXiv:2508.09041](https://arxiv.org/abs/2508.09041)) show that truncations of even and odd dimension lead to different unitary evolutions.
- For the attractive potential 1/r² E. Nelson (1964) found a solution with absorption, and C. Radin (1975) related it to a sum over all self-adjoint extensions. We cite both after M. Bawin and S. A. Coon ([quant-ph/0012039](https://arxiv.org/abs/quant-ph/0012039)).

The search for earlier work was limited; Section 1.6 of the paper says what was looked at. We make no claim of priority.

## Program
The proofs are by hand. They use facts of the earlier preprint, two of which were proved there with interval arithmetic. `programs/checks.py` (Python 3.9 or newer, standard library only, a few seconds) proves nothing. It checks identities of Section 7 with exact rational quaternions and illustrates estimates, the solvable model and Jacobi matrices in floating point. It contains controls, wrong versions that it has to reject.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
