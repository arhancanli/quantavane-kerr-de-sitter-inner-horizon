# The quantum stress tensor at the inner horizon of Kerr-de Sitter black holes

**Arhan Canli** (Quantavane). Preprint, version 1.0.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are not formalized in a proof assistant.

For a free scalar field on a rotating black hole with positive cosmological constant Λ, C. Klein, M. Soltani, M. Casals and S. Hollands ([arXiv:2402.14171](https://arxiv.org/abs/2402.14171)) found a sum over modes, K(θ), for the coefficient of the leading singularity V⁻² of the stress tensor at the inner horizon V = 0, and evaluated it numerically. The paper proves that the terms decay exponentially and that the sum converges if there are no modes with real frequency, that it is positive close to the limit in which the inner and the event horizon merge, and that on the axis it converges and is non-zero for almost all parameters. Given theorems of a preprint of P. Hintz, which is not yet published, it also proves that the sum converges at every angle for field masses 0 ≤ μ² ≤ √2Λ, and that K(θ)/κ₋² is the coefficient of V⁻² for 0 < μ² ≤ √2Λ (V = -exp(-κ₋v), κ₋ the surface gravity of the inner horizon).

## Results
Kerr-de Sitter holes with 0 < r₋ < r₊ < r_c and rotation a > 0; field mass μ; minimal stress tensor. "Given [H]" means: given theorems of the preprint P. Hintz, [arXiv:2608.25868](https://arxiv.org/abs/2608.25868) (Theorems 1.1, 1.2: no real or growing modes; Theorem 1.4, with O. Petersen and A. Vasy: exponential decay).

| | Statement | Hypotheses | Given [H]? |
|---|---|---|---|
| Theorem 1 | an exact identity for each term of the sum, superradiant frequencies included | no real mode at this frequency | no |
| Theorem 2 | an elementary lower bound for each term | μ² ≥ 0, no real mode at this frequency | no |
| Theorem 3 | (i) exponential decay for large l + \|ω\|; (ii) convergence of the sum; (iii) for all holes and 0 ≤ μ² ≤ √2Λ | (ii) no real modes | only (iii) |
| Theorem 4 | K(θ) > 0 at every angle for all holes close enough to the limit r₋ → r₊ | μ² ≥ 0 bounded, r_c tends to a limit > r₊; K = +∞ is possible if there is a real mode | no |
| Theorem 5 | K = 0 at all angles, or K(θ) ≠ 0 at all but finitely many | 0 ≤ μ² ≤ √2Λ | yes |
| Theorem 6 | (a) on the axis K ≠ 0 for almost all (M, a, Λ, μ²); (b) then also at all but finitely many angles | (a) μ² ≥ 0; (b) μ² ≤ √2Λ | only (b) |
| Theorem 7 | the Unruh state exists and is Hadamard up to the inner horizon, for every subextremal hole | 0 < μ² ≤ √2Λ | yes |
| Theorem 8 | ⟨T_VV⟩ = (K(θ) + o(1))/(κ₋V)² in the Unruh state and in every state that is Hadamard up to the inner horizon | 0 < μ² ≤ √2Λ | yes |

If the theorems of [H] were wrong, the statements marked "yes" would be open; the others would stay. √2Λ is the range of the cited theorems, not of the proof.

## What it does not say
- Nothing for one fixed relation between the parameters, such as μ = 0 or μ² = 2Λ/3, away from the limit of Theorem 4; no description of the set where K = 0; no size of the region in Theorem 4; no sign away from it.
- For μ = 0 the theorems are about the number K, and nothing is said about a state.
- For curvature coupling ξ ≠ 0 there is only a computation, marked as such. Λ = 0 is not treated here. For a massless field on the axis of Kerr see the [later paper](https://github.com/arhancanli/quantavane-kerr-inner-horizon): there the sum over modes converges, is negative near both ends of the spin range and has only finitely many zeros.
- The background is fixed. We make no statement on back-reaction or on cosmic censorship.

## An entry in a list of open problems
The public list [open_quantum_problems](https://github.com/jpbruneton/open_quantum_problems) of J.-P. Bruneton, entry G3, part (a), asks for a proof that ⟨T_VV⟩ ~ C V⁻² in every Hadamard state on subextremal Kerr-de Sitter with a coefficient that does not depend on the state, that C ≠ 0 for generic parameters, and for the zero set of C. Theorems 6 and 8 answer the first two questions for ξ = 0 and 0 < μ² ≤ √2Λ, given [H], if "generic" means "outside a closed null set of (M, a, Λ, μ²), on the axis and at all but finitely many angles" and the states are those that are Hadamard up to the inner horizon. The list leaves both words open. Not answered: the zero set, μ = 0, larger masses, other ξ.

## Credits
- C. Klein ([2206.05073](https://arxiv.org/abs/2206.05073), [2510.17623](https://arxiv.org/abs/2510.17623)): the Unruh state on Kerr-de Sitter, and its Hadamard property for Λ below an explicit bound, assuming mode stability.
- C. Klein, M. Soltani, M. Casals, S. Hollands ([2402.14171](https://arxiv.org/abs/2402.14171)): the question for rotating holes, the formula for K, the first numbers.
- P. Hintz, C. Klein ([2310.19655](https://arxiv.org/abs/2310.19655)): the coefficient does not depend on the state if there is a positive spectral gap. S. Hollands, R. M. Wald, J. Zahn ([1912.06047](https://arxiv.org/abs/1912.06047)): the spherical case and the method.
- N. Zilberman, M. Casals, A. Ori, A. C. Ottewill ([2203.08502](https://arxiv.org/abs/2203.08502)) and T. McMaken ([2405.13221](https://arxiv.org/abs/2405.13221)): the fluxes at the inner horizon of Kerr.
- C. Gérard ([1806.07645](https://arxiv.org/abs/1806.07645)): the thermal state used for comparison.
- P. Hintz ([2608.25868](https://arxiv.org/abs/2608.25868)); O. Petersen, A. Vasy ([2112.01355](https://arxiv.org/abs/2112.01355)): mode stability and decay.

We found no earlier proof. Section 13 of the paper lists the places that were searched and those that were not. If you know earlier work, please open an issue and it will be credited.

## What a reader should check
Section 4: facts (F2), (F4), Lemma 3 and the curves; Section 5: the claim for large l; Section 7: Lemma 4, the estimate for complex μ², and the corner; Section 8: Lemma 5 and the use of the proofs in 2206.05073; Section 9: the claim in the proof of Lemma 8; Section 10: the order of the constants; Section 11: Lemma 11 and the compact slab.

## Programs
Python 3.12, `pip install numpy scipy python-flint==0.9.0`. **One computation is part of a proof:** the exact fraction in `test_constants.py` (Section 7 of the paper). Everything else is floating point without error bounds, and no theorem uses it. Every test contains wrong variants of the computation that it must detect, and ends with `RESULT PASS` or `RESULT FAIL`.

| Program | What it does |
|---|---|
| `double.py`, `multi.py` | radial solutions and coefficients in double precision and with 240 bits or more; no common code |
| `core.py` | the forms H_U and H_C between the inner and the event horizon, with a reflecting wall in the comparison space |
| `sums.py`, `report.py` | sums over modes; bookkeeping |
| `test_identity.py` | Theorems 1 and 2 at 375 points, 82 of them superradiant |
| `test_angular.py` | angular eigenvalues against a power series, SciPy and a printed value |
| `test_constants.py` | the exact fraction; the slope at the corner; gaps of eigenvalues |
| `test_limit.py` | K on the axis near the limit r₋ → r₊; the printed value for Kerr of 2203.08502 |
| `test_rate.py a L l ...` | the decay with l for m = l |
| `offaxis.py L lmax nodes d ...` | K at three angles near the limit |
| `test_small.py`, `test_pairs.py`, `test_sum.py` | the limit μ → 0, the majorant at pairs r ≠ r′, and the sum for r → r₋ |

`run_and_check.sh` runs a program and requires the expected line. The workflow `Checks` runs everything and fails if a check fails.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
