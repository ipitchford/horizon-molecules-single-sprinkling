# Review summary (internal, AI-assisted)

This release has had internal AI-assisted review only. It is not peer review, independent reproduction or formal
verification.

## What was done (December 2026)

1. A five-role Claude review panel (editor, methodology, domain, perspective, devil's advocate), run as four Claude
   subagent reports; the full panel was used because the paper is long and corrects a published result.
2. An AI-assisted adversarial review of the original manuscript by Codex (model gpt-6-astra), asked for the strongest
   counterexample or gap, with no desired verdict.
3. A clean replay of the original bundle from a fresh copy, and a check of the provenance of the figure-reconstructed
   Schwarzschild data (the two archived figures of Homšak and Veroni were fetched at the stated commit; their SHA-256
   hashes match; re-extraction reproduces both point files).
4. One revision round with extensions: the correction to the published first-order constants was worked out for all
   three curvature coefficients, with an exact SymPy script that reproduces every printed constant when the omitted
   factor is dropped; new direct Poisson simulations at an expanding null sphere on a flat and a curved slice; a
   context-first restructure; and the conversion of every `assert`-based check into explicit checks that exit with
   status 1, also under `python -O`.
5. A re-review of the changes and a proof audit of the new and rewritten proofs, with fresh runs of every script.
6. A Codex (gpt-6-astra) audit of the new and rewritten material, and a targeted Codex recheck of the one major item
   it raised (below).

No reviewer, model or the lead editor found a mathematical error in a main result.

## Main objections and how they were resolved

| Objection | Resolution |
|---|---|
| The correction was first stated only for the null-expansion coefficient | Section 6 now gives all three coefficients (Table 1, exact for n = 1, 2, 3), locates the step (the coordinate replacement before eq. 4.22 of Barton et al.; their eqs. 4.16-4.17 are correct) and shows that the Schwarzschild sign change comes entirely from the K_par term |
| Weight of the Schwarzschild evidence | Table 2 gives fits under the published weights and, as a stated secondary analysis, under a standard-error reading, with Delta chi^2 at -0.0558, 0 and +0.38945; window effects, the one-number nature of the comparison and its retrospective character are stated; the text says the correction was sought because of the published sign discrepancy |
| The curvature estimator was never demonstrated | New direct simulations (Section 7): the raw contrast keeps a spread of about twice its target at every size; the smoothed contrast at p = 1/4 has a spread of about a quarter of its target |
| Separating the two curvature combinations is practically marginal | Variance constants 1330 and 2205 with correlation 0.97 reported (`first4_three.py`) |
| Hypotheses of Theorem 1 scattered; proof structure | Hypotheses (H1), (H2a-c) listed; proof split into lemmas; the check of (H1) labelled as a sketch; the Schwarzschild slab covered, the full exterior not |
| Missing or inaccurate credit | Dou-Sorkin, Marr, Dou, the Surya review, Moradi-Yazdi-Zilhão, Jubb, Gibbons-Solodukhin, Khetrapal-Surya, Florides-Synge, Sorkin and Lachièze-Rey-Schulte-Yukich added; Buck et al. described accurately; an unpublished dynamical-horizon discrepancy mentioned by Homšak and Veroni credited as such |
| Simulation tension in the planar covariance S_12 | Reported plainly (about 2.3 standard errors pooled); the run made after seeing it is labelled post hoc; the cone-overlap integral is the reference value |
| The first curved-slice simulation shell could cut the cones of deep anchors (Codex, with a concrete case) | Fixed: the program sizes the shell so that every eligible anchor's complete cone lies inside it and checks this for every scored anchor; flat-slice output unchanged; curved-slice data regenerated with new seeds and realisation counts fixed before analysis; the first curved-slice data are superseded and not shipped. A targeted Codex recheck confirmed the containment argument and every Section 7 number |
| Remaining curved-slice tension | The smoothed n = 2, 3 fits lie 1.2 to 3.5 standard errors from the corrected prediction (the published constants are excluded by at least 9); a quadratic-term fit does not remove it; reported as it stands |
| Early stopping of the flat-slice runs | Disclosed in Section 7 and README: stopped under machine load after interim fits had been inspected |
| Notation and readability | Notation clashes removed, dictionary to the notation of Barton et al. and of Homšak and Veroni, numbered results, each section opens with a purpose sentence |

## Remaining limits

Poisson sprinklings of a fixed spacetime, a spacelike slice, a regular cut and known side labels. No horizon is located in
an unlabelled causal set and no black-hole entropy is derived. The curvature estimator needs large sizes in practice. The
Schwarzschild comparison is retrospective and uses figure-reconstructed means; the new simulations test the constants in
flat spacetime only. Prospective Schwarzschild tests of the predicted H_2 and H_3 coefficients (+0.15995, +0.08822) were
not attempted.
