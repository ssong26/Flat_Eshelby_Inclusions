# Work log

All entries are of 31 December 2026.

- **Starting point.** The paper on long inclusions (Long_Eshelby_Inclusions, v1.0.0) needs a bound on the aspect ratio of the cross-section. The public notes of D. Zhang (v0.3.0) announce more; their general plan, a contradiction limit with magnification, was taken from them.
- **Flat inclusions.** A first proof by Claude Opus 5.6 was long; an anonymous review by Gemini Neon found one false step in it. It was replaced by a shorter proof based on derivatives along fields tangent to the ellipsoid.
- **Planar limit.** Gemini Neon worked on the uniqueness of the planar limit. The case 3cos²β ≥ 2 - 2|c| was settled. For larger angles limits with several stacked pieces could not be excluded; an inequality that would exclude them was found to be false in a numerical example with three pieces. This case is left open.
- **Long flat inclusions.** Several working versions by Claude Opus 5.6, with anonymous reviews by separate sessions and by Gemini Neon. Gaps were found and repaired.
- **Paper.** Written by Claude Opus 5.6. Every step was derived again. An argument in the notes that a residue vanishes had a gap (a term in the estimate near the edge was not summable); it was replaced by an argument with the signs of the two residues.
- **Anonymous review 1** (five sessions) and **2** (four sessions). No theorem was refuted. Several false intermediate statements and many gaps were corrected.
- **Anonymous review 3** (two sessions), restricted to the passages changed after review 2 and the steps that depend on them. No theorem was refuted. One statement about constants was wrong (it was not used in that form) and was corrected; further gaps were filled, the main one in the estimate of the potential of distant points in the proof of the filling proposition. These last changes were not reviewed again.
- **Numerical checks.** `checks/check_formulas.py` tests six formulas and signs used in the proofs.
