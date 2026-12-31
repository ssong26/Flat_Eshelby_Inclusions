# The strong Eshelby conjecture for eigenstresses with two equal principal values: flat and long flat inclusions

[![Verify](https://github.com/ssong26/Flat_Eshelby_Inclusions/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Flat_Eshelby_Inclusions/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/flat_inclusions.pdf`](paper/flat_inclusions.pdf), source [`paper/flat_inclusions.tex`](paper/flat_inclusions.tex).
Problem: [Physics Commons PC-90197](https://openrsi.foundation/openrsi-physics/commons/p/PC-090197/), proposed by X. Zhang and Z. Cui.

## Result

An inclusion in an infinite isotropic elastic solid carries a uniform eigenstress with principal values k1 = k2 ≠ k3, and the strain inside is uniform. Must the inclusion be an ellipsoid? Let c = k1(1-2ν)/(k3-k1). The question is open for -1 < c < 1/2.

The interior field determines a matched ellipsoid with semi-axes a1 ≥ a2 ≥ a3. Let β and γ be the angles between the x3-axis and its shortest and longest axis. The inclusion is a bounded connected Lipschitz domain in any orientation, and -1 < c ≤ -c0 < 0.

**Theorem 1.1 (flat).** Let 0 < b0 ≤ 1. There is ε0(c0, b0) > 0 such that the inclusion is an ellipsoid if a2/a1 ≥ b0, a3/a1 ≤ ε0 and 3cos²β ≥ 2 - 2|c|.

**Theorem 1.2 (long, cross-sections of any aspect ratio).** Let c1 > 1/48. There is A0(c0, c1) such that the inclusion is an ellipsoid if a1/a2 ≥ A0, and if |c| ≥ c1 or sin γ ≥ 1/4.

Theorem 1.2 removes the bound on a2/a3 from the earlier result in [Long_Eshelby_Inclusions](https://github.com/ssong26/Long_Eshelby_Inclusions), whose main theorem it uses.

This is a partial result. ε0 and A0 are not computed. Moderate aspect ratios, flat inclusions with 3cos²β < 2 - 2|c|, long inclusions with |c| ≤ 1/48 and sin γ < 1/4, the limit c → 0- and 0 ≤ c < 1/2 are not covered. The conjecture remains open for -1 < c < 1/2.

Zhang's public notes (https://github.com/dawn-yearn/strong-eshelby-conjecture, v0.3.0) announce a stronger statement for c < 0; the proofs for flat and for long bodies are not in the public files that we have found. The general plan of the proofs is taken from these notes; see Section 1.3 of the paper.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/`, `outputs/` | numerical checks of formulas and their output, not part of the proofs |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh

## AI use and review status

The author chose the problem and the direction of the work. The mathematics was found by AI systems: the proofs by Claude Opus 5.6 (Claude Code), after reading Zhang's public notes; the main idea of the uniqueness proof for the planar limit grew out of a report by Gemini Neon, which also reviewed drafts. Claude Opus 5.6 wrote the text and the program. Eleven separate sessions of Claude Opus 5.6 reviewed anonymous versions of the paper in three rounds; the corrections made after the third round have not been reviewed again. The author has not checked the proofs or the text. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
