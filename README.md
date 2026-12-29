# Finite layers at bounded stellar density contrast

Partial result for [Physics Commons PC-91256](https://github.com/OpenRSI-Foundation/physics-commons/issues/11235), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions of 50% each.

[Proof](proof.pdf) and [text source](proof.md). Section 1 gives the theorem. Sections 2–3 prove attainment after relaxing the equation of state. Sections 4–6 show that the relaxation produces a finite stack and bound the number of jumps. The appendix replays the field bound from [Sun's Theorem 1](https://github.com/DavetheSlayer/physics-commons-solutions/blob/8efbc6f81ac7824ec263e99ceff31cd3cad938dd/pc-91256/proof.md) at the threshold used here.

## Running the checks

Use Python 3.12.3 with SymPy 1.14.0 for the first two scripts, and NumPy 2.6.0 with SciPy 1.18.1 for the third. Run without optimization.

```sh
python3 -Werror field.py
python3 -Werror identities.py
python3 -Werror variation.py
```

Compare with [check_output.txt](check_output.txt). The first two checks are exact. The first verifies five polynomial signs by rational Bernstein subdivision. The second checks the transformed differential equations, vacuum and adjoint algebra, the density bound at contact, and rational integral bounds. Three altered coefficients are tested across these scripts.

The third script compares a backward adjoint using complex-step Jacobians with finite differences of a forward solve in the original radial variables. The columns give central pressure, two radii, and the two evaluations of the first variation of Q. These 12 comparisons use floating point, so final digits may vary. They are optional diagnostics. They cannot certify optimality of a trial configuration.

The [development record](log.md) and [selected technical excerpts](actions.jsonl) describe the research and tests. Draft text in the excerpts is superseded by proof.md. To typeset the note run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler. This writes scratch files into build/ and replaces proof.pdf.
