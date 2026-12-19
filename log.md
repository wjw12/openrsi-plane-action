# Work log, 2026-12-19 UTC

18:50. Read problems PC-90234 and PC-90235, the proposal bounds and the written proofs in #2518 and #2510. Fetches of the two putative proof.tex files returned HTTP 404. The pinned submission/proof.md documents were available instead. Selected PC-90234.

A direct degree estimate for the physical two-component field could constrain the action without taking separate norms of two scalar inverses.
Failure to bound the derivative error from the mismatch of velocities would rule out the elementary constant-speed version of the test.

18:52. A direct sphere calculation on the physical field produced an extra derivative of the common scale. For unequal speeds its control by the action was unclear. Switched to the two scalar inverses. Tried moving part of each diagonal into a common weighted norm, with opposite signs and a tunable ratio across the two speeds.

18:54. Numerical exploration with python opt.py and python opt2.py (SciPy constrained minimization) found values near 4.4 at weight ratios 0.3 and 0.4. This splitting alone missed 4.76. A separate direction for the finite-dimensional action is a direction-dependent quadratic constraint on the first temporal Fourier coefficient.

18:55. Returned to PC-90234 with a way to keep the parity information through a phase change. Apply a second sphere identity with an axisymmetric weight before and after rotation. It cancels a cross term on integrating. Completing the complementary derivative square leaves a pointwise estimate for a partially corrected coefficient. Began numerical tests with python phase.py.

18:55–18:56. python phase.py gave 5.40 near the crossover, above 4.76. The first refinement (python phase2.py) used iteration and clipped a discriminant, so its apparent improvement was unreliable. Switched to explicit formulas for the endpoints in azimuth and the single-speed limits (python phase3.py).

18:57. Tested fixed and varying amplitude choices (python phase4.py, python fixed.py, python path.py). Corrected an import error in fixed.py. The ratio of norms depends on the change of amplitude, so optimizing the latter separately at each ratio is insufficient. A common prescription is safer. Integrating the angular formula instead of an endpoint chord (python angular.py) also helps, e.g. about 0.775 instead of 0.749 at one parameter triple.

18:58. Numerical fixed-gauge tests (python fixedag.py and python fixedag2.py). Corrected a root-finder scope error and constraints applied to the wrong number of parameters. A fixed gauge that weights the slow component more heavily gave approximately 5.60 at the most difficult norm ratio. Weighting the fast component more heavily gave less than 4.9. The check still needs continuous-frequency and quadrature enclosures.

18:59. Checked the related literature by topic, including Seo's plane area formula (arXiv:2611.37607) and Frank and Lieb's HLS formula (arXiv:1010.5821). Tested fixed coefficients A = 6.6, B = 11/13, E = 0.619 (python gen.py). Aim for J at least 5.58 on the full admissible space. Use one common amplitude, a frequency matrix check and a rational cover of the positive ratio axis. All endpoint comparisons and integration errors must be one-sided.

19:00–19:01. Generated trial ratio intervals with python make.py. The numerical search suggested 5.5999 at its weakest interval. Designed an exact angular estimate by separating the elementary mean of a reciprocal from a correction with nonnegative cosine coefficients. Equal angular nodes overestimate that correction, including all aliases.

19:01. The first exact run (python -IBS submission/verify.py with 1,024 latitude cells and 16 angles) passed the registered target of 5.58. The lowest certificate value rounded down to six decimals was 5.597999. Tested a better phase coefficient before freezing the final constants.

19:01. python refine.py found a small improvement near the tightest interval when clipping the trial h at 2/(a+b) and using 1.31/a. Set a second target of 5.60 with 4,096 latitude cells and 32 angles.

19:01–19:04. Exact replay at the second target passed with a weakest value of 5.602447 rounded down, on the interval [0.805, 0.835]. Drafted the proof including the inverse argument for rough data and explicit rounding directions.

19:05–19:06. Added the optional diagnostic and search reconstruction. python -IB direct.py passed the source and rotation identities and the sampled frequency test. The minimum direct angular estimate was 5.60244760. python -IB search.py reproduced all 19 trial integers. python -IBS submission/verify.py | diff -u check_output.txt - gave no differences. No official checker is provided for this problem.

19:06–19:07. An independent Codex reviewer checked the phase rotation, analytic limit and matrix inequality and supplied independent.py. Ran python3 -IBS independent.py. The second finite certificate passed with minimum 5.602447560889 rounded down. The main certificate, optional diagnostics and trial-weight search also replayed. Added an explicit distributional adjoint justification.
