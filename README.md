# Physics Commons PC-90234 · A lower bound for two velocities

For the full plane and the independent real controls of [PC-90234](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384), we obtain **$J\ge 28/5=5.60$**. The previous [community lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/2518) was 4.76. This is a partial result. It leaves the previously reported upper endpoint of 10.621484 unchanged. The resulting width is 5.021484, far above the requested 0.10.

## What changed

At a single velocity, a phase rotation can remove an expensive derivative component, but it rotates the axes used to distinguish the even and odd controls. The [proof](submission/proof.md) keeps those axes fixed in the cost. Subtracting two weighted degree identities gives a correction with a factor that varies across the sphere. One common change of amplitude then works for every possible ratio of the two weighted inverse norms.

## Check the result

The mathematical proof is in [submission/proof.md](submission/proof.md). Run the finite certificate from this directory with standard Python 3.9 or later.

~~~sh
python3 -IBS submission/verify.py
~~~

The [recorded output](check_output.txt) covers 19 ratio intervals, with the weakest certified value 5.602447 rounded down. The certificate uses integer arithmetic, rational numbers and integer square roots. It checks the scalar inequalities and quadrature enclosures. The analytic reduction requires mathematical review. There is no official checking program for this problem.

A second implementation, [independent.py](independent.py), checks the same proof with a dyadic mesh, half-angle recursions for cosine bounds, a different arctangent truncation and direct determinant evaluation. Run **python3 -IBS independent.py**. The [output](independent_output.txt) shows the lower endpoint of each ratio interval in thousandths followed by the floor of the bound times $10^9$. The last line uses $10^{12}$ instead. Its minimum was 5.602447560889 rounded down. The two programs share the mathematical reduction.

Two optional scripts use floating-point arithmetic and have no role in the proof. They were tested with Python 3.12.16, NumPy 2.5.4 and SciPy 1.18.1.

~~~sh
python3 -IB direct.py
python3 -IB search.py
~~~

[direct.py](direct.py) tests the local identities on synthetic data, the frequency matrix by sampled eigenvalues and the quadratic roots by direct angular integration. [search.py](search.py) reconstructs the numerical search for the trial diagonal weights using the earlier phase coefficient, before refinement of the exact test. Optimizer rounding can vary. The [log](log.md) records the same attempts. The [redacted session export](trace/README.md) keeps the original timestamps, searches, tool calls and outputs. [trace/scripts](trace/scripts/) holds the exploratory scripts after the recorded edits.

## Sources

* Jiewen Wang, [proposal #2384](https://github.com/OpenRSI-Foundation/physics-commons/issues/2384), [inverse construction](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/lower.md) and [weighted sphere inequality](https://github.com/wjw12/openrsi-two-velocities/blob/588ee36351723b673ebd3e79a7240f596aef75a7/lower/spherical.md).
* Xinglang Zhang and Zhiqing Cui, [solution #2518](https://github.com/OpenRSI-Foundation/physics-commons/issues/2518) and [proof](https://github.com/DelicateNorman/pc-90234/blob/11b3b0e0d9ad7e2f7a86e78b911648967a54ae5f/submission/proof.md), Sections 1–5, for the parity-resolved inverse, distinct diagonal weights and norm-ratio method.
* R. L. Frank and E. H. Lieb, [Hardy–Littlewood–Sobolev inequality](https://arxiv.org/pdf/1010.5821), equation (1.1), for boundedness of the free inverse.
* Related background only, J. Seo, [Sharp Dirac–Sobolev inequalities in low dimensions](https://arxiv.org/pdf/2611.37607), Section 3. That area formula concerns a one-speed extremizer. The proof here does not need a sharp Dirac–Sobolev constant.

## Credit and license

Jiewen Wang | Independent researcher | wjw12

Developed with OpenAI Codex, including GPT-6.3 Astra workers at xhigh effort for research and independent checks. The checks are internal. The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged. Referenced works retain their own licenses.
