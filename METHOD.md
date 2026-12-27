# Review notes

The [original Taylor loop](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/src/mcmctree.c#L1197-L1262) implements an existing likelihood approximation. See [dos Reis and Yang (2011)](https://doi.org/10.1093/molbev/msr045). This patch changes how that same quadratic is evaluated. [UFBD](https://github.com/wnsplim/UFBD/blob/main/UFBD/Models/ApproxBranchLengthLikelihood.cpp#L441-L482) already updates a cached Hessian product. The specific work here is wiring a sparse change list directly into MCMCtree's proposals, including the pruned gene paths, root mapping, trial handling and refresh checks. No claim of priority for the algebra or performance against other programs is intended.

[AncestralAge](https://doi.org/10.1186/s12859-017-1916-1) speeds up exact tree likelihoods through subtree site compression and reuses calculations for the prior on node ages. The [parallel-chain MCMCtree fork](https://github.com/freitas-lucas/MCMCtree) runs chains in parallel with adaptive convergence checks. Both are complementary to reducing the cost of one proposal in a single approximate-likelihood chain. We did not benchmark either project or test applying this patch to that fork.

For each locus let \(z\) be the transformed residual relative to the branch-length MLE. Let \(H\) be symmetric using the original lower triangle. Cache \(z\) and \(q=g+Hz\). For a change \(d\) supported on a set \(K\),

\[
 f(z)=g^Tz+\tfrac12 z^THz,\qquad
 f(z+d)-f(z)=\sum_{i\in K}d_i(q_i+\tfrac12 H_{ii}d_i)
 +\sum_{i,j\in K,\,j<i}H_{ij}d_i d_j.
\]

A branch rate changes one species edge. A node time changes up to three. A pruned locus can collapse several of these edges into the same coordinate or omit some entirely. Each affected unrooted coordinate is recomputed once, walking the original species paths from child to parent. The two paths flanking the gene root are summed separately before combining. The change is multiplied by the existing likelihood power. Scratch entries remain uncommitted on rejection. On acceptance store the newly evaluated residuals and increment \(q\) by \(Hd\).

With \(B\) gene branches and \(k\le3\) changed coordinates, a trial costs the touched path lengths plus \(O(k^2)\). Acceptance adds \(O(kB)\). The original full evaluation is quadratic in \(B\). Extra storage per locus is linear in species and gene nodes. Full evaluations still cost \(O(B^2)\). The age and rate priors, proposal adaptation, sampling output and summarization all remain in the runtime.

## Floating point

At initialization, on existing full checks, every 1,000 rounds and at the end, the original calculation rebuilds the cache. Per-locus error is measured as \(|s_{old}-s_{full}|/(1+|s_{full}|)\) before replacement. The guard stops if this scaled error exceeds \(10^{-6}\) or if the absolute gap exceeds 0.001 log units **at any one locus**. A relative check alone could allow a 0.48-unit gap at a score near −481,248. Opposite errors could cancel in the sum. The separate periodic and final checks on the total also stop above 0.001 absolute log units. The two fault tests isolate each locus threshold by keeping the other below its limit. Scaling all ages and inversely scaling rates in the mixing step preserves lengths algebraically but can perturb low bits. These checks limit observed drift at refresh points. They cannot certify every intervening ratio.

Full subtraction and incremental evaluation round differently. The executable fixture in `test_cache.c` constructs an unchanged contribution of \(-2^{54}\) and a change of \(-1\). Binary64 subtraction of the rounded totals returns zero. With all other log terms zero and a uniform draw of one half, the full comparison accepts and the increment rejects. This is a stress test of the likelihood calculation, independent of whether such a proposal occurs in practice. Even a sign change that leaves acceptance unchanged can alter consumption of a random draw. Do not use this switch when guaranteed trajectory reproduction is required.
