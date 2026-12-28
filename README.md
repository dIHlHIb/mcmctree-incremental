# Incremental approximate likelihood for PAML MCMCtree

**Author of the modification and tests** — dIHlHIb, 26 December 2026. AI wrote the code, ran the experiments and drafted the documentation. No human has reviewed this work. This is an experimental source patch for review. It has no upstream endorsement.

**When is this worth trying?** If you already have an `in.BV` file, use clock 2 or 3, and can turn checkpoints off, try it from about 40 species upward. With a dozen species or fewer, expect roughly a twofold gain in the dating run. These are guides from a few tests. Preparing the Hessian takes just as long, and faster sampling does not improve convergence per round.

MCMCtree uses a quadratic approximation to score a tree when `usedata = 2`. This patch reuses the unchanged terms when one age or rate moves. The original sampling proposals and priors stay in place. Reordering the arithmetic can change rounding and eventually change decisions, even with a fixed seed. Keep an unmodified executable for replication.

## Measured scope

**About 20 to 45 times faster** in the one-block experiment on 177 plant species with an existing matrix. Our two complete dating runs were 30.52× and 32.05× faster. A second AI measured 19.6–44.1× on shorter runs and 26.9× and 35.3× with upstream's default `-O3`. The table separates the two sets of measurements. These are individual runs on a shared machine. A change of workload, machine or compiler can change the ratio substantially.

| Input | First AI, original comparison | Second AI, independent builds and inputs |
|---|---:|---:|
| 177 plants, one block, tuned flags | 30.52×, 32.05× (12,000 rounds) | 39.8×, 44.1×, 24.0×, 19.6× (2,000 rounds, median about 32×) |
| 177 plants, one block, default `-O3` | — | 26.9×, 35.3× |
| 177 plants, four blocks, clock 3 | 10.5× (500 rounds with binary logging) | 16.2× |
| 7 primates, three blocks | 1.72–1.82× | 1.9–2.0× |
| Synthetic, 7 and 12 species | — | 1.8–2.7× |
| Synthetic, 40 species | — | 3.8–10.4× |
| Synthetic, 100 species | — | 42×, 37× |
| Synthetic, 250 species | — | 190× |

These measurements preceded the stricter alarm and startup message. The second AI supplied summary figures only. Its synthetic results describe particular test cases. It rejected occasional 60–77× plant ratios as unreliable. Neither column measures time to convergence.

On an Apple M4 with Apple clang 21 and the `sum` flags below, two opposite-order 12,000-round plant comparisons took 133.23 vs 4.37 and 186.92 vs 5.83 wall seconds. They include MCMCtree startup, the real protein alignment, burn-in, sampling, output and summaries, using a deposited matrix. The seven-primate example took 2.81 vs 1.63 and 2.63 vs 1.44 seconds, plus 0.575 seconds for its shared matrix preparation. Including preparation, the primate gains were 1.53–1.59×.

Four paired binary audits covering the small example, the plant pilot, a longer plant run and a four-partition clock-3 run had 75,476,500 equal acceptance entries and byte-identical parameter and generator states. **Equality is an observation, never a guarantee.** Running log likelihoods differed in their low bits. The second AI measured a mean proposal difference of 2.4×10⁻¹² and a maximum of 2.5×10⁻⁹ over 1.58 million proposals. It estimated 2.7×10⁻⁷ expected changed decisions there, extrapolating to roughly 0.001 over ten million **rounds** for these data only. That estimate is neither a bound nor an observed frequency. One changed decision can change the rest of a chain.

Independent 110,000-round plant chains had a worst classical split R-hat of 1.24. These are performance and reproducibility checks. The plant runs do not establish convergence.

### Recheck of the distributed revision

These are new whole-process runs on the same Mac. Each used an existing matrix. We exclude elapsed speedups whenever the worker paused for other jobs.

| Data and compiler mode | Rounds | Wall seconds, stock → patch | Wall gain | CPU gain |
|---|---:|---:|---:|---:|
| 177 plants, `std` | 2,000 | 61.006 → 1.502 | 40.62× | 40.76× |
| 177 plants, `hist` | 2,000 | 62.021 → 1.536 | 40.39× | 40.43× |
| 177 plants, `sum`, patch first | 12,000 | 148.996 → 5.097 | excluded due to a pause | 22.94× |
| 177 plants, `sum`, stock first | 12,000 | 216.312 → 5.236 | excluded due to a pause | 23.87× |
| 177 plants, four blocks, clock 3, `sum` | 500 | 23.729 → 2.462 | 9.64× | 9.70× |
| 7 primates, `std` | 202,000 | 4.266 → 1.917 | 2.23× | 2.21× |
| 7 primates, `hist` | 202,000 | 3.883 → 2.205 | 1.76× | 1.76× |

The revised code reproduced the original four binary audits against the retained stock results. We rechecked the reference files and reran the changed side. This repeats the same schedules and adds no independent acceptance entries to the total above.

## Apply to an existing installation

Target [PAML 4.10.10, commit 4c7902f](https://github.com/abacus-gene/paml/tree/4c7902fe972737ef5e80bb18f159a6e6acace3d3). Use a fresh source tree. The only file changed is `src/mcmctree.c`. From this directory, with PAML in `paml/`, use

```sh
patch -d paml -p1 < incremental.patch
cc -O3 -ffp-contract=off -o mcmctree-inc paml/src/mcmctree.c paml/src/tools.c -lm
```

Run from your analysis directory with a separate output location for each run.

```sh
PAML_INCREMENTAL=1 ./mcmctree-inc mcmctree.ctl
```

Check for `Incremental Taylor likelihood enabled` at startup and the reported maximum drift at exit. Only the literal value `1` requests acceleration. An unset variable or `0` uses the original evaluation silently.

**If you request the switch on an unsupported run, MCMCtree prints `incremental mode off: <reason>` once and continues with its usual calculation.**

**Set `checkpoint = 0` explicitly.** The supplied DatingSoftBound example enables checkpointing. Saving and resuming both disable acceleration.

The cache requires `usedata = 2`, clock 2 or 3, no tip dates, no shared ages, no fossil-error model and `checkpoint = 0`. The checkpoint restriction avoids writing stale derived gene-node ages. Avoid fast-math builds that can invalidate checks for nonfinite values.

If a drift check fails, the program stops with an error. Samples already written to `mcmc.txt` are kept. Treat this as an incomplete run and investigate before using any samples. At each refresh the allowed absolute gap is 0.001 log units per locus, with a separate scaled limit of 10⁻⁶. The periodic total check also has a 0.001 limit.

The patch does not generate gradients or Hessians. Supply the same valid `in.BV`, tree, sequence file, alphabet, priors and transformation as for ordinary MCMCtree. Sequence type enters the arcsine transform, even though sequence patterns are released before sampling. Use the correct alphabet.

## Reproduce from a clean directory

These scripts require Python 3.11 or later, a POSIX host with `wait4`, `patch`, and a C compiler. The commands below start from an **unmodified** tree. Keep this separate from the manually patched installation above. They patch a copy, build stock and modified binaries separately and run sequentially. Use fresh output and build directories. No upload or telemetry is needed.

Start with `hist` (`-O3 -ffp-contract=off`) on all platforms. On Linux without Clang, run `export CC=gcc` first. For upstream's usual optimization flags use `--mode std` in a new build directory. On Apple Silicon you can use `opt` for the original small benchmark and `sum` for the original plant benchmark. On other machines keep `hist` for both, including the longer audit.

```sh
curl -fL https://codeload.github.com/abacus-gene/paml/tar.gz/4c7902fe972737ef5e80bb18f159a6e6acace3d3 -o paml.tgz
mkdir paml
tar -xzf paml.tgz -C paml --strip-components 1
nice -n 19 python3 reproduce.py build --bin hist --mode hist
nice -n 19 python3 reproduce.py test --bin hist --out checks
nice -n 19 python3 reproduce.py prep --bin hist --out prep
nice -n 19 python3 reproduce.py time --bin hist --out small
nice -n 19 python3 reproduce.py audit --bin hist --out small-log --reverse
```

The small example is PAML's [DatingSoftBound](https://github.com/abacus-gene/paml/tree/4c7902fe972737ef5e80bb18f159a6e6acace3d3/examples/DatingSoftBound), seven primates and three partitions. The prep step runs stock MCMCtree with `usedata = 3` and BASEML. BASEML chooses its own starting seed. The paired runs use the frozen numerical output `fixtures/primates.BV` by default so the input stays identical. To repeat with your own generated file, add `--bv prep/prep/out.BV` to both commands. The sampling schedule is 2,000 burn-in rounds and 20,000 regular draws ten rounds apart.

For the plants use the public [Molecular Clock Analyses deposit](https://doi.org/10.6084/m9.figshare.16847506.v1) from [Harris et al.](https://doi.org/10.1038/s41559-022-01885-x). The optional fetch command downloads five files and checks their hashes. They are not redistributed here. If you have them already, put them under `data/` and skip fetch. The verification script checks alignment names, ordered splits and branch lengths for all five Hessians. The default plant schedule is a performance pilot with 2,000 burn-in and 10,000 subsequent rounds. Our rate priors and sampling schedule are benchmark settings. They do not reproduce the paper's analysis.

```sh
python3 reproduce.py fetch
nice -n 19 python3 reproduce.py time --bin hist --case one --reverse --out plant
nice -n 19 python3 reproduce.py audit --bin hist --case one --out plant-log
nice -n 19 python3 reproduce.py audit --bin hist --case four --clock 3 --burnin 200 --nsample 30 --reverse --out four-log
nice -n 19 python3 diagnose.py plant/b
```

Compiler selection uses `CC` (default `clang`). On Apple Silicon, `opt` uses `-O3 -mcpu=native -ffp-contract=off`. The `sum` build adds `-fno-signed-zeros -fno-trapping-math -fassociative-math` to allow reordered reductions. The optional native modes select `-march=native` on x86 because x86 Clang rejects `-mcpu=native`. To use either benchmark mode, build into a separate directory with e.g. `nice -n 19 python3 reproduce.py build --mode sum --bin sum` and replace `--bin hist` with `--bin sum` in the corresponding commands. Compare only like builds. The aggressive `vec` setting is for testing stock compiler sensitivity only.

## What to check

* Each run writes the exact inputs, screen log, chain, final tree and a JSON record of timing, resource usage and hashes. Directory `a` is stock and `b` is modified, even with `--reverse`. Wall time spans executable launch through exit, including reading files, sampling, writes and final summaries. CPU time is user plus system seconds. Input staging, compilation and audit comparisons are outside those timers. RSS units are bytes on macOS and KiB on Linux.
* `audit` uses two additional builds. It compares every acceptance byte and the binary state at the end of every round, including burn-in. This covers ages, rate hyperparameters, individual branch rates and the two global generator words. It reports the running log likelihood separately. It also checks the saved text, FigTree tree and all of `out.txt` except lines beginning with `Time used:`. Use the ordinary `time` command for performance. Files are native-endian and intended for comparisons on one machine.
* `test` exercises all four transforms, both relaxed clocks, a nonunit likelihood power, both rate hyperprior choices, disabled and unsupported paths, two deliberately corrupted scores and a missing taxon. It runs each transform under both clocks and checks each fallback reason, including matrix generation, checkpoints and summary-only mode. The C fixture compares proposals against full evaluations before either commit or rejection. It also demonstrates a case in which the two floating-point methods can make opposite decisions.
* `diagnose.py` drops the additional generation-1 sample when thinning, writes per-node means, empirical quantiles and initial-positive-sequence ESS to `ages.csv` and prints classical split R-hat. Supply two or more independent run directories for between-chain checks. These screening diagnostics cannot establish convergence. Use `single --seed N` for another chain, with `--stock` to select the unmodified version.

See [the implementation note](METHOD.md) for the numerical limitations. For PAML and MCMCtree citations see [the upstream recommendations](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/README.md).

## Additional regression and sanitizer checks

Run `test` in each build you want to check. For the two 2,000-round trials use `time --case one --burnin 200 --nsample 180` with `std` or `hist`. The last line in the block below compares recorded sanitizer messages by location and type. Read the diagnostics even if both programs agree. Random seeding can trigger a diagnostic in only one preparation. Leak detection was disabled.

```sh
nice -n 19 python3 stress.py --bin hist --out sizes
nice -n 19 python3 reproduce.py build --mode san --bin san
export ASAN_OPTIONS=detect_leaks=0
export UBSAN_OPTIONS=halt_on_error=0
nice -n 19 python3 reproduce.py test --bin san --out san-checks
nice -n 19 python3 reproduce.py prep --bin san --out san-prep
nice -n 19 python3 reproduce.py time --bin san --case one --burnin 0 --nsample 100 --sampfreq 1 --out san-plant
nice -n 19 python3 sanitizers.py san-checks san-prep san-plant
```

The last plant pair needs the optional dataset. Without it, omit that run and the final `san-plant` argument. The size checks use artificial quadratic matrices and two root placements on trees with 7, 12, 40, 100 and 250 tips. We ran them under `sum`. They check the implementation, with no inference about biological dates or the second AI's timings.

ASan produced no findings in these runs. UBSan reported existing array indexing issues on both sides at `treesub.c:3109` and `3156` in the dating tests and at lines 3233, 3274 and 3308 during preparation. During preparation it also reported signed integer overflow at `tools.c:1392` in BASEML's seed initialization on both sides. The patch changes neither file. The second AI separately reported stock indexing warnings at `treesub.c:3109` and `3156`.

## Licence and attribution

PAML is by Ziheng Yang and contributors. The patch contains PAML source context and modifies MCMCtree. The small numerical fixture comes from PAML's example and BASEML. The modification, accompanying software, documentation and fixture are supplied under GNU GPL version 3, without warranty. See [LICENSE](LICENSE) and the [upstream notice](https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/src/README.txt). Keep original notices and identify changes when redistributing. This package contains source changes and tests only, with no compiled PAML executables. External datasets remain subject to their deposit terms.

## Longer audit and results file

To compare every round over a longer run, including the unsaved branch rates, allow roughly 1.2 GB of disk for these two instrumented processes and their outputs. Keep the same input files for both builds.

```sh
nice -n 19 python3 reproduce.py audit --bin hist --case one --seed 11 --burnin 10000 --nsample 10000 --reverse --out audit11
nice -n 19 python3 reproduce.py single --bin hist --case one --seed 12 --burnin 10000 --nsample 10000 --out independent12
nice -n 19 python3 diagnose.py audit11/b independent12/single
```

[Measurement records](measurements.json) include the source revision, compiler options, controls, timings and SHA-256 digests. The `release` section contains the new paired runs, checks and replays. The `original` section identifies the earlier revision and its results. In that section the `plant` and `repeat` cases use the same 12,000 rounds in opposite orders. The `small` and `small_sum` cases use 202,000 rounds. Suffixes `_a` and `_b` select stock and patch. Names with `bin`, plus `long` and `part3`, include the binary audit. `long` is seed 11. Its stock process was paused for 462.2 seconds due to other workloads. Only its CPU time is suitable for comparison. `long12` and `long_plain` are ordinary patched runs. The 100-round `pilot` and `read` cases are compiler and encoding checks. The empty alignment left by cleaning the protein data and the DNA alphabet in `read_historical` are diagnostic controls only.
