# Independent completion decision

**PASS** on 1 January 2027 for commit `68d9b7bb4be005dbbe410f7e59b0111be5ea6848`, Git tree `1ca4f62863018c3dbef3e65330a73f0f84135705`. No unmet prepublication requirements or unresolved scientific findings. I was a fresh fifth reviewer with no development or previous review role. This verdict covers the frozen research contents. Publication and remote verification follow this decision.

## Scientific checks

- I checked the original brief against the protocol, paper, code and raw results. [Gu, Theorem 1.3, Lemmas 3.1, 3.2, 4.1 and §§4–5](https://hexagonmath.org/pdf/2612.02449v1) covers the reflected partner. Here the second factor has unchanged label order. The anti-involution reverses its multipliers before the right-index swap. I checked the resulting two matrix products, interval conventions, inverse recuts, rank-one factors, marked path counts and worked example. The two neighborhoods each have radius at most two.
- The strip count requires rational trace factors uniform in the period. The valuation and basis checks enable the inverse-word argument, which forces both stabilized image dimensions to be at least four while their product is four. The split control escapes this step. The cut of the layered rule leaves exactly one unpaired constrained sheet after blocking. Opposite free translations cancel by swaps. The doubled local change of coordinates therefore proves order two under the stated stable equivalence.
- I challenged the collar reduction at height one. For the ballistic rule a free incident sheet remains alongside the low pair. For the compensated rule the free data are the incident sheet and the second intermediate register. The high outputs fix the other independent variables. Product memory contributes full factors only. The reductions cost at most two and four sites respectively. The cut swap omits precisely the bond from below the wall.
- A square of radius twice the common radius plus its one-site halo fits when `4R+2<L`. Zero exterior indices preserve every inner east and north check, and inverse legality needs only radius `R+1` of free data. Both compositions lift even with site-dependent torus tables. The single-edit chain preserves the required ball and yields reach at least `R−1` in some direction. The direct minimum is bounded between `ceil((L−2)/4)` and `floor(L/2)` for one copy. The double upper bound is two. There is no claim that the measured choices optimize over converters.
- I checked the quench and projection against the [staggered XOR convention](https://arxiv.org/abs/2110.15085), the finite-plane index using [Gross et al., Eq. 33](https://arxiv.org/pdf/0910.3675#page=28), and the discrete opposite-face endpoint against [Long and Else, Eq. 10](https://arxiv.org/pdf/2408.00825#page=6). The scope excludes general quantum gates, unrestricted aperiodic infinite walls and promises of initialized workspace. Single-step equivalence does not predict the compensated rule's repeated currents.

## Executed checks

I used a source-only `git archive` of the candidate as in [REPRODUCE.md](../REPRODUCE.md) and a separate full archive for the primary replays. I used CPython 3.12.13 with the project environment and Tectonic 0.16.9.

```sh
make full
# For the TeX step in a sandbox with the recorded bundle available locally
SOURCE_DATE_EPOCH=1798761600 tectonic -b "$BUNDLE" -o output/pdf paper/reflection.tex
make fast
shasum -a 256 -c artifacts.sha256
python -m reviews.reference --endpoints
python check_witness.py --all
```

**Environment issue, resolved.** The data and figure stages of my clean build succeeded. Default Tectonic network initialization failed in the sandbox. Running just the TeX stage with the recorded local bundle produced the same PDF. All 17 artifact hashes matched, including the table and all seven result files. I separately checked the lead's clean tree, installed package versions, input sources, successful full build log and all 17 hashes. The fast check passed in 5.16 seconds. The reference suite passed 4,194,304 internal endpoints in 29.62 seconds. All 1,260 replays passed in 69.31 seconds. I also ran the independent Python block in [theory.md](theory.md), covering all 256 quadruples.

Additional independent Python probes passed. I enumerated all 5,460 binary stream pairs on rings of lengths one through six, checked the staggered evolution and exactly two lifts per even-parity projection. I checked legality after 4,650 intermediate assignments in the halo construction on widths 4, 5, 8, 9 and 13. I reconstructed the missing low output, inverse and cut swaps for 24 combinations of four planar shapes, three strip heights and single or joint conversion. Direct sampling from the initial masks gave junction counts 253, 652, 119 and mean −0.130859375 with sample standard error 0.018395.

All five slab controls reversed. The 24, 29, 6, 1 and 1 changed sites have reaches 8, 8, 2, 0 and 8. At every tested width, both directions attain the claimed fixed-map upper bounds. The ordinary half-shift shows why long response alone is inconclusive. I counted 41 null probes. The random-trial uncertainty excludes targeted probes and the additional 75 factorial and 25 adaptive observations.

## Review trail and public contents

I checked the unchanged protocol at `a60d1e5`, the preproduction theory verdict and experiment snapshot `6e73c0c`, all four reports and [resolutions](resolutions.md). The theory and precedent rechecks identify the current TeX by SHA-256. The numerical recheck hashes match. The revised figure limits the constants to direct walls, the paired-data comment matches the implementation, and the evidence follow-up separates order, origin and edit effects. Attribution, phase assumptions and periodicity are explicit. I found no pending material request.

I inspected all 14 pages rendered by `pdftoppm`, the standalone radius plot, table, scripts, environment, README, protocol, claim links, provenance and reproduction record. I checked the 45 proposed files and reachable history with `git ls-tree -rl`, `git log`, `git diff` and `git grep`. Relative Markdown links resolve. I found no credentials, private notes, conversations or unrelated files. The approved release may add this verdict. Any scientific change requires renewed review.
