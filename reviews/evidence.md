# Evidence review

**Revision** `6e73c0c132cd1a47a6869cbd82e6614bd52830d2`

**Verdict** PASS for the measurements and their scope, with one figure clarification verified below.

## Method

I read the protocol, configuration, raw results and plots before consulting the analysis, summary or implementation. I used `git archive` of the revision in two stages, first `protocol.md config.json results figures`, then `ca check_witness.py analyze.py Makefile paper/trials.tex`. I ran `python check_witness.py` in the extracted tree (50 recipes passed), plus independent temporary Python checks on the saved masks and a sensitivity test using the frozen encoders. This review was independent.

I unpacked bit `i*L+j` as site `(i,j)`, took the union over tracks, and computed wrapped Chebyshev distances. For one edit I took the largest distance to any changed output. For the paired trials I checked that all inputs in the closed probe ball agreed, then measured nearest changed input only when the central output changed. I also checked the directional joint windows, both ordinary permutations, running maxima and Wilson intervals from the random subset. For transport I propagated the raw time-zero masks by opposite cyclic rotations, rebuilt both XOR substeps and checked each lane's continuity and each stored plane mean.

## What survives the controls

- All 1,260 intervention records agree with the mask calculations. In both directions on widths 4, 8, 16, 32 and 64, each rank order reached half the width, the joint map reached 2 and identity reached 0. The upper bounds from the metric and code make these **exact for these maps**. The ordinary half-shift also reached half the width. Only an independent obstruction can establish a lower bound for the optimum.
- Every group attained the maximum within two random edits. At width 64, 6/6 forward hits for the original rank wall give a nominal 95% Wilson interval of 0.610 to 1, and 5/6 inverse hits give 0.436 to 0.970. This is weak evidence about frequencies beyond the stated edit distribution. Of 100 paired probes, 41 had no central response, including 20 identity, 18 joint and 3 reordered inverse. The two positive joint probes occur at width 4, where the protected radius is only 1.
- At time 4 in the slab the changed site counts were 24, 29, 6, 1 and 1 in plotted order. Both joint outputs count, with four sites in common. The signal travels from height 3 through 0 and returns to height 3 by time 7, before touching the far wall. I checked the recorded masks and the full-state reversal assertion in the experiment. The support is measured in decoded coordinates.
- All 65,536 site-times and 61,440 continuity comparisons agreed with ordinary counterflow. The junction counts for currents `(-1,0,1)` are `(253,652,119)`. The mean of −0.130859375 is 1.62 predicted standard errors below −0.10. These lanes have distinct incoming samples over the window. Current and the Rule 150 projection provide no discrimination here.

## Attempts to falsify and resolutions

**Minor, resolved.** Panel A of the radius plot originally referred to all exact walls. The constants concern direct conversion. I requested a narrower title and verified the updated PNG with SHA-256 `af1c95623328d8639e6210d061643ff9c4a0ee22f57aa37e2c046c74a77de990`.

**Sensitivity, no contradiction.** The second ordering simultaneously moved the origin and reversed the digits. I tested the two changes separately. To repeat, for each tested width set `rng=Random(100*L)`, draw `x=random_x(rng,L,L,'zero')` then `y=random_x(rng,L,L)`. Toggle the low bit of either the label or vertex of `x` at `(L//2,L//2)` with all other values fixed. Compare `phi(x,y)` to its edited output and `encode(x,origin,reverse)` for both `(0,0)` and `(L//2,L//3)` with both reversal flags. I checked legality and both decodings. At width 64 the label edit affected 186 versus 4,096 sites depending on origin, both reaching 32. The joint response involved six sites and reached 1. For the stored width-64 maximal-edge edit, the four rank reaches were 0, 1, 32, 32 in origin-major order. Footprint, reach of an individual edit and worst-case radius answer different questions. I recommended retaining separate controls for origin, order and edit type, and distinguishing the four fixed adversarial choices from adaptive search.

## Follow-up on the added controls

**PASS.** With the frozen core above, I verified SHA-256 `ebedd1d450666052e149dc7812be3f4e8209119e10861244e4f7fd2d3696aa56` for `ca/sensitivity.py` and `ad4f502f858a41fbb8fb92b19fa8a3a3ad0f8bd9937131b51d3f3b114dc35892` for `results/sensitivity.json`. Running `python -m ca.sensitivity` in the extracted tree and comparing with `cmp` reproduced the file byte for byte.

I independently rebuilt the inputs from labels, vertices and matrix bounds, using the frozen encoders and a separate support calculation. All 75 factorial records and 25 adaptive trials agreed, including each track mask and every search position. The extra maximal-edge backgrounds use a common seed of 731902. This explains why at width 32 the initial forward reach is 0 here and 1 in the original trial with a different seed. For every width the default rank search reached half the width on trial two forward and trial three inverse. These are deliberately selected edits. They add no independent random samples or evidence of optimality across maps.
