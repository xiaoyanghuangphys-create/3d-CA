# Review trail

These reports are independent agent reviews, conducted in separate contexts. Each reviewer received the research brief. Reviewers did not audit their own implementations. The numerical and evidence reviewers examined the experiment snapshot before the paper was written. The completion decision is recorded separately after review of the candidate.

| Reviewer and artifact | Finding | Action and retest |
|---|---|---|
| [Theory](theory.md), protocol a60d1e5 before production | No blocking gap. Infinite periodicity, workspace and phase assumptions matter. Minor manuscript ambiguity about conjugating gates. | Specified independent memory, two radii, phases, stacked-inverse equivalence, periodic Q and odd cycles. Reviewer rechecked the final TeX and exact tests. |
| [Numerics](numerics.md), experiment 6e73c0c | Minor mismatch between paired-data comment and code. Direct-wall constants needed a narrower title. | Corrected the comment, regenerated the panel and retained the actual data. Reviewer ran fresh generation, independent reference arithmetic, 1,260 replays, endpoint tests and revised outputs. |
| [Evidence](evidence.md), experiment 6e73c0c | Half-shift confounds an inference from distant influence. The changed ranking bundled two choices. Small random samples give wide intervals. | Included the ordinary control, exact proof, separate order and origin tests, vertex and label edits, and adaptive search. Kept null results. The reviewer replayed the added 100 probes. |
| [Novelty and significance](precedent.md), protocol and final manuscript | Gu already gives reflected recoding, windows, strip proof and layered dynamics. Quantum and classical equivalences differ. | Cited the exact preprint and reflected code. Distinguished the supplied proposals, verification, consequences and limits. Reviewer accepted the revised scope and attribution. |

## Change control

The frozen [protocol](../protocol.md) predicted the conservative two-sided halo bound. We retained that bound. The proposed alternate ordering became a moved origin with reversed final column digits. The main run used both directions of five walls at all five requested widths. The follow-up sensitivity script and extra output were added in response to review. No main trials were discarded or relabeled as independent replications. The executable checks, paper and reproduction record describe the same runs.

Experiment revision IDs identify local Git snapshots. The theory and literature rechecks refer to the manuscript by SHA-256. The public research files exclude private instructions, user paths, credentials, raw agent conversations and external papers.
