# Independent numerical review

**PASS** for the numerical implementation and the data through the figures and trial table. I reviewed commit `6e73c0c132cd1a47a6869cbd82e6614bd52830d2` and the follow-up files identified below. No material numerical defect remains. This review predates the manuscript.

## Reproduction

I extracted a fresh `git archive` of the commit, recorded SHA-256 digests, moved the saved results, figures and trial table aside and used the existing pinned project environment (Python 3.12.13). I ran the following from the archive root, with the last command using my additional [reference code](reference.py).

```sh
make data figures
python check_witness.py --all
python -m reviews.reference --endpoints
```

The first command took 103.45 s including font-cache initialization. All 15 files matched byte for byte, including six result files, eight PNG/PDF files and `paper/trials.tex`. The case file SHA-256 was `a432cdd2de3071eee9aa7eb6e5620a9abdb5d2d12d94d2ed81bc716eb9440456`. Replaying all 1,260 recipes took 70.19 s and validated support, distance, legality and recovery.

## Independent checks

* I rebuilt multiplication from signed basis monomials, used Walsh coefficients for the inverse basis and built the inverse swap directly. Every entry of M, C, E, U0, V, H and G matched, including all 256 label quadruples. The rank-one minors and traces passed. The extra endpoint test checked both ends of **every** intermediate interval in both products, 4,194,304 cases. All four injected production faults were caught.
* I enumerated short marked vertex walks and lesser words directly, including columns of length three, and evaluated the joint code one output at a time. Both walls matched on legal sheets and on decoded independent full symbols. Tests included degenerate sizes, anisotropy, seams and edge extremes. Forward and inverse perturbations respected the stated windows. Reading the recuts gives gap columns i−1 and i and gap rows j−2 through j. Each gap needs its east label and north vertex. In reverse, the two adjacent columns need recuts at rows j and j+1, each reading the next symbol as well.
* I checked both directions of F, T and the ballistic rule against independently encoded planes. Production passed 1,152 transitions and 192 swap checks. The stored bit masks reproduced every density and current, including 253 negative, 652 zero and 119 positive junction samples. The mean −0.130859375 is 1.62 predicted standard errors below −0.1.
* For each slab wall I tracked the cyclic string of return planes followed by independently converted incoming planes in reverse height order. It rotated correctly through both faces for an entire cycle in each direction at heights one and four. The production pulse reflects at step four and would see the other face at step 13, beyond the last observation at seven. In plotted order the reflected counts were 24, 29, 6, 1, 1 and reaches 8, 8, 2, 0, 8.
* I recomputed mask distances, running maxima, probe hits, Wilson intervals and trial cells, and inspected all four rendered plots. Both rank orders and the ordinary half-shift attain half-width in both directions. The joint code attains two and identity zero. These numbers certify the specified maps in conjunction with their upper bounds. The minimum over maps needs the separate proof.

## Findings and retest

Two low-severity presentation issues were resolved. The paired constrained preparation zeros **all** exterior edge indices, halo included. The revised study comment says so. The radius panel now explicitly specifies direct walls. I reran `python -m ca.sensitivity` (12.05 s), `make figures` and the independent reference checks with the revisions. All 16 revised outputs matched their supplied digests. The 75 factorial records and 25 sequential trials passed support checks. All five adaptive runs per direction reached half-width after two forward or three inverse probes. These targeted probes carry no sampling confidence claim.

Follow-up SHA-256 values identify the retested files.

```text
c3dcfd08455585d1a98a319f1cd666e5ac366aafb254ee3c563bd0f91ff7c830  ca/study.py
ebedd1d450666052e149dc7812be3f4e8209119e10861244e4f7fd2d3696aa56  ca/sensitivity.py
015a276c8c6a92bd223a97aae0c955988c3bfa4ce73bc4276b2c13d7a2d605c2  Makefile
5013ac1bd5d54049f0bee99f5ef5acb4f23183eb58a56127d0311a4dc90a9e1b  analyze.py
ad4f502f858a41fbb8fb92b19fa8a3a3ad0f8bd9937131b51d3f3b114dc35892  results/sensitivity.json
3c7b73365855d3410c34579505247a6ddfd70444c03aad41fa41e2a0420ab15d  figures/radius.pdf
af1c95623328d8639e6210d061643ff9c4a0ee22f57aa37e2c046c74a77de990  figures/radius.png
```
