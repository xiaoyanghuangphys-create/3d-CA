# Reversible reflection of constrained classical streams

[Read the paper](output/pdf/reflection.pdf) · [Edit the LaTeX](paper/reflection.tex) · [Check each claim](CLAIMS.md) · [Preproduction protocol](protocol.md) · [Reproduction record](REPRODUCE.md)

**New research draft** · [A quantum circuit obstruction in classical reversible dynamics](output/pdf/classical_qca.pdf) · [Source and verification](paper/quantum/)

The new note proposes that Gu’s permutation QCA has exact order two even with arbitrary quantum gates, shifts and finite-dimensional stabilization. It connects the classical wall tests below to quantum commutators. The one-copy quantum proof is analytical and awaits external review.

Can two streams have equal capacity and opposite velocities, yet resist reversible local reflection? **Yes, for exact one-step reflection in this model.** On a periodic square of width L, every single-sheet converter has forward or inverse radius at least ⌈(L−2)/4⌉. Two identical copies can be converted jointly within radius two. The two-copy wall preserves both outputs. On the infinite plane the no-go result assumes periodic transverse rules and unrestricted product memory.

![Analytic range bounds and measured maxima for fixed maps](figures/radius.png)

The left panel bounds the best possible direct wall. The right panel shows exactly attained radii of particular maps in both directions. We did not optimize across all walls. A deliberately shifted ordinary gas reaches just as far as either single-sheet ranker. This is why a proof is essential.

## Reproduce

Use CPython 3.12.13, Make and Tectonic 0.16.9. The TeX engine may download its standard dependencies on the first run. From a clean checkout with the correct Python selected, use the following commands.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make fast
make full
```

The fast check takes about five seconds on the reference host. It verifies the algebra, product endpoints, small periodic paths, coding, deliberate defects, short bulk histories and ten saved witnesses. The full run takes about two minutes with cached TeX resources. It rebuilds all data, replays the 50 maximal witnesses, plots the figures, writes the trial table and compiles the paper. It can start with the generated files absent. Run the following optional checks **after** generation finishes.

```sh
python check_witness.py --width 64
python check_witness.py --all
python -m reviews.reference --endpoints
```

Use ordinary Python with assertions enabled. Keep runs writing to different working trees if concurrent. The computation uses exact integers and fractions, with GMP for large ranks. Only averages, uncertainties and graphics use floating point. No private source files or external datasets are required.

## From the microscopic model to the data

- [algebra.py](ca/algebra.py) constructs the quaternion multiplication tables and verifies every identity. [local.py](ca/local.py) implements both directions of the identical-sheet code. [verify.py](ca/verify.py) tests endpoints, small cycles and intentional errors.
- [globalwall.py](ca/globalwall.py) ranks periodic paths, rebases mixed radices and encodes columns without alphabet enumeration. [bulk.py](ca/bulk.py) runs all three updates, the quench and the XOR projection.
- [slab.py](ca/slab.py) follows a pulse through the wall and reverses the slab. [study.py](ca/study.py) runs the main paired trials. [sensitivity.py](ca/sensitivity.py) isolates digit order, origin, labels and vertices, and adaptively searches for remote responses.
- [config.json](config.json) fixes the primary seed, widths, trials and slab. [analyze.py](analyze.py) generates every plotted series and the trial table from [results](results). The trial table and curves preserve short responses and null probes in the underlying records.
- [check_witness.py](check_witness.py) reconstructs the input pair, replays the map and its inverse, and independently checks supports and distances. [reference.py](reviews/reference.py) adds an independent algebra and path implementation.

## Attribution and review

[Qiyuan (Alex) Gu](https://hexagonmath.org/pdf/2612.02449v1) supplied the original sheet, arithmetic parameters, strip obstruction, reflected pairing, path construction and layered rule. [Gu's accompanying code](https://github.com/fireflySentinel-experiments/wp-open-math-problem-llm-experiment/blob/b47ccdad987503d62f0cb27ad22beef27ae33c7c/reversible-cellular-automata/paper/anc/verify_revca.py) treats the reflected partner. The identical-copy proposal and experimental questions came from the research brief. The implementation and generated data here were produced for this study. No third-party source files are vendored.

The reports document independent AI-agent checks. They are not external journal peer review. See [theory](reviews/theory.md), [numerics](reviews/numerics.md), [evidence](reviews/evidence.md), [prior art](reviews/precedent.md) and [review resolutions](reviews/resolutions.md). Those reports and the original claim ledger concern the classical study. The separate quantum draft addresses arbitrary gates in the exact setting. Approximate conversion remains open.
