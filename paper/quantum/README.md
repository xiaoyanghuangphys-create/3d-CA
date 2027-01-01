# A quantum circuit obstruction in classical reversible dynamics

[Read the 21-page note](../../output/pdf/classical_qca.pdf) · [LaTeX source](classical_qca.tex) · [Classical companion](../../output/pdf/reflection.pdf)

This is an AI-assisted research draft. Theorem A is a proposed analytic result about the permutation lift of [Gu's automaton](https://hexagonmath.org/pdf/2612.02449v1). Independent AI reviews examined the proof. There is no formal proof or external peer review of the extension. The arithmetic certificate only checks the two-copy construction. The simulations concern specific classical walls.

## Reading guide

- Sections 1–3 state the claims, credit Gu's reflected pairing and construct the identical-copy code. The local conversion costs at most two transverse sites in each direction.
- Sections 4–8 identify the quantum cut and construct a product reference. The full tensor-product range in equation (5) is used to control the last change of coordinates.
- Sections 9–13 recover commuting tests after factorizing the strip projector. The key quantifier in (9) is a single pair of matrix families for all word lengths. The proof allows complex gates, nonperiodic gate patterns and full finite-dimensional idle registers.
- Section 14 deduces a lower bound on accumulated circuit range, with an explicit matching depth scaling on odd cubic tori. Gate diameter is held fixed for the depth statement. The bound concerns a circuit implementing one step, even if output phases are unspecified.
- Sections 15–18 derive the distinct classical wall theorem, analyze the transport and interventions and relate the measurements to commutators. Section 19 discusses state phases and the limits of the result.

## Build the PDF

The vector figures and table are checked in. From the repository root, use a standard TeX Live installation with pdfLaTeX, mathpazo, helvet, titlesec, microtype and booktabs.

```sh
cd paper/quantum
pdflatex -interaction=nonstopmode -halt-on-error classical_qca.tex
pdflatex -interaction=nonstopmode -halt-on-error classical_qca.tex
pdflatex -interaction=nonstopmode -halt-on-error classical_qca.tex
mv classical_qca.pdf ../../output/pdf/classical_qca.pdf
```

The original classical build and artifact manifest remain separate.

## Recreate the certificate and figures

From the repository root in an environment with Python 3.12, run the following commands with assertions enabled.

```sh
python -m pip install sympy==1.14.0 reportlab==4.4.10
python paper/quantum/check_pair.py
python paper/quantum/figures.py
```

The independent SymPy implementation checks exact entries of the matrices in Section 3, both products for all 256 label quadruples, the rank-one identities and the primitive-row convention used in the simulated code. The script names U and inv denote R and its inverse in the paper.

The figure script checks hashes against [the original manifest](../../artifacts.sha256) and reads the original [slab](../../results/slab.json) and [intervention](../../results/cases.jsonl) data. It checks response distances from masks, recomputes sample maxima, fractions and medians, and writes the six vector figures and [table](trials.tex). Figures 1–4 are explanatory diagrams. Figures 5–6 and the table report results. The 860 random records consist of 516 records in the table and 344 for controls. The other 400 records are excluded from random frequencies. The commutator identity is analytic.

To regenerate all seven data files and replay every trial, use the [original environment](../../REPRODUCE.md) and run the following commands sequentially from the repository root. Only run the figure script above after the original results have finished regenerating.

```sh
make data
python analyze.py
python check_witness.py --all
```

The draft uses [revision 24e9dbe](https://github.com/xiaoyanghuangphys-create/3d-CA/tree/24e9dbe19460bce891d8389d8a5952e34dcdb901). During preparation, all seven regenerated result files matched the original checksums. All 1,260 replay recipes passed. The replay here used Python 3.12.16 and gmpy2 2.3.2. PDF metadata and font versions can change build bytes.
