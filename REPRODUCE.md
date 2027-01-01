# Reproduction record

The original and clean builds ran on macOS arm64 with CPython 3.12.13, [pinned Python packages](requirements.txt), GNU Make and Tectonic 0.16.9. The Tectonic bundle identifier was `6ffe055852f8faf66c0acbe1a7fb27f87b869a90bad1204f3bf4d9683f597c7c`. The Makefile fixes the build epoch. A different font or platform can change PDF and PNG bytes. The exact arithmetic and raw response masks are the primary comparison.

For a fresh checkout, install the pinned environment as in the [README](README.md). Alternatively, with uv and the required interpreter available, use the following from the checkout root.

```sh
uv venv --python 3.12.13 .venv
. .venv/bin/activate
uv pip install -r requirements.txt
make fast
make full
python -m reviews.reference --endpoints
python check_witness.py --all
shasum -a 256 -c artifacts.sha256
```

To test generation without any saved outputs, use a separate empty directory and extract only inputs. The fast command uses the small stored witnesses so run it after the full command in this variant.

```sh
build=$(mktemp -d)
git archive HEAD ca reviews Makefile config.json requirements.txt .python-version analyze.py check_witness.py paper/reflection.tex artifacts.sha256 | tar -x -C "$build"
cd "$build"
uv venv --python 3.12.13 .venv
. .venv/bin/activate
uv pip install -r requirements.txt
make full
make fast
python -m reviews.reference --endpoints
shasum -a 256 -c artifacts.sha256
```

## Data dictionary

- [exact.json](results/exact.json) records the arithmetic certificate, pulse digits and negative tests. Failure recipes use Python's Random instance at the stated seed. The fault machinery is in [verify.py](ca/verify.py).
- [bulk.json](results/bulk.json) stores shape, tests, seed, initial densities, space-time means and all observed bits. Element [t][z] uses height indices 0–63 with the upper half starting at 32. Bit 8i+j in each hexadecimal mask labels lane (i,j). Current uses the lower end of a bond.
- [slab.json](results/slab.json) stores time, height, differing channel, supports on each track, reach, seed and exact reversal flags for both faces. The source modification is specified in [slab.py](ca/slab.py).
- [cases.jsonl](results/cases.jsonl) has one recipe per line. The per-trial seed regenerates both inputs with [study.py](ca/study.py). For one-site trials, anchor is the edit. For paired probes it is the output under test. Mask bit iL+j denotes (i,j) in each input or output track. Witness is a changed output with the recorded distance to the nearest change of input. For a null probe both fields are null. Free and constrained draws differ. Maps of the same kind share seeds, so cross-map observations are paired.
- [witnesses.json](results/witnesses.json) selects the first maximum single edit per map, direction and width. [summary.json](results/summary.json) gives random-trial counts, running maxima, nominal Wilson intervals and paired hit counts. Only the random subset estimates hit frequencies. Trial counts are in [config.json](config.json). Independent-trial intervals are descriptive per group and do not adjust for multiple comparisons.
- [sensitivity.json](results/sensitivity.json) stores the added origin, order and edit comparisons plus each step of the adaptive search. These data are excluded from random-trial intervals. The code keeps complete configurations in memory and saves deterministic replay recipes in place of large intermediate states.

## Recorded run, 1 January 2027

A separate directory received only source inputs and a new virtual environment installed from a local wheel cache. The package freeze matched the lock file. First generation via `make data figures` took 129 seconds including font cache creation. All seven result files, eight figure files and the generated trial table matched byte for byte. The first fast check took 5.1 seconds.

During verification an independent reader overlapped a second regeneration and failed its 1,260-line check while the file was being rewritten. The completed file had 1,260 records and matched the original. The reader passed when run sequentially. The shell wrapper around that first full build also used a reserved zsh variable after the PDF had been written. These were execution issues. The repeated clean sequence below uses sequential commands and stops on any failure.

After moving every generated directory and the table out of the clean tree, `make full` passed in 109.51 s. All 17 entries in [the artifact manifest](artifacts.sha256), including the 14-page PDF, matched byte for byte. Subsequent `make fast` passed in 5.03 s. The independent endpoint suite passed in 29.60 s with 4,194,304 internal endpoints. The numerical reviewer also replayed every primary recipe with `--all`. See [the review report](reviews/numerics.md). All pages were rendered for inspection. The TeX source was changed to use the primitive table input after a LaTeX alignment error during drafting.
