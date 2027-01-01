PYTHON ?= python
export XDG_CACHE_HOME := $(CURDIR)/.cache
export MPLCONFIGDIR := $(CURDIR)/.cache/mpl
export SOURCE_DATE_EPOCH := 1798761600
.PHONY: fast data figures paper full
fast:
	$(PYTHON) -m ca.verify
	$(PYTHON) check_witness.py --width 4
	$(PYTHON) -c 'from ca.bulk import roundtrips; print(roundtrips(832903,2))'
data:
	$(PYTHON) -m ca.verify
	$(PYTHON) -m ca.bulk
	$(PYTHON) -m ca.slab
	$(PYTHON) -m ca.study
	$(PYTHON) -m ca.sensitivity
	$(PYTHON) check_witness.py
figures:
	$(PYTHON) analyze.py
paper:
	mkdir -p output/pdf
	tectonic -o output/pdf paper/reflection.tex
full:
	$(MAKE) data
	$(MAKE) figures
	$(MAKE) paper
