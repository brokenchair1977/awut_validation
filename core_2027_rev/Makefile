# make            build both PDFs     make numbers   recompute results and figure data     make test   run the tests
X=xelatex -interaction=nonstopmode -halt-on-error
all: core supplement
core:
	cd manuscript && $(X) AWUT_Core && bibtex AWUT_Core && $(X) AWUT_Core && $(X) AWUT_Core
supplement:
	cd manuscript && $(X) AWUT_Supplement && bibtex AWUT_Supplement && $(X) AWUT_Supplement && $(X) AWUT_Supplement
numbers:
	cd code && python3 run_all.py && python3 make_rosette.py
test:
	cd code && python3 -m pytest -q tests
registers:
	python3 registers/build.py
.PHONY: all core supplement numbers test registers
