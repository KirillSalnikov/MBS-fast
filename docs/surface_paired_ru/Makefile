PYTHON ?= python3
PDF = MBS-fast-surface-paired-RU.pdf
.PHONY: all check
all: $(PDF)

$(PDF): guide.tex draw.py check.py $(wildcard data/*.csv)
	mkdir -p build
	MPLBACKEND=Agg $(PYTHON) draw.py
	xelatex -interaction=nonstopmode -no-shell-escape -halt-on-error -output-directory=build guide.tex
	xelatex -interaction=nonstopmode -no-shell-escape -halt-on-error -output-directory=build guide.tex
	cp build/guide.pdf $(PDF)

check:
	$(PYTHON) -m unittest -v test_check
