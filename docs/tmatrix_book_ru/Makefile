OUT ?= build
PDF := Tmatrix-MBS-fast-RU
all: $(PDF).pdf practicum.html
$(PDF).pdf: book.tex $(wildcard chapters/*.tex) $(wildcard figures/*.pdf)
	mkdir -p $(OUT)
	xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=$(OUT) book.tex
	xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=$(OUT) book.tex
	cp $(OUT)/book.pdf $@
practicum.html: scripts/practicum.py scripts/practicum.template.html data/curves.json data/direct.csv data/orders.csv
	python3 scripts/practicum.py
figures:
	python3 scripts/figures.py
.PHONY: all figures
