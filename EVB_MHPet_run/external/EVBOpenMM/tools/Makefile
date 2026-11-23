TEX := buckingham_lj_fit_math.tex
PDF := $(TEX:.tex=.pdf)

.PHONY: all pdf clean

all: pdf

pdf: $(PDF)

$(PDF): $(TEX)
	@if command -v latexmk >/dev/null 2>&1; then \
		latexmk -pdf -interaction=nonstopmode -halt-on-error $(TEX); \
	else \
		echo "latexmk no trobat; faig servir pdflatex"; \
		pdflatex -interaction=nonstopmode -halt-on-error $(TEX); \
		pdflatex -interaction=nonstopmode -halt-on-error $(TEX); \
	fi

clean:
	@if command -v latexmk >/dev/null 2>&1; then \
		latexmk -C $(TEX); \
	fi
	rm -f *.aux *.fdb_latexmk *.fls *.log *.out *.toc *.synctex.gz
