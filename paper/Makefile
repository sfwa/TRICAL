LATEX  := pdflatex -interaction=nonstopmode -halt-on-error
BIBTEX := bibtex
TARGET := trical

.PHONY: all pdf arxiv clean

all: pdf

pdf: $(TARGET).pdf

$(TARGET).pdf: $(TARGET).tex references.bib
	$(LATEX) $(TARGET).tex
	$(BIBTEX) $(TARGET)
	$(LATEX) $(TARGET).tex
	$(LATEX) $(TARGET).tex

arxiv: $(TARGET).pdf
	tar -czf $(TARGET)_arxiv.tar.gz $(TARGET).tex $(TARGET).bbl references.bib

clean:
	rm -f $(TARGET).aux $(TARGET).blg $(TARGET).fdb_latexmk $(TARGET).fls \
	      $(TARGET).log $(TARGET).out $(TARGET).synctex.gz $(TARGET).toc
