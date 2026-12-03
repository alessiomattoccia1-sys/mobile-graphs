# Build the manuscript

The single LaTeX source contains the bibliography and vector figures. With a complete TeX Live installation, use:

    latexmk -pdf -interaction=nonstopmode -halt-on-error Mobile_Graphs_v1.4.tex

The verified build used Tectonic 0.15.0 with its TeX bundle already cached:

    tectonic --only-cached --untrusted Mobile_Graphs_v1.4.tex

The baseline for the editorial transfer was the v1.3 PDF and the independently recovered v1.2 LaTeX. The v1.4 LaTeX is the new editable source. The build uses no external inputs other than the TeX engine and package bundle. [Article license](../LICENSE.md)
