MC-QBR methodology write-up: LaTeX source

Files
  MC-QBR_Methodology.tex     the full text (27 pages when compiled)
  ../figures/step_diagram.png    Figure 2, the one-time-step diagram
  ../figures/fig_*.png           Figures 1 and 3-7, the computed results

Compile (XeLaTeX, run twice so the table of contents is filled in):
  xelatex MC-QBR_Methodology.tex
  xelatex MC-QBR_Methodology.tex

Fonts used (change them in the preamble with \setmainfont, \setmathfont, \setmonofont if you lack them):
  main text   Liberation Serif   (a Times New Roman equivalent; "Times New Roman" also works)
  math        Latin Modern Math
  code        DejaVu Sans Mono

LaTeX packages needed (all in TeX Live): fontspec, unicode-math, amsmath, graphicx, longtable, booktabs,
fvextra, titlesec, fancyhdr, float, geometry, hyperref, xcolor.

The file was generated with pandoc and compiles as is. To turn it into a journal manuscript
(e.g. achemso for JCTC, revtex for JCP), copy the body between \begin{document} and \end{document}
into the journal template.
