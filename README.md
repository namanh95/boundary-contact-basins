# Boundary contact and weighted basin probabilities in strongly monotone semiflows

Computational supplement S1 · Nam Anh Quach

All data are generated from mathematical formulas. No observations or trajectories are required. The scripts were tested with Python 3.12 and NumPy 2.3.5. Only full_mass.py needs NumPy. Use a TeX distribution with standalone, TikZ and PGFPlots to build the vector figures.

## Reproduce from the repository root

    python figures/generate.py
    python verification/bounds.py
    python verification/profiles.py
    python verification/full_mass.py
    cd figures
    pdflatex -halt-on-error contact.tex
    pdflatex -halt-on-error profiles.tex

The generator replaces cap.dat (planar exterior density), logarithm.dat (exact trace and leading logarithm) and period.dat (three relative gaps). The PDF outputs correspond to Figures 1 and 2 respectively. Each verification script has a matching text file with the expected output. Small floating-point differences across platforms are possible.

## Interpretation

* bounds.py uses rational arithmetic for the exterior integral enclosures and auxiliary inequalities.
* profiles.py checks analytical constants and compares profile quadratures.
* full_mass.py checks derivative margins and evaluates the complete cubic shell at three levels and three relative widths. The column gap_over_p means (p-q)/p. The quotient is the unnormalized mass divided by (p-q) sqrt(p). Its last column reports absolute relative error against the leading prediction.
* The figure tables and Gaussian quadrature are numerical diagnostics. For the planar integrations the geometric approximation uses epsilon zero. Never set epsilon to zero in the singular dynamical system. The extremely small positive model constant is represented exactly in the rational checks.

OpenAI ChatGPT and Codex assisted with derivations, code, tests and plot specifications. The figures are deterministic plots rendered from formulas and tables. No AI service is needed to reproduce them.
