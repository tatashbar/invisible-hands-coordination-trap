# Programs

Python 3 with NumPy and SciPy; `check_numbers_weibull.py` needs mpmath; `make_weibull.py` needs Matplotlib.
Run in this folder. Each program prints to the screen. The saved outputs of the runs of 5 December 2026 are in
`outputs/`.

| Command | What it does |
|---|---|
| `python check_numbers.py` | recomputes every number in the tables and text of the uniform-cost sections and of the two annexes from the displayed equations (the constants 0.8399236757 and 0.2747902257, the frontier tables, the clause frontier, the design table, the annex constants) |
| `python check_numbers_weibull.py` | recomputes the numbers of the lower-tail sections: the table of full-adoption margins, the Gaussian-Weibull frontier (which at exponent 1 must reproduce the uniform table), the clause frontier and its inverse, and the design thresholds |
| `python simulate_finite_economies.py` | simulates finite economies: the finite optimum against the limit of Theorem 1, the ratio of Theorem 2, and the sequential mechanism of Theorem 4 with the lowest balance of its account |
| `python make_weibull.py` | draws the figure `weibull.pdf` and prints two checks |

The simulations are comparisons, not proofs. The first two programs were written independently of the programs
that first produced the numbers of the paper.
