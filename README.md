# Spin squeezing with limited connectivity

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

[Research note](proof.pdf) · [Source](proof.tex) · [Bounds and finite examples](bounds.png)

For one commuting Ising pulse on N = m³ spins with up to m² partners per spin, can allowing both coupling signs improve the asymptotic squared Wineland parameter? The proposed proof gives the nonnegative optimum after multiplication by m² as 3.8130396854…, and a lower bound allowing both signs of 3.7113917307….

## Reproduction

Run `sh run.sh` with Python assertions enabled. Compare with [output.txt](output.txt). Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and mpmath 1.3.0.

- [verify.py](verify.py) brackets both scalar minima using 256-bit Arb balls. It checks the twelve finite examples at powers of two from 2 to 4096 using Eq. (9).
- [graph.py](graph.py) checks the explicit graphs for 8, 64 and 512 vertices and exhausts all 65,536 sign assignments on the eight-spin example at fixed tangent magnitude 3/8.
- [direct.py](direct.py) constructs full state vectors and checks the transverse decomposition in 71 examples. A separate calculation uses numerical differentiation, binomial sums and a symmetric eigensolver to check the rounded benchmark values.
- [controls.py](controls.py) rejects 100 malformed or altered records.

Use `python3 -B figure.py` with Matplotlib 3.11.2 to recreate the plot and `latexmk -pdf proof.tex` with TeX Live and newtx to compile the note.

## Rounded-value certificate

Run `python3 -B verify.py values.json`. Each integer entry of [values.json](values.json) is a value rounded to the nearest multiple of 10^(−11), then scaled up by 10^11. Keys u0 and u1 are the optimizing arguments, C0 and C1 are the objective minima. The remaining keys give m. Their entries are m²ξ² for Eq. (9) at tan² θ = u1 / m². The computed enclosure must be strictly inside the rounding interval. The verifier assumes the analytic graph formula from the note.

The finite examples test the formulas. No finite-size value by itself settles the limiting sign question. See the [audit](audit.md) and [development notes](log.md).
