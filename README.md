# Karlin’s endpoint conjecture for intermediate derivatives

This repository contains the arithmetic checks for the finite comparisons in the paper and two supplementary estimates.

**[Quantitative estimates near an endpoint (PDF)](endpoint-estimates.pdf)** · [LaTeX source](endpoint-estimates.tex)

The supplement gives a lower bound for the loss away from an endpoint in the two highest derivative orders. It also shows that near an endpoint, a small next derivative prevents the current derivative from approaching its sharp bound. References without an S prefix refer to the paper.

## Reproduce the calculations

From the repository directory, run the following commands with Python 3.9 or later.

```sh
python3 verify.py data.txt
python3 orders.py
python3 bounds.py
```

All three programs use only the Python standard library. Leave assertions enabled. Each command prints its results and exits with status zero on success. No TeX installation or network connection is needed.

[Data](data.txt) contains the numerical inputs from Section 6 and Appendix A in their original LaTeX notation, including the table headings used by the reader in `verify.py`. To check the tables directly in the article source, replace `data.txt` in the first command with the path to `karlin.tex`. The other two programs encode their bounds directly.

## What the checks cover

| Paper | Program | Expected result |
| --- | --- | --- |
| §§3–4 | [orders.py](orders.py) | Ten rows for the two highest orders, the cubic identity in two variables and its estimates, including degrees 4 and 35. |
| §5 | [verify.py](verify.py) | 495 order pairs and 112 turning-point brackets. The largest ratio occurs at (9, 6) and lies between 0.724536 and 0.724537. |
| §6.1 | [verify.py](verify.py) | Two derivative signs at degree 35 and the corresponding cosine comparisons. Eleven small-order comparisons with maximum below 0.939. The three rows of eleven determinant bounds have scaled minima 1639022, 89667 and 31. |
| §6.2 | [verify.py](verify.py) | Eleven coefficient reconstructions and the separate remainder bound for order 11. |
| §6.3 | [verify.py](verify.py) | Two polynomial inequalities on each of 105 intervals covering 60 sectors. The scaled minima are 8219616 and 2935. The rounded sum is 347392. |
| §8 | [bounds.py](bounds.py) | 72 strict interval comparisons. |

The determinant calculation rounds outwards at scale 10^125. The three reported minima are rounded down after multiplication by 10^12. The third minimum before scaling exceeds 3 × 10⁻¹¹. The sector minima use a scale of 10^6.

For the logarithms and exponentials in Section 8, `bounds.py` uses series with remainder estimates and rounds interval endpoints outwards to multiples of 2^(-160). Decimal output is for readability. The comparisons use rational arithmetic.

The paper explains how the inequalities reduce to these finite checks. In particular, the arguments for infinite ranges of orders use monotonicity before the programs test an endpoint or a limiting value.
