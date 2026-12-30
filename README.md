# Gradient-Pair Method (GPM)

**THE GRADIENT-PAIR METHOD: A CALCULUS-BASED CONSTRUCTION FOR SOLVING QUADRATIC AND CUBIC EQUATIONS AND MAPPING PARABOLIC SYMMETRY**  
**Batu J J Yagah** — Diabene Senior High Technical School (Diabene SHTS), Ghana Education Service, December 2026  
**Zenodo DOI:** https://doi.org/10.5281/zenodo.24976678

## Contents

- `gpm.py` — reference Python implementation for quadratics, cubics, quartics, and depressed quintics/sextics.
- `gpm_worksheet.md` — classroom worksheet and teacher answer key.

## Divisor Sequence

The centre formula of the Gradient-Pair Method is

`h = (g1 + g2) / (2n!)`

with `g1 = g^(n-1)(a0)`, `g2 = g^(n-1)(-a0)`, `g = -f`.

The divisors are

`N_n = 2n! = 4, 12, 48, 240, 1440, 10080, ...`

listed in OEIS as A052849 and A333330.

## Scope

- `gpm_quadratic` — divisor 4, exact roots.
- `gpm_cubic` — divisor 12, exact roots including `P = 0` boundary and complex roots.
- `gpm_quartic` — divisor 48, Ferrari resolvent cubic, biquadratic branch.
- `gpm_quintic`, `gpm_sextic` — GPM centre and depressed coefficients, followed by numerical root extraction (`numpy.roots`), since general degree >= 5 is not solvable in radicals (Abel–Ruffini).
- Solvable signatures such as `S = 0` and the De Moivre quintic `Q = 0, R = P^2/5` are described in the paper (Section 15.11).

## Requirements

- Python 3
- `numpy`

## Run

```bash
pip install numpy
python3 gpm.py
