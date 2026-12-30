# GPM CLASSROOM WORKSHEET

### THE GRADIENT-PAIR METHOD: A CALCULUS-BASED CONSTRUCTION FOR SOLVING QUADRATIC AND CUBIC EQUATIONS AND MAPPING PARABOLIC SYMMETRY

**Batu J J Yagah — Diabene Senior High Technical School (Diabene SHTS), Ghana Education Service, December 2026**  
**Paper DOI:** https://doi.org/10.5281/zenodo.24976678

**Rule for all questions:** Do NOT use the quadratic formula or Cardano directly.  
Use GPM: mirror `g(x) = -f(x)`, test points `± a0`, centre `h = (g1 + g2) / 2n!`.

Here `g1 = g^(n-1)(a0)` and `g2 = g^(n-1)(-a0)`, where `g = -f`.

- `n = 2`: first derivative, divisor 4
- `n = 3`: second derivative, divisor 12
- `n = 4`: third derivative, divisor 48
- `n = 5`: fourth derivative, divisor 240

**Divisor Sequence:** `N_n = 2n! = 4, 12, 48, 240, 1440, 10080, ...` (OEIS A052849 / A333330).

**Edge case `a0 = 0`:** `g1 = g2` and `h = g1 / n! = -b/n` still works; no special case. For parity split `A(t), D(t)`, choose any `t != 0`.

---

## A. QUADRATICS — Divisor 4

For `f(x) = x^2 + bx + c`: `g1 = g'(c) = -2c - b`, `g2 = g'(-c) = 2c - b`.  
`h = (g1 + g2) / 4 = -b/2`, roots `h ± sqrt(h^2 - c)`.

1. `x^2 - 5x + 6 = 0`
2. `x^2 + 3x + 2 = 0`
3. `x^2 - 9 = 0`

## B. CUBICS — Divisor 12

For `f(x) = x^3 + bx^2 + cx + d`: `g1 = g''(d) = -6d - 2b`, `g2 = g''(-d) = 6d - 2b`.  
`h = (g1 + g2) / 12 = -b/3`. Then

`P = f'(h) = c - b^2/3`, `Q = f(h) = 2b^3/27 - bc/3 + d`.

Depressed cubic `y^3 + Py + Q = 0` (`x = y + h`); roots `x = h + d_k` by Viète.

1. `x^3 - 6x^2 + 11x - 6 = 0`
2. `x^3 - 3x + 2 = 0`
3. `x^3 - 7x^2 + 14x - 8 = 0`

## C. QUARTICS — Divisor 48

For `f(x) = x^4 + bx^3 + cx^2 + dx + e`: `g1 = g'''(e)`, `g2 = g'''(-e)`, `h = (g1 + g2) / 48 = -b/4`.  
After `x = y + h`:

`P = f''(h)/2`, `Q = f'(h)`, `R = f(h)`,

giving `y^4 + Py^2 + Qy + R = 0`. Equivalently, define

`A(t) = [f(h - t) + f(h + t)] / 2`, `D(t) = [f(h + t) - f(h - t)] / (2t)`.

Then `A(t) = t^4 + Pt^2 + R` and `D(t) = Q` for any `t != 0`. Finish by the Ferrari resolvent cubic.

1. `x^4 - 4x^3 - x^2 + 4x = 0`
2. `x^4 - 5x^2 + 4 = 0`
3. `x^4 - 10x^3 + 35x^2 - 50x + 24 = 0`

## D. QUINTICS — Divisor 240

**Abel–Ruffini warning:** general quintic has no radical formula.  
For `f(x) = x^5 + bx^4 + ... + a0`: `g1 = g^(4)(a0)`, `g2 = g^(4)(-a0)`, `h = (g1 + g2) / 240 = -b/5`.  
After `x = y + h`:

`P = f'''(h)/6`, `Q = f''(h)/2`, `R = f'(h)`, `S = f(h)`,

giving `y^5 + Py^3 + Qy^2 + Ry + S = 0`. Solve only if `S = 0` (factor `y`) or a solvable signature (`Q = 0`, `R = P^2/5`, De Moivre quintic).

1. `x^5 - 5x^3 + 4x = 0`
2. `x^5 - 5x^4 + x^3 + 21x^2 - 18x = 0`
3. `x^5 - 10x^3 + 9x = 0`

---

## TEACHER ANSWERS & CHECKS

- **A:** 1) `2, 3` | 2) `-2, -1` | 3) `-3, 3` (h: `5/2, -3/2, 0`)
- **B:** 1) `1, 2, 3` | 2) `-2, 1, 1` | 3) `1, 2, 4` (h: `2, 0, 7/3`; Q: `0, 2, -20/27`)
- **C:** 1) `1, -1, 4, 0` | 2) `1, -1, 2, -2` | 3) `1, 2, 3, 4` (h: `1, 0, 5/2`)
- **D:** 1) `0, 1, -1, 2, -2` | 2) `0, 1, 3, 3, -2` | 3) `0, 1, -1, 3, -3` (h: `0, 1, 0`)

**Key checks:**
- C1: `h = 1, P = -7, Q = -6, R = 0 => y^4 - 7y^2 - 6y = y(y - 3)(y + 1)(y + 2)`.
- D2: `h = 1, P = -9, Q = 4, R = 12, S = 0 => y(y^4 - 9y^2 + 4y + 12) = y(y - 2)(y + 3)(y - 2)(y + 1)`.
