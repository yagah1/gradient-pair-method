import math
import cmath
import numpy as np


def divisor_sequence(n_max=10):
    """Return N_n = 2 n! for n = 2, ..., n_max."""
    return [2 * math.factorial(n) for n in range(2, n_max + 1)]


def real_cuberoot(x):
    """Real cube root for real x."""
    if x >= 0:
        return x ** (1.0 / 3.0)
    return -((-x) ** (1.0 / 3.0))


def clean(z, tol=1e-8):
    """Round near-zero imaginary parts for clean display."""
    return round(z.real, 8) if abs(z.imag) < tol else z


def gpm_quadratic(b, c):
    """
    Solve x^2 + b x + c = 0 by the Gradient-Pair Method.

    f(x) = x^2 + b x + c, g = -f.
    Test points are +/- c.
    g1 = g'(c), g2 = g'(-c), h = (g1 + g2)/4.
    Roots = h +/- sqrt(h^2 - c).
    """
    g1 = -2 * c - b
    g2 = 2 * c - b
    h = (g1 + g2) / 4.0
    disc = h * h - c

    if abs(getattr(disc, "imag", 0.0)) < 1e-12 and disc.real >= 0:
        d = math.sqrt(disc.real)
        return h, (h - d, h + d)
    else:
        d = cmath.sqrt(disc)
        return h, (h - d, h + d)


def gpm_cubic(b, c, d):
    """
    Solve x^3 + b x^2 + c x + d = 0 by the Gradient-Pair Method.

    Cubic convention: f(x) = x^3 + b x^2 + c x + d.
    Divisor 12 uses the second-derivative pair at +/- d:
        g1 = g''(d), g2 = g''(-d), h = (g1 + g2)/12.
    Then:
        P = f'(h) = c - b^2/3,
        Q = f(h) = 2 b^3/27 - b c/3 + d.
    """
    g1 = -6 * d - 2 * b
    g2 = 6 * d - 2 * b
    h = (g1 + g2) / 12.0

    P = c - b * b / 3.0
    Q = 2 * b ** 3 / 27.0 - b * c / 3.0 + d

    # Boundary case P = 0: y^3 + Q = 0
    if abs(P) < 1e-12:
        if abs(Q) < 1e-12:
            return h, P, Q, (h, h, h)
        r = real_cuberoot(-Q)
        omega = cmath.exp(2j * math.pi / 3.0)
        roots = [h + r * (omega ** k) for k in range(3)]
        return h, P, Q, tuple(roots)

    disc = (Q / 2.0) ** 2 + (P / 3.0) ** 3

    # Three real roots (or repeated) when P < 0 and disc <= 0
    if P < 0 and disc <= 1e-12:
        arg = (3.0 * Q / (2.0 * P)) * math.sqrt(-3.0 / P)
        arg = max(-1.0, min(1.0, arg))
        theta = math.acos(arg)
        amp = 2.0 * math.sqrt(-P / 3.0)
        roots = [
            h + amp * math.cos(theta / 3.0 - 2.0 * math.pi * k / 3.0)
            for k in range(3)
        ]
        return h, P, Q, tuple(roots)

    # One real root and two complex roots (disc > 0)
    sqrt_disc = math.sqrt(max(disc, 0.0))
    u3 = -Q / 2.0 + sqrt_disc
    v3 = -Q / 2.0 - sqrt_disc
    u = real_cuberoot(u3)
    v = real_cuberoot(v3)

    omega = complex(-0.5, math.sqrt(3.0) / 2.0)
    omega2 = omega.conjugate()

    y0 = u + v
    y1 = u * omega + v * omega2
    y2 = u * omega2 + v * omega

    return h, P, Q, (h + y0, h + y1, h + y2)


def gpm_quartic(b, c, d, e):
    """
    Solve x^4 + b x^3 + c x^2 + d x + e = 0 by the Gradient-Pair Method.

    Divisor 48 uses the third-derivative pair at +/- e:
        g1 = g'''(e), g2 = g'''(-e), h = (g1 + g2)/48 = -b/4.
    After x = y + h:
        P = f''(h)/2, Q = f'(h), R = f(h),
        y^4 + P y^2 + Q y + R = 0.
    Finish by the Ferrari resolvent cubic.
    """
    g1 = -24 * e - 6 * b
    g2 = 24 * e - 6 * b
    h = (g1 + g2) / 48.0

    R = h**4 + b * h**3 + c * h**2 + d * h + e
    Q = 4 * h**3 + 3 * b * h**2 + 2 * c * h + d
    P = 6 * h * h + 3 * b * h + c

    # Biquadratic case Q = 0
    if abs(Q) < 1e-12:
        _, (r1, r2) = gpm_quadratic(P, R)
        roots_y = []
        for r in (r1, r2):
            s = cmath.sqrt(r)
            roots_y.extend([s, -s])
        return h, P, Q, R, tuple(h + y for y in roots_y)

    # Ferrari resolvent: z^3 + 2P z^2 + (P^2 - 4R) z - Q^2 = 0
    _, _, _, res_roots = gpm_cubic(2 * P, P * P - 4 * R, -Q * Q)

    z = None
    for r in res_roots:
        if abs(getattr(r, "imag", 0.0)) < 1e-8 and r.real > 0:
            z = r.real
            break
    if z is None:
        z = res_roots[0].real if hasattr(res_roots[0], "real") else res_roots[0]

    a = math.sqrt(z)
    m_plus_n = P + z
    m_minus_n = -Q / a
    m = (m_plus_n + m_minus_n) / 2.0
    n = (m_plus_n - m_minus_n) / 2.0

    _, roots1 = gpm_quadratic(a, m)
    _, roots2 = gpm_quadratic(-a, n)
    roots = tuple(h + y for y in (roots1 + roots2))
    return h, P, Q, R, roots


def _shift_to_centre(coeffs, h):
    """
    Given monic polynomial coeffs = [1, b, c, ..., a0] of degree n,
    return the coefficients of the depressed polynomial in y = x - h.
    """
    p = np.poly1d([complex(a) for a in coeffs])
    shifted = p(np.poly1d([1.0, h]))
    c = []
    for val in shifted.c:
        if abs(val.imag) < 1e-12:
            c.append(val.real)
        else:
            c.append(val)
    return c


def gpm_centre(coeffs):
    """
    Compute the centre h = -b/n for a monic polynomial
    coeffs = [1, b, c, ..., a0].
    """
    n = len(coeffs) - 1
    b = coeffs[1]
    return -b / n


def gpm_quintic(b, c, d, e, f):
    """
    Solve x^5 + b x^4 + c x^3 + d x^2 + e x + f = 0
    by the Gradient-Pair Method.

    1. Centre h = -b/5 via divisor 240.
    2. Depress to y^5 + P y^3 + Q y^2 + R y + S = 0.
    3. Extract roots numerically with np.roots.

    Note: GPM supplies the centre h and depressed coefficients P, Q, R, S.
    The roots are then obtained numerically with np.roots, since the general
    quintic is not solvable in radicals (Abel-Ruffini).
    """
    coeffs = [1.0, b, c, d, e, f]
    h = gpm_centre(coeffs)
    depressed = _shift_to_centre(coeffs, h)
    P = depressed[2]
    Q = depressed[3]
    R = depressed[4]
    S = depressed[5]

    monic_dep = [1.0, 0.0, P, Q, R, S]
    roots_y = np.roots(monic_dep)
    roots = tuple(h + y for y in roots_y)
    return h, (P, Q, R, S), roots


def gpm_sextic(b, c, d, e, f, g):
    """
    Solve x^6 + b x^5 + c x^4 + d x^3 + e x^2 + f x + g = 0
    by the Gradient-Pair Method.

    1. Centre h = -b/6 via divisor 1440.
    2. Depress to y^6 + P y^4 + Q y^3 + R y^2 + S y + T = 0.
    3. Extract roots numerically with np.roots.

    Note: GPM supplies the centre h and depressed coefficients P, Q, R, S, T.
    The roots are then obtained numerically with np.roots, since the general
    sextic is not solvable in radicals (Abel-Ruffini).
    """
    coeffs = [1.0, b, c, d, e, f, g]
    h = gpm_centre(coeffs)
    depressed = _shift_to_centre(coeffs, h)
    P = depressed[2]
    Q = depressed[3]
    R = depressed[4]
    S = depressed[5]
    T = depressed[6]

    monic_dep = [1.0, 0.0, P, Q, R, S, T]
    roots_y = np.roots(monic_dep)
    roots = tuple(h + y for y in roots_y)
    return h, (P, Q, R, S, T), roots


if __name__ == "__main__":
    print("Divisor sequence N_n = 2 n! (n=2..7):", divisor_sequence(7))
    print()

    print("Quadratic x^2 - 5x + 6 = 0:")
    print("  ", gpm_quadratic(-5, 6))
    print()

    print("Cubic x^3 - 6x^2 + 11x - 6 = 0:")
    print("  ", gpm_cubic(-6, 11, -6))
    print()

    print("Cubic x^3 + 3x + 1 = 0  (P > 0 branch):")
    print("  ", gpm_cubic(0, 3, 1))
    print()

    print("Cubic x^3 + 1 = 0  (P = 0 boundary):")
    print("  ", gpm_cubic(0, 0, 1))
    print()

    print("Cubic x^3 + 2x^2 - 5x + 1 = 0:")
    print("  ", gpm_cubic(2, -5, 1))
    print()

    print("Quartic x^4 - 4x^3 - x^2 + 4x = 0  (C1):")
    print("  ", gpm_quartic(-4, -1, 4, 0))
    print()

    print("Quartic x^4 - 5x^2 + 4 = 0  (C2, biquadratic):")
    print("  ", gpm_quartic(0, -5, 0, 4))
    print()

    print("Quartic x^4 - 10x^3 + 35x^2 - 50x + 24 = 0  (C3):")
    print("  ", gpm_quartic(-10, 35, -50, 24))
    print()

    print("Quintic x^5 - 5x^4 + x^3 + 21x^2 - 18x = 0:")
    h5, deps5, roots5 = gpm_quintic(-5, 1, 21, -18, 0)
    print("  h =", h5)
    print("  depressed coeffs (P,Q,R,S) =", deps5)
    print("  roots =", [clean(r) for r in roots5])
    print()

    print("Quintic (x-1)(x-2)(x-3)(x-4)(x-5) = 0:")
    h5b, deps5b, roots5b = gpm_quintic(-15, 85, -225, 274, -120)
    print("  h =", h5b)
    print("  depressed coeffs =", deps5b)
    print(
        "  roots =",
        sorted(
            [clean(r) for r in roots5b],
            key=lambda z: (getattr(z, "real", z), getattr(z, "imag", 0)),
        ),
    )
    print()

    print("Sextic x^6 -6x^5 -6x^4 +64x^3 -27x^2 -90x = 0:")
    h6, deps6, roots6 = gpm_sextic(-6, -6, 64, -27, -90, 0)
    print("  h =", h6)
    print("  depressed coeffs (P,Q,R,S,T) =", deps6)
    print("  roots =", [clean(r) for r in roots6])
    print()

    print("Sextic with roots -3,-1,0,2,3,5:")
    from numpy.polynomial.polynomial import polyfromroots

    rts = [-3, -1, 0, 2, 3, 5]
    cfs = polyfromroots(rts)[::-1]
    h6b, deps6b, roots6b = gpm_sextic(*cfs[1:])
    print("  h =", h6b)
    print("  depressed coeffs =", deps6b)
    print(
        "  roots =",
        sorted(
            [clean(r) for r in roots6b],
            key=lambda z: (getattr(z, "real", z), getattr(z, "imag", 0)),
        ),
    )

---

### Related Sequences and Works

- **Quantum Crash Rhythm (QCR):** https://github.com/yagah1
- **Combinatorial Array of a Triangle:** https://github.com/yagah1
- **n9-Blocks:** https://github.com/yagah1/n9-blocks-

### OEIS Sequences Referenced
- **A052849:** https://oeis.org/A052849
- **A333330:** https://oeis.org/A333330

### Author Links
- **GitHub:** https://github.com/yagah1
- **Academia.edu:** https://independent.academia.edu/batujjyagah
- **Zenodo DOI (GPM Paper):** https://doi.org/10.5281/zenodo.24976678
