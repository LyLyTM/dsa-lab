"""Exact toy model of source iteration + diffusion synthetic acceleration.

Inspired only by the abstract of arXiv:2612.40690.  This module does not
reproduce the paper's operators, proofs or constants; it formalises, on
small rational grids, mechanisms the abstract names: a scattering ratio
c, leakage through the boundary of a bounded domain versus an infinite /
periodic medium, a diffusion correction that removes smooth error modes,
variable coefficients, spherical-harmonic-type 1/N correction tails, an
exterior-extension boundary energy, and a coercivity scale ~ sigma_t^-2.

Exact parts use fractions.Fraction.  Floats appear only where labelled:
Fourier factors (arctan), Jacobi eigenvalues of symmetric matrices, and
power iteration.
"""
from __future__ import annotations

import math
from fractions import Fraction
from itertools import product

F = Fraction


# ---------------------------------------------------------------- matrices
def row_sums(m):
    return [sum(row, F(0)) for row in m]


def col_sums(m):
    return [sum((m[i][j] for i in range(len(m))), F(0)) for j in range(len(m[0]))]


def matvec(m, v):
    return [sum((a * b for a, b in zip(row, v)), F(0)) for row in m]


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(row, col)), F(0)) for col in bt] for row in a]


def transpose(m):
    return [list(col) for col in zip(*m)]


def scale(m, s):
    return [[s * x for x in row] for row in m]


def sub(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def identity(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def frobenius_sq(m):
    return sum((x * x for row in m for x in row), F(0))


def is_symmetric(m):
    return all(m[i][j] == m[j][i] for i in range(len(m)) for j in range(len(m)))


def inverse(m):
    """Exact Gauss-Jordan inverse of a small Fraction matrix."""
    n = len(m)
    aug = [list(m[i]) + [F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        d = aug[col][col]
        aug[col] = [x / d for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


def solve(m, b):
    return matvec(inverse(m), b)


# ------------------------------------------------------------- kernels
def geometric_kernel(n, r):
    """Bounded-domain scattering kernel on n cells.

    K_ij = ((1-r)/(1+r)) * r^|i-j|  -- the infinite-line kernel normalised
    to row sum 1, truncated to the bounded domain, so boundary rows leak:
    every row sum is < 1 and the deficit is the leakage.
    """
    if not (F(0) <= r < 1):
        raise ValueError("need 0 <= r < 1")
    a = (1 - r) / (1 + r)
    return [[a * r ** abs(i - j) for j in range(n)] for i in range(n)]


def periodic_kernel(n, r):
    """Same kernel wrapped on a ring: every row sum is exactly 1."""
    if not (F(0) <= r < 1):
        raise ValueError("need 0 <= r < 1")
    raw = [[r ** min(abs(i - j), n - abs(i - j)) for j in range(n)] for i in range(n)]
    s = sum(raw[0], F(0))
    return [[x / s for x in row] for row in raw]


def path_laplacian(n):
    lap = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        deg = (1 if i > 0 else 0) + (1 if i < n - 1 else 0)
        lap[i][i] = F(deg)
        if i > 0:
            lap[i][i - 1] = F(-1)
        if i < n - 1:
            lap[i][i + 1] = F(-1)
    return lap


def diffusion_smoother(n, a):
    """G = (I + a L)^-1 : the toy diffusion correction operator.

    G fixes constants (L 1 = 0), is symmetric, and damps oscillatory
    modes; (I - G) therefore removes the smooth part of an error.
    """
    lap = path_laplacian(n)
    m = [[(F(1) if i == j else F(0)) + a * lap[i][j] for j in range(n)] for i in range(n)]
    return inverse(m)


def si_matrix(n, r, c):
    """Source-iteration error propagator cK on the bounded domain."""
    return scale(geometric_kernel(n, r), c)


def dsa_matrix(n, r, c, a=F(1, 3)):
    """Toy DSA propagator (I - G) cK: sweep, then subtract the diffusion
    correction G applied to the swept error."""
    g = diffusion_smoother(n, a)
    return matmul(sub(identity(n), g), si_matrix(n, r, c))


def variable_c_matrix(n, r, cs):
    """Row i scaled by its own scattering ratio c_i (variable medium)."""
    k = geometric_kernel(n, r)
    return [[cs[i] * k[i][j] for j in range(n)] for i in range(n)]


# ------------------------------------------------- float spectral tools
def jacobi_eigenvalues(m, sweeps=200):
    """Eigenvalues (float, descending) of a symmetric Fraction matrix."""
    n = len(m)
    a = [[float(m[i][j]) for j in range(n)] for i in range(n)]
    for _ in range(sweeps):
        off = math.sqrt(sum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j))
        if off < 1e-14:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-16:
                    continue
                theta = 0.5 * math.atan2(2 * a[p][q], a[q][q] - a[p][p]) \
                    if a[p][p] != a[q][q] else math.pi / 4
                # rotate so that a[p][q] -> 0
                tau = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = math.copysign(1.0, tau) / (abs(tau) + math.sqrt(1 + tau * tau)) if tau else 1.0
                cs = 1.0 / math.sqrt(1 + t * t)
                sn = t * cs
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = cs * akp - sn * akq
                    a[k][q] = sn * akp + cs * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = cs * apk - sn * aqk
                    a[q][k] = sn * apk + cs * aqk
    return sorted((a[i][i] for i in range(n)), reverse=True)


def spectral_radius_symmetric(m):
    return max(abs(x) for x in jacobi_eigenvalues(m))


def power_radius(m, iters=4000):
    """Dominant eigenvalue magnitude by power iteration (float).

    Used for the non-symmetric DSA product (I-G)cK, whose eigenvalues are
    real (similar to a symmetric PSD product) with a positive dominant
    one in every case censused here; the Rayleigh quotient is reported.
    """
    n = len(m)
    a = [[float(x) for x in row] for row in m]
    v = [1.0 + 0.1 * i for i in range(n)]
    lam = 0.0
    for _ in range(iters):
        w = [sum(a[i][j] * v[j] for j in range(n)) for i in range(n)]
        norm = math.sqrt(sum(x * x for x in w))
        if norm == 0:
            return 0.0
        v = [x / norm for x in w]
        av = [sum(a[i][j] * v[j] for j in range(n)) for i in range(n)]
        lam = sum(v[i] * av[i] for i in range(n))
    return abs(lam)


def operator_norm_bound(m):
    """Exact upper bound on the spectral radius: min(max row sum of |M|,
    max col sum of |M|, sqrt(Frobenius^2)) -- first two exact Fractions."""
    rows = max(sum((abs(x) for x in row), F(0)) for row in m)
    cols = max(sum((abs(m[i][j]) for i in range(len(m))), F(0)) for j in range(len(m[0])))
    return min(rows, cols)


# ------------------------------------------------------------- Fourier toy
def fourier_si(lam, c=1.0):
    """Infinite-medium SI amplification c * arctan(lam)/lam (float)."""
    if lam == 0:
        return float(c)
    return c * math.atan(lam) / lam


def fourier_dsa(lam, c=1.0, a=1.0 / 3.0):
    """Toy DSA Fourier factor: SI factor times a lam^2/(1 + a lam^2),
    the (I-G) symbol.  Kills lam=0, decays like pi/(2 lam) at infinity."""
    return fourier_si(lam, c) * (a * lam * lam) / (1 + a * lam * lam)


def fourier_dsa_max(c=1.0, a=1.0 / 3.0):
    """Maximise the toy DSA factor over lam > 0 (golden section, float)."""
    lo, hi = 1e-9, 200.0
    gr = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = fourier_dsa(x1, c, a), fourier_dsa(x2, c, a)
    for _ in range(300):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + gr * (hi - lo)
            f2 = fourier_dsa(x2, c, a)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - gr * (hi - lo)
            f1 = fourier_dsa(x1, c, a)
    lam = (lo + hi) / 2
    return lam, fourier_dsa(lam, c, a)


def iterations_to(rate, tol=1e-10):
    """Iterations for rate^k <= tol; None if rate >= 1 (no convergence)."""
    if rate >= 1:
        return None
    if rate <= 0:
        return 1
    return math.ceil(math.log(tol) / math.log(rate))


# ------------------------------------------------- harmonic tail / coercivity
def harmonic_tail_bound(n):
    """Exact bound sum_{k>n} 1/k^2 <= 1/n (telescoping 1/(k(k-1)))."""
    return F(1, n)


def harmonic_tail_exact(n, terms):
    """Partial exact tail sum_{k=n+1}^{n+terms} 1/k^2 (Fraction)."""
    return sum((F(1, k * k) for k in range(n + 1, n + terms + 1)), F(0))


def even_harmonic_correction_tail(n, terms):
    """Toy spherical-harmonic correction tail: sum over even degrees
    2m > n of 1/(2m)^2, exact partial sum (Fraction)."""
    return sum((F(1, (2 * m) ** 2) for m in range(1, terms + 1) if 2 * m > n), F(0))


def diffusion_eigenvalues(n, sigma_t, sigma_a):
    """Eigenvalues (float) of -(1/(3 sigma_t)) L_h + sigma_a I on a path
    graph with unit spacing: sigma_a + (2-2cos(pi k/(n+1)))/(3 sigma_t)."""
    return sorted(
        float(sigma_a) + (2 - 2 * math.cos(math.pi * k / (n + 1))) / (3 * float(sigma_t))
        for k in range(1, n + 1)
    )


# ------------------------------------------------- exterior extension energy
def extension_energy(values, decay):
    """Minimum energy of extending boundary values to a purely absorbing
    exterior chain, toy version.

    Exterior nodes x_1, x_2, ... with energy sum (x_{k} - x_{k-1})^2 +
    mu * sum x_k^2 (mu = decay) and x_0 fixed: the minimiser decays
    geometrically with ratio rho solving rho + 1/rho = 2 + mu, and the
    minimum energy is (1 - rho) * x_0^2 per side.  Here decay is given
    through rho directly as a Fraction in (0,1): energy per side is
    (1-rho) x_0^2, versus x_0^2 for the zero extension (jump at once).
    Returns (optimal_energy, zero_extension_energy) exact Fractions for
    the two sides of a 1-D domain with the given end values.
    """
    if not (F(0) < decay < 1):
        raise ValueError("need 0 < decay < 1")
    left, right = values[0], values[-1]
    optimal = (1 - decay) * (left * left + right * right)
    zero = left * left + right * right
    return optimal, zero


def extension_chain_energy(x0, rho, terms):
    """Exact energy of the geometric exterior chain x_k = rho^k x_0 with
    mu chosen so rho is the minimiser: mu = (1-rho)^2/rho.  Partial sum
    over `terms` exterior nodes (Fraction); tends to (1-rho) x_0^2."""
    mu = (1 - rho) ** 2 / rho
    total = F(0)
    prev = x0
    for k in range(1, terms + 1):
        xk = rho ** k * x0
        total += (xk - prev) ** 2 + mu * xk * xk
        prev = xk
    return total


# ------------------------------------------------------------- censuses
def leakage_census(ns, rs):
    """For each (n, r): max/min row sum of K (exact) and rho(K) float."""
    out = []
    for n, r in product(ns, rs):
        k = geometric_kernel(n, r)
        sums = row_sums(k)
        out.append((n, r, max(sums), min(sums), spectral_radius_symmetric(k)))
    return out


def dsa_census(ns, rs, cs):
    """(n, r, c, rho_SI, rho_DSA, exact row-sum bound for DSA)."""
    out = []
    for n, r, c in product(ns, rs, cs):
        rho_si = spectral_radius_symmetric(si_matrix(n, r, c))
        dm = dsa_matrix(n, r, c)
        out.append((n, r, c, rho_si, power_radius(dm), operator_norm_bound(dm)))
    return out


def variable_c_census(n, r, levels):
    """All assignments c_i in `levels` (n small): check rho <= max c_i
    (exact row bound) and record worst rho / max c_i ratio (float)."""
    worst = 0.0
    count = 0
    for cs in product(levels, repeat=n):
        m = variable_c_matrix(n, r, list(cs))
        bound = operator_norm_bound(m)
        assert bound <= max(cs), (cs, bound)
        rho = power_radius(m, iters=800)
        if max(cs) > 0:
            worst = max(worst, rho / float(max(cs)))
        count += 1
    return count, worst


def grid_leakage(dim, side, r):
    """Mean row sum of the geometric kernel on a dim-dimensional grid
    (side^dim cells, product kernel): leakage grows with dimension at
    fixed side because surface/volume grows.  Exact Fraction."""
    k1 = geometric_kernel(side, r)
    sums1 = row_sums(k1)
    # product kernel row sum factorises over coordinates
    total = F(0)
    for idx in product(range(side), repeat=dim):
        s = F(1)
        for coord in idx:
            s *= sums1[coord]
        total += s
    return total / side ** dim
