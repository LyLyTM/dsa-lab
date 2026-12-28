"""Benchmark tables for dsa-lab. Run: PYTHONPATH=. python3 benchmarks/bench.py"""
import math
import time
from fractions import Fraction as F

from dsa_lab.core import (
    diffusion_eigenvalues, dsa_census, dsa_matrix, even_harmonic_correction_tail,
    extension_energy, fourier_dsa, fourier_dsa_max, fourier_si,
    geometric_kernel, grid_leakage, harmonic_tail_bound, iterations_to,
    matvec, periodic_kernel, power_radius, row_sums, si_matrix,
    spectral_radius_symmetric, variable_c_census,
)


def main():
    t0 = time.time()
    print("== 1. Bounded domain leakage: max row sum / rho(K), r=1/2 ==")
    for n in (2, 4, 8, 16, 32, 64):
        k = geometric_kernel(n, F(1, 2))
        rho = spectral_radius_symmetric(k) if n <= 16 else float("nan")
        print(f"  n={n:3d} maxrow={float(max(row_sums(k))):.6f} rho(K)={rho:.6f}")
    print("  periodic ring: every row sum = 1 exactly, rho(cK) = c")

    print("== 2. Optical thickness: n=8, rho(K) vs transmission r ==")
    for r in (F(0), F(1, 4), F(1, 2), F(3, 4), F(9, 10), F(99, 100)):
        k = geometric_kernel(8, r)
        print(f"  r={str(r):>6} maxrow={float(max(row_sums(k))):.6f} "
              f"rho(K)={spectral_radius_symmetric(k):.6f}")

    print("== 3. SI vs DSA spectral radius (matrix toy) ==")
    for n, r, c in [(8, F(1, 2), F(99, 100)), (8, F(9, 10), F(99, 100)),
                    (16, F(9, 10), F(1)), (8, F(1, 2), F(1, 2))]:
        print(f"  n={n} r={r} c={c}: rho_SI={spectral_radius_symmetric(si_matrix(n, r, c)):.6f} "
              f"rho_DSA={power_radius(dsa_matrix(n, r, c)):.6f}")
    rows = dsa_census([4, 6, 8, 12], [F(1, 4), F(1, 2), F(3, 4), F(9, 10)],
                      [F(1, 2), F(9, 10), F(99, 100), F(1)])
    print(f"  census {len(rows)} cases: DSA<SI in {sum(1 for x in rows if x[4] < x[3])}, "
          f"max rho_DSA/rho_SI = {max(x[4] / x[3] for x in rows):.4f}")

    print("== 4. One-step damping by mode (n=8, r=1/2, c=1) ==")
    nrm = lambda v: math.sqrt(sum(float(x) ** 2 for x in v))
    for name, v in [("constant", [F(1)] * 8),
                    ("alternating", [F(1) if i % 2 == 0 else F(-1) for i in range(8)]),
                    ("ramp", [F(i, 7) for i in range(8)])]:
        print(f"  {name:>11}: |e|={nrm(v):.4f} SI={nrm(matvec(si_matrix(8, F(1, 2), F(1)), v)):.4f} "
              f"DSA={nrm(matvec(dsa_matrix(8, F(1, 2), F(1)), v)):.4f}")

    print("== 5. Fourier factors (infinite medium, float) ==")
    for lam in (0, 0.5, 1, 2, 2.374, 5, 20):
        print(f"  lam={lam:>6}: SI={fourier_si(lam):.6f} DSAtoy={fourier_dsa(lam):.6f}")
    lam, mx = fourier_dsa_max(1.0)
    print(f"  DSA toy max {mx:.6f} at lam={lam:.4f} (scales linearly with c)")

    print("== 6. Iterations to 1e-10: SI (rate c) vs DSA toy (rate max) ==")
    for c in (0.5, 0.9, 0.99, 0.999, 1.0):
        print(f"  c={c}: SI={iterations_to(c)} DSAtoy={iterations_to(fourier_dsa_max(c)[1])}")

    print("== 7. Diffusion coefficient a sensitivity (Fourier toy) ==")
    for a in (F(1, 12), F(1, 6), F(1, 3), F(2, 3), F(4, 3)):
        lam, mx = fourier_dsa_max(1.0, float(a))
        print(f"  a={str(a):>5}: max={mx:.6f} at lam={lam:.4f}")

    print("== 8. Variable scattering ratio census (n=4, r=1/2) ==")
    count, worst = variable_c_census(4, F(1, 2), [F(0), F(1, 2), F(1)])
    print(f"  {count} assignments: rho <= max c_i always (exact row bound), "
          f"worst rho/max c_i = {worst:.6f}")

    print("== 9. Leakage by dimension (side=4, r=1/2, mean row sum exact) ==")
    for dim in (1, 2, 3):
        m = grid_leakage(dim, 4, F(1, 2))
        print(f"  dim={dim}: {m} = {float(m):.6f}")

    print("== 10. Harmonic correction tail ~ 1/N ==")
    for n in (10, 20, 40, 80):
        t = float(even_harmonic_correction_tail(n, 5000))
        print(f"  N={n}: even tail={t:.6f}  bound 1/N={float(harmonic_tail_bound(n)):.6f}")

    print("== 11. Exterior extension energy (ends 2 and 1) ==")
    for rho in (F(1, 4), F(1, 2), F(3, 4), F(9, 10)):
        opt, zero = extension_energy([F(2), F(0), F(1)], rho)
        print(f"  rho={str(rho):>5}: optimal={opt} zero-extension={zero}")

    print("== 12. Coercivity scale (n=15, sigma_a=0) ==")
    for st in (1, 2, 4, 8, 16):
        lam = diffusion_eigenvalues(15, st, F(0))[0]
        print(f"  sigma_t={st:2d}: lambda_min={lam:.8f} lambda_min*sigma_t={lam * st:.8f}")
    print(f"total {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
