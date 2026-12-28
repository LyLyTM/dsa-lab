import math
import unittest
from fractions import Fraction as F

from dsa_lab.core import (
    diffusion_eigenvalues, diffusion_smoother, dsa_census, dsa_matrix,
    even_harmonic_correction_tail, extension_chain_energy, extension_energy,
    fourier_dsa, fourier_dsa_max, fourier_si, geometric_kernel,
    grid_leakage, harmonic_tail_bound, harmonic_tail_exact, identity,
    inverse, is_symmetric, iterations_to, jacobi_eigenvalues, matmul,
    matvec, operator_norm_bound, periodic_kernel, power_radius, row_sums,
    si_matrix, spectral_radius_symmetric, variable_c_census,
    variable_c_matrix,
)


class KernelTest(unittest.TestCase):
    def test_bounded_rows_leak(self):
        k = geometric_kernel(8, F(1, 2))
        sums = row_sums(k)
        self.assertEqual(max(sums), F(15, 16))
        self.assertTrue(all(s < 1 for s in sums))
        self.assertTrue(is_symmetric(k))

    def test_periodic_rows_sum_to_one(self):
        for r in (F(0), F(1, 4), F(1, 2), F(9, 10)):
            self.assertEqual(row_sums(periodic_kernel(6, r)), [F(1)] * 6)

    def test_r_zero_is_identity(self):
        self.assertEqual(geometric_kernel(4, F(0)), identity(4))

    def test_domain_growth_recovers_infinite_medium(self):
        maxrows = [max(row_sums(geometric_kernel(n, F(1, 2))))
                   for n in (2, 4, 8, 16, 32)]
        self.assertEqual(maxrows, sorted(maxrows))
        self.assertLess(maxrows[-1], 1)
        self.assertGreater(maxrows[-1], F(999, 1000))

    def test_thinner_cells_leak_more(self):
        rhos = [spectral_radius_symmetric(geometric_kernel(8, r))
                for r in (F(0), F(1, 4), F(1, 2), F(3, 4), F(9, 10))]
        self.assertEqual(rhos, sorted(rhos, reverse=True))
        self.assertAlmostEqual(rhos[0], 1.0, places=12)

    def test_bounded_radius_below_periodic(self):
        # periodic: ones is an eigenvector with eigenvalue c exactly
        p = [[F(99, 100) * x for x in row] for row in periodic_kernel(6, F(1, 2))]
        self.assertEqual(matvec(p, [F(1)] * 6), [F(99, 100)] * 6)
        rho = spectral_radius_symmetric(si_matrix(8, F(1, 2), F(99, 100)))
        self.assertLess(rho, 0.99)


class DsaTest(unittest.TestCase):
    def test_smoother_fixes_constants(self):
        g = diffusion_smoother(6, F(1, 3))
        self.assertEqual(matvec(g, [F(1)] * 6), [F(1)] * 6)
        self.assertTrue(is_symmetric(g))

    def test_inverse_exact(self):
        g = diffusion_smoother(5, F(1, 3))
        self.assertEqual(matmul(g, inverse(g)), identity(5))

    def test_dsa_beats_si_census(self):
        rows = dsa_census([4, 6, 8], [F(1, 4), F(1, 2), F(9, 10)],
                          [F(1, 2), F(99, 100), F(1)])
        self.assertEqual(len(rows), 27)
        for _, _, _, rho_si, rho_dsa, bound in rows:
            self.assertLess(rho_dsa, rho_si)
            self.assertGreaterEqual(float(bound), rho_dsa - 1e-12)

    def test_smooth_mode_killed_oscillatory_not(self):
        const = [F(1)] * 8
        alt = [F(1) if i % 2 == 0 else F(-1) for i in range(8)]
        nrm = lambda v: math.sqrt(sum(float(x) ** 2 for x in v))
        d_const = nrm(matvec(dsa_matrix(8, F(1, 2), F(1)), const))
        d_alt = nrm(matvec(dsa_matrix(8, F(1, 2), F(1)), alt))
        self.assertLess(d_const, 0.1)
        self.assertGreater(d_alt, 2 * d_const)

    def test_variable_c_bound(self):
        count, worst = variable_c_census(4, F(1, 2), [F(0), F(1, 2), F(1)])
        self.assertEqual(count, 81)
        self.assertLess(worst, 1.0)
        m = variable_c_matrix(4, F(1, 2), [F(1), F(1, 2), F(1, 4), F(0)])
        self.assertLessEqual(operator_norm_bound(m), F(1))


class FourierTest(unittest.TestCase):
    def test_si_factor(self):
        self.assertEqual(fourier_si(0.0, 0.99), 0.99)
        self.assertAlmostEqual(fourier_si(1.0), math.pi / 4, places=12)
        vals = [fourier_si(x) for x in (0.1, 0.5, 1, 2, 5, 20)]
        self.assertEqual(vals, sorted(vals, reverse=True))

    def test_dsa_factor_max_scales_with_c(self):
        lam1, m1 = fourier_dsa_max(1.0)
        lam2, m2 = fourier_dsa_max(0.99)
        self.assertAlmostEqual(lam1, lam2, places=6)
        self.assertAlmostEqual(m2, 0.99 * m1, places=9)
        self.assertTrue(0.32 < m1 < 0.33)
        self.assertEqual(fourier_dsa(0.0), 0.0)

    def test_iteration_counts(self):
        self.assertIsNone(iterations_to(1.0))
        self.assertEqual(iterations_to(0.99), 2292)
        self.assertEqual(iterations_to(fourier_dsa_max(0.99)[1]), 21)
        self.assertEqual(iterations_to(fourier_dsa_max(1.0)[1]), 21)


class TailAndCoercivityTest(unittest.TestCase):
    def test_harmonic_tail_bound(self):
        for n in (1, 2, 5, 10, 50):
            self.assertLess(harmonic_tail_exact(n, 200), harmonic_tail_bound(n))
        # true tail pi^2/6 - H_10^(2) = 0.095166...; 2000 terms miss ~1/2010
        partial = float(harmonic_tail_exact(10, 2000))
        self.assertTrue(0.0946 < partial < 0.095166)

    def test_even_tail_decays_like_inverse_n(self):
        t10 = float(even_harmonic_correction_tail(10, 5000))
        t20 = float(even_harmonic_correction_tail(20, 5000))
        t40 = float(even_harmonic_correction_tail(40, 5000))
        self.assertTrue(1.8 < t10 / t20 < 2.2)
        self.assertTrue(1.8 < t20 / t40 < 2.2)

    def test_coercivity_scaling(self):
        # lambda_min ~ 1/sigma_t at fixed domain; relative to the
        # sigma_t-weighted norm the constant scales like sigma_t^-2.
        vals = []
        for st in (1, 2, 4, 8):
            lam = diffusion_eigenvalues(15, st, F(0))[0]
            vals.append(lam * st)
        for v in vals:
            self.assertAlmostEqual(v, vals[0], places=12)


class ExtensionTest(unittest.TestCase):
    def test_optimal_beats_zero_extension(self):
        opt, zero = extension_energy([F(2), F(0), F(1)], F(1, 2))
        self.assertEqual((opt, zero), (F(5, 2), F(5)))
        opt2, _ = extension_energy([F(2), F(0), F(1)], F(9, 10))
        self.assertLess(opt2, opt)

    def test_chain_energy_approaches_optimum(self):
        e = extension_chain_energy(F(2), F(1, 2), 40)
        self.assertAlmostEqual(float(e), 2.0, places=9)  # (1-rho)*x0^2 = 2
        e12 = extension_chain_energy(F(2), F(1, 2), 12)
        self.assertLess(e12, F(2))


class GridTest(unittest.TestCase):
    def test_leakage_grows_with_dimension(self):
        m1 = grid_leakage(1, 4, F(1, 2))
        m2 = grid_leakage(2, 4, F(1, 2))
        m3 = grid_leakage(3, 4, F(1, 2))
        self.assertEqual((m1, m2, m3), (F(11, 16), F(121, 256), F(1331, 4096)))
        self.assertEqual(m2, m1 * m1)
        self.assertEqual(m3, m1 ** 3)

    def test_jacobi_known_matrix(self):
        ev = jacobi_eigenvalues([[F(2), F(1)], [F(1), F(2)]])
        self.assertAlmostEqual(ev[0], 3.0, places=10)
        self.assertAlmostEqual(ev[1], 1.0, places=10)
        self.assertAlmostEqual(power_radius([[F(1, 2), F(0)], [F(0), F(1, 4)]]),
                               0.5, places=9)


if __name__ == "__main__":
    unittest.main()
