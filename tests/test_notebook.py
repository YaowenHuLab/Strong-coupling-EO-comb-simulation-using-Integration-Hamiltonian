"""Execute the repository notebook in a temporary directory and test its IH functions."""
import math
from pathlib import Path
import tempfile
import unittest

from run_example import execute_notebook
import numpy as np
from numpy.testing import assert_allclose

def bessel_integer(n, x):
    """J_n(x) from its convergent power series for the test depths, |x| <= 3 pi."""
    order = abs(n)
    term = (x / 2)**order / math.factorial(order)
    terms = [term]
    for j in range(1, 80):
        term *= -(x / 2)**2 / (j * (order + j))
        terms.append(term)
        if abs(term) < 1e-20:
            break
    sign = -1 if n < 0 and order % 2 else 1
    return sign * math.fsum(terms)


class IntegrationHamiltonianTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.env, cls.output = execute_notebook(Path(cls.temp.name))

    def test_sinusoidal_coefficients(self):
        env = self.env
        m = np.arange(-15, 16)
        for depth, offset in [(0.05, 0), (3*np.pi, 0), (-1.8, 0.13), (0, -0.21)]:
            with self.subTest(depth=depth, detuning_in_fsr=offset):
                U, G, gm = env["integration_coefficients"](
                    env["phi"], depth, offset*env["omega_R"], m, env["FR"])
                J = np.array([bessel_integer(-int(i), depth) for i in m])
                exact = 1j * (np.exp(-2j*np.pi*offset)*J - (m == 0))
                assert_allclose(gm/env["FR"], exact, atol=2e-12, rtol=0)
                assert_allclose(abs(U), 1, atol=2e-15, rtol=0)
                self.assertTrue(np.isfinite(G).all())

    def test_destination_minus_source(self):
        modes = np.arange(-4, 5)
        gm = np.array([1+3j, 2-1j, -5, 4j, 8+9j])
        H = self.env["modal_matrix"](gm, modes)
        for row, nu in enumerate(modes):
            for col, mu in enumerate(modes):
                m = nu - mu
                self.assertEqual(H[row, col], gm[m+2] if abs(m) <= 2 else 0)

    def test_round_trip_energy_defaults(self):
        e = self.env
        assert_allclose(np.exp(-e["kappa_i"]*e["TR"]), 0.90, atol=1e-14, rtol=0)
        assert_allclose(-np.expm1(-e["kappa_e"]*e["TR"]), 0.10, atol=1e-14, rtol=0)
        assert_allclose(e["kappa_i"], e["kappa_e"], rtol=1e-14)
        assert_allclose(e["kappa"], e["kappa_i"] + e["kappa_e"])

    def test_unmodulated_resonance(self):
        e = self.env
        _, _, gm = e["integration_coefficients"](e["phi"], 0, 0, np.arange(-2, 3), e["FR"])
        H = e["modal_matrix"](gm, np.arange(-5, 6))
        for intrinsic, external in [(e["kappa_i"], e["kappa_e"]), (1e8, 3e8), (0.0, 2e8)]:
            with self.subTest(intrinsic=intrinsic, external=external):
                a, residual = e["stationary_ih"](H, intrinsic, external, e["a_in"])
                expected = np.zeros(11)
                expected[5] = 2*np.sqrt(external)*e["a_in"]/(intrinsic+external)
                assert_allclose(a, expected, atol=1e-18)
                self.assertLess(residual, 1e-12)
                s, power, db = e["through_port"](a, e["a_in"], external)
                assert_allclose(s[5], (intrinsic-external)/(intrinsic+external), atol=1e-14)
                self.assertTrue(np.isneginf(db[np.arange(len(s)) != 5]).all())
                if intrinsic == external:
                    self.assertLess(power[5], 1e-26)

    def test_input_normalization(self):
        e = self.env
        self.assertEqual(e["Ein"], 10.0)
        assert_allclose(e["a_in"], 0.1, atol=1e-15)
        assert_allclose(e["power_mW"], e["power"] * e["Ein"])
        new_field = e["input_field"](4*e["Ein"])
        assert_allclose(new_field, 2*e["a_in"])
        s, power, _ = e["through_port"](2*e["a_list0"], new_field, e["kappa_e"])
        assert_allclose(s, e["a_out_list0"], atol=2e-14)
        assert_allclose(power, e["power"], atol=2e-14)
        assert_allclose(new_field**2 * 1e3 * power, 4*e["power_mW"])

    def test_invalid_power_and_rates(self):
        e = self.env
        for value in [0, -1.0, np.inf, np.nan, 2j]:
            with self.assertRaises(ValueError):
                e["input_field"](value)
        for pair in [(-1, 2), (1, 0), (1, -2), (np.nan, 1), (1, np.inf)]:
            with self.assertRaises(ValueError):
                e["validate_rates"](*pair)

    def test_stationary_equation(self):
        e = self.env
        a = e["a_list0"]
        lhs = 1j * (e["H_ig"] @ a) + (e["kappa_i"] + e["kappa_e"])*a/2
        rhs = np.sqrt(e["kappa_e"]) * e["a_in"] * (e["mode_list"] == 0)
        self.assertLess(np.linalg.norm(lhs - rhs)/np.linalg.norm(rhs), 1e-11)
        fine_phi = -2*np.pi*np.arange(2*e["L"])/(2*e["L"])
        _, _, fine = e["integration_coefficients"](
            fine_phi, e["beta1"], e["Delta"], e["orders"], e["FR"])
        assert_allclose(fine/e["FR"], e["G_m"]/e["FR"], rtol=0, atol=1e-11)

    def test_invalid_basis(self):
        for args in [(99, 20, 4), (100, 20, 41), (100, 50, 50), (100, 0, 1),
                     (100, 20, -1), (100, 20, 3.1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.env["validate_basis"](*args)

    def test_default_comb(self):
        e = self.env
        self.assertEqual(len(e["power"]), 1001)
        assert_allclose(e["power_mW"].sum(), 8.68685467531196, rtol=1e-10)
        assert_allclose(e["a_out_list0_db"][e["N"]], -0.7768169410604863, atol=1e-9)
        self.assertTrue(np.isfinite(e["a_out_list0_db"]).all())

    def test_only_comb_image_is_written(self):
        image = self.output / "output_frequency_comb.png"
        files = [p for p in Path(self.temp.name).rglob("*") if p.is_file()]
        self.assertEqual(files, [image])
        self.assertTrue(image.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
        self.assertGreater(image.stat().st_size, 1000)


if __name__ == "__main__":
    unittest.main()
