"""Regression tests for the public conic factory and transformations."""

import unittest

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt

from conics.conic_factory import Conic


class TestConic(unittest.TestCase):
    def test_factory_classifies_non_degenerate_conics(self):
        cases = {
            "x**2 + y**2 - 1": "Circle",
            "x**2/4 + y**2/9 - 1": "Ellipse",
            "x**2 - 2*y": "Parabola",
            "x**2/4 - y**2/9 - 1": "Hyperbola",
            "x**2 - y**2 - 1": "Rectangular Hyperbola",
        }
        for equation, expected in cases.items():
            with self.subTest(equation=equation):
                conic = Conic.create(equation)
                self.assertEqual(conic.type, expected)

    def test_rejects_non_quadratic_inputs(self):
        for equation in ("x**3 + y**3 - 1", "2*x + 10"):
            with self.subTest(equation=equation):
                with self.assertRaises(ValueError):
                    Conic(equation)

    def test_degenerate_conic_is_identified_but_not_created(self):
        equation = "x**2 - 2*x*y + y**2"
        self.assertEqual(Conic(equation).classify(), "Degenerate")
        with self.assertRaises(ValueError):
            Conic.create(equation)

    def test_fractional_equation_has_integer_coefficients(self):
        conic = Conic.create("x**2/4 + y**2/9 - 1")
        self.assertEqual(conic.coeff, {(2, 0): 9, (0, 2): 4, (0, 0): -36})

    def test_zero_degree_rotation_preserves_coefficients(self):
        conic = Conic.create("x**2/4 + y**2/9 - 1")
        original = conic.coeff_matrix.copy()
        conic.rotate(rotate_it=0)
        self.assertEqual(conic.coeff_matrix, original)

    def test_translation_moves_circle_centre_to_origin(self):
        conic = Conic.create("(x - 2)**2 + (y + 3)**2 - 25")
        self.assertEqual(conic.centre, (2, -3))
        conic.translate()
        self.assertEqual(conic.centre, (0, 0))

    def test_plot_smoke(self):
        conic = Conic.create("x**2 + y**2 - 1")
        try:
            conic.plot()
            self.assertTrue(plt.get_fignums())
        finally:
            plt.close("all")


if __name__ == "__main__":
    unittest.main()
