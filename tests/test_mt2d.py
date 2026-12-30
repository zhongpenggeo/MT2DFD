import os
import sys
import unittest

import numpy as np


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from MT2D import MT2DFD, generate_model


MU0 = 4.0e-7 * np.pi


def analytic_impedance(freq, resistivities, thicknesses):
    freq = np.atleast_1d(np.asarray(freq, dtype=float))
    omega = 2.0 * np.pi * freq
    sigma = 1.0 / np.asarray(resistivities, dtype=float)
    eta = np.sqrt(-1j * omega[:, None] * MU0 / sigma[None, :])
    gamma = np.sqrt(-1j * omega[:, None] * MU0 * sigma[None, :])

    impedance = eta[:, -1]
    for layer in range(len(resistivities) - 2, -1, -1):
        tanh_term = np.tanh(gamma[:, layer] * thicknesses[layer])
        impedance = eta[:, layer] * (
            impedance + eta[:, layer] * tanh_term
        ) / (
            eta[:, layer] + impedance * tanh_term
        )
    return impedance


def analytic_resistivity_phase(freq, resistivities, thicknesses):
    impedance = analytic_impedance(freq, resistivities, thicknesses)
    rho = abs(impedance) ** 2 / (2.0 * np.pi * freq * MU0)
    phase = np.angle(impedance, deg=True)
    return rho, phase


def make_model(freq, layer_sig=None):
    nza = 10
    size_b = 10
    size_k = 20
    zn, yn, _, ry, sig = generate_model(
        nza=nza,
        y=10e3,
        z=20e3,
        size_b=size_b,
        size_k=size_k,
        n_freq=1,
    )
    if layer_sig is not None:
        sig[nza + 5:nza + 10, :] = layer_sig
    return MT2DFD(nza, zn, yn, np.asarray(freq, dtype=float), ry, sig)


class MT2DForwardTests(unittest.TestCase):
    def test_halfspace_te_tm_match_analytic_solution(self):
        freqs = np.array([1.0, 0.1])
        model = make_model(freqs)
        observed_index = 20

        rhoxy, phsxy, _, rhoyx, phsyx, _ = model.mt2d("TETM")
        analytic_rho, analytic_phase = analytic_resistivity_phase(
            freqs, [100.0], []
        )

        np.testing.assert_allclose(rhoxy[:, observed_index], analytic_rho, rtol=0.02)
        np.testing.assert_allclose(rhoyx[:, observed_index], analytic_rho, rtol=0.02)
        np.testing.assert_allclose(phsxy[:, observed_index], analytic_phase, atol=0.5)
        np.testing.assert_allclose(
            phsyx[:, observed_index], analytic_phase + 180.0, atol=0.5
        )

    def test_layered_model_matches_analytic_solution(self):
        freqs = np.array([0.1, 0.01, 0.001])
        resistivities = [100.0, 10.0, 100.0]
        thicknesses = [5e3, 5e3]
        model = make_model(freqs, layer_sig=1.0 / resistivities[1])
        observed_index = 20

        rhoxy, phsxy, _, rhoyx, phsyx, _ = model.mt2d("TETM")
        analytic_rho, analytic_phase = analytic_resistivity_phase(
            freqs, resistivities, thicknesses
        )

        np.testing.assert_allclose(rhoxy[:, observed_index], analytic_rho, rtol=0.02)
        np.testing.assert_allclose(rhoyx[:, observed_index], analytic_rho, rtol=0.02)
        np.testing.assert_allclose(phsxy[:, observed_index], analytic_phase, atol=0.5)
        np.testing.assert_allclose(
            phsyx[:, observed_index], analytic_phase + 180.0, atol=0.5
        )

    def test_invalid_mode_raises_value_error(self):
        model = make_model(np.array([0.1]))
        with self.assertRaises(ValueError):
            model.mt2d("INVALID")


if __name__ == "__main__":
    unittest.main()
