"""LEiDA 的主向量及完整片段统计。"""

import unittest

import numpy as np

from common.leida import leading_eigenvectors, state_summary


class TestLeida(unittest.TestCase):
    def test_vectors(self):
        phase = np.random.default_rng(12).normal(size=(20, 50))
        v = leading_eigenvectors(phase)
        matrix = np.cos(phase.T[:, :, None] - phase.T[:, None, :])
        np.testing.assert_allclose(np.linalg.norm(v, axis=1), 1)
        np.testing.assert_allclose(
            np.einsum("ti,tij,tj->t", v, matrix, v),
            np.linalg.eigvalsh(matrix)[:, -1],
        )
        self.assertTrue(np.all((v > 0).mean(1) <= 0.5))

    def test_complete_runs(self):
        result = state_summary([0, 1, 1, 0, 2, 0], 4, 2)
        np.testing.assert_allclose(result[:, 0], [0.5, 2/6, 1/6, 0])
        np.testing.assert_allclose(result[:, 1], [2, 4, 2, 0])
        np.testing.assert_array_equal(state_summary([1, 1], 2, 2), [[0, 0], [1, 0]])
