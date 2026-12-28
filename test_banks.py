"""Independent structure checks, without the proprietary MATLAB runtime."""
from io import BytesIO
import unittest

from verify_matlab import REFERENCE, verify
import numpy as np
from filter_banks import DESIGNS, analysis_tree, orthogonal, prototype, synthesize, tree


class TestBanks(unittest.TestCase):
    def test_matlab_magnitudes(self):
        self.assertEqual(len(verify()), 14)

    def test_one_bad_bin_is_detected(self):
        with np.load(REFERENCE, allow_pickle=False) as data:
            arrays = dict(data)
        arrays["paths"][5, 1234] += 1e-9
        altered = BytesIO()
        np.savez(altered, **arrays)
        altered.seek(0)
        with self.assertRaisesRegex(AssertionError, "path 101, bin 1234"):
            verify(altered)

    def test_analysis_tree(self):
        h = analysis_tree()
        impulse = np.zeros(2801)
        impulse[1400] = 1
        np.testing.assert_allclose(h.sum(axis=0), impulse, atol=1e-12, rtol=0)
        mag = abs(np.fft.rfft(h, 8192))
        np.testing.assert_allclose(mag, mag[:, ::-1], atol=2e-14)
        order = [7, 6, 4, 5, 1, 0, 2, 3]
        np.testing.assert_array_equal(mag[:, 128::256].argmax(0), order + order[::-1])
        self.assertGreater(mag[3, 2048], .98)

    def test_recursive_decimation_and_synthesis(self):
        x = np.random.default_rng(538).normal(size=128)
        for name, length, rolloff in DESIGNS:
            h = prototype(length, rolloff)
            pair = (h, h * (-1.)**np.arange(length))
            direct = tree(*pair)
            branches = [x]
            for _ in range(3):
                branches = [np.convolve(a, b)[::2] for a in branches for b in pair]
            for branch, row in zip(branches, direct):
                reference = np.convolve(x, row)[::8]
                # A truncated all-zero tail can differ in length.
                size = max(len(branch), len(reference))
                np.testing.assert_allclose(np.pad(branch, (0, size-len(branch))),
                                           np.pad(reference, (0, size-len(reference))), atol=1e-12)
            parity = np.array([(-1)**k.bit_count() for k in range(8)])
            np.testing.assert_allclose(direct[:, ::-1], direct * parity[:, None], atol=1e-12)
            y = synthesize(x, direct)
            err = np.linalg.norm(y-x) / np.linalg.norm(x)
            if name == 'Haar':
                self.assertLess(err, 1e-12)
            else:
                self.assertAlmostEqual(err, {'SRRC-32': .00522071001603,
                                             'SRRC-48': .00570100419804}[name], places=11)

    def test_four_channel_alias_terms(self):
        h = np.array([[1,3,5,7],[-3,1,-7,5],[-5,7,1,-3],[-7,-5,3,1]])
        for r in range(4):
            phase = np.exp(2j*np.pi*r*np.arange(4)/4)
            term = sum(np.convolve(row * phase, row[::-1]) for row in h)
            target = np.zeros(7)
            if r == 0:
                target[3] = 336
            np.testing.assert_allclose(term, target, atol=1e-10)
        for length in [1, 7, 128, 401]:
            self.assertLess(orthogonal(np.random.default_rng(length).normal(size=length)), 1e-12)


if __name__ == '__main__':
    unittest.main()
