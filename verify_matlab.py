"""Compare every FFT bin with the magnitudes archived in two MATLAB figures."""
from pathlib import Path

import numpy as np

from filter_banks import analysis_pair, analysis_tree, expand

REFERENCE = Path(__file__).resolve().parent / "reference" / "matlab_magnitudes.npz"
N = 8192
LIMIT = 1e-15
STAGES = tuple(f"H{b}({m}w)" for b in (0, 1) for m in (1, 2, 4))
PATHS = tuple(f"path {i:03b}" for i in range(8))


def magnitude(taps):
    return np.abs(np.fft.fftshift(np.fft.fft(taps, n=N)))


def compare(reference=REFERENCE):
    """Return (label, maximum absolute error, bin index) for each trace."""
    rows = []
    with np.load(reference, allow_pickle=False) as data:
        if set(data.files) != {"omega", "stages", "paths"}:
            raise ValueError("Unexpected reference arrays")
        omega = data["omega"]
        if omega.dtype != np.float64:
            raise ValueError("Expected float64 frequencies")
        np.testing.assert_array_equal(omega, np.arange(-N//2, N//2) * (2*np.pi/N))
        stages = [expand(h, m) for h in analysis_pair() for m in (1, 2, 4)]
        for key, labels, filters in (("stages", STAGES, stages),
                                      ("paths", PATHS, analysis_tree())):
            saved = data[key]
            if saved.shape != (len(labels), N) or saved.dtype != np.float64:
                raise ValueError(f"Unexpected shape or dtype for {key}")
            for label, h, expected in zip(labels, filters, saved, strict=True):
                error = np.abs(magnitude(h) - expected)
                if not np.isfinite(error).all():
                    raise ValueError(f"Nonfinite result for {label}")
                i = int(error.argmax())
                rows.append((label, float(error[i]), i))
    return rows


def verify(reference=REFERENCE, *, verbose=False):
    rows = compare(reference)
    label, worst, index = max(rows, key=lambda row: row[1])
    if verbose:
        print("Response     Max abs error     FFT bin (shifted, zero-based)")
        for name, value, i in rows:
            print(f"{name:<12} {value:.9e}   {i:4d}")
        print(f"{len(rows)} responses, {len(rows)*N:,} bins. Maximum {worst:.16g}.")
    if worst > LIMIT:
        raise AssertionError(f"{label}, bin {index}: {worst:.16g} exceeds {LIMIT:g}")
    return rows


if __name__ == "__main__":
    verify(verbose=True)
