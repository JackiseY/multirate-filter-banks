# MATLAB magnitude reference

[matlab_magnitudes.npz](matlab_magnitudes.npz) contains only numerical line data from two saved MATLAB figures for the ECE 538 analysis tree. The file contains no graphics objects, personal metadata, instructor code or recordings. The [NumPy implementation](../filter_banks.py) computes the comparison values independently.

| Float64 array | Shape | Order and units |
| --- | --- | --- |
| `omega` | (8192,) | Radians per sample, from −π inclusive to π exclusive in steps of 2π/8192 |
| `stages` | (6, 8192) | Linear magnitudes for H₀ at ω, 2ω, 4ω, followed by H₁ at the same arguments |
| `paths` | (8, 8192) | Linear magnitudes in binary path order 000 to 111, most significant bit first |

Each column uses the corresponding entry of `omega`. Row order follows the plotted panels in [tree_analysis.m](../matlab/tree_analysis.m), from top to bottom. The common frequency grid is stored once. The magnitudes retain the original double precision, without normalization, interpolation or rounding.

## Verify from the repository root

```sh
python verify_matlab.py
python -m unittest -v test_banks
```

The first command prints the maximum absolute difference and its zero-based shifted bin for each row. The second also checks that changing one sample in a temporary copy triggers a failure in the expected channel and bin. The acceptance limit is 1e-15. The reference run with NumPy 2.3.5 gave 6.661338147750939e-16 for the six stages and 8.881784197001252e-16 for the eight paths (group maxima).

## Provenance

The archive is a fixed test input. The tests never regenerate it. The optional [extraction script](extract_figures.py) requires SciPy and the original private files `Q2partA.fig` and `Q2partC.fig`. It checks their SHA-256 digests before reading the embedded MATLAB data. The script recognizes the exact 1 × 8192 double records in these two archives, validates all frequency grids, then reverses the stored bottom-to-top panel order. It does not use the NumPy filter predictions to identify curves.

With both original files available, extract to a new path and compare all arrays from the repository root.

```sh
python reference/extract_figures.py /path/to/figures /tmp/extracted.npz
python - <<'PY'
import numpy as np
with np.load("reference/matlab_magnitudes.npz") as saved, np.load("/tmp/extracted.npz") as other:
    assert set(saved.files) == set(other.files)
    for key in saved.files:
        np.testing.assert_array_equal(saved[key], other[key], strict=True)
PY
```

The extraction script is specific to these two files. Re-saving a figure can change the internal layout and file digest. New figures require separate validation.
