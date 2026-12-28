"""Optional provenance check for the two archived figures. Requires SciPy.

This reader only handles the exact course archives listed below. It does not
import the filter implementation or select traces by matching its predictions.
"""
import argparse
import hashlib
from io import BytesIO
from pathlib import Path
import re
import struct

import numpy as np
from scipy.io import loadmat

SOURCES = {
    "Q2partA.fig": ("8f0444c86ae21a9355763bb2af1d9428e3eb8c2cbf3f13c2f8d0e6ca5a1fb8ac", 6),
    "Q2partC.fig": ("51f6c62572439e6b2c35ba38af56aa20b95e3a3281d51338f998c385a7355217", 8),
}
N = 8192
# MAT v5 miMATRIX, real double, shape 1 x N, empty name, miDOUBLE data.
HEADER = struct.pack("<14I", 14, 48 + 8*N, 6, 8, 6, 0, 5, 8, 1, N, 1, 0, 9, 8*N)


def read_figure(path):
    digest, count = SOURCES[path.name]
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected archive version for {path.name}")
    workspace = loadmat(BytesIO(raw))["__function_workspace__"].tobytes()
    rows = [np.frombuffer(workspace, "<f8", count=N, offset=m.end())
            for m in re.finditer(re.escape(HEADER), workspace)]
    if len(rows) != 2 * count:
        raise ValueError(f"Expected {count} pairs of XData and YData")
    grid = np.arange(-N//2, N//2) * (2*np.pi/N)
    for x in rows[::2]:
        np.testing.assert_array_equal(x, grid)
    # The archived figure objects are serialized from bottom to top.
    values = np.stack(rows[1::2][::-1])
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Invalid line magnitudes")
    return rows[0], values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Folder containing both original figures")
    parser.add_argument("output", type=Path, help="New NPZ file (will not overwrite)")
    args = parser.parse_args()
    omega, stages = read_figure(args.directory / "Q2partA.fig")
    other, paths = read_figure(args.directory / "Q2partC.fig")
    np.testing.assert_array_equal(omega, other)
    with args.output.open("xb") as out:
        np.savez_compressed(out, omega=omega, stages=stages, paths=paths)


if __name__ == "__main__":
    main()
