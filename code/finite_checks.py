"""Exact integer computation of small sandpile identities (Python standard library and numpy).

python finite_checks.py            table of corner counts b(n) and front columns
python finite_checks.py FIG.png    also writes the figure of the paper

The potential u of the identity is the least integer function that vanishes outside the
grid and has Laplacian at most 3.  With q(y) = y(y-L) and d = u - q it is obtained by
toppling the pile 2 + (input at the short ends) until it is stable; the toppling counts
are d.  The result is tested again: Laplacian of u in {0,...,3} and Dhar's burning test.
"""
import struct
import sys
import zlib

import numpy as np


def laplacian(u):
    return u[:-2, 1:-1] + u[2:, 1:-1] + u[1:-1, :-2] + u[1:-1, 2:] - 4 * u[1:-1, 1:-1]


def potential(n, m):
    """Integer potential on columns 0..n+1 and rows 0..m+1 (zero outside the grid)."""
    L = m + 1
    y = np.arange(m + 2, dtype=np.int64)
    d = np.zeros((n + 2, m + 2), dtype=np.int64)
    d[0] = d[-1] = y * (L - y)
    while True:
        over = laplacian(d) - 1
        fire = np.where(over > 0, (over + 3) // 4, 0)
        if not fire.any():
            break
        d[1:-1, 1:-1] += fire
    u = d + y * (y - L)
    e = laplacian(u)
    assert e.min() >= 0 and e.max() <= 3 and burns(e)
    return u, e, d


def burns(e):
    left = np.ones((e.shape[0] + 2, e.shape[1] + 2), dtype=np.int64)
    left[0] = left[-1] = 0
    left[:, 0] = left[:, -1] = 0
    while left.any():
        deg = left[:-2, 1:-1] + left[2:, 1:-1] + left[1:-1, :-2] + left[1:-1, 2:]
        burn = (left[1:-1, 1:-1] == 1) & (e >= deg)
        if not burn.any():
            return False
        left[1:-1, 1:-1][burn] = 0
    return True


def front(m):
    """Last column with a positive value of the one-ended function."""
    L = m + 1
    y = np.arange(m + 2, dtype=np.int64)
    width = int(0.75 * L) + 4
    d = np.zeros((width, m + 2), dtype=np.int64)
    d[0] = y * (L - y)
    while True:
        over = laplacian(d) - 1
        fire = np.where(over > 0, (over + 3) // 4, 0)
        if not fire.any():
            break
        d[1:-1, 1:-1] += fire
    assert not d[-3:].any()
    return int(np.flatnonzero(d[1:, 1:-1].any(axis=1)).max(initial=-1)) + 1


def write_png(path, panels, scale, gap):
    shade = np.array([20, 105, 235, 170], dtype=np.uint8)   # heights 0, 1, 2, 3
    blocks = [np.kron(shade[p], np.ones((scale, scale), dtype=np.uint8)) for p in panels]
    height = max(b.shape[0] for b in blocks)
    row = []
    for b in blocks:
        full = np.full((height, b.shape[1]), 255, dtype=np.uint8)
        full[:b.shape[0]] = b
        row += [full, np.full((height, gap), 255, dtype=np.uint8)]
    img = np.hstack(row[:-1])
    raw = b"".join(b"\0" + r.tobytes() for r in img)

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n"
                + chunk(b"IHDR", struct.pack(">IIBBBBB", img.shape[1], img.shape[0], 8, 0, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))


if __name__ == "__main__":
    print("n  b(n)")
    for n in (1, 3, 7, 15, 31, 63):
        print(n, -int(potential(n, n)[0][1, 1]))
    print("m  front column  ratio to m+1")
    for m in (7, 15, 31, 63):
        a = front(m)
        print(m, a, round(a / (m + 1), 4))
    if len(sys.argv) > 1:
        rect = potential(120, 63)[1].T
        square = potential(63, 63)[1].T
        write_png(sys.argv[1], [rect, square], 6, 60)
