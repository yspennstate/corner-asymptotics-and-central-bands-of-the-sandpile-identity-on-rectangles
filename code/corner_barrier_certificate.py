"""Uniform integer enclosures of the two log-polar corner test functions."""

from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

from rectangle_front_bounds import GUARD, PI, Interval, ceil_div, sine

Q = 36 * 10**11
DATA = Path(__file__).resolve().parents[1] / "data"
CIRCLES = [(Q, 0, Q), (Q//4, Q, Q//4), (7*Q//4, Q, Q//4)]
for x in [Q//9, 17*Q//9]:
    for y in [2*Q//3, 4*Q//3]:
        CIRCLES.append((x, y, Q//9))


def interval(value):
    value = Fraction(value)
    return Interval.rational(value.numerator, value.denominator)


def fixed(v):
    """The returned integer divided by Q differs from v by at most 2/Q."""
    a = v.lo * Q // GUARD
    assert v.hi * Q <= (a + 2) * GUARD
    return a


def mul(a, b):
    return a * b // Q


@lru_cache(maxsize=None)
def sin_fixed(a, den):
    return fixed(sine(a, den))


def cos_fixed(a, den):
    return sin_fixed(2*a + den, 2*den)


def amplitude(x, y):
    return Fraction(abs(fixed(x)) + abs(fixed(y)) + 4, Q)


def load_modes(path, k, base):
    source = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        m, ell, kind, coefficient = line.split()
        pair = source.setdefault((int(m), int(ell)), [0, 0])
        slot = int(kind)
        assert slot in (0, 1) and pair[slot] == 0
        pair[slot] = Fraction(coefficient)
    delta = k - interval(2*base) * PI.inv()
    # Each quadruple lists the two pure second derivative bounds for
    # the height and for either traceless coordinate, respectively.
    d = amplitude(delta, interval(0))
    gtt, gqq, ztt, zqq = Fraction(0), 8*d, Fraction(0), 8*d
    rows = {}
    total_size = Fraction(0)
    for (m, ell), (rc, rs) in source.items():
        assert m >= 1 and m % 2 == 1 and ell >= 0 and (m, ell) != (1, 0)
        nu = 2*m
        omega = PI.times(2*ell) * k
        ar = interval(4-nu**2) - omega*omega
        ai = omega.times(4)
        inv = (ar*ar + ai*ai).inv()
        cr, ci = interval(rc), interval(-rs)
        pr, pj = (cr*ar + ci*ai)*inv, (ci*ar - cr*ai)*inv
        vfactor = interval(nu**2) - omega*omega
        vr = vfactor*pr - omega.times(2)*pj
        vi = vfactor*pj + omega.times(2)*pr
        hr = (pr - omega*pj).times(2*nu)
        hi = (pj + omega*pr).times(2*nu)
        data = [(cr, ci), (vr, vi), (hr, hi)]
        rows.setdefault(m, []).append((ell, [(fixed(x), fixed(y)) for x, y in data]))
        ga = amplitude(cr, ci)
        za = amplitude(vr, vi) + amplitude(hr, hi)
        total_size += ga + za
        freq = 2 * Fraction(22, 7) * ell
        gtt += ga*freq**2
        gqq += ga*nu**2
        ztt += za*freq**2
        zqq += za*(nu+2)**2
    assert len(source) <= 200 and total_size < 100 and abs(fixed(delta)) < Q
    return rows, fixed(delta), (gtt, gqq, ztt, zqq)


def interpolate_errors(bounds, nt, na):
    # Coordinate nodes enclose the true values up to this fixed-point budget.
    # Less than 200 complex products for each of three fields use scalar
    # approximations of width 2/Q, scalar amplitudes with total norm <100,
    # and at most two further multiplications by sines/cosines of norm one.
    # The individual product truncations each cost at most 1/Q.
    node_error = 100000
    e = []
    for tt, qq in [bounds[:2], bounds[2:]]:
        err = (tt/nt**2 + qq * (Fraction(22, 7)/(4*na))**2)/8
        e.append(node_error + ceil_div(Q*err.numerator, err.denominator))
    return e


def grid_rows(rows, delta, base, nt, na, times=None, angles_to_use=None):
    ms = sorted(set(rows) | {1})
    angles = []
    for i in (range(na+1) if angles_to_use is None else angles_to_use):
        sn = [sin_fixed(m*i, 2*na) for m in ms]
        cs = [cos_fixed(m*i, 2*na) for m in ms]
        s, c = sn[ms.index(1)], cs[ms.index(1)]
        a0 = fixed(interval(base * (Fraction(i, na)-1))) - mul(delta, mul(s, c))
        b0 = mul(delta, mul(c, c) - Q//2)
        angles.append((sn, cs, s, c, a0, b0))
    origin = fixed(interval(base-2))
    for j in (range(nt+1) if times is None else times):
        coeff = []
        for m in ms:
            entry = [2*delta if m == 1 else 0, 0, 0]
            for ell, values in rows.get(m, []):
                c, s = cos_fixed(2*ell*j, nt), sin_fixed(2*ell*j, nt)
                for h, (ar, ai) in enumerate(values):
                    entry[h] += mul(c, ar) - mul(s, ai)
            coeff.append(entry)
        out = []
        for sn, cs, s, c, a0, b0 in angles:
            g = origin
            v = h = 0
            for idx, (G, V, H) in enumerate(coeff):
                g += mul(sn[idx], G)
                v += mul(sn[idx], V)
                h += mul(cs[idx], H)
            out.append((g, a0 + mul(v, c) - mul(h, s),
                        2*j*Q//nt + b0 + mul(v, s) + mul(h, c)))
        yield out


def nearest(center, x):
    return center + 2*Q*((x-center+Q)//(2*Q))


def lower_ok(nodes, eg, ez):
    if all(g + eg <= 0 for g, _, _ in nodes):
        return True
    for cx, cy, radius in CIRCLES:
        x = nearest(cx, nodes[0][1])
        y = nearest(cy, nodes[0][2])
        valid = True
        for g, a, b in nodes:
            budget = radius - g - eg - 2*ez
            if budget < 0 or (a-x)**2 + (b-y)**2 > budget**2:
                valid = False
                break
        if valid:
            return True
    return False


def min_distance(center, lo, hi):
    c = nearest(center, (lo+hi)//2)
    return max(0, lo-c, c-hi)


def upper_ok(nodes, eg, ez):
    gs, aa, bb = zip(*nodes)
    low = min(gs)-eg
    if low < Q//12:
        return False
    amin, amax = min(aa)-ez, max(aa)+ez
    bmin, bmax = min(bb)-ez, max(bb)+ez
    for cx, cy, radius in CIRCLES:
        if low >= radius:
            continue
        dx = min_distance(cx, amin, amax)
        dy = min_distance(cy, bmin, bmax)
        if dx**2 + dy**2 >= (radius-low)**2:
            continue
        ax = sum(aa)//4
        ay = sum(bb)//4
        base_x, base_y = nearest(cx, ax), nearest(cy, ay)
        assert amax-amin < Q and bmax-bmin < Q
        for x in (base_x-2*Q, base_x, base_x+2*Q):
            dx = max(0, amin-x, x-amax)
            for y in (base_y-2*Q, base_y, base_y+2*Q):
                dy = max(0, bmin-y, y-bmax)
                if dx**2 + dy**2 >= (radius-low)**2:
                    continue
                # A single affine lower support for the Euclidean norm
                # works on the entire bilinear interpolation of this cell.
                vx, vy = ax-x, ay-y
                norm = isqrt(vx*vx+vy*vy)+1
                for g, a, b in nodes:
                    if (g-radius-eg-2*ez)*norm + vx*(a-x) + vy*(b-y) < 0:
                        return False
    return True


def certify(path, nt, na, depth=4):
    # Header: comparison direction, target coefficient, base trace.
    direction, target, base = path.read_text().splitlines()[0].removeprefix("# ").split()
    assert direction in ("lower", "upper")
    rows, delta, bounds = load_modes(path, interval(target), Fraction(base))
    eg, ez = interpolate_errors(bounds, nt, na)
    test = lower_ok if direction == "lower" else upper_ok
    pending = []
    base = Fraction(base)
    previous = None
    for j, current in enumerate(grid_rows(rows, delta, base, nt, na)):
        if previous is not None:
            for i in range(na):
                nodes = (previous[i], previous[i+1], current[i], current[i+1])
                if not test(nodes, eg, ez):
                    pending.append((j-1, i))
        previous = current
    initial = nt*na
    counts = [len(pending)]
    for _ in range(depth):
        if not pending:
            break
        nt *= 2
        na *= 2
        eg, ez = interpolate_errors(bounds, nt, na)
        children = []
        for j, i in pending:
            patch = list(grid_rows(rows, delta, base, nt, na, range(2*j,2*j+3), range(2*i,2*i+3)))
            for u in range(2):
                for v in range(2):
                    nodes = (patch[u][v], patch[u+1][v], patch[u][v+1], patch[u+1][v+1])
                    if not test(nodes, eg, ez):
                        children.append((2*j+u,2*i+v))
        pending = children
        counts.append(len(pending))
    print(direction, target, "initial cells", initial, "unresolved by level", counts,
          "first unresolved", pending[:1], "last errors (billionths)",
          ceil_div(10**9*eg, Q), ceil_div(10**9*ez, Q), flush=True)
    return not pending


if __name__ == "__main__":
    direction, nt, na = sys.argv[1:]
    ok = certify(DATA / ("corner_modes_" + direction + ".txt"), int(nt), int(na))
    raise SystemExit(0 if ok else 1)
