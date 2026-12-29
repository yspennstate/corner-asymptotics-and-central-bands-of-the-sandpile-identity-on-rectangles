"""Integer certificates for the continuum rectangle-front bounds. Standard library only."""
from fractions import Fraction
from functools import lru_cache
from math import isqrt

GUARD = 10**48
SCALE = 10**12


def ceil_div(a, b):
    return -(-a // b)


class Interval:
    """Endpoints represent multiples of 1/GUARD. Each operation rounds outward."""
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @classmethod
    def rational(cls, p, q=1):
        return cls(p * GUARD // q, ceil_div(p * GUARD, q))

    def __add__(self, b):
        return Interval(self.lo + b.lo, self.hi + b.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        ends = (self.lo*b.lo, self.hi*b.lo, self.lo*b.hi, self.hi*b.hi)
        return Interval(min(ends)//GUARD, ceil_div(max(ends), GUARD))

    def inv(self):
        assert self.lo > 0
        return Interval(GUARD**2 // self.hi, ceil_div(GUARD**2, self.lo))

    def times(self, p, q=1):
        return self * Interval.rational(p, q)

    def approx(self):
        result = self.lo * SCALE // GUARD
        assert self.hi * SCALE <= (result + 2) * GUARD
        return result


ONE = Interval.rational(1)


def atan_inverse(a):
    terms = [Fraction((-1)**j, (2*j + 1)*a**(2*j + 1)) for j in range(51)]
    ends = sorted((sum(terms[:-1]), sum(terms)))
    return Interval(Interval.rational(ends[0].numerator, ends[0].denominator).lo,
                    Interval.rational(ends[1].numerator, ends[1].denominator).hi)


PI = atan_inverse(5).times(16) - atan_inverse(239).times(4)
assert 3*GUARD < PI.lo < PI.hi < 4*GUARD


@lru_cache(maxsize=None)
def quarter_sine(a, den):
    assert 0 <= 2*a <= den
    x = PI.times(a, den)
    x2 = x*x
    term = total = x
    for j in range(1, 23):
        term = -(term*x2).times(1, (2*j)*(2*j+1))
        total = total + term
    # The first omitted term is at most 2^47/47! < 10^-40.
    return total + Interval(-GUARD//10**40, GUARD//10**40)


def sine(a, den):
    a %= 2*den
    sign = 1
    if a >= den:
        a -= den
        sign = -1
    if 2*a > den:
        a = den-a
    s = quarter_sine(a, den)
    return s if sign == 1 else -s


def exp_minus(x):
    # exp(-x/128), followed by seven squarings.
    assert x.lo >= 0 and x.hi <= 64*GUARD
    z = x.times(-1, 128)
    term = total = ONE
    for j in range(1, 33):
        term = (term*z).times(1, j)
        total = total+term
    #  e^(1/2) 2^-33 / 33! < 10^-40.
    total = total + Interval(-GUARD//10**40, GUARD//10**40)
    for _ in range(7):
        total = total*total
    return total


def root_upper(a):
    # SCALE times an upper bound for sqrt(2a/SCALE).
    v = 2*a*SCALE
    return isqrt(v) + int(isqrt(v)**2 != v)


def upper_certificate():
    bins, slices, iterations = 512, 9, 32
    h = Fraction(2, 25)
    step = SCALE*h.numerator//h.denominator
    odds = range(1, 96, 2)
    sin_rows, weight_rows = [], []
    for k in odds:
        z = PI.times(k*h.numerator, h.denominator)
        exp = exp_minus(z)
        inv_cosh = (exp.times(2)) * (ONE+exp*exp).inv()
        factor = PI.times(k).inv().times(2)*inv_cosh
        sin_rows.append([sine(k*j, 2*bins).approx() for j in range(1, bins+1)])
        cosine = [sine(bins+k*j, 2*bins) for j in range(bins+1)]
        weight_rows.append([(factor*(c-d)).approx() for c,d in zip(cosine, cosine[1:])])

    # All traces are bounded by 1, and their sums by 2. The sine-series tail is
    # at most 4 exp(-97*pi*h)/(1-exp(-2*pi*h)). The rounded products below
    # have error at most (len(odds)*(4*bins+12)+1)/SCALE.
    tail = exp_minus(PI.times(97*h.numerator, h.denominator)).times(4)
    tail = tail*(ONE-exp_minus(PI.times(2*h.numerator, h.denominator))).inv()
    margin = ceil_div(tail.hi*SCALE, GUARD) + len(odds)*(4*bins+12)+1
    table = [[SCALE//4]*bins for _ in range(slices+1)]
    table[0] = [ceil_div(SCALE*j*(2*bins-j), (2*bins)**2) for j in range(1,bins+1)]
    table[-1] = [0]*bins  # 9h=0.72>1/sqrt(2).

    def apply_caps():
        for i in range(1, slices+1):
            velocity = max(0, root_upper(max(table[i-1]))-step)
            cap = ceil_div(velocity**2, 2*SCALE)
            table[i] = [min(cap, v) for v in table[i]]

    apply_caps()
    for _ in range(iterations):
        old = table[:]
        for i in range(1,slices):
            data = [a+b for a,b in zip(old[i-1],old[i+1])]
            coeffs = [sum(v*w for v,w in zip(data, weights))//SCALE for weights in weight_rows]
            assert max(map(abs,coeffs)) <= 4*SCALE
            values = [0]*bins
            for c, row in zip(coeffs,sin_rows):
                for j,v in enumerate(row):
                    values[j] += c*v
            # A harmonic extension of symmetric, increasing half-traces is
            # increasing to the center. Take a nondecreasing upper step trace.
            high = 0
            for j,val in enumerate(values):
                high = max(high, min(old[i][j],val//SCALE+margin))
                values[j] = high
            table[i] = values
        apply_caps()
    best,i = min((step*i + root_upper(max(row)), i) for i,row in enumerate(table))
    print('upper: slice, step, scaled upper bound, scale, iterations, bins =',
          i, h, best, SCALE, iterations, bins)
    assert best < 700*SCALE//1000


def lower_certificate():
    g = Fraction(147, 250)
    coeffs = (1000,-1120,804,-608,316)  # divide by 1000
    bins = 512
    moment = Interval.rational(0)
    transverse, profile = [], []
    for idx,c in enumerate(coeffs):
        k=2*idx+1
        freq=PI.times(k)
        z=freq.times(g.numerator,g.denominator)
        den=(ONE-exp_minus(z.times(2))).inv()
        inv_sinh=exp_minus(z).times(2)*den
        moment=moment+(inv_sinh*freq.inv()*freq.inv()).times(4*c,1000)
        transverse.append([sine(k*j,2*bins).approx() for j in range(bins+1)])
        profile.append([(exp_minus(z.times(bins-i,bins)) *
                         (ONE-exp_minus(z.times(2*i,bins))) * den).approx()
                        for i in range(bins+1)])
    weights = [1]+[2]*(bins-1)+[1]
    total = 0
    err = 32*1000*SCALE
    for i,wi in enumerate(weights):
        row = [err]*(bins+1)
        for c,pr,tr in zip(coeffs,profile,transverse):
            ci = c*pr[i]
            for j,sy in enumerate(tr):
                row[j] += ci*sy
        total += wi*sum(wj*max(0,v) for wj,v in zip(weights,row))
    # Bilinear interpolation of the smooth test function has pointwise error
    # bounded by (dx^2+dy^2)/8 times a bound for each pure second derivative.
    second = sum(abs(c)*(2*j+1)**2 for j,c in enumerate(coeffs))*Fraction(22,7)**2/1000
    interp_err = second*(g**2+Fraction(1,4))/(8*bins**2)
    mass = g*(Fraction(total,4*bins**2 *1000*SCALE**2)+interp_err)
    lower_moment = Fraction(moment.lo,GUARD)
    print('lower: candidate, moment lower (millionths), positive integral upper (millionths) =',
          g, (10**6*lower_moment).__floor__(), (10**6*mass).__ceil__())
    assert lower_moment > mass


if __name__ == '__main__':
    lower_certificate()
    upper_certificate()
