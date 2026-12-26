"""Verify the five exclusions using outward integer bounds only."""
from functools import lru_cache
from math import isqrt

S = 10**16
PI = 31415926535897932
TICKS = 4096
# Units per degree for a single run. Multiplying by n keeps grid angles exact.
D = 0
ENDS = [0,20,44,49,52,54,56,57,58,59,60,61,62,63,64,66,68,70,74,78,90]
WIDTH = [0,77,92,96,98,101,104,106,107,109,111,113,115,117,120,124,128,133,140,148]
SHIFT = [0,5,12,12,17,22,25,25,25,25,25,25,25,25,25,25,25,25,25,25]


@lru_cache(maxsize=40000)
def sin0(j):
    """Return an approximation with absolute error < 64 units."""
    j %= 360*D
    sign = 1
    if j >= 180*D:
        j -= 180*D
        sign = -1
    if j > 90*D:
        j = 180*D - j
    x = j*PI//(180*D)
    term = value = x
    for i in range(1, 12):
        term = (term*x*x)//(S*S*2*i*(2*i+1))
        value += (-1)**i * term
    return sign*value


def low(a, b):
    """Lower bound times S for sine on a closed interval."""
    if a + (270*D-a) % (360*D) <= b:
        return -S
    return max(-S, min(sin0(a), sin0(b))-64)


@lru_cache(maxsize=20000)
def positive(j):
    """Sine bounds in [0,90] degrees."""
    s = sin0(j)
    return max(0, s-64), min(S, s+64)


def times(a, b):
    """Product of nonnegative intervals at scale S."""
    return a[0]*b[0]//S, (a[1]*b[1]+S-1)//S


def lower_product(bounds, v):
    return bounds[0]*v if v >= 0 else bounds[1]*v


def peak(q):
    """Lower bound for the continuous squared displacement at fixed q."""
    if 5*q >= 4*S:
        return 4*q
    return 4*S - 2*q + q*q//(4*(S-q))


def certify(n):
    global D
    exact_grid = n < 33
    D = TICKS * n
    sin0.cache_clear()
    positive.cache_clear()
    ends, widths = ENDS, WIDTH
    # eps = e / S bounds (pi/n)^2 for the continuous relaxation,
    # and there is no error penalty on the exact discrete orbit.
    e = 0 if exact_grid else S*91//10000
    grid = [360*TICKS*j for j in range(1, n)] if exact_grid else []
    coef = [(S-sin0(90*D+t)-64, S-sin0(90*D+2*t)-64) for t in grid]

    @lru_cache(maxsize=10000)
    def radii(a, b):
        sa = positive(a)[0], positive(b)[1]
        ca = positive(90*D-b)[0], positive(90*D-a)[1]
        x, y = times(sa, sa)
        if exact_grid:
            denom = max((2*(c*q+f*(S-q)))//S
                        for c, f in coef for q in [x if c >= f else y])
        else:
            m = 3*S if 3*x <= 2*S <= 3*y else min(peak(x), peak(y))
            denom = m - (e*(4*S-3*x)+S-1)//S
        if not (2*S < denom <= 4*S):
            raise ArithmeticError((a, b, denom))
        return sa, ca, isqrt(S**3//denom)+1

    def gain(t, p, q, u, U, v, V):
        # t is even in ticks. The coefficient sin(t) in the second
        # product is replaced by its absolute value, changing the phase.
        x = lower_product(positive(min(t, 360*D-t)//2), low(u+t//2, U+t//2))
        z = min(t, 360*D-t)
        phase = t if t <= 180*D else t+180*D
        y = lower_product(positive(min(z, 180*D-z)), low(v+phase, V+phase))
        return lower_product(p, 4*x-e*S) + lower_product(q, 4*y-4*e*S) > 0

    def impossible(a, A, b, B, u, U, v, V):
        sa, ca, R = radii(a, A)
        sb, cb, T = radii(b, B)
        p, q = times(sa, sb), times(ca, cb)
        dot = (lower_product(p, low(u+90*D, U+90*D))
               + lower_product(q, low(v+90*D, V+90*D)))
        if (R*R+T*T)*S*S - 2*R*T*min(0, dot) < S**4:
            return True
        if n*U < (n-1)*180*D and n*V < (n-2)*180*D:
            return True
        if exact_grid:
            return any(gain(t, p, q, u, U, v, V) for t in grid)
        # Only a choice of trial angles. Validity uses gain(), not
        # the quality of the minimizer of this finite list.
        m, k = (u+U)//2, (v+V)//2
        t0 = min(range(2, 360, 6), key=lambda t:
                 (p[0]+p[1])*sin0(m+(t+90)*D)
                 + (q[0]+q[1])*sin0(k+(2*t+90)*D))
        angles = (t0*D, 180*D, 180*D-m, 360*D-2*m, (t0-3)*D, (t0+3)*D)
        for t in angles:
            t -= t % 2
            if 0 < t < 360*D and gain(t, p, q, u, U, v, V):
                return True
        return False

    totals = [0]*5
    def verify(w, i, j, minu, maxu, v1, v2):
        start = (ends[i], ends[i+1], ends[j], ends[j+1], minu, maxu, v1, v2)
        stack = [[a*D for a in start]]
        while stack:
            x = stack.pop()
            totals[w] += 1
            if impossible(*x):
                continue
            ix = [k for k in range(0, 8, 2) if x[k+1]-x[k] >= 2]
            if not ix:
                raise ValueError(('unchecked', n, w, i, j, x, D))
            k = max(ix, key=lambda k: (2 if k < 4 else 1)*(x[k+1]-x[k]))
            y = x.copy()
            x[k+1] = y[k] = (x[k+1]+x[k])//2
            stack.extend([x, y])

    def outside(kind, i, j, u, U, first, last):
        verify(kind, i, j, u, U, 0, first)
        verify(kind, i, j, u, U, last, 360)

    for i in range(len(widths)):
        for j in range(i+1):
            a, b = widths[i], widths[j]
            p, q = SHIFT[i], SHIFT[j]
            if j == 0:
                outside(0, i, j, 0, 180, 120+p, 240-p)
                continue
            verify(1, i, j, 0, max(a, b), 0, 360)
            outside(2, i, j, 0, min(180, 360-a-b), 120+p+q, 240+p+q)
            if a+b <= 180:
                outside(3, i, j, a+b, 180, 120-p-q, 240-p-q)
            if min(a, b) < 90:
                s = abs(p-q)
                outside(4, i, j, 0, 180-min(a,b), 120+s, 240-s)
    print('PASS', n if exact_grid else '>=33', *totals, flush=True)
    radii.cache_clear()


if __name__ == '__main__':
    for order in range(33, 16, -1):
        certify(order)

