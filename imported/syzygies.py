#!/usr/bin/env python3
"""BHH:45 (PC-14356), topology supplement. Python >= 3.10, no dependencies.

The data below reproduce seed.dat in BHH45-OpenRSI.zip, in the published
order x1 y1 x2 y2 x3 y3 vx1 vy1 vx2 vy2 vx3 vy3. Use the original units.
Here a syzygy digit is the one-based index of the middle body.
Source: nkollias/Pinns-three-body-problem, 92b9b1d, baseline/results/orbits_A_BHH.csv.
"""
from fractions import Fraction
from math import isqrt

SEED = """45 3.0132164300044217 -0.14353032848748368 -0.4231848628369928
-0.009708189099675921 -0.0014138049291659142 0.1532385175871596 0.42459866776615873
-1.283185887094425 0.6254097223092829 1.6922413149117415 -0.5643322045995978
-0.40905542781731646 -0.06107751770968509"""

S = 10**55
N, ORDER = 1000, 23
Q_PAD, V_PAD = S//5000, S//500  # 2e-4 and 2e-3
PAIRS = ((1, 2), (2, 0), (0, 1))  # pair opposite body i (zero-based)


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


class I:
    """Closed [lo/S, hi/S]. Integer operations round out, including divisions."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi

    def __add__(x, y):
        return I(x.lo+y.lo, x.hi+y.hi)

    def __sub__(x, y):
        return I(x.lo-y.hi, x.hi-y.lo)

    def __mul__(x, y):
        p = x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi
        return I(min(p)//S, -(-max(p)//S))

    def scale(x, n, d=1):
        a, b = (x.lo, x.hi) if n >= 0 else (x.hi, x.lo)
        return I(a*n//d, -(-b*n//d))

    def inv(x):
        check(x.lo > 0, "separation")
        return I(S*S//x.hi, -(-S*S//x.lo))

    def sqrt(x):
        check(x.lo > 0, "square root")
        return I(isqrt(x.lo*S), isqrt(x.hi*S)+1)

    def sign(x):
        return int(x.lo > 0) - int(x.hi < 0)

    def pad(x, r):
        return I(x.lo-r, x.hi+r)

    def mag(x):
        return max(-x.lo, x.hi)

ZERO = I(0)


def decimal(s):
    f = Fraction(s)*S
    check(f.denominator == 1, "decimal not on grid")
    return I(f.numerator)


def delta(q, i, j):
    return q[2*j]-q[2*i], q[2*j+1]-q[2*i+1]


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def cross(u, v):
    return u[0]*v[1]-u[1]*v[0]


def jet(z, h, order):
    """Normalized coefficients of the trajectory at step time h*s."""
    c = [z]
    series = [([], [], []) for _ in PAIRS]
    for n in range(order):
        a = [ZERO]*6
        for (i, j), (r, w, g) in zip(PAIRS, series):
            r.append(delta(c[n], i, j))
            w.append(sum((dot(r[jj], r[n-jj]) for jj in range(n+1)), ZERO))
            # g=w^(-3/2). Match powers in 2*w*g' + 3*w'*g = 0.
            if n == 0:
                g.append((w[0]*w[0].sqrt()).inv())
            else:
                u = sum(((w[k]*g[n-k]).scale(-2*n-k) for k in range(1, n+1)), ZERO)
                g.append((u*w[0].inv()).scale(1, 2*n))
            for d in (0, 1):
                force = sum((r[k][d]*g[n-k] for k in range(n+1)), ZERO)
                a[2*i+d] = a[2*i+d]+force
                a[2*j+d] = a[2*j+d]-force
        c.append([(h*v).scale(1, n+1) for v in c[n][6:]+a])
    return c


def step(z, h):
    # The tube test excludes collisions and bounds every intermediate state.
    box = [x.pad(S//125 if i<6 else S//10) for i, x in enumerate(z)]
    b = jet(box, h, ORDER)
    slab = [x+I(0, S)*v for x, v in zip(z, b[1])]
    check(all(u.lo<v.lo and v.hi<u.hi for u, v in zip(box, slab)), "tube")
    # Taylor theorem: the last coefficient is evaluated on the whole box.
    c = jet(z, h, ORDER-1)+[b[ORDER]]
    return [sum(col, ZERO) for col in zip(*c)], slab, c


def area(z):
    return cross(delta(z, 0, 1), delta(z, 0, 2))


def identify(z):
    """Test on a whole slab, including any possible syzygy."""
    check(area(z).sign() == 0, "missing event candidate")
    d = (cross(delta(z[6:], 0, 1), delta(z, 0, 2)) +
         cross(delta(z, 0, 1), delta(z[6:], 0, 2)))
    check(d.sign(), "possible grazing")
    # At collinearity the two vectors from the middle body point apart.
    m = [i+1 for i, (j, k) in enumerate(PAIRS)
         if dot(delta(z, i, j), delta(z, i, k)).hi < 0]
    check(len(m)==1, "undecided middle body")
    return d.sign(), m[0]


def count(slabs):
    """Merge contiguous candidate slabs. Each block needs one strict sign change."""
    prev = area(slabs[0]).sign()
    check(prev and area(slabs[-1]).sign()==prev, "endpoints")
    event, word = None, []
    for z in slabs:
        side = area(z).sign()
        if side == 0:
            current = identify(z)
            check(event is None or current==event, "inconsistent block")
            event = current
        elif event:
            check(side == -prev and side == event[0], "no crossing")
            word.append(event[1])
            event, prev = None, side
        else:
            check(side == prev, "disconnected signs")
    return ''.join(map(str, word))


def root_cell(c, h, i):
    """One crossing in cell i. Enclose its time for the decimal data only."""
    a, b = 0, S
    left = area(c[0]).sign()
    for _ in range(40):
        m = (a+b)//2
        y = c[-1][:6]
        for row in reversed(c[:-1]):
            y = [x+v*I(m) for x, v in zip(row, y)]
        sg = area(y).sign()
        if not sg:
            break
        if sg==left:
            a = m
        else:
            b = m
    t = h*I(i*S+a, i*S+b)
    grid = 10**12
    lo, hi = t.lo*grid//S, -(-t.hi*grid//S)
    check(hi-lo<=1, "time enclosure too wide")

    def fmt(n):
        return f"{n//grid}.{n%grid:012d}"

    return fmt(lo), fmt(hi)


def padded(z):
    return [x.pad(Q_PAD if j<6 else V_PAD) for j, x in enumerate(z)]


def compare(slabs, h, direction):
    """Propagate Euclidean position and velocity error bounds from one end."""
    r = v = decimal("1e-10")
    for box in slabs:
        # ||D acceleration||_2 <= 6 / (minimum pair distance)^3.
        w = I(min(dot(d, d).lo for d in (delta(box, i, j) for i, j in PAIRS)))
        check(w.lo > decimal("0.27").lo**2//S, "small separation")
        k = (w*w.sqrt()).inv().scale(6)
        # On an initial subinterval up to a putative first exit, the sup
        # errors satisfy R <= r + h*V and V <= v + h*k*R. Strict bounds
        # below both padding radii exclude such an exit.
        r = (r+h*v)*(I(S)-h*h*k).inv()
        v = v+h*k*r
        check(r.hi < Q_PAD and v.hi < V_PAD, "comparison radius")
    print(direction, "half, q and v error bounds in units of 1e-6:",
          -(-r.hi*10**6//S), -(-v.hi*10**6//S))


def run():
    label, t, *data = SEED.split()
    check(label == "45" and len(data) == 12, "seed")
    z = z0 = list(map(decimal, data))
    h = decimal(t).scale(1, N)
    check(h.lo == h.hi and N%2 == 0, "time grid")
    # Given the endpoint A bounds of 4.4e-12 and 2.7e-13, its per-coordinate
    # discrepancy at time T is < 4.4e-12 + 20*2.7e-13 + 1e-12. Thus 1e-10
    # bounds each 6-vector error at both ends. See README for the argument.
    # A has a slightly different period. Control the small time overhang at
    # either end by a tube around the starting data, with |f_j| < 20.
    tiny = [x.pad(S//10**6) for x in z0]
    check(all(x.mag()<20*S for x in jet(tiny, I(S), 1)[1]), "initial speed")
    check(area(tiny).sign()!=0, "near-start crossing")
    slabs, roots = [],[]
    for i in range(N):
        end, box, c = step(z, h)
        slabs.append(box)
        check(area(end).sign()!=0, "root on mesh")
        if area(z).sign()!=area(end).sign():
            sign, middle = identify(box)
            roots.append((*root_cell(c, h, i), sign, middle))
        z = end
    check(max((x-y).mag() for x, y in zip(z, z0))<S//10**12, "closure error")
    print("Decimal seed: infinity-norm return error < 1e-12 (no exact closure assumed)")
    word = count(slabs)
    check(word==''.join(str(e[-1]) for e in roots), "root count")
    print("Lower time      Upper time      sign(D')  middle")
    for lo, hi, sign, middle in roots:
        print(f"{lo}  {hi}     {sign:+d}       {middle}")
    print("Decimal syzygy sequence:", word)
    wide = list(map(padded, slabs))
    compare(wide[:N//2], h, "Forward")
    compare(wide[N//2:][::-1], h, "Backward")
    check(count([padded(z0)]+wide+[padded(z)])==word and word=="23"*4, "word mismatch")
    print("Endpoint A, conditional on the state and period bounds in README:")
    print("eight transverse syzygies, sequence", word, "=> a^4 up to orientation and labelling")

if __name__ == "__main__":
    run()
