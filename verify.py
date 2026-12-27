#!/usr/bin/env python3
"""Finite algebra checks for the manuscript. Python 3.8+, standard library only.

All equalities and certified inequalities use integers or rational arithmetic.
There is no access to a network, database, installed CAS or local research cache.
The checks do not prove automorphic transfers, analytic continuation, prime
number theorems, descent or novelty.  See README.md for verification scope.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial


def check(predicate, description):
    """Checks remain active even under python -O."""
    if not predicate:
        raise AssertionError(description)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def sub(u, v):
    return tuple(x - y for x, y in zip(u, v))


def basis(n):
    return [tuple(int(j == i) for i in range(n)) for j in range(n)]


def tensor(left, right):
    return [add(u, v) for u in left for v in right]


def square(weights, symmetric):
    pairs = combinations_with_replacement if symmetric else combinations
    return [add(u, v) for u, v in pairs(weights, 2)]


def adjoint(weights):
    ans = [sub(u, v) for u in weights for v in weights]
    ans.remove((0,) * len(weights[0]))
    return ans


def endomorphisms(weights):
    return [sub(u, v) for u in weights for v in weights]


def multiply(left, right):
    result = Counter()
    for u, c in left.items():
        for v, d in right.items():
            result[add(u, v)] += c * d
    return Counter({u: c for u, c in result.items() if c})


def char_identities():
    # Laurent monomials of arbitrary eigenvalues, with multiplicities.
    w = basis(3)
    b = adjoint(w)
    s2 = square(w, True)
    lhs = square(b, True)
    check(len(lhs) == 36 and Counter(lhs) == Counter(endomorphisms(s2)),
          "Sym^2(Ad_3) = End(Sym^2 std_3)")
    x = Counter(endomorphisms(w))
    zero = (0, 0, 0)
    det = (1, 1, 1)
    y2 = Counter()
    for u in tensor(tensor(w, w), w):
        y2[sub(u, det)] += 1
        y2[sub(det, u)] += 1
    h = multiply(x, x)
    h.update(x)
    h.subtract(y2)
    check(+h == Counter(lhs) and not -h, "x^2+x-2y")

    # Discriminant divided by determinant squared, computed in two ways.
    vander = Counter({tuple(-2 for _ in w): 1})
    for u, v in combinations(w, 2):
        for _ in range(2):
            vander = multiply(vander, {u: 1, v: -1})
    disc = multiply(x, x)
    disc.update({u: 18 * c for u, c in x.items()})
    disc.subtract({u: 4 * c for u, c in y2.items()})
    disc[zero] -= 27
    check(dict(vander) == {u: c for u, c in disc.items() if c},
          "Vandermonde discriminant")
    w4 = basis(4)
    l2 = square(w4, False)
    ad4 = adjoint(w4)
    check(Counter(square(l2, False)) == Counter(add((1,) * 4, u) for u in ad4),
          "exterior square of exterior square")
    # Sym^2(U+1) = Sym^2(U) + U + 1.
    u = basis(5)
    t = u + [(0,) * 5]
    check(Counter(square(t, True)) == Counter(square(u, True) + t),
          "removal of rank-one summand")
    print("PASS  character identities and discriminant, exact Laurent coefficients")


def local_bounds():
    d = lambda n: F(1, 2) - F(1, n * (n + 1) // 2 + 1)
    lrs = lambda n: F(1, 2) - F(1, n * n + 1)
    check(d(8) / 2 == F(35, 148) < lrs(8) / 2 == F(63, 260) < d(3),
          "adjoint exponents")
    check(d(5) == F(7, 16) < lrs(5) == F(6, 13), "rank five")
    check(d(6) == F(5, 11) < lrs(6) == F(35, 74), "rank six")
    check(d(4) == F(9, 22) and d(6) / 2 == F(5, 22), "rank four")
    check(4 * (d(8) / 2) == F(35, 37) < 1, "prime power cutoff")
    # For R>=4, (R-1-1/R)/R >= 1/2 and (|z|^2-1)/R^2 >=3/16.
    check(1 - F(1, 4) - F(1, 16) > F(1, 2)
          and F(1, 4) - F(1, 16) == F(3, 16)
          and F(16, 3)**2 < 256 == 4**4, "rank three trace domination")
    # Sum of five secondary magnitudes divided by RS for R>=S>=4.
    check(F(1, 16) + F(2, 16) + F(1, 16) + F(1, 256) < F(1, 2),
          "rank four trace domination")
    check(1 + 3**2 + 5**2 == 35 and 1 - F(1, 35) == F(34, 35),
          "rank two amplifier")
    print("PASS  exponent arithmetic, trace bounds, higher-power exponent 35/37")


def G(a):
    return a**4 - 6*a**3 + 12*a**2 - 32*a + 24


def bval(a):
    return a*(9-2*a)/(4-a)


def mass(a):
    return a*(3-a)**3/(4-a)


def fval(x):
    return (x*x + 18*x - 27)/8


def probability(a):
    b = bval(a)
    pa = (b-2)/(a*a*(b-a*a))
    pb = (2-a*a)/(b*(b-a*a))
    return 1-pa-pb, pa, pb


def density_identities():
    # Exact interpolation. In the single-form square completion, after multiplication by 4(4-a)^2,
    # degrees in (a,x,y) are at most (6,2,1).
    # For the mean residual, clear denominators with
    # 8*a^2*b*(b-a^2)*(2*a-9)*(4-a)^2, before substituting b(a)
    # and clearing any residual powers of 4-a. Degree <= 14 suffices.
    for j in range(20):
        a = F(41+j, 64)
        b = bval(a)
        for x, y in product(map(F, (0, 1, 4)), map(F, (-1, 2))):
            disc = x*x + 18*x - 8*y - 27
            q = x*x + a*a*x - 2*a*y
            check(q == a*disc/4 + (1-a/4)*(x-b)**2 + mass(a),
                  "completed square")
        # Quotient rule, both sides cleared by the same nonzero denominator.
        n = (a*a-2*a+2)*(4-a)
        d = a*(3-a)**3
        dn = (2*a-2)*(4-a) - (a*a-2*a+2)
        dd = (3-a)**2*(3-4*a)
        check(n*dd-dn*d == (3-a)**2*G(a), "derivative numerator")
        p0, pa, pb = probability(a)
        check(p0 + pa + pb == 1 and pa*a*a + pb*b == 1
              and pa*a**4 + pb*b*b == 2, "first two x moments")
        check(pa*a**3 + pb*fval(b) - 1 == G(a)/(2*a*a*(2*a-9)),
              "third moment residual")
        check(64*(b**3-fval(b)**2) == (b-1)*(9-b)**3,
              "boundary can be perturbed")
    print("PASS  square completion, derivative, mass identities, boundary perturbation")


def density_certificate():
    left, right = F(19, 20), F(24, 25)
    check(G(left) > 0 > G(right), "root bracket")
    # Upper bound on G' on the entire bracket.
    check(4*right**3 - 18*left**2 + 24*right - 32 < 0, "simple unique root")
    for _ in range(88):
        mid = (left + right)/2
        if G(mid) > 0:
            left = mid
        else:
            right = mid
    check(G(left) > 0 > G(right), "refined bracket")
    check(F("0.95455418118619") < left < right < F("0.95455418118620"),
          "root decimal")
    # Independent endpoint operations, positive factors only.
    lo_m = left*(3-right)**3/(4-left)
    hi_m = right*(3-left)**3/(4-right)
    lo_c = 1 - (1 + (1-left)**2)/lo_m
    hi_c = 1 - (1 + (1-right)**2)/hi_m
    check(F("0.6264210595") < lo_c < hi_c < F("0.6264210596"),
          "certified constant")
    check(2*lo_c-1 > F("0.25284"), "simultaneous density")
    lo_b = left*(9-2*right)/(4-left)
    hi_b = right*(9-2*left)/(4-right)
    check(right**2 < 1 < 2 < lo_b < hi_b < 9, "feasible boundary")
    gap_l, gap_h = lo_b-right**2, hi_b-left**2
    pa_l = (lo_b-2)/(right**2*gap_h)
    pa_h = (hi_b-2)/(left**2*gap_l)
    pb_l = (2-right**2)/(hi_b*gap_h)
    pb_h = (2-left**2)/(lo_b*gap_l)
    check(0 < pa_l < pa_h and 0 < pb_l < pb_h and pa_h+pb_h < 1,
          "all masses strictly positive")
    check(F("0.18624") < pa_l < pa_h < F("0.18625")
          and F("0.37357") < pb_l < pb_h < F("0.37358")
          and F("0.44017") < 1-pa_h-pb_h < 1-pa_l-pb_l < F("0.44018"),
          "extremal masses")
    print("PASS  0.6264210595 < c_* < 0.6264210596, positive extremal masses")


def coset_example():
    # Finite sanity test, not the proof for arbitrary finite groups.
    group = list(permutations(range(4)))
    unit = group[0]

    def compose(x, y):
        return tuple(x[i] for i in y)

    def inverse(x):
        return tuple(x.index(i) for i in range(4))

    def conj(x, h):
        return compose(inverse(x), compose(h, x))

    for g in group:
        H = {unit}
        t = g
        while t != unit:
            H.add(t)
            t = compose(t, g)
        reps = {min(compose(x, u) for u in H) for x in group}
        cl = {conj(x, g) for x in group}
        centralizer = sum(conj(x, g) == g for x in group)
        check(len(reps)*len(H) == factorial(4) == centralizer*len(cl),
              "index and orbit")
        for h in group:
            count = sum(conj(x, h) == g for x in reps)
            check(count*len(H) == (centralizer if h in cl else 0),
                  "Frobenius multiplicity")
    print("PASS  all 576 ordered pairs in S_4 for the coset multiplicity example")


def trace_examples():
    """Check the finite-group endpoint construction in specified small fields."""
    for d, ell, z, m, scalar in [(2, 13, 12, 6, 4), (3, 19, 7, 9, 4),
                                  (4, 17, 4, 8, 2), (5, 11, 3, 10, 2)]:
        roots = [pow(z, j, ell) for j in range(d)]
        scalars = {pow(scalar, j, ell) for j in range(m)}
        check(pow(z, d, ell) == 1 and len(set(roots)) == d, "d distinct roots")
        check(pow(scalar, m, ell) == 1 and len(scalars) == m
              and set(roots) <= scalars, "central scalars")
        matrices = set()
        nonzero = 0
        for s, i, j in product(scalars, range(d), range(d)):
            columns = tuple(((a+i) % d, s*roots[a*j % d] % ell) for a in range(d))
            matrices.add(columns)
            nonzero += (sum(v for a, (b, v) in enumerate(columns) if a == b) % ell != 0)
        check(len(matrices) == m*d*d and nonzero == m, "finite trace mass")
    print("PASS  sharp trace examples in dimensions 2, 3, 4, 5")


class Polynomial(dict):
    """Small integer polynomials in the two coordinates (t, lambda)."""

    def __add__(self, other):
        coeff = Counter(self)
        coeff.update(poly(other))
        return Polynomial({u: v for u, v in coeff.items() if v})

    __radd__ = __add__

    def __mul__(self, other):
        return Polynomial(multiply(self, poly(other)))

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1)*other

    def __rsub__(self, other):
        return other + (-1)*self

    def value(self, t, lam, dt=0, dl=0):
        return sum(v * (i if dt else 1) * (j if dl else 1)
                   * t**(i-dt) * lam**(j-dl)
                   for (i, j), v in self.items() if i >= dt and j >= dl)


def poly(x):
    return Polynomial({(0, 0): x}) if isinstance(x, int) else x


def pair_certificate():
    t, lam = Polynomial({(1, 0): 1}), Polynomial({(0, 1): 1})
    h = 4-t
    # b = t*b0/h, c = t*c0/h. Clear the second and third moments.
    b0 = (9-2*t)*(1-lam)
    c0 = b0+lam*t*h
    e1 = ((4-lam)*h-2*t*b0)*c0-h*(t*h-b0)
    e2 = 27*h*(2*t*c0-(lam+1)*h)-t*b0*(24*t*c0-h*(t*t-8*t+18))
    t0, l0 = F("1.166961187113096"), F("0.272291078950557")
    radius, margin = F(1, 10**13), F(1, 1000)
    check(2*radius*42*10**5*F(6, 5)**5 < margin, "variation of derivatives")
    for i, (f, bounds) in enumerate([(e2-13*e1, (220, 9)), (e2-10*e1, (18, 179))]):
        check(max(sum(u) for u in f) <= 7 and sum(map(abs, f.values())) < 10**5,
              "degree and coefficient norm")
        check(abs(f.value(t0, l0)) < radius, "central residual")
        row = 0
        for j, lower in enumerate(bounds):
            d = f.value(t0, l0, 1-j, j)
            check(lower < d < lower+1, "Jacobian bracket")
            row += abs(int(i == j)-d/200)+margin/200
        check(row < F(1, 4) and row*radius+radius/200 < radius, "contraction")
    # Outward bounds by monotonicity of the individual positive factors.
    u, v, w, z = t0-radius, t0+radius, l0-radius, l0+radius
    check(1 < u < v < F(6, 5) and 0 < w < z < 1, "coordinate box")
    bl, bh = u*(9-2*v)*(1-z)/(4-u), v*(9-2*u)*(1-w)/(4-v)
    cl, ch = bl+w*u*u, bh+z*v*v
    pl, ph = (4-v)/(8*v*(1-w*w)), (4-u)/(8*u*(1-z*z))
    check(1 < bl < bh < cl < ch < 3 and 0 < pl < ph, "boundary points")
    check(F(27, 8)-ph*bh*bh > 2 and
          4*(F(1, 8)+pl*(1-z))*(F(9, 4)-2*ph*bh) > F(13, 10),
          "positive bad-set threshold and global nonnegativity")
    ml, mh = 1/(v*v*ch), 1/(u*u*cl)
    rl, rh = (2-mh*(ch+v*v))/bh, (2-ml*(cl+u*u))/bl
    check(0 < ml < mh < F(1, 2) and 0 < rl < rh < F(1, 2), "pair masses")
    lo, hi = F("0.26786144690"), F("0.26786144691")
    check(lo < 1-mh-rh < 1-ml-rl < hi, "pair constant from masses")
    # Independently enclose the dual objective.
    nl = 4*(pl+F(1, 8))+2*(F(9, 4)-2*ph*bh)-2-2*ph*z
    nh = 4*(ph+F(1, 8))+2*(F(9, 4)-2*pl*bl)-2-2*pl*w
    check(0 < nl < nh and lo < 1-nh/(F(27, 8)-ph*bh*bh)
          < 1-nl/(F(27, 8)-pl*bl*bl) < hi, "pair constant from majorant")
    check(F(265759, 992152) < lo < hi < F(34, 35)+F("0.6264210595")-1,
          "previous certificate and exceptional cases")
    # Test both coefficient identities in the two-point completion directly.
    for t, lam in product((u, t0, v), (w, l0, z)):
        p = (4-t)/(8*t*(1-lam*lam))
        b = t*(9-2*t)*(1-lam)/(4-t)
        check(p+F(1, 8)-p*lam*lam == 1/(2*t)
              and F(9, 4)-2*p*b-2*p*lam*b == t/2, "two-square coefficients")


def simultaneous_density():
    # Retain the simpler rational specialization as an independent lower bound.
    check(4*(8523-1683)*17696 > 18816**2, "global nonnegativity")
    # Interpolation of a quadratic in x_1 and quartic in t=sqrt(x_2).
    for x, t in product(map(F, (0, 1, 3)), map(F, (0, 1, 2, 3, 4))):
        z = t*t
        p = 8523*(x*x+z*z) + 17696*(x+z) - 18816*(fval(x)+t**3) - 3366*x*z
        certificate = (F(1984304, 51) + 6171*(x-F(1120, 561)-3*z/11)**2
                       + 8064*z*(t-F(7, 6))**2)
        check(p == certificate, "bad-set polynomial identity")
    mean = 4*8523 + 2*17696 - 2*18816 - 3366
    joint = 1-F(mean*51, 1984304)
    check(mean == 28486 and joint == F(265759, 992152) > F("0.26786"),
          "joint density lower bound")
    check(F(34, 35)+F("0.6264210595")-1 > joint, "exceptional case")
    pair_certificate()
    print("PASS  simultaneous density, rational certificate and 0.26786144690 < c_2 < 0.26786144691")


def cyclotomic_reduce(terms, p):
    """Canonical coefficients modulo Phi_(p^2), no floating-point roots."""
    modulus = p*p
    a = [terms.get(i, 0) for i in range(modulus)]
    # T^(p*(p-1)) = -(1+T^p+...+T^(p*(p-2))).
    for i in range(p):
        r = a[modulus-p+i]
        for j in range(p-1):
            a[i+j*p] -= r
    return a[:modulus-p]


def prime_square(p, d, extension=False, direct=False):
    """Check the exact normalized second moment and stationary support.

    The ring is Z/p^2 or its unramified quadratic extension by i for p=3.
    Direct tests also use full convolution before taking a stationary sum.
    """
    modulus = p*p
    q = p**(1+int(extension))
    check((q-1) % d == 0 and (not extension or p % 4 == 3), "test residue field")
    units = [(x, y) for x in range(modulus)
             for y in (range(modulus) if extension else (0,)) if x % p or y % p]
    one = (1, 0)

    def mult(u, v):
        x, y = u
        a, b = v
        return (x*a-y*b) % modulus, (x*b+y*a) % modulus

    def inv(u):
        x, y = u
        r = pow(x*x+y*y, -1, modulus)
        return x*r % modulus, -y*r % modulus

    def trace(u):
        return ((2 if extension else 1)*u[0]) % modulus

    def power(u, n):
        v = one
        for _ in range(n):
            v = mult(v, u)
        return v

    def reduced(u):
        return u[0] % p, u[1] % p

    lifts = sorted(set(map(reduced, units)))
    check(len(lifts) == q-1 and len(units) == q*(q-1), "unit count")
    roots = {}
    for x in lifts:
        roots.setdefault(reduced(power(x, d)), []).append(x)
    check(len(roots)*d == q-1 and all(len(v) == d for v in roots.values()),
          "stationary support fraction")
    raw = {z: Counter({trace(z): 1}) for z in units}
    if direct:
        for _ in range(d-1):
            nxt = {z: Counter() for z in units}
            for x, y in product(units, repeat=2):
                h = trace(y)
                dest = nxt[mult(x, y)]
                for exponent, count in raw[x].items():
                    dest[(exponent+h) % modulus] += count
            raw = nxt
    # K_d = sum over residue roots of e((d-1)x + z/x^(d-1)).
    # The q^(d-1) stationary multiplicity cancels its normalization.
    total = Counter()
    for z in units:
        phases = Counter()
        for x in roots.get(reduced(z), []):
            y = mult(z, inv(power(x, d-1)))
            phases[((d-1)*trace(x)+trace(y)) % modulus] += 1
        if direct:
            expected = Counter({h: c*q**(d-1) for h, c in phases.items()})
            check(cyclotomic_reduce(raw[z], p) == cyclotomic_reduce(expected, p),
                  "raw Kloosterman convolution versus stationary reduction")
        for a, b in product(phases, repeat=2):
            total[(a-b) % modulus] += phases[a]*phases[b]
    check(cyclotomic_reduce(total, p) == [len(units)]+[0]*(modulus-p-1),
          "exact normalized prime-square Parseval identity")


def square_checks():
    for p, d, extension in [(5, 4, False), (7, 6, False),
                            (3, 4, True), (3, 8, True)]:
        prime_square(p, d, extension, direct=True)
    for p, d in [(11, 10), (31, 15), (43, 21), (37, 36)]:
        prime_square(p, d)
    print("PASS  prime-square support and mean squares in degrees 4, 6, 8, 10, 15, 21, 36")
    print("      direct convolution at (q,d) = (5,4), (7,6), (9,4), (9,8)")


def tower_balance():
    # m <= y^2 for y=ceil(sqrt(m)), r>=10*sqrt(m)-1.
    # With m>=4, r>=9*sqrt(m), and r^2-4r-8m-12
    # >= 73*m - 36*sqrt(m) - 12 > 0, by monotonicity.
    check(9**2-8 == 73 and 73*4-36*2-12 > 0 and 2*73*2-36 > 0,
          "tower relation margin")
    for d in list(range(4, 129)) + [256, 1024]:
        a = F(d+1, 2)
        beta = 1-1/a
        check(beta*a == a-1 == d-a and 1-beta == 1/a, "balance and gap")
        # Conductors contribute d, coefficient magnitude contributes -a.
        # Divide by q^(2*(a-1)) to compare each pattern with the top shell.
        check(1*(d-a)-1-2*(a-1) == -a, "conductor one")
        check(0*(d-a)-2-2*(a-1) == -2*a, "conductor zero, leading power")
        check(2*(d-a)-2*(a-1) == 0, "conductor two")
    for d, scale, target in [(15, 8, F(7, 64)), (36, 4, F(35, 148)),
                              (10, 2, F(9, 22)), (15, 2, F(7, 16)),
                              (21, 2, F(5, 11))]:
        check((1-F(2, d+1))/scale == target, "local-to-global rescaling")
    check(F(9, 22) < F(7, 16) < F(5, 11), "visibility threshold")
    # Complete cancellation through l-1 coefficients is possible.  The selected
    # inverse root can always be detected in a window of length l.
    for roots in [(2, -2), (3, -3, 1, -1), (5, 5, -2, 1), (2, 2, -2, -2)]:
        coeff = [1]+[0]*56
        for root in roots:
            for j in range(1, len(coeff)):
                coeff[j] += root*coeff[j-1]
        rem = coeff[:]
        for root in roots[1:]:
            rem = [rem[0]]+[rem[j]-root*rem[j-1] for j in range(1, len(rem))]
        check(rem == [roots[0]**j for j in range(len(rem))], "local pole identity")
        for j in range(len(roots)-1, len(coeff)):
            check(any(abs(coeff[i])*2**(len(roots)-1) >= roots[0]**i
                      for i in range(j-len(roots)+1, j+1)), "bounded window")
    print("PASS  tower relation margin, shell exponents, exponent balance and root windows")



def mixed_characters():
    # Expand the alternating twist signs in the group algebra of roots of unity.
    # Do not numerically evaluate any root of unity.
    primes = (2, 3, 5, 7, 11)
    modulus = 2*3*5*7*11
    for f in range(1, 13):
        for j in range(1, 28):
            values = Counter()
            for flags in product((0, 1), repeat=len(primes)):
                phase = sum(b*(modulus//p) for b, p in zip(flags, primes))
                values[f*j*phase % modulus] += (-1)**sum(flags)
            canceled = not any(values.values())
            check(canceled == any(f*j % p == 0 for p in primes),
                  "alternating character filter")
            if f > 1 or 2 <= j <= 12:
                check(canceled, "small powers or higher degrees")
    for p in primes:
        for f in range(1, 91):
            # Check the separate intermediate field divisibility.
            for b in range(1, p):
                if (p-1) % b or f % b:
                    continue
                for j in range(1, p+2):
                    if f*j % p == 0:
                        check((f//b)*j % p == 0, "cyclotomic residue degree")
    for n in (1, 2, 3):
        # One projector per prime l. If valuation vector t is nonzero
        # modulo l, its dot products with all characters are equidistributed.
        for p in (2, 3, 5):
            g = list(product(range(p), repeat=n))
            for t in g:
                dp = Counter(sum(a*b for a, b in zip(t, h)) % p for h in g)
                check(dp == (Counter({i: p**(n-1) for i in range(p)})
                             if any(t) else Counter({0: p**n})),
                      "positive projector")
    print("PASS  mixed twists, cyclotomic divisibility and character projectors")


def integral_trace_checks():
    weights = (F(1, 3), F(1, 2), F(0), F(1, 6))
    def mean(poly):
        return sum(w*poly(x) for x, w in enumerate(weights))
    def h(x):
        return x*(x-1)*(x-2)*(x-3)
    polys = (lambda x: 1, lambda x: x-1, lambda x: x*x-3*x+1)
    check([mean(lambda x: x**i) for i in range(5)] == [1, 1, 2, 5, 14],
          "four moments")
    for a, b in product(range(3), repeat=2):
        check(mean(lambda x: polys[a](x)*polys[b](x)) == (a == b),
              "orthogonal polynomials")
    for x in map(F, range(5)):   # degree at most four
        check(x*(x-1)*(x-4)*(x+3) == (x-3)**2*(x+2)**2-36,
              "interval polynomial")
        check((1-x*(4-x)/3)**2 == (1-polys[1](x)+polys[2](x))**2/9,
              "regularity polynomial")
        check(h(x) == polys[2](x)**2-1, "integrality polynomial")
    check(mean(lambda x: x*(x-1)*(x-4)*(x+3)) == -6 and
          mean(lambda x: F((3-x*(4-x))**2, 9)) == F(1, 3) and
          mean(lambda x: F((1-polys[2](x))**2, 4)) == F(1, 2),
          "interval and zero bounds")
    check(mean(h) == 0 and [h((x-2)**2) for x in range(4)] == [24, 0, 0, 0]
          and mean(lambda x: h((x-2)**2))/2 == 4, "forced square residue")
    # x=2+t+t^-1 where t is the ratio. x_2=2+t^2+t^-2.
    for t in (F(1), F(2), F(-2), F(3), F(-3)):
        x = 2+t+1/t
        check((x-2)**2 == 2+t**2+t**(-2) and
              polys[2](x) == sum(t**i for i in range(-2, 3)),
              "ratio and normalized fourth-power characters")
    print("PASS  four moments, regularity tests and forced prime-square residue 4")



def local_reconstruction():
    # A block is (monodromy length, absolute real shift).  Each positive
    # shift stands for a pair of equal-length blocks with opposite shifts.
    blocks = tuple(product(range(1, 7), (F(0), F(1, 8), F(1, 4), F(49, 100))))
    count = 0
    for sample in combinations_with_replacement(blocks, 3):
        endpoints = []
        for length, t in sample:
            endpoints.append(F(length-1, 2)-t)
            if t:
                endpoints.append(F(length-1, 2)+t)
        recovered = []
        while endpoints:
            e = min(endpoints)
            endpoints.remove(e)
            length = 1-((-2*e)//1)
            t = F(length-1, 2)-e
            check(0 <= t < F(1, 2), "half-open endpoint interval")
            if t:
                endpoints.remove(length-1-e)
            recovered.append((length, t))
        check(Counter(sample) == Counter(recovered), "endpoint reconstruction")
        count += 1
    # Verify the convolution inverse for all pairs in the sample range,
    # including negative angular frequencies and the cusp of |k+j|.
    for r in (F(1, 3), F(2, 3), F(99, 100)):
        for k, j in product(range(-9, 10), repeat=2):
            h = k+j
            value = (1+r*r)*r**abs(h)-r*(r**abs(h-1)+r**abs(h+1))
            check(value == (1-r*r)*(h == 0), "gamma shift inversion")
    # In the basis e,h,f the bracket with e+a*f has columns
    # (0,-a,0), (-2,0,2a), (0,1,0).  Test det(X I - ad) exactly
    # on a grid larger than its degree in each variable.
    for a, x in product(range(-2, 4), repeat=2):
        m = ((x, 2, 0), (a, x, -1), (0, -2*a, x))
        det = sum(m[0][i]*(m[1][(i+1) % 3]*m[2][(i+2) % 3]
                           - m[1][(i+2) % 3]*m[2][(i+1) % 3]) for i in range(3))
        check(det == x*(x*x-4*a), "split triple characteristic polynomial")
    print("PASS  local reconstruction (%d triples), angular inversion and Lie identity" % count)


def triality():
    # Work in doubled coordinates.  The two half-spin systems have equal
    # exterior squares and together give every possible sign vector.
    vector = [tuple(s*i for i in v) for v in basis(4) for s in (-2, 2)]
    signs = list(product((-1, 1), repeat=4))
    even = [v for v in signs if v.count(-1) % 2 == 0]
    odd = [v for v in signs if v.count(-1) % 2 == 1]
    check(len(even) == len(odd) == 8 and set(even+odd) == set(signs), "half-spin sizes")
    for spin in (even, odd):
        check(Counter(square(vector, False)) == Counter(square(spin, False)),
              "triality adjoint weights")
    for x in product(range(-3, 4), repeat=4):
        maxima = [max(sum(a*b for a, b in zip(v, x)) for v in system)
                  for system in (even, odd)]
        check(max(maxima) == sum(map(abs, x)), "joint extreme weight")
    theta = F(1, 2)-F(1, 65)
    check(2*F(5, 11) < 2*theta == F(63, 65) and 2*theta/3 == F(21, 65)
          and 2*theta/4 == F(63, 260), "rank seven and eight fractions")
    # Compare zero monodromy with arbitrary blocks on the same shift list.
    # Coordinates are in quarters. The endpoints include only nonnegative ones.
    cases = 0
    for sample in combinations_with_replacement(list(product(range(1, 5), range(4))), 3):
        shifts, endpoints = [], []
        for length, t in sample:
            for a in ({t, -t} if t else {0}):
                if a >= 0:
                    shifts.extend([a]*length)
                if a+2*(length-1) >= 0:
                    endpoints.append(a+2*(length-1))
        check((sorted(shifts) == sorted(endpoints)) == all(n == 1 for n, _ in sample),
              "detect nonzero monodromy on a fixed shift list")
        cases += 1
    check(cases == 816, "test count")
    print("PASS  triality weights, joint fractions and 816 monodromy comparisons")


def main():
    char_identities()
    local_bounds()
    density_identities()
    density_certificate()
    coset_example()
    trace_examples()
    simultaneous_density()
    square_checks()
    tower_balance()
    mixed_characters()
    integral_trace_checks()
    local_reconstruction()
    triality()
    print("Finite checks passed. Automorphic and analytic arguments are not machine-proved.")


if __name__ == "__main__":
    main()
