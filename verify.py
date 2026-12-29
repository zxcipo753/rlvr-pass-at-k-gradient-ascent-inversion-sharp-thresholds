#!/usr/bin/env python3
"""Offline exact-arithmetic checks for the Pass@k pilot-weight problem.

Run with python3 -I -B verify.py. The only data are the rational witnesses
below. No optimizer, external files or floating-point comparisons are used.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def evaluate(a, t):
    y = 0
    for c in reversed(a):
        y = t*y + c
    return y


def law(m, p):
    return [comb(m, i)*p**i*(1-p)**(m-i) for i in range(m+1)]


def kernel_weights(m, n):
    return [Q(comb(m, j), n**j) for j in range(m+1)]


def count_rule(a, m, n):
    """Convert W(1-kp) to degree-m Bernstein coefficients in p."""
    assert len(a) <= m+1
    c = [(-n-1)**r * sum(comb(j, r)*a[j] for j in range(r, len(a)))
         for r in range(len(a))]
    return [sum(c[r]*Q(comb(i, r), comb(m, r))
                for r in range(min(i+1, len(a)))) for i in range(m+1)]


def solve(matrix, rhs):
    """Rational elimination. The kernel matrix is positive definite."""
    rows = [r[:] + [y] for r, y in zip(matrix, rhs)]
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot > 0
        row[i:] = [z/pivot for z in row[i:]]
        for other in rows[i+1:]:
            factor = other[i]
            other[i:] = [b-factor*a for a, b in zip(row[i:], other[i:])]
    sol = [Q(0)]*len(rows)
    for i in reversed(range(len(rows))):
        sol[i] = rows[i][-1] - dot(rows[i][i+1:-1], sol[i+1:])
    return sol


# The interior nodes of the three examples were located numerically
# by looking for alternating contacts with zero derivative of W/f.
# Each string below is an exact rational witness, with endpoints added later.
CASES = (
    (48, 1024, ("0.218949856443457118", "0.714644315049697832")),
    (192, 491520, ("0.088786883011819291", "0.326553571446758098",
                   "0.633789388543633976", "0.896007761467215022")),
    (768, 440401920, ("0.047482610578017006", "0.181134571398790032",
                      "0.376570799832878298", "0.597936115886405222",
                      "0.802524784905148541", "0.947507128499477941")),
)
SCALE = 1 << 192


def down(x):
    return Q((x.numerator*SCALE)//x.denominator, SCALE)


def f_interval(n, t):
    x = (n+t)/(n+1)
    num, den = x.numerator**n, x.denominator**n
    z = (num*SCALE)//den
    assert z*den <= num*SCALE < (z+1)*den
    return Q(z, SCALE), Q(z+1, SCALE)


def check_window(a, n, tau, nodes, bounds):
    """Isolate all positive roots of (n+t)W'-nW by signs and variations."""
    m = len(a)-1
    q = [(i-n)*a[i] + (n*(i+1)*a[i+1] if i < m else 0)
         for i in range(m+1)]
    signs = [v > 0 for v in q if v]
    assert signs and sum(u != v for u, v in zip(signs, signs[1:])) == len(nodes)-2
    h = Q(1, 10**13)
    assert all(r-l > 2*h for l, r in zip(nodes, nodes[1:]))
    lip = sum(i*abs(v) for i, v in enumerate(q))
    for x, (lo, hi) in zip(nodes, bounds):
        w = evaluate(a, x)
        assert lo > Q(1, 3)
        err = max(abs(w-lo), abs(w-hi))/lo
        if 0 < x < 1:
            assert evaluate(q, x-h)*evaluate(q, x+h) < 0
            # f >= 1/e > 1/3. Enclose W/f at the whole critical interval.
            err += 3*h*(abs(evaluate(q, x))+h*lip)/n
        assert err < tau, (n, x, "uniform feasibility")


def check_inversion(n, b):
    # G has eigenvalues 1 and 25.
    def bilinear(x, y):
        return 13*dot(x, y) - 12*(x[0]*y[1]+x[1]*y[0])
    mu = [Q(3, 8), Q(5, 8)]
    p = [Q(1, 32*(n+1)), Q(1, n+1)]
    u = [v*(1-t)**n for v, t in zip(mu, p)]
    z = [v*dot(law(len(b)-1, t), b) for v, t in zip(mu, p)]
    assert bilinear(mu, mu) > 0 and bilinear(u, mu) < 0 < bilinear(u, z)


def check_negative_control(a, n, tau, nodes, bounds):
    """Both endpoints stay feasible. Force a violation inside the window."""
    bad = a[:]
    delta = tau*Q(1, 10**15)
    bad[1] -= delta
    bad[2] += delta
    assert all(evaluate(a, t) == evaluate(bad, t) for t in (0, 1))
    x = nodes[1]
    assert evaluate(bad, x) < (1-tau)*((n+x)/(n+1))**n
    try:
        check_window(bad, n, tau, nodes, bounds)
    except AssertionError as exc:
        assert exc.args == ((n, x, "uniform feasibility"),)
    else:
        raise AssertionError("missed a strict interior violation")


def outward(x, places, up):
    unit = 10**places
    v = -((-unit*x)//1) if up else (unit*x)//1
    return f"{v//unit}.{v%unit:0{places}d}"


def finite_case(n, root, interior):
    """Use the same rounded multipliers for a lower and a strict upper bound."""
    m, k = 12, n+1
    tau = Q(2*root, root**2+1)
    assert root**2 >= 25 and Q(k, n)**(n-m) > Q(root+1, root-1)**2
    nodes = [Q(0), *map(Q, interior), Q(1)]
    bounds = [f_interval(n, x) for x in nodes]
    s = len(nodes)-1
    K = [[(1+x*y/n)**m for y in nodes] for x in nodes]
    # A small inward shift makes the open tolerance test possible.
    target = [lo*(1-(-1)**(s-i)*tau*(1-Q(1, 10**18)))
              for i, (lo, _) in enumerate(bounds)]
    u = [down(v) for v in solve(K, target)]
    assert all(v*(-1)**(s-i) > 0 for i, v in enumerate(u))
    h = kernel_weights(m, n)
    a = [h[j]*dot(u, [x**j for x in nodes]) for j in range(m+1)]
    assert a[-1] != 0
    check_window(a, n, tau, nodes, bounds)
    check_negative_control(a, n, tau, nodes, bounds)
    b = count_rule(a, m, n)
    assert min(b) < 0 < max(b)
    for i in range(m+1):
        t = Q(i, m)
        assert dot(b, law(m, (1-t)/k)) == evaluate(a, t)
    check_inversion(n, b)
    cost = dot(law(m, Q(1, k)), [v*v for v in b])
    dual_norm_sq = dot(u, [dot(row, u) for row in K])
    assert cost == dual_norm_sq == sum(v*v/z for v, z in zip(a, h))
    signal = sum((v-tau*abs(v))*(lo if v >= 0 else hi)
                 for v, (lo, hi) in zip(u, bounds))
    assert signal > 0
    lower = signal**2/dual_norm_sq
    assert 0 < lower <= cost and (cost-lower)*10**15 < lower
    # The endpoint test applies to every rule in the strict band.
    assert (1-Q(m, k))*lower >= Q(n, k)**m*(1+tau)**2
    places = 18-len(str(cost//1))
    row = {49: ("3.54566361253868677", "3.54566361253868678", 11),
           193: ("4573.38169097242419", "4573.38169097242420", 10),
           769: ("1784311591.82507079", "1784311591.82507080", 9)}
    assert (outward(lower, places, False), outward(cost, places, True),
            sum(v < 0 for v in b)) == row[k]
    print(f"k={k} m={m} sqrt_kappa={root} roots={len(interior)} "
          f"M=M_win in [{outward(lower, places, False)}, {outward(cost, places, True)}] "
          f"negative_weights={sum(v < 0 for v in b)} inversion=PASS")
    return lower, cost


def extreme_pair(p, roots, b, s):
    """Positive prompt masses. The two entries of roots are sqrt(w/F)."""
    f = [(1-t)**3 for t in p]
    w = [dot(b, law(1, t)) for t in p]
    assert all(0 < t <= Q(1, 4) for t in p)
    assert [v/y for v, y in zip(w, f)] == [r*r for r in roots]
    x, y = roots
    raw = [y/f[0], x/f[1]]
    mu = [z/sum(raw) for z in raw]
    assert min(mu) > 0 and sum(mu) == 1
    u = [a*v for a, v in zip(mu, f)]
    z = [a*v for a, v in zip(mu, w)]
    norm_product = x*y*dot(u, u)
    assert norm_product**2 == dot(u, u)*dot(z, z)
    A, B = Q(s*s+1, 2), Q(s*s-1, 2)
    assert A-B == 1 and A+B == s*s
    margin = (A*dot(u, z)-B*dot(u, z[::-1]))/norm_product
    assert margin == A*(2*x*y)/(x*x+y*y) - B
    centered = abs(x*x-y*y)/(x*x+y*y)
    tau = Q(2*s, s*s+1)
    assert (margin > 0) == (centered < tau)
    assert (margin == 0) == (centered == tau)
    return margin


def check_angles():
    # n=3,m=1. With b=(1,0), the minimum ratio 1 occurs only at p=0.
    assert Q(4, 3)**2 == Q(7+1, 7-1)**2
    previous = 1
    for N in (128, 1024, 10**6, 10**12):
        p = [Q(1, N), Q(1, 4)]
        r = [1/(1-t) for t in p]
        pos, limit, neg = [extreme_pair(p, r, [1, 0], s) for s in (6, 7, 8)]
        assert pos > 0 > neg and 0 < limit < previous
        previous = limit
    assert previous < Q(1, 10**10)
    # The specific pair below realizes an actual zero at kappa=81.
    assert extreme_pair([Q(1, 16), Q(1, 4)], [Q(16, 15), Q(4, 3)],
                        [1, 0], 9) == 0
    # w=p is positive on the prompt domain but has a vanishing infimum.
    p = [Q(1, j*j+1) for j in (100, 2)]
    roots = [Q(j*j+1, j**3) for j in (100, 2)]
    assert extreme_pair(p, roots, [0, 1], 2) < 0
    count = 0
    for n in range(2, 7):
        for m in range(1, n):
            pmf = law(m, Q(1, n+1))
            for b in product(range(3), repeat=m+1):
                if not b[0]:
                    continue
                ratio = dot(b, pmf)*Q(n+1, n)**n/b[0]
                best = Q(n+1, n)**(n-m)
                assert ratio >= best and (ratio == best) == (not any(b[1:]))
                count += 1
    print(f"angle: positive masses, both signs, exact zero, limit zero, "
          f"vanishing infimum, nonnegative rules={count} PASS")


def check_kernel(m, n):
    # Expand each count likelihood ratio directly in the monomial basis.
    cols = [[sum(Q((-1)**h * comb(i, h) * comb(m-i, j-h), n**(j-h))
                 for h in range(min(j, i)+1)) for i in range(m+1)]
            for j in range(m+1)]
    pi = law(m, Q(1, n+1))
    H = kernel_weights(m, n)
    for j, col in enumerate(cols):
        assert [dot([p*x for p, x in zip(pi, col)], y) for y in cols] == [
            H[j] if j == l else 0 for l in range(m+1)]
        # Three-term recurrence for multiplication by the count.
        for i, x in enumerate(col):
            lhs = (n+1)*i*x
            rhs = (m+(n-1)*j)*x
            if j:
                rhs -= (m-j+1)*cols[j-1][i]
            if j < m:
                rhs -= n*(j+1)*cols[j+1][i]
            assert lhs == rhs
    # Test the inverse map with nonzero coefficients through degree m.
    a = [Q((-1)**j, j+1) for j in range(m+1)]
    b = count_rule(a, m, n)
    assert b == [dot([x/y for x, y in zip(a, H)], row) for row in zip(*cols)]
    assert dot(pi, [x*x for x in b]) == sum(x*x/y for x, y in zip(a, H))


def check_functional(m, n, nodes):
    """Exact minimum cost for one divided difference equal to one."""
    j = len(nodes)-1
    U = [1/prod(x-y for y in nodes if y != x) for x in nodes]
    V = [dot(U, [x**l for x in nodes]) for l in range(m+1)]
    assert V[:j] == [0]*j and V[j] == 1
    assert all(0 <= v <= comb(l, j) for l, v in enumerate(V))
    H = kernel_weights(m, n)
    norm_sq = sum(v*v*h for v, h in zip(V, H))
    assert norm_sq == sum(u*v*(1+x*y/n)**m for x, u in zip(nodes, U)
                          for y, v in zip(nodes, U))
    # This extremizer uses every available higher coefficient.
    a = [v*h/norm_sq for v, h in zip(V, H)]
    assert all(x > 0 for x in a[j:])
    b = count_rule(a, m, n)
    assert dot(U, [dot(law(m, (1-x)/(n+1)), b) for x in nodes]) == 1
    assert dot(law(m, Q(1, n+1)), [v*v for v in b]) == 1/norm_sq < 1/H[j]
    L = Q((j+1)*m, n)
    R = [Q(comb(j+r, r)*comb(m-j, r), n**r) for r in range(m-j+1)]
    assert norm_sq/H[j] <= sum(R)
    for r, v in enumerate(R):
        assert v == comb(j+r, j)**2*H[j+r]/H[j]
        assert v <= L**r/factorial(r)
    return sum(abs(u) for u in U)


def check_dual():
    extrema = [[0, 1], [0, Q(1, 2), 1], [0, Q(1, 4), Q(3, 4), 1]]
    for j, xs in enumerate(extrema, 1):
        assert check_functional(12, 192, list(map(Q, xs))) == 4**j//2
    for j in range(1, 13):
        xs = [Q(i, j) for i in range(j+1)]
        assert check_functional(14, 168, xs) == Q((2*j)**j, factorial(j))
    print("kernel: full coefficient Gram matrices and inverse PASS")
    print("dual: 15 exact minimum-norm high-degree tests PASS")


def check_transition():
    # tau = D^(-D) specifies a valid kappa. m=D^3, n/(mD) near one.
    cases = 0
    for D in (16, 32, 64, 128, 256, 1024):
        m = D**3
        scale = D**D
        s, size = 0, 1
        while size < 8*scale:
            s += 1
            size *= 4*s
        d = s-1
        assert d >= 12 and s*s <= m and 4**d*factorial(d) < 8*scale <= size
        assert Q(2, size) < Q(1, 3*scale)
        assert Q(4**(d-1)*factorial(d-1), 2*scale) < Q(1, d)
        assert 1-Q(d*(d-1), 2*m) > Q(1, 2)
        for rho in (Q(7, 8), Q(1), Q(9, 8)):
            n = rho*m*D
            assert n.denominator == 1
            n = int(n)
            for j in sorted({d-1, d, D}):
                L = Q((j+1)*m, n)
                # Bound the entire remaining tail by a geometric series.
                R = [Q(comb(j+r, r)*comb(m-j, r), n**r) for r in range(17)]
                for r in range(1, len(R)):
                    assert R[r]*n*r*r == R[r-1]*(j+r)*(m-j-r+1)
                    assert r*R[r] <= L*R[r-1]
                assert L < 17 and sum(R)+R[-1]*L/(17-L) < 4
                cases += 1
    print(f"transition: {cases} full dual majorants < 4, "
          "rho=7/8,1,9/8, D=16..1024 (six sizes) PASS")


def check_boundaries():
    # Exact contact and annihilator at m=1, n=2. Both endpoints of
    # the test are attained: one cannot close the tolerance band.
    xs = [Q(0), Q(2, 5), Q(1)]
    v = [3, -5, 2]
    f = [((2+x)/3)**2 for x in xs]
    assert sum(v) == dot(xs, v) == 0
    for tau, expected in [(Q(1, 49), Q(0)), (Q(256, 128**2+1), Q(7682, 245775))]:
        assert dot([z-tau*abs(z) for z in v], f) == expected
    for t in xs + [Q(1, 3), Q(5, 7)]:
        p = 48*(4+5*t)/441
        assert 441*p-48*(2+t)**2 == 48*t*(1-t)
        assert 50*(2+t)**2-441*p == 2*(5*t-2)**2
    assert Q(127, 96)**3 > Q(145, 63)
    assert Q(3, 2)**2 == Q(5+1, 5-1)**2
    assert 1-Q(4, 9)-Q(1, 4)*(1+Q(4, 9)) > Q(1, 6)
    # Here q=d=J_*=2. The last constraint is indispensable.
    n, m, tau = 3, 2, Q(1, 40)
    assert 4**2*factorial(2)*tau < 8 <= 4**3*factorial(3)*tau
    xs = [Q(0), Q(1, 2), Q(1)]
    f = [((n+x)/(n+1))**n for x in xs]
    assert dot([1, -2, 1], f)/dot([1, 2, 1], f) == Q(3, 101) > tau
    upper = 2*prod(1-Q(i, n) for i in range(3))/(4**3*factorial(3)*f[0])
    assert upper == Q(2, 729) < tau and min(m, 12*n//m) == 2
    # Both sides of the borderline m=d-1, using the two explicit
    # Chebyshev bounds. Keep d fixed while moving tau.
    for d in (4, 8, 16, 32, 64):
        m = d-1
        n = d*m
        C = Q(n, n+1)**n
        B = prod(1-Q(i, n) for i in range(d))
        c = 4**d*factorial(d)
        small, large = Q(2, (d+1)*c), Q(7, c)
        for tau in (small, large):
            assert c*tau < 8 <= 4*(d+1)*c*tau
        assert small < 2*C*B/c <= 2*B/(C*c) < large
        # Check the corrected energy by two independent recurrences.
        U = Q(1)
        for j in range(m+1):
            b = prod(1-Q(i, n) for i in range(j))
            assert U == b*b*n**j/(factorial(j)**2*comb(m, j))
            if j < m:
                U *= Q((n-j)**2, n*(j+1)*(m-j))
    print("open band, small budgets and finite order costs PASS")


def check_reuse():
    # Success scores are -1 and 3 with equal conditional probability.
    # The failure score centers the score distribution. Enumerate
    # each outcome of the entire group, including the dependent terms.
    for m, n in [(1, 2), (2, 3), (3, 7), (5, 8), (6, 30)]:
        N = m+1
        p = Q(1, n+1)
        trials = [(0, -p/(1-p), 1-p), (1, -1, p/2), (1, 3, p/2)]
        assert sum(s*h for _, s, h in trials) == 0
        v = sum(r*s*h for r, s, h in trials)
        L = sum(r*s*s*h for r, s, h in trials)
        eta = v*v/(p*L)
        a = [Q((-1)**j, 1+j) for j in range(N)]
        b = count_rule(a, m, n)
        mean, second = Q(0), Q(0)
        for group in product(trials, repeat=N):
            k = sum(r for r, _, _ in group)
            g = sum(r*s*b[k-r] for r, s, _ in group)/N
            prob = prod(h for _, _, h in group)
            mean += prob*g
            second += prob*g*g
        pi = law(m, p)
        assert mean == v*a[0]
        score = dot(pi, [(1+eta*i)*x*x for i, x in enumerate(b)])
        assert N*second/L == score
        X2 = [x*x/h for x, h in zip(a, kernel_weights(m, n))]
        diff = dot(law(m-1, p), [(y-x)**2 for x, y in zip(b, b[1:])])
        assert dot(range(N), X2) == m*p*(1-p)*diff
        energy = dot([1+eta*j for j in range(N)], X2)
        assert energy/3 <= score <= 3*energy
    print("shared score update and weighted energy PASS")



def check_baselines():
    """Enumerate raw scores and rewards before conditioning on the count."""
    for m in (2, 3, 4):
        n, N = m*m, m+1
        p0, z = Q(1, n+1), Q(m-1, m)
        b = [Q((-3)**j, j+1) for j in range(N)]
        mu = dot(law(m, p0), b)
        # One recursion makes the estimate constant, the other kills
        # the nonzero counts. The final equation at count zero is forced.
        def cancel(target):
            c = [Q(0)]*N
            for h in range(N, 0, -1):
                rem = (N-h)*c[h]/n if h < N else 0
                c[h-1] = b[h-1] + (rem-N*p0*target)/h
            return c
        flat, sparse = cancel(mu), cancel(0)
        assert flat[0] == (1-p0)*mu
        assert sparse[0]*(1-p0)**m == mu
        for p in (p0, z*p0, z*z*p0):
            pi = law(m, p)
            w = dot(pi, b)
            for kind, c in [('constant', flat), ('sparse', sparse),
                            ('noisy failure', sparse), ('failure only', b)]:
                # v = 1. Split the noisy outcome using rational masses.
                L = 1/p
                trials = [(1, 1/p, p), (0, -1/(1-p), 1-p)]
                if kind == 'noisy failure':
                    a = N*L/(1-p)
                    r = (1-p)/(2*a)
                    trials = trials[:1] + [(0, -1/(1-p)+a, r),
                                          (0, -1/(1-p)-a, r),
                                          (0, -1/(1-p), 1-p-2*r)]
                elif kind == 'failure only':
                    trials = [(1, 0, p/2), (1, 2/p, p/2), trials[-1]]
                    L = 2/p
                assert min(t[-1] for t in trials) > 0
                assert sum(s*r for _, s, r in trials) == 0
                assert sum(h*s*s*r for h, s, r in trials) == L
                means, second = [Q(0)]*(N+1), Q(0)
                for group in product(trials, repeat=N):
                    h = sum(r for r, _, _ in group)
                    prob = prod(t for _, _, t in group)
                    g = sum((r*b[h-r]-c[h-r])*s for r, s, _ in group)/N
                    means[h] += prob*g
                    second += prob*g*g
                assert sum(means) == w
                costs = Q(0)
                for h, mass in enumerate(law(N, p)):
                    success = h*(b[h-1]-c[h-1]) if h else 0
                    failure = (N-h)*p*c[h]/(1-p) if h < N else 0
                    pred = (success+failure)/(N*p)
                    assert means[h] == mass*pred
                    costs += mass*pred*pred
                    if kind == 'constant' and p == p0:
                        assert pred == mu
                    if kind == 'sparse' and h:
                        tail = (N-h)*c[h] if h < N else 0
                        assert pred == tail*(p/(1-p)-Q(1, n))/(N*p)
                extra = N*dot(pi, [x*x for x in c]) if kind == 'noisy failure' else 0
                assert N*(second-costs)/L == extra
                if kind == 'failure only':
                    assert N*second/L == p/(2*(1-p))*dot(
                        pi, [(N-j)*x*x for j, x in enumerate(b)])
            # Re-expand the Bernstein mean about a different reference law.
            t0 = 1-(n+1)*p
            W = [dot(law(m, (1-t)/(n+1)), b)
                 for t in (t0+Q(j, m+1) for j in range(m+1))]
            nodes = [Q(i, m+1) for i in range(m+1)]
            # Interpolation by products, allowing extrapolation.
            a = [Q(0)]*(m+1)
            for i, x in enumerate(nodes):
                terms = [W[i]]
                for y in nodes:
                    if x != y:
                        terms = [(u-y*v)/(x-y) for u, v in
                                 zip([0]+terms, terms+[0])]
                a = [u+v for u, v in zip(a, terms)]
            energy = sum(v*v*((n+1)**2*p*(1-p))**j/comb(m, j)
                         for j, v in enumerate(a))
            assert energy == dot(pi, [x*x for x in b])
    print("count baselines, conditional means, noise and recentering PASS")


if __name__ == "__main__":
    check_baselines()
    check_boundaries()
    check_reuse()
    check_angles()
    for dims in [(1, 2), (5, 7), (12, 48), (12, 192), (12, 768)]:
        check_kernel(*dims)
    check_dual()
    check_transition()
    for args in CASES:
        finite_case(*args)
    print("window: all three endpoint-preserving interior violations rejected PASS")
    print("PASS (finite certificates only)")
