"""Checks for the paper "Cutting off the Lorentzian constraint of loop quantum gravity by the lapse:
no unitary limit at vertices of valence three". Python 3.9 or newer, standard library only, about one second.
The proofs of the paper do not use this program. Part 1 is exact (rational quaternions). Parts 2 to 4 are floating
point: they illustrate estimates and limits for sample values and prove nothing. Lines "control" are wrong versions
that must be rejected."""
import itertools, math, random
from fractions import Fraction as Fr

bad = 0
def report(ok, text):
    global bad
    bad += not ok
    print(("ok      " if ok else "FAILED  ") + text)
def control(rejected, text): report(rejected, "control, rejected as it must be: " + text)

# ---------------------------------------------------------------- 1. exact identities of Section 7
def mul(p, q):                      # p = (a, u) stands for a + i u.sigma
    a, x, y, z = p; b, r, s, t = q
    return (a*b-x*r-y*s-z*t, a*r+b*x-(y*t-z*s), a*s+b*y-(z*r-x*t), a*t+b*z-(x*s-y*r))
def inv(p): return (p[0], -p[1], -p[2], -p[3])
def prod(*ps):
    r = (Fr(1), Fr(0), Fr(0), Fr(0))
    for p in ps: r = mul(r, p)
    return r
rnd = random.Random(1)
def rot():                          # random rational element of SU(2), inverse stereographic projection
    v = [Fr(rnd.randint(-9, 9), rnd.randint(1, 7)) for _ in range(3)]; n = sum(x*x for x in v)
    return ((1-n)/(1+n),) + tuple(2*x/(1+n) for x in v)
ONE = prod(); W = (Fr(0), Fr(0), Fr(1), Fr(0)); MINUS = (Fr(-1), Fr(0), Fr(0), Fr(0))
def diag(m): m = Fr(m); return ((1-m*m)/(1+m*m), Fr(0), Fr(0), 2*m/(1+m*m))
def arcs(a12, a23, a31):
    return {(0,1): a12, (1,2): a23, (2,0): a31, (1,0): inv(a12), (2,1): inv(a23), (0,2): inv(a31),
            (0,0): ONE, (1,1): ONE, (2,2): ONE}
def loops(h, a): return {(i,j): prod(h[i], a[i,j], inv(h[j])) for i in range(3) for j in range(3) if i != j}
def act(u, a): return {(i,j): prod(u[i], a[i,j], inv(u[j])) for (i,j) in a}
def right(h, u): return tuple(mul(x, y) for x, y in zip(h, u))
def perm(x, p): return tuple(x[p[i]] for i in range(3))
def permarcs(a, p): return {(i,j): a[p[i],p[j]] for (i,j) in a}

tests = 8
ok = dict.fromkeys("cov zeta varpi stab rho exch loopx square gauge".split(), True)
wrong = dict.fromkeys("varpi exch stab".split(), 0)
for _ in range(tests):
    h = tuple(rot() for _ in range(3)); u = tuple(rot() for _ in range(3)); a = arcs(rot(), rot(), rot())
    tau = diag(Fr(rnd.randint(1, 9), rnd.randint(10, 17))); a_s = arcs(tau, tau, tau); t = diag(Fr(rnd.randint(1, 9), 5))
    ok["cov"] &= loops(right(h, u), a) == loops(h, act(u, a))
    z = (1, 2, 0); g = loops(h, a_s)
    ok["zeta"] &= loops(perm(h, z), a_s) == {(i,j): g[z[i],z[j]] for (i,j) in g}
    p = (0, 2, 1)
    ok["varpi"] &= loops(right(perm(h, p), (W, W, W)), a_s) == {(i,j): g[p[i],p[j]] for (i,j) in g}
    wrong["varpi"] += loops(perm(h, p), a_s) != {(i,j): g[p[i],p[j]] for (i,j) in g}
    ok["stab"] &= act((t, t, t), a_s) == a_s and prod(tau, tau, tau) not in (ONE, MINUS)
    wrong["stab"] += act((t, ONE, t), a_s) != a_s
    ok["gauge"] &= act((ONE, inv(tau), tau), arcs(ONE, prod(tau, tau, tau), ONE)) == a_s
    for q in itertools.permutations(range(3)):
        ok["rho"] &= right(perm(h, q), perm(u, q)) == perm(right(h, u), q) and permarcs(act(u, a), q) == act(perm(u, q), permarcs(a, q))
    for q in ((1, 0, 2), (0, 2, 1), (2, 1, 0)):
        def S(h, a):                # the exchange of [L, Theorem A], written out
            return (tuple(prod(h[q[i]], a[q[i], i]) for i in range(3)),
                    {(i,j): prod(a[i,q[i]], a[q[i],q[j]], a[q[j],j]) for (i,j) in a})
        v = tuple(a[q[i], i] for i in range(3)); h1, a1 = S(h, a)
        ok["exch"] &= h1 == right(perm(h, q), v) and a1 == act(tuple(map(inv, v)), permarcs(a, q))
        wrong["exch"] += a1 != act(v, permarcs(a, q))
        g1 = loops(h, a); ok["loopx"] &= loops(h1, a1) == {(i,j): g1[q[i],q[j]] for (i,j) in g1}
        ok["square"] &= S(h1, a1) == (h, a)
print("1. Exact identities, %d random rational examples each" % tests)
report(ok["cov"], "R_u carries the loops for the arcs a to those for u.a")
report(ok["zeta"], "zeta permutes the three loops cyclically")
report(ok["varpi"] and prod(W, W) == MINUS, "varpi carries the loop (ij) to (p(i)p(j)), p = (2 3), and w^2 = -1")
control(wrong["varpi"] == tests, "varpi without the factor w")
report(ok["stab"], "(t,t,t) fixes the symmetric arcs, and tau^3 is not +-1")
control(wrong["stab"] == tests, "(t,1,t) does not fix them")
report(ok["gauge"], "(1, tau^-1, tau) carries the arcs (1, tau^3, 1) of the earlier preprint to (tau, tau, tau)")
report(ok["rho"], "rho_p R_(u^p) = R_u rho_p and (u.a)^p = u^p.a^p for all six permutations")
report(ok["exch"] and ok["loopx"] and ok["square"], "S_p = relabelling after the gauge transformation v(a), acts on the loops as p, and S_p^2 = 1")
control(wrong["exch"] == 3*tests, "v in place of its inverse")

# ---------------------------------------------------------------- 2. the test vectors of Proposition 11
print("2. Estimates of the test vectors, floating point, sample values")
def omega(x, k):                    # one below 1, x^-k above 2, smooth enough between
    if x <= 1: return 1.0
    y = min(1.0, x-1); return x**(-k*y*y*y*(10-15*y+6*y*y))
def travel(k, R, factor, steps=4000):  # list of (ln j, t, j t') with the trapezoidal rule in ln j
    out = []; t = 0.0; prev = None; d = math.log(factor)/steps
    for i in range(steps+1):
        j = R*math.exp(i*d); f = omega(j/R, k)**-2 * j**-0.75
        if prev is not None: t += d*(f+prev)/2
        out.append((j, t, f)); prev = f
    return out
r1 = r2 = 0.0
for k in (0.375, 0.5, 0.625, 1.0):
    for R in (10.0, 1e3, 1e5):
        fac = 1e80 if k < 0.4 else 1e30
        data = travel(k, R, fac); r1 = max(r1, max(f/(1+t) for _, t, f in data))
        for T in (1.0, 3.0, 10.0):  # second term of (tail): T^-2 * integral of omega^2 j^(7/4) (t')^2 dj over t <= T (T is called Lambda in the paper), times T
            tot = 0.0; d = math.log(fac)/4000
            for j, t, f in data:
                if t <= T: tot += d*omega(j/R, k)**2 * j**0.75 * f*f
            r2 = max(r2, tot/T)
report(r1 <= 2.0, "j t'(j) <= C (1+t(j)) with C = %.3f in all samples" % r1)
report(r2 <= 2.0, "the sum in the estimate of C_R v is at most C Lambda with C = %.3f in all samples" % r2)
fin = [travel(0.25, R, 1e60)[-1][1] for R in (10.0, 1e3, 1e5)]
control(fin[0] > fin[1] > fin[2] and fin[0] < 1, "k = 1/4: the travel time beyond R is finite, %.4f, %.5f, %.6f" % tuple(fin))

# ---------------------------------------------------------------- 3. the solvable model
print("3. The model -i d/dx on (-1,1), floating point")
L = 1.0
def bump(x, c, r): y = (x-c)/r; return math.exp(-1/(1-y*y)) if abs(y) < 1 else 0.0
f = lambda x: bump(x, 0.3, 0.4); n = 2000; xs = [-L+(i+0.5)*2*L/n for i in range(n)]
def chart(R, k):                    # y_R(x) and its inverse, omega with a corner: omega = 1 for s <= R, (s/R)^-k beyond
    e = 4/3*R**-0.75; A = 2*k-0.75; s = lambda x: (0.75*(L-abs(x)))**(-4/3)
    def y(x):
        if abs(x) <= L-e: return x
        q = s(x)/R; add = R**-0.75*(math.log(q) if A == 0 else (q**A-1)/A)
        return math.copysign(L-e+add, x)
    def back(v):
        if abs(v) <= L-e: return v
        add = (abs(v)-L+e)*R**0.75; m = math.exp(-0.75*add) if A == 0 else (1+A*add)**(-0.75/A)   # m = (s/R)^(-3/4)
        return math.copysign(L-e*m, v)
    return y, back, (lambda x: 1.0 if s(x) <= R else (s(x)/R)**-k)
worst = 0.0; lost = []
for k in (0.375, 0.625):
    y, back, om = chart(1e4, k)
    worst = max(worst, max(abs(back(y(x))-x) for x in xs))
    for t in (0.5, 0.9, 1.4, -0.6):
        keep = 0.0
        for x in xs:                # (exp(itC_R) f)(x) = om(x)^-1 om(x') f(x'), y(x') = y(x)+t
            x2 = back(y(x)+t); val = f(x2)
            if val and abs(x) <= 0.998: keep += (om(x2)/om(x)*val)**2*2*L/n
        exact = sum(f(x)**2 for x in xs if -L < x-t < L)*2*L/n
        lost.append(abs(keep-exact))
total = sum(f(x)**2 for x in xs)*2*L/n; inside = sum(f(x)**2 for x in xs if x-1.4 > -L)*2*L/n
report(worst < 1e-9, "the chart y_R and its inverse agree")
report(max(lost) < 0.02*total, "R = 10^4: the norm that stays in |x| <= 0.998 agrees with the formula for G(t), error %.1e" % (max(lost)/total))
control(inside < 0.9*total, "a unitary limit would keep the whole norm, but at t = 1.4 only the part %.3f is left" % (inside/total))

# ---------------------------------------------------------------- 4. Jacobi matrices
print("4. Jacobi matrices, mu = -i <e_0,(J-i)^-1 e_0>, floating point")
def mu(a, end):                     # mu_n = 1/(1+a_n^2 mu_(n+1)), backwards from the value end
    m = end
    for x in reversed(a): m = 1/(1+x*x*m)
    return m
def entries(length, R=None, k=0.0, p=1.75):
    a = [(i+1.0)**p for i in range(length)]
    if R:
        o = [1.0 if i <= R else (i/R)**-k for i in range(length+1)]
        a = [a[i]*o[i]*o[i+1] for i in range(length)]
    return a
wall = 1.0                          # one more site and then nothing
out = lambda a: 1/a[-1]             # the wave that runs outwards for ever
even, odd = mu(entries(20001), wall), mu(entries(20000), wall)
report(abs(even-0.6239) < 5e-4 and abs(odd-0.8573) < 5e-4, "truncations of even and odd size: %.4f and %.4f" % (even, odd))
vals = [mu(a, out(a)) for a in (entries(20000, 40, .625), entries(20000, 120, .875), entries(30000, 120, .375))]
report(all(abs(v-0.7468) < 5e-4 for v in vals), "lapse cut-off, k = 5/8, 7/8, 3/8: %.4f %.4f %.4f" % tuple(vals))
report(all(even+0.05 < v < odd-0.05 for v in vals), "these values lie strictly inside the circle of the extensions")
q = [mu(entries(m, 2000, .25), wall) for m in (60001, 60000)]
control(abs(q[0]-even) < 2e-3 and abs(q[1]-odd) < 2e-3, "k = 1/4 with a truncation at a fixed parity gives the two unitary values: %.4f %.4f" % tuple(q))
a = entries(20000, 2000, .625, 1.0); b = mu(a, out(a))
control(abs(b-math.log(2)) < 1e-3, "a_n = n+1, essentially self-adjoint: the lapse cut-off gives ln 2: %.4f" % b)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT %d CHECKS FAILED" % bad)
raise SystemExit(bool(bad))
