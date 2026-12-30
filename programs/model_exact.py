# Exact check of the matter model in the section "An example: a star whose support is switched off" of the paper
# "Slow evaporation of a black hole after a prescribed spherical collapse" (Lemma on the metric (gmat)).
#
# Metric:     -(ds - q dR)^2 + (r1/g)^2 dR^2 + r^2 dOmega^2,     r1 = r_R + q r_s,     g^2 = 1 + r_s^2 - 2 m(R)/r
# Equations:  r_ss = 2 nu g^2/r - m/r^2,     q_s = 2 nu r1/r     (nu(s,R) and m(R) are arbitrary functions)
# Claim:      Einstein tensor = 8 pi e (u u + nu * metric of the spheres),     u = d/ds,     8 pi e = 2 m_R/(r^2 r1)
#
# Method: the functions are power series in (s, R) at a point, with random rational coefficients; r and q are computed from the
# equations as power series in s. The Einstein tensor is computed from the Christoffel symbols of the metric in four dimensions,
# with theta = pi/2 + z. All numbers are rational and exact, there is no rounding. An identity that contains only finitely many
# derivatives of the functions and that holds for random coefficients is tested in this way, not proved; the proof is in the paper.
# Control: with a wrong factor in the equation for q the identity must fail. Python standard library only.
import itertools, random, sys
from fractions import Fraction as Fr

ORDER = 5          # total order of the truncated power series in (s, R, z); the Einstein tensor at the point needs order 2 of the metric
bad = 0
def check(name, good, info=''):
    global bad
    bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + name + ('   ' + info if info else ''), flush=True)

# --- truncated power series: dictionaries {(i, j, k): coefficient of s^i R^j z^k}
def cut(a): return {k: v for k, v in a.items() if v != 0 and sum(k) <= ORDER}
def const(x): return {(0, 0, 0): Fr(x)}
def scale(a, x): return cut({k: v*x for k, v in a.items()})
def value(a): return a.get((0, 0, 0), Fr(0))
def add(a, b, t=1):
    r = dict(a)
    for k, v in b.items(): r[k] = r.get(k, 0) + t*v
    return cut(r)
def mul(a, b):
    r = {}
    for k, v in a.items():
        for l, w in b.items():
            if sum(k) + sum(l) <= ORDER:
                n = (k[0] + l[0], k[1] + l[1], k[2] + l[2]); r[n] = r.get(n, 0) + v*w
    return cut(r)
def inv(a):
    a0 = value(a); h = add(const(1), scale(a, 1/a0), -1); s = const(1); t = const(1)
    for _ in range(ORDER): t = mul(t, h); s = add(s, t)
    return scale(s, 1/a0)
def diff(a, i):
    r = {}
    for k, v in a.items():
        if k[i]: n = list(k); n[i] -= 1; r[tuple(n)] = v*k[i]
    return r
def int_s(a): return cut({(k[0] + 1, k[1], k[2]): v/(k[0] + 1) for k, v in a.items()})

def einstein(seed, factor=2):
    """Solves the equations of the model with q_s = factor * nu r1/r and returns the differences that have to be zero:
    G(u,u) - 8 pi e,  G(u,E),  G(E,E),  G(sphere) - nu 8 pi e  for both directions, where E = d/dR + q d/ds."""
    random.seed(seed); rnd = lambda: Fr(random.randint(-9, 9), random.randint(10, 20))
    fun = lambda a0: cut({(0, j, 0): (Fr(a0) if j == 0 else rnd()) for j in range(4)})
    r0, v0, q0, m = fun(5), fun('-1/3'), fun('1/7'), fun('6/5'); m[(0, 1, 0)] = Fr(3, 7)
    nu = cut({(i, j, 0): rnd() for i in range(3) for j in range(3)}); nu[(0, 0, 0)] = Fr(2, 9)
    start = add(r0, int_s(v0)); r, q = start, q0
    def parts(r, q):
        ri = inv(r); v = diff(r, 0)
        return ri, add(add(const(1), mul(v, v)), scale(mul(m, ri), 2), -1), add(diff(r, 1), mul(q, v))      # 1/r, g^2, r1
    for _ in range(ORDER + 2):                                                # each step gives one more order in s
        ri, g2, r1 = parts(r, q)
        r = add(start, int_s(int_s(add(scale(mul(nu, mul(g2, ri)), 2), mul(m, mul(ri, ri)), -1))))
        q = add(q0, int_s(scale(mul(nu, mul(r1, ri)), factor)))
    ri, g2, r1 = parts(r, q); B = mul(mul(r1, r1), inv(g2)); Bi = inv(B)
    cosz = cut({(0, 0, 0): Fr(1), (0, 0, 2): Fr(-1, 2), (0, 0, 4): Fr(1, 24)}); sin2 = mul(cosz, cosz); r2 = mul(r, r); r2i = inv(r2)
    g = [[{} for _ in range(4)] for _ in range(4)]; gi = [[{} for _ in range(4)] for _ in range(4)]
    g[0][0] = const(-1); g[0][1] = g[1][0] = q; g[1][1] = add(B, mul(q, q), -1); g[2][2] = r2; g[3][3] = mul(r2, sin2)
    gi[0][0] = add(const(-1), mul(mul(q, q), Bi)); gi[0][1] = gi[1][0] = mul(q, Bi); gi[1][1] = Bi; gi[2][2] = r2i; gi[3][3] = mul(r2i, inv(sin2))
    unit = all(value(add({}, sum_prod)) == (1 if a == b else 0) for a in range(4) for b in range(4)
               for sum_prod in [total([mul(g[a][c], gi[c][b]) for c in range(4)])])
    d = lambda a, i: diff(a, i) if i < 3 else {}
    Ch = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a, b, c in itertools.product(range(4), repeat=3):
        t = {}
        for f in range(4):
            if gi[a][f]: t = add(t, mul(gi[a][f], add(add(d(g[f][b], c), d(g[f][c], b)), d(g[b][c], f), -1)))
        Ch[a][b][c] = scale(t, Fr(1, 2))
    C0 = [[[value(Ch[a][b][c]) for c in range(4)] for b in range(4)] for a in range(4)]
    Ric = [[sum(value(d(Ch[a][b][c], a)) - value(d(Ch[a][b][a], c)) + sum(C0[a][a][f]*C0[f][b][c] - C0[a][c][f]*C0[f][b][a] for f in range(4))
                for a in range(4)) for c in range(4)] for b in range(4)]
    S = sum(value(gi[a][b])*Ric[a][b] for a in range(4) for b in range(4))
    G = [[Ric[a][b] - value(g[a][b])*S/2 for b in range(4)] for a in range(4)]
    qv, rv = value(q), value(r); e8 = 2*value(diff(m, 1))/(rv*rv*value(r1))
    return unit, e8, (G[0][0] - e8, G[0][1] + qv*G[0][0], G[1][1] + 2*qv*G[0][1] + qv*qv*G[0][0],
                      G[2][2]/rv**2 - value(nu)*e8, G[3][3]/rv**2 - value(nu)*e8)
def total(terms):
    s = {}
    for t in terms: s = add(s, t)
    return s

for seed in (1, 2, 3):
    unit, e8, w = einstein(seed)
    check(f'random functions {seed}: metric times inverse metric is 1 at the point', unit)
    check(f'random functions {seed}: G = 8 pi e (u u + nu spheres), five components, exactly', all(x == 0 for x in w) and e8 != 0,
          'differences ' + ' '.join(map(str, w)) + f',  8 pi e = {e8}')
_, _, w = einstein(1, factor=3)
check('control: with the factor 3 in place of 2 in the equation for q all five differences are nonzero', all(x != 0 for x in w),
      ' '.join(f'{float(x):.4f}' for x in w))
print('RESULT ' + ('ALL CHECKS PASSED' if bad == 0 else f'{bad} CHECKS WRONG'))
sys.exit(bad != 0)
