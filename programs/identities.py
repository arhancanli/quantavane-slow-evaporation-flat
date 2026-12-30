# Exact checks (computer algebra, sympy) of formulas in the paper "Slow evaporation of a black hole after a prescribed spherical collapse".
# Controls are wrong statements; they must fail. The proofs in the paper are by hand and do not use this program. About one minute.
import sys
import sympy as sp
bad = 0
D = sp.diff
def zero(e):
    e = sp.cancel(sp.together(sp.expand(sp.powsimp(sp.expand(e)))))
    return sp.expand(sp.powsimp(sp.expand(e))) == 0
def ok(name, e, want=True):
    global bad
    good = (zero(e) == want); bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + ('' if want else 'control, must not vanish: ') + name, flush=True)

r, x, u, s, l, p, a, M, L = sp.symbols('r x u s l p a M L')      # L = l(l+1); r stands for the radius rho in units of M
m = sp.Function('m')(u); f = 1 - 2*m/r
print('--- slices and metric')
xi = 8*M**2/r**2 - 1; F = 1 - 2*M/r; eta = 16*M**2/r**2*(1 + 2*M/r)
ok('1 - xi^2 = f eta near the hole', 1 - xi**2 - F*eta); ok('the same with another eta', 1 - xi**2 - F*eta*(1 + M/r), False)
k = sp.Function('k')(r); kp = D(k, r); X = -1 + f*kp; E = kp*(2 - f*kp)
ok('eta = k\'(2 - f k\')', (1 - X**2) - f*E)
ok('in (u, r) the metric is -f du^2 - 2 du dr (coefficient du dr)', -2*f*kp + 2*X + 2); ok('coefficient dr^2', -f*kp**2 + 2*X*kp + E)

print('--- current identity for X = z d_sigma - y d_rho on a static metric')
h = sp.Function('h')(s, r); xg = sp.Function('xi')(r); fg = sp.Function('f')(r); eg = (1 - xg**2)/fg; z = sp.Function('z')(r); y = sp.Function('y')(r)
P = [[-r**2*eg, r**2*xg], [r**2*xg, r**2*fg]]; dh = [D(h, s), D(h, r)]; V2 = [z, -y]; Xh = z*dh[0] - y*dh[1]
Pi = sum(P[i][j]*dh[i]*dh[j] for i in (0, 1) for j in (0, 1))
J = [sum(P[i][j]*dh[j] for j in (0, 1))*Xh - V2[i]*(Pi + L*h**2)/2 for i in (0, 1)]
eq = D(sum(P[0][j]*dh[j] for j in (0, 1)), s) + D(sum(P[1][j]*dh[j] for j in (0, 1)), r) - L*h
B = -D(z, r)*r**2*(xg*dh[0]**2 + fg*dh[0]*dh[1]) + D(y, r)/2*(r**2*fg*dh[1]**2 + r**2*eg*dh[0]**2 - L*h**2) \
    - y/2*(D(r**2*fg, r)*dh[1]**2 + 2*D(r**2*xg, r)*dh[0]*dh[1] - D(r**2*eg, r)*dh[0]**2)
ok('bulk term B(X)', -(D(J[0], s) + D(J[1], r)) - B + Xh*eq)
ok('current of d_sigma', J[1].subs({z: 1, y: 0}).doit() - r**2*(xg*dh[0]**2 + fg*dh[0]*dh[1]))

print('--- waves on outgoing Vaidya metrics, mass m(u) arbitrary')
ps = sp.Function('psi')(u, r); ph = ps/r
box = (D(-r**2*D(ph, r), u) + D(-r**2*D(ph, u), r) + D(r**2*f*D(ph, r), r))/r**2 - L*ph/r**2
U = L/r**2 + 2*m/r**3; eqr = 2*D(ps, u, r) - D(f*D(ps, r), r) + U*ps
ok('wave equation: no m\'(u) in it', r*box + eqr)
w = r**p; Ju = w*D(ps, r)**2; Jr = w*(U*ps**2 - f*D(ps, r)**2)/2
bulk = (p*r**(p - 1)*f - w*D(f, r))/2*D(ps, r)**2 + ((2 - p)*L*r**(p - 3) + (3 - p)*2*m*r**(p - 4))/2*ps**2
ok('identity with weight r^p', sp.simplify((D(Ju, u) + D(Jr, r) + bulk - w*D(ps, r)*eqr)/r**p))
ok('its density on the slices', (Ju + kp*Jr - (w*D(ps, r)**2*(1 - f*kp/2) + kp*w*U*ps**2/2))/w)
q = sp.Function('q')(u, x); fx = 1 - 2*m*x; ch = D(q, x); c2 = D(q, x, 2)
eqx = 2*D(q, u, x) + D(fx*x**2*ch, x) - (L + 2*m*x)*q
ok('equation in x = 1/r', sp.simplify(sp.simplify(eqr.subs(ps, sp.Function('q')(u, 1/r)).doit()).subs(r, 1/x) + x**2*eqx))
c1 = 2*D(q, u, x, x) + fx*x**2*D(q, x, 3) + 4*x*(1 - 3*m*x)*c2 - (L - 2 + 14*m*x)*ch - 2*m*q
ok('commuted equation', D(eqx, x) - c1); ok('commuted equation with 15 for 14', D(eqx, x) - c1 - m*x*ch, False)
W = x**a; Jx = (fx*x**(2 + a)*c2**2 - (L - 2 + 14*m*x)*W*ch**2)/2
b1 = x**(1 + a)*((6 - a)/2 - (9 - a)*m*x)*c2**2 + (a*(L - 2)*x**(a - 1) + 14*m*(a + 1)*W)/2*ch**2 - 2*m*W*q*c2
ok('commuted identity with weight x^a', sp.simplify((D(W*c2**2, u) + D(Jx, x) + b1 - W*c2*c1)/W))
ok('its density on sigma = u - 8x', sp.simplify((W*c2**2 - 8*Jx - (W*c2**2*(1 - 4*fx*x**2) + 4*(L - 2 + 14*m*x)*W*ch**2))/W))
n = lambda e: D(e, u) - f/2*D(e, r)
ok('outgoing rays: d_r(n psi) = -U psi/2', 2*(D(n(ps), r) + U*ps/2) - eqr)
ok('ingoing rays: n(d_r psi) = (m/r^2) d_r psi - U psi/2', 2*(n(D(ps, r)) - m/r**2*D(ps, r) + U*ps/2) - eqr)
Lh = lambda e: D(e, u) + fx*x**2/2*D(e, x); ux1 = (-D(fx*x**2*ch, x) + (L + 2*m*x)*q)/2
def red(e):
    for j in (3, 2, 1, 0): e = e.subs(D(q, u, *([x]*(j + 1))), D(ux1, x, j).doit() if j else ux1)
    return e
ok('transport of x psi_x', red(Lh(x*ch)) - (-(x/2)*(1 - 4*m*x)*x*ch + x*(L + 2*m*x)*q/2))
ok('transport of x^2 psi_xx', red(Lh(x**2*c2)) - (-x*(1 - 4*m*x)*x**2*c2 + x*(L - 2 + 14*m*x)*(x*ch)/2 + m*x**2*q))
c3 = D(q, x, 3)
t3 = lambda k: red(Lh(x**3*c3)) - (-(3*x/2)*(1 - 4*m*x)*x**3*c3 + x*(L - 6 + k*m*x)*(x**2*c2)/2 + 8*m*x**2*(x*ch))
ok('transport of x^3 psi_xxx: damping (3x/2)(1 - 4mx), sources of lower order', t3(38)); ok('the same with 36 for 38', t3(36), False)
print('--- response to a change of the mass')
m1, m2 = sp.Function('m1')(u), sp.Function('m2')(u); q1 = sp.Function('q1')(u, x); zz = q1 - q
e_ = lambda Q, mm: 2*D(Q, u, x) + D((1 - 2*mm*x)*x**2*D(Q, x), x) - (L + 2*mm*x)*Q
S0 = x**3*c2 + 3*x**2*ch + x*q
ok('source of z = psi\' - psi\'\'', (2*D(zz, u, x) + D((1 - 2*m1*x)*x**2*D(zz, x), x) - (L + 2*m1*x)*zz - 2*(m1 - m2)*S0) - e_(q1, m1) + e_(q, m2))
ok('d_x of the source', D(S0, x) - (q + 7*x*ch + 6*x**2*c2 + x**3*D(q, x, 3)))

print('--- multipliers in bounded regions')
dy = lambda e: F*D(e, r); G = -1 - M/r; hy = dy(h); ht = D(h, s)
ok('l = 0', D(2*G*hy*ht, s) - dy(G*(ht**2 + hy**2)) + F*(M/r**2*ht**2 + (M/r**2 + 4/r + 4*M/r**2)*hy**2) - 2*G*hy*(D(h, s, 2) - dy(hy) - 2*F/r*hy))
f1 = 1 - 2/r; F0 = 1 - 3/r; V = f1*(L/r**2 + 2/r**3); yy = lambda e: f1*D(e, r); zr = 1/r
ok('l >= 1', -(F0*yy(V) + yy(yy(yy(F0)))/2)/f1 - (2*(L - 2)*(1 - 3*zr)**2 + 4 - 27*zr + 62*zr**2 - 42*zr**3)/r**3)
Z = sp.Symbol('Z'); Pz = sp.Poly(4 - 27*Z + 62*Z**2 - 42*Z**3, Z)
good = Pz.count_roots(0, sp.Rational(20, 38)) == 0 and Pz.eval(0) > 0; bad += (not good); print(('OK      ' if good else 'FAILED  ') + 'the cubic has no zero for 0 <= 1/r <= 1/1.9')

print('--- Einstein tensor')
th, pph = sp.symbols('th ph'); sn = r**2*sp.sin(th)**2; N4 = range(4)
def einstein(g, Y):
    gi = g.inv().applyfunc(sp.simplify)
    Ga = [[[sum(gi[i, e]*(D(g[e, j], Y[c]) + D(g[e, c], Y[j]) - D(g[j, c], Y[e])) for e in N4)/2 for c in N4] for j in N4] for i in N4]
    R = sp.Matrix(4, 4, lambda b, c: sum(D(Ga[e][b][c], Y[e]) - D(Ga[e][b][e], Y[c]) + sum(Ga[e][e][d]*Ga[d][b][c] - Ga[e][c][d]*Ga[d][b][e] for d in N4) for e in N4))
    return (R - g*sum(gi[i, j]*R[i, j] for i in N4 for j in N4)/2), gi
mu = sp.Function('mu')(s, r); xt = sp.Function('xi')(s, r); ft = 1 - 2*mu/r
Gt, gi = einstein(sp.Matrix([[-ft, xt, 0, 0], [xt, (1 - xt**2)/ft, 0, 0], [0, 0, r**2, 0], [0, 0, 0, sn]]), [s, r, th, pph])
ok('G_sigma^rho = 2 d_sigma(mass)/rho^2, for every time-dependent slicing', sp.simplify(sum(Gt[0, e]*gi[e, 1] for e in N4) - 2*D(mu, s)/r**2))
g_t = [sp.simplify(e_.subs(mu, sp.Function('mu')(s)).doit()) for e_ in (sum(Gt[0, e]*gi[e, 0] for e in N4), sum(Gt[0, e]*gi[e, 1] for e in N4), Gt[1, 1])]
mt = sp.Function('mu')(s); et = (1 - xt**2)/(1 - 2*mt/r); rr = (2*et*D(xt, s) - xt*D(et, s))/r       # slices that move with the mass: xi and eta are functions of r/mu
ok('mass mu(t), any slices: G_t^t = 0', g_t[0]); ok('G_t^r = 2 mu\'/r^2', g_t[1] - 2*D(mt, s)/r**2); ok('G_rr = (2 eta d_t xi - xi d_t eta)/r', sp.simplify(g_t[2] - rr))
ok('G_rr with eta d_t xi in place of 2 eta d_t xi', sp.simplify(g_t[2] - (et*D(xt, s) - xt*D(et, s))/r), False)
Gv = einstein(sp.Matrix([[-f, -1, 0, 0], [-1, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, sn]]), [u, r, th, pph])[0].applyfunc(sp.simplify)
ok('Vaidya: G_uu = -2 m\'/r^2', Gv[0, 0] + 2*D(m, u)/r**2); ok('Vaidya: the other components', sum(Gv[i, j]**2 for i in N4 for j in N4 if (i, j) != (0, 0)))
mh = sp.Function('mh')(r); Bh = sp.Function('B')(r); Fh = 1 - 2*mh/r
Gs, gsi = einstein(sp.diag(-Bh**2*Fh, 1/Fh, r**2, sn), [s, r, th, pph])
ok('static: G_t^t', sp.simplify(Gs[0, 0]*gsi[0, 0] + 2*D(mh, r)/r**2)); ok('static: G_r^r - G_t^t', sp.simplify(Gs[1, 1]*gsi[1, 1] - Gs[0, 0]*gsi[0, 0] - 2*Fh*D(Bh, r)/(r*Bh)))
e = sp.Symbol('e'); b1_, f1_ = sp.symbols('b1 f1'); x1 = -xg*eg*f1_/2; Fe = fg + e*f1_; Be = 1 + e*b1_
ok('first order metric, sigma sigma', D(-Be**2*Fe, e).subs(e, 0) + 2*b1_*fg + f1_); ok('sigma rho', D(Be*(xg + e*x1), e).subs(e, 0) - (b1_*xg - xg*eg*f1_/2))
ok('rho rho', sp.simplify(D((1 - (xg + e*x1)**2)/Fe, e).subs(e, 0) + eg**2*f1_))

print('--- conservation of a static tensor on Schwarzschild, A = T(D,D), B = T(D,n), C = T(n,n), P on the sphere')
A, Bb, C, pp, cu = [sp.Function(nm)(r) for nm in ('A', 'Bb', 'C', 'pp', 'cu')]
def cons(A, Bb, C, pp):
    Tur = Bb + F*A/2; Tuu = C + F*Tur - F**2/4*A
    T = sp.Matrix([[Tuu, Tur, 0, 0], [Tur, A, 0, 0], [0, 0, r**2*pp, 0], [0, 0, 0, sn*pp]]); g0 = sp.Matrix([[-F, -1, 0, 0], [-1, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, sn]]); g0i = g0.inv(); Y = [u, r, th, pph]
    Ga = [[[sum(g0i[i, e]*(D(g0[e, j], Y[c]) + D(g0[e, c], Y[j]) - D(g0[j, c], Y[e])) for e in N4)/2 for c in N4] for j in N4] for i in N4]
    return [sum(g0i[c, d]*(D(T[c, b], Y[d]) - sum(Ga[e][d][c]*T[e, b] + Ga[e][d][b]*T[c, e] for e in N4)) for c in N4 for d in N4) for b in (0, 1)]
d0, d1 = cons(A, Bb, C, pp)
ok('rho^2 (C - f^2 A/4) is constant', sp.simplify(r**2*d0 + D(r**2*(C - F**2*A/4), r)))
Pc = lambda A, Bb: (D(F*r**2*A, r)/2 - D(r**2*Bb, r) + r**2*D(F, r)*A/2)/(2*r)
ok('2 rho P = (f rho^2 A)\'/2 - (rho^2 B)\' + rho^2 f\' A/2', sp.simplify(r**2*d1 + 2*r*(pp - Pc(A, Bb))))
ok('sphere part of the source that is switched off', Pc(cu*A, cu*Bb) - cu*Pc(A, Bb) - r*D(cu, r)*(F*A/2 - Bb)/2)

print('--- conformal change of the stress tensor, g = x^-2 ghat, mass m(u) arbitrary')
u, x, t = sp.symbols('u x t', real=True); Y4 = [u, x, t, pph]; m = sp.Function('m')(u); S = lambda e: sp.simplify(sp.expand(e)); N = N4
class Geo:
    def __init__(o, g):
        o.g = g; gi = o.gi = g.inv().applyfunc(S)
        G = o.G = [[[S(sum(gi[i, e]*(D(g[e, j], Y4[c]) + D(g[e, c], Y4[j]) - D(g[j, c], Y4[e])) for e in N)/2) for c in N] for j in N] for i in N]
        Rm = lambda a, b, c, d: D(G[a][b][d], Y4[c]) - D(G[a][b][c], Y4[d]) + sum(G[a][c][e]*G[e][b][d] - G[a][d][e]*G[e][b][c] for e in N)
        Ru = [[[[S(Rm(a, b, c, d)) for d in N] for c in N] for b in N] for a in N]
        Rl = [[[[S(sum(g[a, e]*Ru[e][b][c][d] for e in N)) for d in N] for c in N] for b in N] for a in N]
        Ric = o.Ric = sp.Matrix(4, 4, lambda b, d: S(sum(Ru[a][b][a][d] for a in N))); R = o.R = S(sum(gi[a, b]*Ric[a, b] for a in N for b in N))
        o.C = [[[[S(Rl[a][b][c][d] - (g[a, c]*Ric[b, d] - g[a, d]*Ric[b, c] - g[b, c]*Ric[a, d] + g[b, d]*Ric[a, c])/2 + R*(g[a, c]*g[b, d] - g[a, d]*g[b, c])/6) for d in N] for c in N] for b in N] for a in N]
        o.Rcu = (gi*Ric*gi).applyfunc(S); o.Ric2 = S(sum(o.Rcu[a, b]*Ric[a, b] for a in N for b in N)); nz = [(a, e) for a in N for e in N if gi[a, e] != 0]
        o.C2 = S(sum(gi[a, e]*gi[b, f_]*gi[c, h_]*gi[d, k_]*o.C[a][b][c][d]*o.C[e][f_][h_][k_] for a, e in nz for b, f_ in nz for c, h_ in nz for d, k_ in nz if o.C[a][b][c][d] != 0))
        o.Gb = S(o.C2 - 2*o.Ric2 + sp.Rational(2, 3)*R**2)
        H = (-Ric*gi*Ric + sp.Rational(2, 3)*R*Ric + (o.Ric2/2 - R**2/4)*g).applyfunc(S)
        o.E = sp.Matrix(4, 4, lambda a, b: S(4*sum(o.Rcu[c, d]*o.C[a][c][b][d] for c in N for d in N) - 2*H[a, b]))
        hR = sp.Matrix(4, 4, lambda a, b: D(R, Y4[a], Y4[b]) - sum(G[e][a][b]*D(R, Y4[e]) for e in N)); o.boxR = S(sum(gi[a, b]*hR[a, b] for a in N for b in N))
        o.I = (2*hR - 2*g*o.boxR - 2*R*Ric + g*R**2/2).applyfunc(S)
    def cov(o, T, rk):
        def F_(ix, e):
            v = D(T(ix), Y4[e])
            for k_ in range(rk):
                for q_ in N:
                    if o.G[q_][e][ix[k_]] != 0: v -= o.G[q_][e][ix[k_]]*T(ix[:k_] + (q_,) + ix[k_ + 1:])
            return v
        return F_
    def div(o, Mx):
        c = o.cov(lambda ix: Mx[ix[0], ix[1]], 2); return [S(sum(o.gi[a, e]*c((a, b), e) for a in N for e in N if o.gi[a, e] != 0)) for b in N]
    def tr(o, Mx): return S(sum(o.gi[a, b]*Mx[a, b] for a in N for b in N))
    def tau(o, w):
        c1 = o.cov(lambda ix: o.C[ix[0]][ix[1]][ix[2]][ix[3]]*w, 4); memo = {}
        def B_(ix):
            if ix not in memo: memo[ix] = S(sum(o.gi[d, e]*c1(ix + (d,), e) for d in N for e in N if o.gi[d, e] != 0))
            return memo[ix]
        c2 = o.cov(B_, 3)
        return sp.Matrix(4, 4, lambda a, b: S(sum(o.gi[c, e]*c2((a, c, b), e) for c in N for e in N if o.gi[c, e] != 0) + sum(o.Rcu[c, d]*o.C[a][c][b][d] for c in N for d in N)*w/2))
Fx = x**2 - 2*m*x**3; gh = sp.Matrix([[-Fx, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, sp.sin(t)**2]]); hh = Geo(gh); gg = Geo((gh/x**2).applyfunc(S)); lw = sp.log(x)
a_, b_, c_ = sp.symbols('a b c'); an = lambda o: a_*o.C2 + b_*o.Gb - 6*c_*o.boxR; T = hh.tau(lw)
Xab = (8*a_*T + b_*(gg.E/x**2 - hh.E) + c_*(gg.I/x**2 - hh.I)).applyfunc(S)
ok('trace of the change = difference of the trace anomalies', S(hh.tr(Xab) - (an(gg)/x**4 - an(hh)))); dv = hh.div(Xab)
for i, nm in ((0, 'u'), (1, 'x')): ok('divergence of the change, component ' + nm, S(dv[i] + D(lw, Y4[i])*an(gg)/x**4))
ok('trace with the wrong sign of one local term', S(hh.tr(8*a_*T - b_*(gg.E/x**2 - hh.E)) - (a_*gg.C2 + b_*gg.Gb)/x**4 + a_*hh.C2 + b_*hh.Gb), False)
fr = lambda Mx: (S(Mx[1, 1]), S(Mx[0, 1] + Fx/2*Mx[1, 1]), S(Mx[0, 0] + Fx*Mx[0, 1] + Fx**2/4*Mx[1, 1]), S(Mx[2, 2])); tf = fr(T); mp = D(m, u)
ok('logarithmic part, component (d_x, d_x) = -2m/x', tf[0] + 2*m/x); ok('component (d_x, n) = 3mx - 8m^2x^2 + 2m\'(1 + ln x)', tf[1] - (3*m*x - 8*m**2*x**2 + 2*mp*(1 + lw)))
ok('local part, component (d_x, d_x) of E and I', sp.Abs(fr(hh.E)[0]) + sp.Abs(fr(hh.I)[0])); ok('local tensor of the Vaidya metric: only (n, n), = 16 m m\' x^5', fr(gg.E)[2] - 16*m*mp*x**5)
Dv = [0, -x**2, 0, 0]; nv = [1, Fx/2, 0, 0]; cd = lambda A_, B_: [S(sum(A_[j]*(D(B_[i], Y4[j]) + sum(gg.G[i][j][k_]*B_[k_] for k_ in N)) for j in N)) for i in N]
ok('nabla_D D = 0 and nabla_D n = 0', sum(v**2 for v in cd(Dv, Dv) + cd(Dv, nv)))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
