# Waves of one angular momentum l on the slices of the paper "Slow evaporation of a black hole after a prescribed spherical collapse", up to infinity.
# Floating point, no error bounds: a test of the statements, not a proof. Needs numpy only. Less than two minutes.
#   psi = rho phi, x = 1/rho from 0 (infinity) to a little inside the hole;  Pi = eh psi_s + xi psi_x;  Pi_s = d_x(-xi psi_s + x^2 f psi_x) - (l(l+1) + V) psi
#   The grid is finer near x = 0, because at the time t the wave has a layer of width 1/t there. Largest speed in x: 1/8 there, so the time step is below 16 grid steps.
import sys, time
import numpy as np
bad = 0; T0 = time.time()
def check(name, good, info=''):
    global bad
    bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + name + ('   ' + info if info else '') + '   [%.0f s]' % (time.time() - T0), flush=True)
def smooth(t): t = np.clip(t, 0, 1); return t**4*(35 - 84*t + 70*t**2 - 20*t**3)
def dsm(t): t = np.clip(t, 0, 1); return 140*t**3*(1 - t)**3

class Run:
    # mass(t) returns m, m'; pot(t) returns an additional constant in the potential (used in one control only); al: share of the uniform part of the grid
    def __init__(o, l, mass, N, al=1., xmax=1.05, pot=None):
        o.L2 = l*(l + 1); o.mass = mass; o.pot = pot; q = np.linspace(0, 1, N + 1); o.dq = q[1]
        o.x = x = xmax*(al*q + (1 - al)*q**3); o.jac = xmax*(al + 3*(1 - al)*q**2)
        o.w = smooth((.1 - x)/.05); wx = -dsm((.1 - x)/.05)/.05; o.zeta = -8*x*o.w; o.zx = -8*o.w - 8*x*wx
    def coef(o, t):
        x, w = o.x, o.w; m, mp = o.mass(t - o.zeta); f = 1 - 2*m*x; q = (1 - w)*8*m*m + 8*w*f; near = (w == 0)
        kk = np.where(near, 0, (1 - w)*8*m*m/np.where(np.abs(f) < 1e-9, 1, f) + 8*w); eh = np.where(near, 16*m*m*(1 + 2*m*x), kk*(2 - x*x*q))
        V = x*((1 - w)*16*m - 16*w*x)*mp + 2*m*x - 2*x*x*mp*o.zx + (o.pot(t - o.zeta) if o.pot else 0)
        return m, f, -1 + x*x*q, eh, V
    def D(o, u):
        d = np.empty_like(u); h = 12*o.dq; d[2:-2] = u[:-4] - 8*u[1:-3] + 8*u[3:-1] - u[4:]
        d[0] = -25*u[0] + 48*u[1] - 36*u[2] + 16*u[3] - 3*u[4]; d[1] = -3*u[0] - 10*u[1] + 18*u[2] - 6*u[3] + u[4]
        d[-1] = 25*u[-1] - 48*u[-2] + 36*u[-3] - 16*u[-4] + 3*u[-5]; d[-2] = 3*u[-1] + 10*u[-2] - 18*u[-3] + 6*u[-4] - u[-5]
        return d/(h*o.jac)
    def damp(o, u): d = np.zeros_like(u); d[3:-3] = (u[:-6] - 6*u[1:-5] + 15*u[2:-4] - 20*u[3:-3] + 15*u[4:-2] - 6*u[5:-1] + u[6:])*5/64; return d
    def rhs(o, t, psi, Pi):
        m, f, xi, eh, V = o.coef(t); px = o.D(psi); ps = (Pi - xi*px)/eh
        return ps + o.damp(psi), o.D(-xi*ps + o.x**2*f*px) - (o.L2 + V)*psi + o.damp(Pi)
    def go(o, psi, Pi, t, t1, dt, at=None, every=0):
        for k in range(int(round((t1 - t)/dt))):
            a = o.rhs(t, psi, Pi); b = o.rhs(t + dt/2, psi + dt/2*a[0], Pi + dt/2*a[1]); c = o.rhs(t + dt/2, psi + dt/2*b[0], Pi + dt/2*b[1]); d = o.rhs(t + dt, psi + dt*c[0], Pi + dt*c[1])
            psi = psi + dt/6*(a[0] + 2*b[0] + 2*c[0] + d[0]); Pi = Pi + dt/6*(a[1] + 2*b[1] + 2*c[1] + d[1]); t += dt
            if every and (k + 1) % every == 0: at(t, psi, Pi, o)
        return psi, Pi
def start(o):                                                             # smooth up to infinity, with psi and psi_x not zero there
    x = o.x; psi = np.exp(-(x - .15)**2/.02); return psi, o.coef(0.)[2]*o.D(psi)
one = lambda t: (np.ones_like(t), np.zeros_like(t))

T = 200.
def slow(t): return 1 - .25*t/T, -.25/T*np.ones_like(t)
def slopes(l, mass, N, al, dt):
    o = Run(l, mass, N, al); p, q = start(o); rec = []
    def at(t, psi, Pi, o):
        m, f, xi, eh, V = o.coef(t); px = o.D(psi); ps = (Pi - xi*px)/eh; g = o.D(psi*o.x)
        rec.append((t, np.sum((ps**2 + g**2 + o.L2*psi**2)*(o.x < 1/(1.9*m))*o.jac)*o.dq, abs(ps[0]), abs(psi[0]), px[0] - 8*ps[0]))   # last entry: d_x psi at fixed u
    o.go(p, q, 0., T, dt, at, int(round(10/dt))); r = np.array(rec); i, j = len(r)//2 - 1, -1
    return [np.log(r[j, k]/r[i, k])/np.log(r[j, 0]/r[i, 0]) for k in (1, 2, 3)] + [r[i, 4]/r[0, 4], T*r[j, 3]/abs(2*r[0, 4])]
print('exponents between t = 100 and t = 200;  the paper proves at least -3, -3/2, -1 (up to any delta > 0)')
res = {}
for nm, mass in (('constant mass', one), ('mass falls from 1 to 3/4', slow)):
    for l in (0, 1):
        e = res[nm, l] = slopes(l, mass, 240, .2, .01)
        check('%s, l = %d' % (nm, l), e[0] < -2.9 and e[1] < -1.5 and e[2] < -.95, 'energy %.4f   n psi at infinity %.4f   psi at infinity %.4f' % tuple(e[:3]))
    e = res[nm, 0]
    check('%s, l = 0: psi_x at infinity does not decay (exact conservation), and t psi -> 2 psi_x there: the exponent -3 is the true one' % nm, abs(e[3] - 1) < .01 and abs(e[4] - 1) < .1,
          'psi_x: end/start %.4f   t psi/(2 psi_x) %.3f' % tuple(e[3:]))
e = slopes(0, one, 300, .2, .008); dev = max(abs(a - b) for a, b in zip(e[:3], res['constant mass', 0][:3]))
check('another resolution, l = 0', dev < .05, 'largest change of an exponent %.4f' % dev)

print('response to a change of the mass by a small step at the age s; Sym = largest value of |psi|, |x psi_x|, |x^2 psi_xx|; values divided by step * Sym')
d = 1e-3
def response(l, s, control=False):
    st = lambda t: d*smooth((t - s)/2); A = Run(l, one, 300, .3)
    B = Run(l, one, 300, .3, pot=st) if control else Run(l, lambda t: (1 + st(t), d*dsm((t - s)/2)/2), 300, .3)
    p, q = A.go(*start(A), 0., s, .015); Sym = max(abs(p).max(), abs(A.x*A.D(p)).max(), abs(A.x**2*A.D(A.D(p))).max())
    a = A.go(p, q, s, s + 4, .01); b = B.go(p, q, s, s + 4, .01); z = (b[0] - a[0])/d; far = A.x <= .05
    zx = A.D(z); return abs(z).max()/Sym, abs(zx[far]).max()/Sym, abs(A.D(zx)[far]).max()/Sym, abs(A.D(a[0])[far]).max()/Sym, abs(A.D(A.D(a[0]))[far]).max()/Sym
normal = {}
for l in (0, 1):
    R = normal[l] = [response(l, s) for s in (25., 50., 100.)]
    for s, r in zip((25, 50, 100), R): print('   l = %d, age %3d: |z| %.2f  |z_x| %.2f  |z_xx| %.2f     the wave itself: |psi_x| %.0f  |psi_xx| %.0f' % (l, s, *r))
    check('l = %d: the response stays regular at infinity, although the wave does not' % l, max(max(r[:3]) for r in R) < 10 and R[-1][4] > 1000 and R[-1][4] > 3*R[0][4])
c0, c1 = response(0, 25., True), response(0, 100., True)
check('control: a change that does not carry a power of x must give a growing response', c1[2] > 5*c0[2] and c1[2] > 10*normal[0][-1][2], '|z_xx| %.0f at age 25, %.0f at age 100' % (c0[2], c1[2]))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
