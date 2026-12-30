# The weighted integral on the light cones u = const, over several halvings of the mass: a test of the inequality (cone) in Section 10.2 of the paper
# "Slow evaporation of a black hole after a prescribed spherical collapse". Floating point, no error bounds: a test, not a proof. Needs numpy only. About two minutes.
#   2 psi_ur = (f psi_r)_r - U psi,   f = 1 - 2 mu(u)/r,   U = l(l+1)/r^2 + 2 mu/r^3,   mu' = -b/mu^2:  the mass falls from 6 to 1, much faster than in nature.
#   P(u) = int_{r > R(u)} r^q psi_r^2 dr,  R(u) = 10 mu(u),  q = 5/4.   Balance:  P' = S - (loss at R) - (loss in the bulk),  S = R^q U psi(R)^2/2.
#   Statement of the paper:  P(b) - P(a) <= int_a^b S du  for all a < b, with the coefficient 1 in front of P(a), also when the mass falls. NOT: P never grows.
#   Scheme: light cones u = const, points that move along ingoing rays, second order in time.
import sys, time
import numpy as np
T0 = time.time(); q = 1.25; b = .02; c = 10.; M = 6.; mend = 1.; bad = 0
Utot = (M**3 - mend**3)/(3*b); rmax = Utot/2 + 500; h = .1; du = .1
def mass(u, fall): return (M**3 - 3*b*u)**(1/3) if fall else M
def rhs(m, L, r, d, dpsi):
    psi = np.empty(len(r)); psi[0] = 0; np.cumsum(dpsi, out=psi[1:]); y = 1/r; ym = 2/(r[1:] + r[:-1])
    return -.5 + m*y, -m*d*y[1:]*y[:-1], -.5*ym*ym*(L + 2*m*ym)*.5*(psi[1:] + psi[:-1])*d
def run(l, fall):
    L = l*(l + 1.); r = np.arange(2.5*M, rmax, h); d = np.diff(r); s = np.clip((r/M - 3)/4, 0, 1)
    dpsi = np.diff(s**4*(35 - 84*s + 70*s**2 - 20*s**3)*M/r); n = int(Utot/du); rec = []; iS = iX = iW = 0.; old = None
    for i in range(n + 1):
        u = i*du; m = mass(u, fall)
        if i % 4 == 0:
            psi = np.concatenate(([0.], np.cumsum(dpsi))); R = c*m; k = max(np.searchsorted(r, R) - 3, 0)
            rr = r[k:]; dd = d[k:]; rm = .5*(rr[1:] + rr[:-1]); g = dpsi[k:]/dd; pm = .5*(psi[k+1:] + psi[k:-1]); f = 1 - 2*m/rm
            e = np.clip((rr[1:] - R)/dd, 0, 1)*dd; P = np.sum(rm**q*g*g*e)                       # e: the part of each cell with r > R
            bulk = lambda q1: .5*np.sum(((q1*rm**(q - 1)*f - 2*m*rm**(q - 2))*g*g + ((2 - q)*L*rm**(q - 3) + (3 - q)*2*m*rm**(q - 4))*pm**2)*e)
            pR = np.interp(R, rr, psi[k:]); gR = np.interp(R, rm, g); Z = r[-1]
            S = .5*R**q*(L/R**2 + 2*m/R**3)*pR**2
            X = S + ((c*b/m**2 if fall else 0) - (1 - 2/c)/2)*R**q*gR**2 - .5*Z**q*(L/Z**2 + 2*m/Z**3)*psi[-1]**2 - bulk(q); W = X + bulk(q) - bulk(1.)
            if old is not None: iS += 2*du*(S + old[0]); iX += 2*du*(X + old[1]); iW += 2*du*(W + old[2])
            old = (S, X, W); rec.append((u, P, iS, iX, iW))
        m2 = mass(min(u + du, Utot), fall); a1 = rhs(m, L, r, d, dpsi); a2 = rhs(m2, L, r + du*a1[0], d + du*a1[1], dpsi + du*a1[2])
        r = r + .5*du*(a1[0] + a2[0]); d = d + .5*du*(a1[1] + a2[1]); dpsi = dpsi + .5*du*(a1[2] + a2[2])
    return np.array(rec).T
def check(name, good, info=''):
    global bad
    bad += (not good); print(('OK      ' if good else 'FAILED  ') + name + '   ' + info + '   [%.0f s]' % (time.time() - T0), flush=True)
for l, fall in ((0, True), (1, True), (2, True), (0, False), (1, False)):
    u, P, S, X, W = run(l, fall); tag = 'l = %d, %s' % (l, 'mass falls from 6 to 1' if fall else 'mass constant')
    H = P - S; later = np.maximum.accumulate(H[::-1])[::-1]; worst = np.max((later - H)/P)       # largest H(b) - H(a), b >= a, divided by P(a)
    err = np.max(np.abs(P - P[0] - X))/P[0]; wrong = np.max(np.abs(P - P[0] - W))/P[0]; up = int(np.sum(np.diff(P) > 0))
    check(tag + ': the balance closes', err < 2e-3, 'largest error/P(0) %.1e' % err)
    check(tag + ': P(b) - P(a) <= integral of S for all a < b', worst < 1e-6, 'largest excess/P(a) %.1e;  P(end)/P(0) %.1e' % (worst, P[-1]/P[0]))
    check(tag + ', control: with a wrong coefficient (1 for q) in the bulk the balance must not close', wrong > 20*max(err, 1e-4), 'error/P(0) %.1e' % wrong)
    if l: check(tag + ', control: "P never grows" must be wrong, for a falling and for a constant mass', up > 50, 'P grows in %d of %d intervals' % (up, len(P) - 1))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
