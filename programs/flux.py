# Hawking's number lambda_H of the paper "Slow evaporation of a black hole after a prescribed spherical collapse" for one free massless scalar field
# with minimal coupling, and the coefficient c of the formal expansion T(D,D) = c/rho^4 of the stationary tensor far from the hole.
# Floating point, no error bounds; the accuracy is estimated by a second step size, a second frequency grid and a second end radius.
# The proofs in the paper do not use these numbers. Needs numpy only. Less than one minute.
import sys
import numpy as np
bad = 0
def check(name, good, info=''):
    global bad
    bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + name + ('   ' + info if info else ''), flush=True)

def scatter(ell, om, dx=.05, Rend=400., drop=False, d0=1e-9):
    # mass 1, f = 1 - 2/R, potential f (ell/R^2 + 2/R^3). Starts at the horizon with the ingoing wave; returns A, B with psi = A e^(-i om x) + B e^(i om x) at infinity.
    F = lambda y: y/(2 + y)                                               # f as a function of y = R - 2
    U = lambda y: ell[:, None]/(2 + y)**2 + (0. if drop else 2/(2 + y)**3)
    O = om[None, :]; y = d0; psi = np.ones((len(ell), len(om)), complex); dp = -1j*O*psi
    while y < Rend:
        k1 = F(y); k2 = F(y + dx/2*k1); k3 = F(y + dx/2*k2); k4 = F(y + dx*k3)
        ym = y + dx/4*(k1 + k2); yn = y + dx/6*(k1 + 2*k2 + 2*k3 + k4)
        V0, V1, V2 = (F(q)*U(q) - O**2 for q in (y, ym, yn))
        a1 = dp; b1 = V0*psi; a2 = dp + dx/2*b1; b2 = V1*(psi + dx/2*a1); a3 = dp + dx/2*b2; b3 = V1*(psi + dx/2*a2); a4 = dp + dx*b3; b4 = V2*(psi + dx*a3)
        psi = psi + dx/6*(a1 + 2*a2 + 2*a3 + a4); dp = dp + dx/6*(b1 + 2*b2 + 2*b3 + b4); y = yn
    R = 2 + y; l2 = ell[:, None]; s2 = 0. if drop else 1.
    def g(sg):                                                            # e^(+-i om x) sum a_n R^-n
        w = sg*O; a, b = np.ones_like(psi), -l2/(2j*w); G = a + b/R; dG = -b/R**2
        for n in range(1, 9): a, b = b, ((n*(n + 1) - l2)*b - (2*n*n - 2 + 2*s2)*a)/(2j*w*(n + 1)); G = G + b/R**(n + 1); dG = dG - (n + 1)*b/R**(n + 2)
        return G, 1j*w*G + (1 - 2/R)*dG
    gp, dgp = g(+1.); gm, dgm = g(-1.); W = gm*dgp - dgm*gp
    return (psi*dgp - dp*gp)/W, (gm*dp - dgm*psi)/W

def grid(n, top=1.6, low=.006):
    z, w = np.polynomial.legendre.leggauss(n); p = [low, .02, .05, .1, .2, .3, .45, .65, 1., top]
    return np.concatenate([(a + b)/2 + (b - a)/2*z for a, b in zip(p[:-1], p[1:])]), np.concatenate([(b - a)/2*w for a, b in zip(p[:-1], p[1:])])

def numbers(n, dx, Rend, lmax=4, drop=False, T=8*np.pi):
    om, w = grid(n); l = np.arange(lmax + 1.); A, B = scatter(l*(l + 1), om, dx, Rend, drop); t2 = 1/np.abs(A)**2; bose = 1/np.expm1(T*om); low = .006
    lam = (2*l + 1)/(2*np.pi)*((om*t2*bose)@w); lam[0] += 16*low**3/3/(2*np.pi)/T                     # below low: |t_0|^2 = 16 om^2, bose = 1/(T om)
    c = (2*l + 1)/(4*np.pi)*((t2*bose/om)@w)/(2*np.pi); c[0] += 16*low/T/(8*np.pi**2)
    g = om*t2*bose*w*(2*l + 1)[:, None]; return lam, c, float((g*np.abs(np.abs(A)**2 - np.abs(B)**2 - 1)/np.abs(A)**2).sum()/g.sum())

lam, c, wr = numbers(12, .05, 400.); LH = lam.sum(); C = c.sum()
alt = [numbers(12, .1, 400.), numbers(8, .1, 400.), numbers(12, .1, 800.)]
err = max(abs(q[0].sum()/LH - 1) for q in alt); errc = max(abs(q[1].sum()/C - 1) for q in alt)
print('l-parts of lambda_H:', ' '.join('%.3e' % v for v in lam))
check('1 lambda_H = 7.44e-5 within 0.1 percent', abs(LH/7.44e-5 - 1) < 1e-3, '%.5e, estimated relative error %.0e' % (LH, err))
check('2 estimated errors below 1e-3', max(err, errc) < 1e-3, 'lambda_H %.0e, c %.0e' % (err, errc))
check('3 the last part (l = 4) is below 1e-6 of the sum', lam[-1] < 1e-6*LH)
check('4 |A|^2 - |B|^2 = 1: mean defect relative to |A|^2, weighted with the flux', wr < 1e-6, '%.0e' % wr)
A, B = scatter(np.array([0.]), np.array([2e-3]), .1, 4000.); t = 1/abs(A[0, 0])**2/4e-6
check('5 l = 0, om -> 0: |t|^2 = 16 om^2', abs(t/16 - 1) < .03, '%.3f om^2' % t)
A, B = scatter(np.array([0.]), np.array([2e-3]), .1, 4000., drop=True); td = 1/abs(A[0, 0])**2/4e-6
check('6 control: without the term 2/R^3 the value 16 must be missed', abs(td/16 - 1) > .2, '%.3f om^2' % td)
w2 = numbers(8, .1, 400., T=4*np.pi)[0].sum()
check('7 control: twice the temperature must give another number', w2/LH > 5, 'factor %.1f' % (w2/LH))
print('time for the fall of the mass from M to theta M: %.0f (1 - theta^3) M^3' % (1/(3*LH)))
ratio = 4*np.pi*C/LH
print('coefficient c = %.4e;  T(D,D) / T(n,n) = %.1f (M/r)^2 to leading order far out' % (C, ratio))
for R in (25., 100.): print('   infalling part of the energy flux at r = %3.0f M: %.2f percent of the outgoing one' % (R, 100*(1 - 2/R)**2*ratio/4/R**2))
om, w = grid(12); l = np.arange(5.); A, B = scatter(l*(l + 1), om); g = ((2*l + 1)[:, None]/np.abs(A)**2*om/np.expm1(8*np.pi*om)*w).sum(0); kap = float((g*om).sum()/g.sum())
print('mean energy of a quantum, weighted with the energy: %.3f/mu. Rough estimate for independent quanta, no proof: the spread of the mass is' % kap)
print('   sqrt(kappa ((M/mu)^4 - 1))/2, about %.2f (M/mu)^2 for mu much smaller than M; it is equal to mu at mu = %.2f M^(2/3)' % (kap**.5/2, (kap**.5/2)**(1/3)))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
