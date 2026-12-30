# Numbers in the section "Which stars are allowed" of the paper "Slow evaporation of a black hole after a prescribed spherical collapse".
# A spherical star has no circular light ray exactly if   G(r) := 3 (m/r) (1 + p/ebar) = 3 m/r + 4 pi r^2 p   is less than 1 at all radii.
# Floating point, no error bounds; no proof uses these numbers. Needs numpy only. A few seconds.
import sys
import numpy as np
bad = 0
def check(name, good, info=''):
    global bad
    bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + name + ('   ' + info if info else ''), flush=True)

# Tolman's solution VII: density proportional to 1 - x^2, x = r/R, b = M/R. Units R = 1: mu = m/R, E = 4 pi e R^2, P = 4 pi p R^2.
x = np.linspace(1e-4, 1, 100001)
def tolman(b):
    mu = b*x**3*(5 - 3*x**2)/2; E = 7.5*b*(1 - x**2); el = 1 - 2*mu/x
    w = np.log(x**2 - 5/6 + np.sqrt(el/(3*b))); w1 = np.log(1/6 + np.sqrt((1 - 2*b)/(3*b)))
    phi = (w1 - w)/2 + np.arctan(np.sqrt(b/(3*(1 - 2*b))))
    return mu, E, np.sqrt(3*b*el)*np.tan(phi) - b/2*(5 - 3*x**2)
def residual(mu, E, P):                                    # equation of hydrostatic equilibrium, without the end points
    return np.abs(np.gradient(P, x) + (E + P)*(mu + x**3*P)/(x*(x - 2*mu)))[2:-2].max()
for b, expected in ((.17, .5338), (.20, .6291), (.25, .7899), (.27, .8554)):
    mu, E, P = tolman(b); G = 3*mu/x + x**2*P; i = G.argmax()
    check(f'Tolman VII, M/R = {b:.2f} (R/M = {1/b:.2f}): equilibrium, zero pressure at the surface', residual(mu, E, P) < 1e-6 and abs(P[-1]) < 1e-12,
          f'residual {residual(mu, E, P):.1e}')
    check(f'Tolman VII, M/R = {b:.2f}: no circular light ray, largest G = {expected}', abs(G[i] - expected) < 1e-4, f'G = {G[i]:.4f} at r/R = {x[i]:.3f}')
check('control: the equilibrium test fails if the pressure is changed by one percent', residual(mu, E, 1.01*P) > 1e-3, f'residual {residual(mu, E, 1.01*P):.1e}')

# Constant density: p/e = (s - s1)/(3 s1 - s), s^2 = 1 - 2 b x^2, s1 = s(1). The largest G is 3 M/R, so the condition is exactly R > 3M.
def uniform(b):
    s = np.sqrt(1 - 2*b*x**2); s1 = np.sqrt(1 - 2*b); return (3*b*x**2*(1 + (s - s1)/(3*s1 - s))).max()
check('constant density: largest G = 3 M/R for M/R = 0.20, 0.32, 0.34', all(abs(uniform(b) - 3*b) < 1e-9 for b in (.20, .32, .34)))
check('control: for M/R = 0.34 the condition is violated', uniform(.34) > 1)

# The example, radius 10: a shell that falls from rest at r = 10 reaches r = 1.65 at the angle theta_0 = (eta + sin eta)/2, r/10 = (1 + cos eta)/2;
# a homogeneous ball has its centre at r = 0 at the angle pi/2.
eta = np.arccos(2*1.65/10 - 1); t0 = (eta + np.sin(eta))/2; q = t0/(np.pi/2)
check('example: theta_0/(pi/2) = 0.97, largest thickness of the layer about two percent of the radius', abs(q - .97) < 5e-4 and abs(1 - q**(2/3) - .02) < 1e-3,
      f'theta_0 = {t0:.4f}, ratio {q:.4f}, thickness {1 - q**(2/3):.4f}')
print('RESULT ' + ('ALL CHECKS PASSED' if bad == 0 else f'{bad} CHECKS WRONG'))
sys.exit(bad != 0)
