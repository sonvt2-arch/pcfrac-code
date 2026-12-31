"""Kiem ham griffith voi so tay (Tada): CCT, TPB (S/W=4, a/W=.5), DENT."""
import numpy as np
from ketcau import griffith
E, nu, Gc = 1., .3, 1.; Kc = np.sqrt(E / (1 - nu**2))
F, d = griffith('sent', 1, .5, .5, 210e3, .3, 2.7, 'strain'); print('sent', F, d)
F, d = griffith('cct', 1, .4, 3, E, nu, Gc, 'strain'); a = .4; Y = np.sqrt(1 / np.cos(np.pi * a / 2)) * (1 - .025 * a**2 + .06 * a**4); print('cct', F / (Kc / Y / np.sqrt(np.pi * a)), d)
F, d = griffith('dent', 1, .4, 3, E, nu, Gc, 'strain'); Y = (1.122 - .561 * a - .205 * a**2 + .471 * a**3 - .19 * a**4) / np.sqrt(1 - a); print('dent', F / (Kc / Y / np.sqrt(np.pi * a)), d)
F, d = griffith('tpb', 1, .5, 2, E, nu, Gc, 'strain'); a = .5; f = 3 * np.sqrt(a) * (1.99 - a * (1 - a) * (2.15 - 3.93 * a + 2.7 * a * a)) / 2 / (1 + 2 * a) / (1 - a)**1.5; print('tpb', F / (Kc / 4 / f), d)
