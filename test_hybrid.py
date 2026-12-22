"""Checks on simulated data, run with: python test_hybrid.py"""
import numpy as np
from hybrid import (coherency_matrix, cloude_alpha, coherence_threshold, freeman_durden,
                    hybrid_polinsar, hybrid_polsar, pauli_entropy)

rng = np.random.default_rng(1)


def noise(shape):
    return (rng.normal(size=shape) + 1j * rng.normal(size=shape)) / np.sqrt(2)


# left half: rotated double bounce with some clutter, right half: random volume
n = 60
hh, hv, vv = noise((n, 2 * n)), 0.6 * noise((n, 2 * n)), noise((n, 2 * n))
s = noise((n, n))
hh[:, :n] = 2 * s + 0.6 * noise((n, n))
vv[:, :n] = -2 * s + 0.6 * noise((n, n))
hv[:, :n] = 1.2 * s + 0.4 * noise((n, n))
coh = np.full((n, 2 * n), 0.4)
coh[:, :n] = 0.85

T = coherency_matrix(hh, hv, vv)
span = T[0] + T[1] + T[2]
alpha = cloude_alpha(*T)
h = pauli_entropy(*T[:3])

# known values
one, zero = np.ones((1, 1)), np.zeros((1, 1))
assert np.isclose(pauli_entropy(one, one, one), 1).all()
assert np.isclose(pauli_entropy(one, zero, zero), 0).all()
assert np.isclose(cloude_alpha(one, zero, zero, zero, zero, zero), 0).all()
assert np.isclose(cloude_alpha(zero, one, zero, zero, zero, zero), 90).all()
assert np.allclose([coherence_threshold(d) for d in (0, 14, 24)],
                   [0.922, 0.743, 0.636], atol=1e-3)

# Freeman-Durden on pure targets: plane, dihedral and random volume (T11 = 2 T22 = 2 T33)
for t, share in (((1, 0, 0), (0, 0, 1)), ((0, 1, 0), (1, 0, 0)), ((2, 1, 1), (0, 1, 0))):
    p = freeman_durden(*[x * one for x in t], zero + 0j)
    assert np.allclose(np.ravel(p) / sum(t), share)

for name, result in (('PolInSAR', hybrid_polinsar(T, coh, alpha, 24)),
                     ('PolSAR', hybrid_polsar(T, alpha))):
    pd, pv, ps, sel = result
    assert np.allclose(pd + pv + ps, span)
    assert min(pd.min(), pv.min(), ps.min()) >= 0
    print(name)
    for label, half in (('building', np.s_[:, :n]), ('volume', np.s_[:, n:])):
        p = [100 * x[half].sum() / span[half].sum() for x in (pd, ps, pv)]
        print('  %-9s Pd = %.1f %%, Ps = %.1f %%, Pv = %.1f %%, selected %.0f %%'
              % (label, *p, 100 * sel[half].mean()))
    if name == 'PolInSAR':
        assert not sel[:, n:].any()
        assert (sel[:, :n] == (h[:, :n] > 0.5)).all()
print('all checks passed')
