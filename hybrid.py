"""Hybrid PolInSAR decomposition: double bounce, volume and surface power."""
import numpy as np
from scipy.ndimage import uniform_filter


def boxcar(x, win=3):
    if np.iscomplexobj(x):
        return uniform_filter(x.real, win) + 1j * uniform_filter(x.imag, win)
    return uniform_filter(x, win)


def coherency_matrix(hh, hv, vv, win=3):
    """Averaged T3 from the scattering matrix. Returns the six unique elements."""
    k1 = (hh + vv) / np.sqrt(2)
    k2 = (hh - vv) / np.sqrt(2)
    k3 = np.sqrt(2) * hv
    t11 = boxcar(np.abs(k1)**2, win)
    t22 = boxcar(np.abs(k2)**2, win)
    t33 = boxcar(np.abs(k3)**2, win)
    t12 = boxcar(k1 * np.conj(k2), win)
    t13 = boxcar(k1 * np.conj(k3), win)
    t23 = boxcar(k2 * np.conj(k3), win)
    return t11, t22, t33, t12, t13, t23


def pauli_entropy(t11, t22, t33):
    """Entropy of the Pauli powers (diagonal of T3), between 0 and 1.

    This is not the Cloude-Pottier entropy, which uses the eigenvalues.
    """
    span = t11 + t22 + t33
    h = np.zeros_like(span)
    for t in (t11, t22, t33):
        p = np.divide(t, span, out=np.zeros_like(span), where=span > 0)
        h -= p * np.log(np.where(p > 0, p, 1)) / np.log(3)
    return h


def cloude_alpha(t11, t22, t33, t12, t13, t23, rows=200):
    """Mean Cloude-Pottier alpha angle in degrees, done in blocks of rows."""
    alpha = np.zeros(t11.shape)
    for i in range(0, t11.shape[0], rows):
        s = slice(i, i + rows)
        T = np.empty(t11[s].shape + (3, 3), dtype=complex)
        T[..., 0, 0], T[..., 1, 1], T[..., 2, 2] = t11[s], t22[s], t33[s]
        T[..., 0, 1], T[..., 1, 0] = t12[s], np.conj(t12[s])
        T[..., 0, 2], T[..., 2, 0] = t13[s], np.conj(t13[s])
        T[..., 1, 2], T[..., 2, 1] = t23[s], np.conj(t23[s])
        lam, vec = np.linalg.eigh(T)
        lam = np.clip(lam, 0, None)
        total = lam.sum(axis=-1)
        a = np.arccos(np.clip(np.abs(vec[..., 0, :]), 0, 1))
        alpha[s] = np.divide((lam * a).sum(axis=-1), total,
                             out=np.zeros_like(total), where=total > 0)
    return np.degrees(alpha)


def coherence_threshold(days):
    """Coherence threshold for a temporal baseline in days."""
    return 0.922 * np.exp(-days / 64.7)


def freeman_durden(t11, t22, t33, t12):
    """Freeman-Durden three-component decomposition (FRE3)."""
    span = t11 + t22 + t33
    # covariance terms, with the volume part removed
    fv = 1.5 * t33
    c11 = (t11 + t22) / 2 + t12.real - fv
    c33 = (t11 + t22) / 2 - t12.real - fv
    re = (t11 - t22) / 2 - fv / 3
    im = -t12.imag

    # nothing left for surface and double bounce, all power is volume
    allvol = (c11 <= 0) | (c33 <= 0)
    c11 = np.where(allvol, 1, c11)
    c33 = np.where(allvol, 1, c33)

    # keep |C13|^2 below C11 C33
    r = re**2 + im**2
    k = np.where(r > c11 * c33, np.sqrt(c11 * c33 / np.maximum(r, 1e-30)), 1)
    re, im = re * k, im * k
    det = c11 * c33 - re**2 - im**2

    with np.errstate(divide='ignore', invalid='ignore'):
        # surface dominant, alpha = -1
        fd = det / (c11 + c33 + 2 * re)
        fs = c33 - fd
        ps1 = fs + ((re + fd)**2 + im**2) / fs
        pd1 = 2 * fd
        # double bounce dominant, beta = 1
        fs = det / (c11 + c33 - 2 * re)
        fd = c33 - fs
        ps2 = 2 * fs
        pd2 = fd + ((re - fs)**2 + im**2) / fd

    ps = np.nan_to_num(np.where(re >= 0, ps1, ps2))
    pd = np.nan_to_num(np.where(re >= 0, pd1, pd2))
    ps = np.where(allvol, 0, np.maximum(ps, 0))
    pd = np.where(allvol, 0, np.maximum(pd, 0))
    pv = np.where(allvol, span, 4 * t33)
    return scale_to_span(pd, pv, ps, span)


def scale_to_span(pd, pv, ps, span):
    """Scale the three powers of each pixel so that they add up to the span."""
    pd, pv, ps = np.abs(pd), np.abs(pv), np.abs(ps)
    total = pd + pv + ps
    f = np.divide(span, total, out=np.zeros_like(span), where=total > 0)
    return pd * f, np.where(total > 0, pv * f, span), ps * f


def split_power(span, alpha, reduction, C=10):
    """Volume from alpha and the reduction term, the rest split by alpha."""
    a = np.radians(alpha)
    pv = np.minimum(span * np.sin(2 * a)**2 / (C * reduction), span)
    pd = (span - pv) * np.sin(a)**2
    ps = (span - pv) * np.cos(a)**2
    return pd, pv, ps


def hybrid_polinsar(T, coh, alpha, days, C=10, fre3=None):
    """Hybrid model with coherence.

    T     : output of coherency_matrix
    coh   : magnitude of the first optimum coherence
    alpha : Cloude-Pottier alpha in degrees
    days  : temporal baseline
    fre3  : pd, pv, ps from PolSARpro's Freeman-Durden (computed if not given)
    Returns pd, pv, ps and the mask of selected pixels.
    """
    t11, t22, t33, t12 = T[:4]
    span = t11 + t22 + t33
    if fre3 is None:
        fre3 = freeman_durden(t11, t22, t33, t12)
    pd, pv, ps = scale_to_span(*fre3, span)

    sel = (pauli_entropy(t11, t22, t33) > 0.5) & (coh >= coherence_threshold(days))
    pd[sel], pv[sel], ps[sel] = split_power(span[sel], alpha[sel], coh[sel], C)
    return pd, pv, ps, sel


def hybrid_polsar(T, alpha, C=10, alpha_min=47.5, h_max=None, fre3=None):
    """Single-image version, entropy takes the place of the coherence.

    Give h_max to also leave out pixels with an entropy of h_max or more.
    """
    t11, t22, t33, t12 = T[:4]
    span = t11 + t22 + t33
    if fre3 is None:
        fre3 = freeman_durden(t11, t22, t33, t12)
    pd, pv, ps = scale_to_span(*fre3, span)

    h = pauli_entropy(t11, t22, t33)
    sel = (alpha > alpha_min) & (h > 0.5)
    if h_max is not None:
        sel &= h < h_max
    pd[sel], pv[sel], ps[sel] = split_power(span[sel], alpha[sel], h[sel], C)
    return pd, pv, ps, sel
