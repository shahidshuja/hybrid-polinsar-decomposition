"""Run the hybrid decomposition on PolSARpro files.

With coherence:
    python run_hybrid.py S2_folder out --coh cmplx_coh_Opt1.bin --days 24
Single image:
    python run_hybrid.py S2_folder out
The input folder can also be a PolSARpro T3 folder.
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from envi import read_envi
from hybrid import boxcar, coherency_matrix, cloude_alpha, hybrid_polinsar, hybrid_polsar


def stretch(p):
    db = 10 * np.log10(np.maximum(p, 1e-10))
    lo, hi = np.percentile(db, [2.5, 97.5])
    return np.clip((db - lo) / (hi - lo), 0, 1)


parser = argparse.ArgumentParser()
parser.add_argument('folder', help='PolSARpro S2 or T3 folder')
parser.add_argument('out', help='output folder')
parser.add_argument('--coh', help='first optimum coherence')
parser.add_argument('--days', type=float, help='temporal baseline in days')
parser.add_argument('--alpha', help='alpha.bin from PolSARpro (computed if not given)')
parser.add_argument('--fre3', help='folder with the PolSARpro Freeman_*.bin files '
                    '(computed if not given)')
parser.add_argument('--hmax', type=float,
                    help='upper entropy limit without coherence (none by default)')
parser.add_argument('--win', type=int, default=3, help='averaging window')
parser.add_argument('--crop', type=int, nargs=4, metavar=('R0', 'R1', 'C0', 'C1'))
args = parser.parse_args()
if (args.coh is None) != (args.days is None):
    parser.error('--coh and --days go together')

r0, r1, c0, c1 = args.crop or (None, None, None, None)
window = np.s_[r0:r1, c0:c1]


def load(name):
    x = np.nan_to_num(read_envi(name)[window])
    return x.astype(complex if np.iscomplexobj(x) else float)


def band(name):
    return load(os.path.join(args.folder, name + '.bin'))


if os.path.exists(os.path.join(args.folder, 'T11.bin')):
    T = [band('T11'), band('T22'), band('T33')]
    T += [band(t + '_real') + 1j * band(t + '_imag') for t in ('T12', 'T13', 'T23')]
    T = [boxcar(t, args.win) for t in T]
else:
    T = coherency_matrix(band('s11'), band('s12'), band('s22'), args.win)
fre3 = None
if args.fre3:
    fre3 = [load(os.path.join(args.fre3, 'Freeman_%s.bin' % k)) for k in ('Dbl', 'Vol', 'Odd')]
alpha = load(args.alpha) if args.alpha else cloude_alpha(*T)

if args.coh:
    coh = np.abs(load(args.coh))
    pd, pv, ps, sel = hybrid_polinsar(T, coh, alpha, args.days, fre3=fre3)
else:
    pd, pv, ps, sel = hybrid_polsar(T, alpha, h_max=args.hmax, fre3=fre3)

os.makedirs(args.out, exist_ok=True)
for name, x in (('pd', pd), ('pv', pv), ('ps', ps)):
    np.save(os.path.join(args.out, name + '.npy'), x.astype('float32'))
np.save(os.path.join(args.out, 'selected.npy'), sel)

rgb = np.dstack([stretch(pd), stretch(pv), stretch(ps)])
plt.imsave(os.path.join(args.out, 'rgb.png'), rgb)

total = pd.sum() + pv.sum() + ps.sum()
print('selected pixels: %.1f %%' % (100 * sel.mean()))
print('Pd = %.1f %%, Ps = %.1f %%, Pv = %.1f %%'
      % (100 * pd.sum() / total, 100 * ps.sum() / total, 100 * pv.sum() / total))
