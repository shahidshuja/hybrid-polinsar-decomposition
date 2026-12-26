# Hybrid PolInSAR decomposition

Python code for a hybrid scattering decomposition that uses interferometric
coherence to reduce the volume power over buildings while keeping it over forest.
The paper describing the method is under review.

## Method

T3 is averaged with a 3x3 window. A pixel is selected as a stable urban target if

    H_P > 0.5   and   coherence >= 0.922 exp(-B / 64.7)

where H_P is the entropy of the Pauli powers (T11, T22, T33 divided by the span),
the coherence is the magnitude of the first optimum coherence, and B is the temporal
baseline in days. For selected pixels

    Pv = SPAN sin^2(2 alpha) / (10 coherence)
    Pd = (SPAN - Pv) sin^2(alpha)
    Ps = (SPAN - Pv) cos^2(alpha)

with alpha the mean Cloude-Pottier angle. The other pixels keep the Freeman-Durden
three-component decomposition (FRE3), scaled to the span, so Pd + Pv + Ps = SPAN
everywhere.

For a single image without coherence, pixels are selected with alpha > 47.5 degrees
and H_P > 0.5, and H_P replaces the coherence in Pv.

## Usage

    pip install -r requirements.txt
    python test_hybrid.py

The input is what PolSARpro writes: s11.bin, s12.bin and s22.bin with their .hdr
files, and the optimum coherence cmplx_coh_Opt1.bin, all on the same grid. A T3 folder
(T11.bin, T12_real.bin, ...) works too, it is averaged with the same window.

    python run_hybrid.py path/to/S2 out --coh path/to/cmplx_coh_Opt1.bin --days 24
    python run_hybrid.py path/to/S2 out

The second form is the single-image version. --hmax adds an upper entropy limit to it.
Use --crop R0 R1 C0 C1 for part of a scene and --alpha to read alpha.bin from PolSARpro
instead of computing it.

FRE3 is computed from T3 unless --fre3 gives the PolSARpro folder with Freeman_Dbl.bin,
Freeman_Vol.bin and Freeman_Odd.bin (3x3 window, same grid). The two can differ, mostly
in how many pixels are all volume. The satellite pairs in the paper use the PolSARpro
files, so use --fre3 to follow the paper.

The output is pd.npy, pv.npy, ps.npy, selected.npy and rgb.png (R = Pd, G = Pv, B = Ps).

From Python:

    from hybrid import coherency_matrix, cloude_alpha, hybrid_polinsar

    T = coherency_matrix(hh, hv, vv)
    pd, pv, ps, selected = hybrid_polinsar(T, coh, cloude_alpha(*T), days=24)

## Examples

The folder examples has a 300 x 300 pixel subset of each coherent data set. T3 is already
averaged there, so run them with --win 1:

    python run_hybrid.py examples/rs2/T3 out_rs2 --win 1 --days 24 --coh examples/rs2/coherence/coh_Opt1_mag.bin --fre3 examples/rs2/FRE3 --alpha examples/rs2/alpha/alpha.bin
    python run_hybrid.py examples/tsx/T3 out_tsx --win 1 --days 0.000116 --coh examples/tsx/coherence/coh_Opt1_mag.bin --fre3 examples/tsx/FRE3 --alpha examples/tsx/alpha/alpha.bin
    python run_hybrid.py examples/alos/T3 out_alos --win 1 --days 14 --coh examples/alos/coherence/coh_Opt1_mag.bin --fre3 examples/alos/FRE3
    python run_hybrid.py examples/esar/T3 out_esar --win 1 --days 0.0104 --coh examples/esar/coherence/coh_Opt1_mag.bin --fre3 examples/esar/FRE3

Expected output:

| Subset | Selected | Pd | Ps | Pv |
|---|---|---|---|---|
| rs2 | 28.8 % | 28.6 % | 31.6 % | 39.7 % |
| tsx | 28.1 % | 46.6 % | 31.8 % | 21.6 % |
| alos | 39.2 % | 24.0 % | 31.5 % | 44.5 % |
| esar | 6.5 % | 22.6 % | 24.2 % | 53.2 % |

The threshold was fitted on satellite pairs and may be too strict for the airborne E-SAR pair.
See examples/README.txt for where the data come from. The licence of the code does not
cover them.

## Validation

The folder [validation](validation) has the script that compares the urban area of each model
with a high-resolution basemap of Dehradun, with its settings and results.

## Notes

- The threshold 0.922 exp(-B / 64.7) was fitted on three scenes of one area (baselines
  of about 0, 14 and 24 days, in three different bands). Check it before using it
  on other data.
- FRE3 sets the surface or double-bounce power to zero in some pixels, and this carries
  over to the pixels that are not selected.
- H_P changes if the target is rotated about the line of sight, the
  Cloude-Pottier entropy does not.
- The full satellite scenes used in the paper are licensed and not included.

## Licence

The code is under the MIT licence, see LICENSE. The data in examples is not covered by it.
