Example subsets, 300 x 300 pixels each, float32 with ENVI headers.

rs2    RADARSAT-2, Dehradun, 24 days between the images
tsx    TanDEM-X, Dehradun, 10 seconds
alos   ALOS PALSAR-2, Dehradun, 14 days
esar   E-SAR L-band, Oberpfaffenhofen, 15 minutes

T3/         coherency matrix, already averaged with a 3x3 window
coherence/  magnitude of the first optimum coherence
FRE3/       Freeman-Durden powers from PolSARpro, 3x3 window
alpha/      Cloude-Pottier alpha from PolSARpro (rs2 and tsx only)

These files are not under the MIT licence of the code.
rs2, tsx and alos: data licensed through the Indian Institute of Remote Sensing (IIRS),
Dehradun, and shared here only as processed subsets. The original images belong to MDA
(RADARSAT-2), DLR (TanDEM-X) and JAXA (ALOS PALSAR-2).
esar: data of the German Aerospace Center (DLR), from the PolSARpro sample datasets.
