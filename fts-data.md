# A measured spatial Fourier coefficient and an eleven-harmonic separation test

Strauch et al. recorded far-field diffraction patterns from an EUV-illuminated object and reference at controlled delays. Their off-axis hologram contains complex coefficients even though each camera pixel records a real intensity. Using **two experimental frames totalling 32 MiB**, we find a delay-induced change of **−0.027879 − 0.142086 i** in a spatial Fourier bin of the hologram. Independently, the deposited delay calibration gives a condition number of **1.341** for separating all eleven harmonics with the authors’ eleven selected delays. These verify a spatially localized interference observable and the conditioning of its temporal inverse. [Strauch et al., Eqs. (1)–(2) and experiment](https://ir.arcnl.nl/pub/413/00325publishedVersion.pdf) · [Jansen, Strauch et al., GRO.data replication set V1.0, CC BY 4.0](https://doi.org/10.25625/YA0MNQ)

## Real camera measurements

The two individually available 2,048×2,048 TIFFs are measured frames 128 and 366. The deposit identifies local artifact corrections in these two images. Their common-clock delays from the authors’ mean of the eleven calibrated delay columns are −2.8489260 and +2.6852851 fs. We applied the source notebook's centred spatial Fourier convention and divided by the pixel count to express coefficients in camera-count units. In the published right-hand hologram region choose Fourier-bin offset $(q_y,q_x)=(64,512)$ from the array centre, or row 1088 and column 1536 with zero-based indexing. The individual coefficients before dark subtraction are

| Frame | Real part | Imaginary part |
|---|---:|---:|
| 128 | +0.0317126 | +0.1025831 |
| 366 | +0.0038336 | −0.0395030 |

A fixed dark image cancels exactly in the difference. Direct summation of the original detector pixels reproduces the FFT difference, and the conjugate bin agrees by reality of the camera image. The RMS magnitude of the change in a 17×17-bin patch is 0.14611, compared with 0.002752 in a perpendicular patch at the same radius. Their ratio of 53.1 is a descriptive spatial contrast. Instrument drift, sample structure and noise all contribute to the two images. The complex number is a **multiwavelength object–reference correlation at a Fourier-plane coordinate**. Its argument depends on detector registration; it does not supply an absolute temporal carrier phase. [Frame 128](https://data.goettingen-research-online.de/api/access/datafile/104620) · [Frame 366](https://data.goettingen-research-online.de/api/access/datafile/104598) · [Original preprocessing notebook](https://data.goettingen-research-online.de/api/access/datafile/107122)

## Separation on the measured clock

On a spatially isolated hologram sideband, the per-bin model is $y_j=\sum_n a_n\exp[-2\pi i(cn/\lambda_0)\tau_j]$ with $\lambda_0=1030$ nm and odd orders $n=13,15,\ldots,33$. The authors use eleven Gaussian-fit delay calibrations from the recorded data and take their mean. Their selection rule gives rows **49, 55, 62, 68, 75, 82, 88, 95, 102, 108, 115**. For comparison across different sample counts, normalize each sensing-matrix column to Euclidean norm one. The final column below is the largest absolute inner product between two distinct harmonic columns, a measure of cross-talk in simple matched filtering. [Calibrated delay table](https://data.goettingen-research-online.de/api/access/datafile/104591) · [Authors’ eleven-delay selection and frequency model](https://data.goettingen-research-online.de/api/access/datafile/107119)

| Delay data | Rank for 11 complex amplitudes | Smallest gain | Condition number | Maximum column overlap |
|---|---:|---:|---:|---:|
| The two TIFFs above | 2 | 0 | ∞ | 0.99984 |
| Eleven selected delays | 11 | 0.82800 | 1.34097 | 0.10818 |
| Full 500-delay scan, frames 1–500 | 11 | 0.94155 | 1.08048 | 0.03133 |
| Eleven selected delays, each harmonic's own clock fit | 11 | 0.82298 | 1.36359 | 0.10930 |

The eleven-delay matrix can separate eleven simultaneous coherent harmonic contributions at a spatial coordinate under this sideband model. This calculation tests the clock and spatial interferometry parts of PC-431; the two images alone leave nine complex harmonic amplitudes undetermined at each unconstrained coordinate. The measurements used reproducible pulses and a structured sample. They do not measure two independent electric polarizations or a single shot's complete signed field. [Original experiment and data availability](https://doi.org/10.1364/OE.523102)

## Reproduction

The checker accepts the three original files and verifies the MD5 fingerprints in the archive metadata. Python with NumPy and Pillow suffices. From this directory use:

~~~sh
curl -fL https://data.goettingen-research-online.de/api/access/datafile/104591 -o delaysnew.dat
curl -fL https://data.goettingen-research-online.de/api/access/datafile/104620 -o frame128.tif
curl -fL https://data.goettingen-research-online.de/api/access/datafile/104598 -o frame366.tif
python3 verify_fts_data.py delaysnew.dat frame128.tif frame366.tif
~~~

[Verification code](verify_fts_data.py) · [Executed output](fts_data_output.txt)
