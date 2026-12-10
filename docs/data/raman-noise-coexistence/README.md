# Receiver spectra in the Raman worked example

## 25 km photon-count spectrum

`thomas2023-fig1a-1550nm.csv` contains all 123 wavelength and count-density pairs
from the 1550 nm series in the original physics demo. The values and their order are
preserved. They were digitized from the orange trace in Fig. 1(a) of
bibkey:thomas2023a. Count density is in thousands of counts per second per mW of
launch power per nm of filter bandwidth.

At 1290 nm the adjacent entries are (1289.59, 2.903) and (1290.27, 3.226).
At 1310 nm they are (1309.73, 20.161) and (1310.41, 20.672). Linear interpolation
in wavelength gives a ratio of 6.57. Choosing either adjacent ordinate at each
wavelength gives 6.25–7.12. As a separate check, the most occupied orange pixel row
within 0.5 nm of each target in the authors' original raster gives about 3.21
and 19.99, a ratio of 6.23. One vertical pixel spans about 0.27 in count-density
units. The ranges characterize reading the graph. The authors offer the underlying
data on request. [Original figure in the paper](https://arxiv.org/pdf/2304.09076#page=2)

## 14 km optical-power spectrum

`aleksic2015-fig4-inset.csv` samples the solid blue measurement in the inset of
Fig. 4 of bibkey:aleksic2015a. The ordinate is received power in dBm in a 0.1 nm
resolution band. The 3.5 dBm value in §5 is the source output. The plotted ratio
cancels a common input coupling loss.

The source JPEG is 1432 × 579 pixels. The extractor fits straight lines to eight
wavelength ticks and five horizontal power gridlines, giving 2.940 pixels/nm and
0.165 dB per vertical pixel. At each whole nm from 1270 through 1350 it interpolates
the median blue-ink row between adjacent pixel columns. It omits ten wavelengths
where the overlaid dashed simulation obscures the blue measurement. The low and high
columns cover the visible blue ink, including one additional pixel in each direction.
They describe graphical readout only. Fig. 4 provides no separate background
spectrum or pointwise experimental uncertainties for this measurement.

To reproduce the CSV, use Python 3 and `djpeg` from libjpeg-turbo. The script verifies
the input image's SHA-256 before extracting the curve.

```sh
curl -fLsS https://figures.academia-assets.com/39606429/figure_004.jpg -o /tmp/aleksic-fig4.jpg
python3 digitize_aleksic2015.py /tmp/aleksic-fig4.jpg /tmp/aleksic-fig4.csv
diff -u aleksic2015-fig4-inset.csv /tmp/aleksic-fig4.csv
```
