# ZTF18aaadsqa | Offline numerical check

This checks the Andromeda paper. It searches 3,281,228 frequencies, then tests 1,450 selected windows in each sector. It also checks the November contrast change and the exclusion of one repeating low interval. The search can take several minutes.

## Derived data and sources

- visits.csv contains camera, band, BJD and local residual for 917 visits from the old analysis. [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html). Cite Shappee et al. (2014), Kochanek et al. (2017) and the Sky Patrol V3 paper. Get [star 4863582](https://asassn-v3.ifa.hawaii.edu/v3/stars/4863582/lc?format=csv). Exclude preliminary data. Group by band and camera at gaps over 15 minutes. Subtract the median of visits 1–60 days away in the same camera and band, requiring four references.
- sector*.npz stores BTJD and fitted Gaussian peak coefficients. Credit NASA TESS and STScI/MAST. Get [TESScut](https://mast.stsci.edu/tesscut/) data at the URL below with S equal to 18, 58 or 85. Keep quality zero, finite times and fluxes and positive finite errors in every pixel. Fit a plane and a sigma 0.8 pixel Gaussian at the WCS position in the central 5 by 5 pixels using inverse variance. The script integrates the fitted template over those pixels.

`https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=32.34481238&dec=41.64968688&y=9&x=9&units=px&sector=S`

- events.csv contains the project selection of red measurements. delta and upper are magnitude and magnitude plus three errors relative to 17.5. Time is barycentric JD minus 2400000.5. strict and zero are the saved quality cuts. ZTF at Palomar via [NASA/IPAC IRSA](https://doi.org/10.26131/IRSA598). Cite Bellm et al. and Masci et al. (2019). Query 32.34481238°, +41.64968688° within one arcsec and select object 697209200009745. Use [frame metadata](https://doi.org/10.26131/IRSA539) for image flags. Apply the cuts on page 18 and exclude exposures touching phase ±0.10.
- bounds.csv and witness.csv are project recovery brackets and 115 interval links. The script recomputes endpoints from the selected exposures, verifies each link and independently sweeps the intervals. bootstrap.csv contains project ZTF parameter draws. The adopted ZTF ephemeris and Gaussian width are fixed inputs from the old fit.

The archive omitted the original full frequency search and TESS analysis. These were reconstructed from the paper. The initial ZTF fit, individual-band searches, all alternative windows, control stars, sinusoidal models and injection tests are outside this run. Raw survey tables are omitted.

## Run and verify

Use Python 3.11.18 with NumPy 1.26.4. Open a terminal in this folder. Run the following commands with the dependencies already installed.

```sh
shasum -a 256 -c checksums.txt
python3 -B reproduce.py
```

The program reads local files only. Compare standard output with result.txt at the paper's precision. Small differences in the last digits can occur across computers. checksums.txt covers every other file in this folder.

## Reuse

Credit the paper and the surveys listed above. The script is under the MIT licence and the tables measured for the paper are under CC BY 4.0, see the main README. Survey data keep the terms of the survey.
