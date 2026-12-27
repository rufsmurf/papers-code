# TIC251169987 | Offline numerical check

This checks the Perseus revision 1.1. It refits 61 TESS events twice, measures 22 triplets, fits the ZTF drift, tests nine held-out blocks and predicts eight January windows. Table 3 rows are drift, quadratic, static, then six-neighbour medians at the fitted static period, 2.730331 and 1.414835 days.

## Inputs and retrieval

- tess-minima.csv and forecast-2027-01.csv are the project tables A1 and 6. The first defines event membership. The second only checks predictions. The HJD clock for picking windows comes from the original aperture script.
- sector*.npz contains BTJD and project flux series. maps*.npz holds one fitted deficit image per accepted event in A1 order within each sector, plus the WCS target position. Credit NASA TESS and STScI/MAST. For the omitted images use [TESScut](https://mast.stsci.edu/tesscut/) with this URL, replacing S with 18, 58, 85 or 86.

`https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=43.230621&dec=56.483749&y=9&x=9&units=px&sector=S`

Keep quality zero and finite times and pixels. Subtract the median sky at radius ≥3.5 pixels from (4,4). Use normalized Gaussian weights with sigma 0.9 at (4,4) and at the WCS position. The box series averages the central nine pixels. For maps, fit each pixel with a line and the negative integrated Gaussian from the original aperture within 0.24 days. Subtract the median outer coefficient at radius ≥3.5 from the projected target. See DIFFERENCES.md.

- ztf.csv is a project table of barycentric times and magnitude residuals by object. ZTF at Palomar via [NASA/IPAC IRSA](https://doi.org/10.26131/IRSA598). Cite Bellm et al. and Masci et al. (2019). Download the [cone extract](https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%2043.230621%2056.483749%200.000416667&FORMAT=csv). From 3,469 rows select zg and zr, catflags zero and magerr below 0.06. Add half the exposure to MJD UTC and convert to geocentric BJD TDB. Subtract each object's median. The fit recalculates medians on training data for each fold.

## What is missing

The original resampling indices and fit code are missing for the 400 date draws, nine-block uncertainties, separate bands and 500 interval draws. The original candidate screen, rejected fit list, flux moments, full shape tests, shoulder estimator, Gaussian image centres and 2,000 event resamples also need the original recipes or outputs. No raw image or archive table is distributed here.

## Run and verify

Use Python 3.11.18 with NumPy 1.26.4, SciPy 1.15.3 and Astropy 7.2.4. Open a terminal in this folder. Run the following commands with the dependencies already installed.

```sh
shasum -a 256 -c checksums.txt
python3 -B reproduce.py
```

The program reads local files only. Compare standard output with result.txt at the paper's precision. Small differences in the last digits can occur across computers. checksums.txt covers every other file in this folder.
Future UTC times assume the leap seconds known to this Astropy version. ERFA may warn about future years.

## Reuse

Credit the paper and the surveys listed above. The script is under the MIT licence and the tables measured for the paper are under CC BY 4.0, see the main README. Survey data keep the terms of the survey.
