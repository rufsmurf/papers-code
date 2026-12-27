# TIC43325349 | Offline numerical check

The historical fit uses nightly medians. The forecast weights 150,000 profiles and resamples 30,000. For each feature it prints MJD, dates, depth and magnitude at 2.5, 16, 50, 84 and 97.5 percent. The baseline uses the historical scatter printed at the end. Model widths and the second dip are assumptions.

## Derived inputs

- nightly.csv contains time, scaled dimming, cycle and band. Use the negative cycles for the historical fit. Windows are centred 22 days after 61402 + 581.9 times the cycle, within 65 days. Band scales for g, V, zg, zr and Gaia G are 0.60, 0.55, 0.72, 0.74 and 0.60 mag. Optical baselines use local medians within 145 days excluding days −17 through +70. Gaia uses the global median. The original ground tables are omitted.
- triplet.csv gives the three flux ratios for each star on camera bH at BJD 2461400.55–2461400.57. Divide by the median from 2461300–2461392 with magnitude error below 0.14. For this file and nightly.csv use [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html). Cite Shappee et al. (2014), Kochanek et al. (2017) and the Sky Patrol V3 paper. Download stars 48817434 and 48817439 at `https://asassn-v3.ifa.hawaii.edu/v3/stars/NUMBER/lc?format=csv`. Release 85548276addd484b, serve ID 59a069d24cd114b7. The flagged live data of 26 December 2026 may change.
- For Gaia in nightly.csv request epoch photometry for 3117307883579047168. ESA/Gaia/DPAC DR4 data use [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) as recorded in the supplied DR4 data credits. Give credit, identify changes and use these data only for noncommercial purposes. [Gaia Archive](https://gea.esac.esa.int/archive/).
- baseline.csv holds the ten neighbouring order statistics needed for linear percentile interpolation. For this file and nightly.csv use ZTF at Palomar via [NASA/IPAC IRSA](https://doi.org/10.26131/IRSA598). Cite Bellm et al. and Masci et al. (2019). Search 97.683458°, −2.189141° within 3 arcsec. Keep catflags zero. For baseline use zg outside days −20 through +70 relative to MJD 61404 modulo 582.3.
- rise.csv gives time and magnitude offsets from MJD 61400 and 15.245 for the last six corrected observations. Search [ALeRCE](https://alerce.online/) for ZTF18acpvkix through 26 December 2026. Cite Förster et al. (2021). Only the four g points enter the likelihood.
- TIC43325349_daily_forecast.csv is the paper's reference. Each of its 15 rows is tested. The script does not check the preliminary flags from raw frames, the NEOWISE suggestion or catalogue classifications.

## Run and verify

Use Python 3.11.18 with NumPy 1.26.4 and SciPy 1.15.3. Open a terminal in this folder. Run the following commands with the dependencies already installed.

```sh
shasum -a 256 -c checksums.txt
python3 -B reproduce.py
```

The program reads local files only. Compare standard output with result.txt at the paper's precision. Small differences in the last digits can occur across computers. checksums.txt covers every other file in this folder.

## Reuse

Credit the paper and the surveys listed above. The script is under the MIT licence and the tables measured for the paper are under CC BY 4.0, see the main README. Survey data keep the terms of the survey.
