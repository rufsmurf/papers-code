# TIC32711373 | Offline numerical check

The original paper script fits trapezoids to TESS data. It searches for the period in two ground surveys and checks Gaia flux and radial velocity. The added section converts five predictions to geocentric UTC and finds solar angles. It uses the published disc durations for the July contacts.

## Inputs and limits

- TIC32711373_photometry.csv is the paper's grouped relative flux table. The sky position is 09:35:26.21 −43:56:13.5. For original images use [MAST TESScut](https://mast.stsci.edu/tesscut/), sectors 9, 89 and 111. Credit NASA TESS and MAST. For ground observations use [ATLAS forced photometry](https://fallingstar-data.com/forcedphot/). Request difference photometry at the coordinates above. Credit ATLAS, Tonry et al. (2018), Smith et al. (2020) and Shingles et al. (2021). Also use [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html). Cite Shappee et al. (2014), Kochanek et al. (2017) and the Sky Patrol V3 paper. Search this position in release 85548276addd484b. Raw survey tables are omitted.
- TIC32711373_gaia.csv contains selected target and neighbour transits and radial velocities. Search around Gaia DR3 5424698489775781504 and the neighbour 9.1 arcsec away. Times are converted to BJD TDB. Values are rounded and flags added. ESA/Gaia/DPAC DR4 data use [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) as recorded in the supplied DR4 data credits. Give credit, identify changes and use these data only for noncommercial purposes. [Gaia Archive](https://gea.esac.esa.int/archive/).
- The paper grants [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the author's own work only. This copy adds time and angle calculations.

The package starts after extraction. It cannot verify the difference images, the other 54 reductions, the second starting solution for sector 111, disc fits, the bias-corrected DR4 distance, site visibility or corrected Gaia errors. The DR3 distance uses the parallax and G from section 3. The printed Gaia flux errors are formal errors.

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
