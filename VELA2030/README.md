# VELA2030 | Offline numerical check

This checks the July 2030 lens prediction. It fits the two stars, resamples 37 time blocks and tests larger catalogue errors. Each simulation uses 20,000 draws. The last three lines give Table 1 directly. Reading rounded CSV numbers and rounding again can change a last digit.

## Inputs and retrieval

- DR4.csv contains two Gaia catalogue records. Run `SELECT * FROM gaiadr4.gaia_source WHERE source_id IN (5353795554766535296,5353795554760773632)` at [Gaia TAP](https://gea.esac.esa.int/tap-server/tap/sync).
- Both source-number.epoch files are Gaia epoch astrometry. source_phot.csv contains source G photometry for 5353795554760773632. At [Gaia DataLink](https://gea.esac.esa.int/data-server/data) use ID equal to Gaia DR4 followed by a space and the number. Request FORMAT=csv with RETRIEVAL_TYPE=EPOCH_ASTROMETRY or EPOCH_PHOTOMETRY. The catalogue and epoch extracts are unchanged. ESA/Gaia/DPAC DR4 data use [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) as recorded in the supplied DR4 data credits. Give credit, identify changes and use these data only for noncommercial purposes. [Gaia Archive](https://gea.esac.esa.int/archive/).
- The 2MASS table is omitted. The script uses the two published Ks inputs. Look up 10432554-5500527 in [2MASS PSC](https://irsa.ipac.caltech.edu/Missions/2mass.html), columns k_m and k_msigcom. Credit the University of Massachusetts and IPAC/Caltech, with NASA and NSF funding.
- lens_vela_table.csv is the project's numerical reference, used only after fitting. The check does not repeat the search for earlier papers or establish the true mass.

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
