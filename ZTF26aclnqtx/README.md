# ZTF26aclnqtx | Offline numerical check

This repeats the December decline and colour and selects earlier outbursts from nightly data at 07:55:47.57 −07:47:27.1. It ignores event labels. Significance uses the robust scatter without subtracting the median. The event gaps use UTC dates. In 2023 the unrounded significance matters.

## Inputs and retrieval

- ZTF26aclnqtx_history.csv contains project ATLAS run means and fitted ZTF and DECam science-image photometry. Alert records are excluded. [ATLAS forced photometry](https://fallingstar-data.com/forcedphot/). Request difference photometry at the coordinates above. Credit ATLAS, Tonry et al. (2018), Smith et al. (2020) and Shingles et al. (2021). Start in October 2015. Use no error flag, reduced chi squared below 8, error below 100 microJy and edge distance over 100 pixels. Scale errors by the larger of one and the square root of reduced chi squared.
- weights.csv gives the count and sums of w, wF and wF² for each December station run, with inverse variance weights. It replaces the individual ATLAS exposure table. These station checks use exported rounded values. The historical table may combine stations. The colour uses the Chile c measurement from the more precise project summary.
- fit.csv gives weighted sums for two groups of three ZTF i detections. For the omitted alerts search [ALeRCE](https://alerce.online/) for ZTF26aclnqtx, 13–20 December 2026. Cite Förster et al. (2021). Use t = MJD − 61390 and w = 1/error². The peak magnitude for the amplitude is an input.
- For science images search [ZTF IRSA](https://doi.org/10.26131/IRSA539) and the [NOIRLab archive](https://astroarchive.noirlab.edu/) at the dates in the history table. Credit Palomar ZTF, DECam and Pan-STARRS1 for calibration.

This does not repeat the pixel fits, historical single-exposure cuts, sky-object checks or g/r forced photometry. The classification is photometric.

## Run and verify

Use Python 3.11.18 with the standard library only. Open a terminal in this folder. Run the following commands with the dependencies already installed.

```sh
shasum -a 256 -c checksums.txt
python3 -B reproduce.py
```

The program reads local files only. Compare standard output with result.txt at the paper's precision. Small differences in the last digits can occur across computers. checksums.txt covers every other file in this folder.

## Reuse

Credit the paper and the surveys listed above. The script is under the MIT licence and the tables measured for the paper are under CC BY 4.0, see the main README. Survey data keep the terms of the survey.
