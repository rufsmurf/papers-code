# Code and data for our papers

One folder per paper. Each folder holds the measurements behind the main numbers, one script that recomputes them, the expected output and a short explanation. Everything runs offline.

| Folder | Paper | What the script recomputes |
|---|---|---|
| [TIC32711373](TIC32711373/) | A 433.9-day photometric ephemeris for the candidate eclipsing binary TIC 32711373. [Zenodo](https://doi.org/10.5281/zenodo.25652229) · [alphaXiv](https://www.alphaxiv.org/abs/2612.tic-32711373-eclipsing-binary-ephemeris) | The period, five predicted eclipses, the Gaia light losses and the velocity check |
| [TIC43325349](TIC43325349/) | A forecast for the double fading of TIC 43325349 in Monoceros. [Zenodo](https://doi.org/10.5281/zenodo.25683301) · [alphaXiv](https://www.alphaxiv.org/abs/2612.tic-43325349-double-fading-forecast) | The 582.3-day period and the daily forecast for January to March 2027 |
| [VELA2030](VELA2030/) | A candidate photometric microlensing event in Vela in July 2030. [Zenodo](https://doi.org/10.5281/zenodo.25687469) · [alphaXiv](https://www.alphaxiv.org/abs/2612.vela-microlensing-event-july-2030) | The motion of both stars, the closest approach and the expected brightening |
| [ZTF26aclnqtx](ZTF26aclnqtx/) | ZTF26aclnqtx: A Dwarf Nova Candidate with Seven Recorded Outbursts since 2017. [Zenodo](https://doi.org/10.5281/zenodo.25596126) · [alphaXiv](https://www.alphaxiv.org/abs/2612.ztf26aclnqtx-dwarf-nova-outbursts) | The selection of the outbursts, the fading rate and the colour |
| [TIC251169987](TIC251169987/) | The Changing Eclipse Separation of TIC 251169987. [alphaXiv](https://www.alphaxiv.org/abs/2612.tic-251169987-eclipse-timing) | The eclipse times, the drift and the eight predictions for January 2027 |
| [ZTF18aaadsqa](ZTF18aaadsqa/) | A 206-Minute Clock in ZTF18aaadsqa: Timing Across Three Surveys and the Changing Depth of Stellar Dips. [alphaXiv](https://www.alphaxiv.org/abs/2612.ztf18aaadsqa-stellar-dip-timing) | The 205.955-minute period, the test in three TESS sectors and the change in depth |

## Run it

```sh
python3 -m pip install -r requirements.txt
cd VELA2030
python3 -B reproduce.py
```

Compare the output with `result.txt`. The last digits can differ between computers. Tested with Python 3.11.18. `checksums.txt` lists the SHA-256 sum of every file in a folder.

## What these scripts do not show

They repeat the calculations from the measured values. They do not repeat every step from the original telescope images, and each folder says what is left out. A matching number confirms the arithmetic, not the explanation. Events described as candidates in the papers are still candidates here.

In TIC251169987, four of the numbers that compare images do not match the paper. `TIC251169987/DIFFERENCES.md` lists them. The main result does not depend on those four numbers.

## Data

Measurements come from public surveys: NASA TESS, ESA Gaia, ZTF, ASAS-SN, ATLAS, DECam and 2MASS. Each folder names its sources, how to retrieve the originals and what to cite. Large original files are not copied here. Gaia DR4 extracts are CC BY-NC 3.0 IGO: credit ESA/Gaia/DPAC and use them for noncommercial purposes only.

## Cite

Please cite the paper you use, with the DOI in the table where there is one, and the surveys named in that folder. Author: Rufus Krauss.

## How this was made

The analysis, the scripts and the texts were made with AI (Claude and ChatGPT). The scripts were run again from a clean copy and gave the same output. Found a mistake? Please open an issue.

## Reuse

The scripts are under the MIT licence. Tables measured for the papers are under CC BY 4.0. Survey data keep the terms of the survey.
