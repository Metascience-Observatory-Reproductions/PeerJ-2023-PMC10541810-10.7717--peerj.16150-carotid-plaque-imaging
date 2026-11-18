# Reproducing data in "Comparison of ultrasonic shear wave elastography, AngioPLUS planewave ultrasensitive imaging, and optimized high-resolution magnetic resonance imaging in evaluating carotid plaque stability" with a random number generator

**Summary**

- All 400 values in four columns (Age, BMI, Plaque thickness, IMT) of the supplementary raw-data file, for both the Vulnerable (62 rows) and Stable (38 rows) sheets, are reproduced exactly at their printed precision by one stream of MATLAB's default random normal generator, `rng('default'); randn`, draws 0-585.
- Each column is `round(mean + sd * z)` over one block of consecutive draws. The mean and SD are the ones the paper's Tables 2 and 3 print for the group (for example plaque thickness 3.23 ± 0.63 and 2.06 ± 0.77).
- The paper calls the file "Raw Data" and does not say the values were generated or simulated.
- The rows' own means and SDs differ from the printed ones (vulnerable-group age: 60.42 ± 4.22 in the rows, 59.67 ± 3.54 printed). The printed t statistics equal the t recomputed from the printed mean ± SD, not from the rows.
- Plaque thickness and IMT (200 cells) are in draw order. Age and BMI (200 cells) use the same draws but in a different row order, which was found by matching and is not explained.

## Paper

Shaoqin Zhang, Shuyan Jiang, Chunye Wang, Chao Han. "Comparison of ultrasonic shear wave elastography, AngioPLUS planewave ultrasensitive imaging, and optimized high-resolution magnetic resonance imaging in evaluating carotid plaque stability". *PeerJ* 11:e16150 (2023).
DOI: [10.7717/peerj.16150](https://doi.org/10.7717/peerj.16150) · Europe PMC: [PMC10541810](https://europepmc.org/article/PMC/PMC10541810)

## Dataset

The article's only supplementary file, `peerj-11-16150-s001.xlsx`, is listed as "Supplemental Information 1 Raw Data". The Data Availability statement says: "The raw data are available in the Supplementary File". It has two sheets, `Vulnerable` (62 patients) and `Stable` (38 patients), one row per patient, with 15 columns: Num, Gender, Age, BMI, five history columns, Plaque thickness (mm), IMT (mm), three further ultrasound features and the degree of carotid stenosis. `PMC10541810-carotid-plaque.csv` is a transcription of both sheets with the paper's column names (one extra `Sheet` column).

What the paper says about these measurements: "A total of 100 patients who underwent carotid endarterectomy at our hospital from October 2019 to August 2022 were enrolled" (Abstract, Methods); "Plaque thickness, carotid intima-media thickness (IMT), and stenosis were also measured." (Methods, Conventional ultrasound examination); "The double-entry method was used to ensure that the collected data were true and reliable." (Statistical methods). Tables 2 and 3 give age, BMI, plaque thickness and IMT as mean ± SD (x̄ ± s) for each group. Nothing in the paper mentions simulation, random numbers or generated values.

## Finding

```matlab
rng('default');                     % Mersenne Twister, seed 5489
z = randn(586, 1);                  % replay.py counts draws from 0; MATLAB indices are 1-based
% Vulnerable group, n = 62
age_v = round(59.67 + 3.54 * z(1:62));      bmi_v = round(25.88 + 2.56 * z(125:186), 2);
pt_v  = round(3.23 + 0.63 * z(387:448), 1); imt_v = round(1.37 + 0.38 * z(449:510), 1);
% Stable group, n = 38
bmi_s = round(25.74 + 2.78 * z(249:286), 2); age_s = round(59.31 + 3.68 * z(287:324));
pt_s  = round(2.06 + 0.77 * z(511:548), 1);  imt_s = round(1.33 + 0.41 * z(549:586), 1);
% the sheet's Age and BMI rows hold these vectors in the row order PERM (see below)
```

- **Distributions.** Every column is a normal draw scaled by the mean and SD printed in Tables 2 and 3 and printed to the precision of the sheet (age to 0 decimals, BMI to 2, plaque thickness and IMT to 1). Nothing is clipped or floored.
- **Stream positions.** Draws 0-61 vulnerable age; 124-185 vulnerable BMI; 386-447 vulnerable plaque thickness; 448-509 vulnerable IMT; 248-285 stable BMI; 286-323 stable age; 510-547 stable plaque thickness; 548-585 stable IMT. The vulnerable group uses the blocks in the order age, BMI, plaque thickness, IMT with unused draws between age and BMI and between BMI and plaque thickness; the stable group uses BMI, age, plaque thickness, IMT.
- **Draw order.** Plaque thickness and IMT: row *i* of the sheet is draw *i* of its block, in both sheets (200 cells).
- **Row order of Age and BMI.** Row *r* of the sheet holds draw `PERM[r]` of the Age block and of the BMI block, the same index for both columns (`PERM` is listed in `replay.py`). It was found by matching each row's (Age, BMI) pair to the draws; for every one of the 100 rows exactly one draw is compatible with both values, so `PERM` is unique, and it is not a sort by a visible column (checks.py, section 3). No seeded generator was found that produces it, so these 200 cells reproduce only given `PERM`.
- **Derived columns.** None: the sheets hold no calculated columns.
- **Paper's statement.** The paper does not say the values were generated or simulated.

Run `python replay.py` (needs NumPy only; it re-implements MATLAB's `randn` on the Mersenne Twister outputs) or `octave --no-gui --quiet replay.m`. The last line printed is:

```
400 of 400 cells reproduced exactly at their printed precision.
```

## Published vs generated values

Generated values are rounded to the printed precision. The first and last three rows of each sheet are shown; `compare.csv` has all 100 rows with the exact (unrounded) generated values and the differences.

<table>
<tr><th rowspan="2">Sheet</th><th rowspan="2">Num</th><th colspan="2">Age (years)</th><th colspan="2">BMI (kg/m2)</th><th colspan="2">Plaque thickness (mm)</th><th colspan="2">IMT (mm)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Vulnerable</td><td>1</td><td>59</td><td>59</td><td>26.67</td><td>26.67</td><td>3.8</td><td>3.8</td><td>1.2</td><td>1.2</td></tr>
<tr><td>Vulnerable</td><td>2</td><td>57</td><td>57</td><td>26.88</td><td>26.88</td><td>3.7</td><td>3.7</td><td>1.6</td><td>1.6</td></tr>
<tr><td>Vulnerable</td><td>3</td><td>65</td><td>65</td><td>23.01</td><td>23.01</td><td>2.7</td><td>2.7</td><td>1.3</td><td>1.3</td></tr>
<tr><td colspan="10" align="center">…</td></tr>
<tr><td>Vulnerable</td><td>60</td><td>62</td><td>62</td><td>26.78</td><td>26.78</td><td>4.2</td><td>4.2</td><td>2.4</td><td>2.4</td></tr>
<tr><td>Vulnerable</td><td>61</td><td>59</td><td>59</td><td>25.83</td><td>25.83</td><td>3.2</td><td>3.2</td><td>0.9</td><td>0.9</td></tr>
<tr><td>Vulnerable</td><td>62</td><td>59</td><td>59</td><td>23.71</td><td>23.71</td><td>4.3</td><td>4.3</td><td>0.7</td><td>0.7</td></tr>
<tr><td>Stable</td><td>1</td><td>61</td><td>61</td><td>25.92</td><td>25.92</td><td>1.2</td><td>1.2</td><td>0.9</td><td>0.9</td></tr>
<tr><td>Stable</td><td>2</td><td>61</td><td>61</td><td>26.92</td><td>26.92</td><td>1.2</td><td>1.2</td><td>1.2</td><td>1.2</td></tr>
<tr><td>Stable</td><td>3</td><td>59</td><td>59</td><td>26.39</td><td>26.39</td><td>1.7</td><td>1.7</td><td>1.2</td><td>1.2</td></tr>
<tr><td colspan="10" align="center">…</td></tr>
<tr><td>Stable</td><td>36</td><td>60</td><td>60</td><td>28.32</td><td>28.32</td><td>2.5</td><td>2.5</td><td>0.7</td><td>0.7</td></tr>
<tr><td>Stable</td><td>37</td><td>52</td><td>52</td><td>26.93</td><td>26.93</td><td>1.9</td><td>1.9</td><td>1</td><td>1.0</td></tr>
<tr><td>Stable</td><td>38</td><td>56</td><td>56</td><td>24.97</td><td>24.97</td><td>1.4</td><td>1.4</td><td>1</td><td>1.0</td></tr>
</table>

## Supporting observations

`python checks.py` prints all of these.

1. **Printed summaries equal the generator's parameters, not the rows.** In all 8 groups × variables the mean ± SD printed in Tables 2 and 3 is the (mean, sd) of the matching block. The sheet's own rows give different values: age 60.42 ± 4.22 (vulnerable) and 58.45 ± 3.84 (stable) against 59.67 ± 3.54 and 59.31 ± 3.68 printed; plaque thickness SD 0.568 in the vulnerable rows against 0.63 printed; BMI 25.34 and 26.02 in the rows against 25.88 and 25.74.
2. **Reported tests follow the printed summaries.** The t values in Tables 2 and 3 (age 0.486, BMI 0.257, plaque thickness 8.276, IMT 0.496) equal the pooled-variance t recomputed from the printed mean ± SD with n = 62 and 38 to three decimals. From the rows they are 2.345 (p = 0.021), -1.304, 9.051 and 0.217. The text says "No significant differences were observed in sex, age, body mass index (BMI), and history of hypertension, hyperglycemia, and hyperlipidemia between the two groups" (Results); the rows give p = 0.021 for age.
3. **Categorical columns agree with the tables.** The yes/no counts printed for 9 binary variables and the four stenosis grades equal the sheet's counts, and the chi-square values (for example smoking 4.135, coronary heart disease 8.165) are recomputed from them. Two differ in the last digit: hypertension 0.822 recomputed against 0.823 printed, surface characteristics 16.978 against 16.981.
4. **Age and BMI blocks stand out in a blind scan.** Sorting each column and each of 2,900 windows of the stream, BMI's best window has a maximum line-fit residual of 0.006 (vulnerable) and 0.005 (stable) against 0.29 and 0.52 for the next windows; Age's best windows have residuals 0.53 and 0.48 (age is whole years). Against the BMI row order, Age correlates 0.998 and 0.997 with its block, against about 0.03-0.08 at neighbouring offsets.
5. **Same-order check.** With one row order for both columns, every row has exactly one compatible draw (62 of 62 and 38 of 38). Age alone leaves 1-8 candidates per row (vulnerable) or 1-6 (stable), BMI alone 1-2 or 1.
6. **No other column found.** The categorical columns and Num do not match any window of 3,000 `randn` or `rand` draws, in row order or in the Age/BMI row order (best |r| 0.39-0.67 over 3,000 windows, as expected by chance for these lengths).

## Not explained

- **Row order of Age and BMI.** `PERM` is a fitted input, not a generator output. The draws within each block are in the Age/BMI order of one stream, but the rows are permuted. Its rank correlation with the row number is -0.12 and +0.12 (p = 0.35, 0.49). A shuffle, a sort on some other variable, or an unrecorded step could explain it; checks.py tests no further cause.
- **Unused draws.** Draws 62-123, 186-247 and 324-385 (62 draws each) are not used by any column found. They could belong to columns that were later replaced or to draws that were discarded; nothing here shows which.
- **Categorical columns.** Gender, the history columns, the three ultrasound features and the stenosis grade were not matched in the windows scanned (checks.py section 4). Their counts equal the printed ones. Other generators, seeds or thresholds were not searched.
- **Age parameters.** For age alone, 26 (vulnerable) and 43 (stable) (mean, sd) pairs on a 0.01 grid reproduce every printed age (means 59.63-59.72 and 59.23-59.32); the printed Table 2 values are among them, so they are used (checks.py, section 3b).
- **Other results.** Tables 4-7 (SWE, AP and MRI classification, correlations) have no per-patient data in the file and were not checked.

## Open checks

- Whether the original per-patient SPSS data or an earlier version of the work (thesis, preprint) exist; none was looked for here.
- Whether the unused draws correspond to columns that are not in this file.
- A note on the paper's own text: the Methods say "The requirement of obtaining the informed consent was waived" and, in the inclusion criteria, "agreed to participate in this study and signed the informed consent". This is unrelated to the match.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-15).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | peerj-11-16150-s001.xlsx [Stable], column 'Plaque thickness (mm)' | `matlab:normal`, seed 0, value = `2.06 + 0.77 * draw` | — | 510–547 | 38 of 38 |
| F1B2 | peerj-11-16150-s001.xlsx [Stable], column 'IMT (mm)' | `matlab:normal`, seed 0, value = `1.33 + 0.41 * draw` | — | 548–585 | 38 of 38 |
| F2B1 | peerj-11-16150-s001.xlsx [Vulnerable], column 'Plaque thickness (mm)' | `matlab:normal`, seed 0, value = `3.23 + 0.63 * draw` | — | 386–447 | 62 of 62 |
| F2B2 | peerj-11-16150-s001.xlsx [Vulnerable], column 'IMT (mm)' | `matlab:normal`, seed 0, value = `1.37 + 0.38 * draw` | — | 448–509 | 62 of 62 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC10541810-carotid-plaque.csv` | both sheets of `peerj-11-16150-s001.xlsx`, transcribed, plus a `Sheet` column |
| `replay.py` | regenerates the 400 Age, BMI, plaque thickness and IMT cells with NumPy only; writes `compare.csv`; exits non-zero on any mismatch |
| `replay.m`, `zig_randn_from_state.m`, `mt19937_seed5489_state.txt` | the same recipe in MATLAB (own `randn`) or GNU Octave (ziggurat rebuilt from the saved Mersenne Twister state) |
| `compare.csv` | draw index, published, exact generated value and difference for every cell |
| `checks.py` | printed summaries vs rows, t and chi-square recomputation, row-order matching, window scans |
| `screen/` | `age_bmi_columns.csv` and the `rngdetect screen` output that found the BMI blocks |
| `requirements.txt` | `numpy`, `scipy` |
| `sources/` | the downloaded workbook, not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding statement). "This work was supported by the Project of Yantai Science and Technology Bureau (No. 2022YD063) and the Shandong Province Traditional Chinese Medicine Technology Development Plan Project (No. 2019-0686). The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
