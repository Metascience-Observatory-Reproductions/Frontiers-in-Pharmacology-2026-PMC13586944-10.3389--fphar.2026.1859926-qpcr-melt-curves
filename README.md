# Reproducing data in "DepPrior: integrating CRISPR dependency predictability with multi-omics reproducibility to prioritize candidate LUAD therapeutic targets" with a random number generator

**Summary**

- 5,796 values in two files of the paper's qPCR source-data package (DataSheet5.zip) are reproduced exactly by NumPy's legacy generator seeded with 314159, seeded once and drawn in file order: the amplification curves of 27 wells (Delta_Rn, Raw_Fluorescence_FAM and Raw_Fluorescence_ROX, 3,240 cells) and then the melt curves of 18 wells (Melt_Derivative_-dRn_dT and Melt_Fluorescence, 2,556 cells).
- The recipe is a smooth model curve plus normal noise: a logistic amplification curve placed 1.6 cycles after the well's Ct, and a Gaussian melt peak at the target's Tm. The melt "fluorescence" column is the running sum of the generated derivative, written in reverse temperature order.
- All 45 generated wells (27 in the amplification file, 18 in the melt file) are the H1975, PC9 and H1437 baseline wells. The other wells of the same files (BEAS-2B, A549, HCC827) contain no random component: smooth curves given by a formula.
- The paper describes the package as "instrument-generated" and its files as "SDS7500 raw export files"; every row of both files carries the status `SDS7500_EXPORT`. The paper states no seed 314159 and does not say that any qPCR values were simulated.

**Paper.** Feng Zhou, Cheng Wang, Lizhi Mo, Xuan Sun, Ji Zhang. "DepPrior: integrating CRISPR dependency predictability with multi-omics reproducibility to prioritize candidate LUAD therapeutic targets." *Frontiers in Pharmacology* 2026; 17: 1859926.
[doi:10.3389/fphar.2026.1859926](https://doi.org/10.3389/fphar.2026.1859926) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC13586944).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download the paper's supplementary file DataSheet5.zip from the PMC Open Access copy, <https://pmc-oa-opendata.s3.amazonaws.com/PMC13586944.1/DataSheet5.zip> (it is also on the article's page, <https://www.frontiersin.org/articles/10.3389/fphar.2026.1859926/full#supplementary-material>, and is the same file as `qPCR_raw_data.zip` in the authors' repository <https://github.com/jizhang0114/DepPrior1>). Inside it, open the folder `SDS7500_exports_20260314_20260319/20260314_164605_baseline_expression/` and the two files
   - `20260314_164605_baseline_expression_SDS7500_export_Amplification_Data_03_raw_per_cycle_fluorescence_tables_raw_per_cycle_amplification_baseline_expression.csv`: columns `Delta_Rn`, `Raw_Fluorescence_FAM` and `Raw_Fluorescence_ROX` (I, J, K), rows 1082-2161 (wells D4-F7);
   - `20260314_164605_baseline_expression_SDS7500_export_Dissociation_Melt_Curve_03_raw_per_cycle_fluorescence_tables_raw_melt_derivative_baseline_expression.csv`: columns `Melt_Derivative_-dRn_dT` and `Melt_Fluorescence` (I, J), rows 1280-2557 (wells C3-D5).

   `amplification_baseline_expression.csv` and `melt_derivative_baseline_expression.csv` in this repository are unchanged copies of these two files, so you can check them against the originals.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Pharmacology-2026-PMC13586944-10.3389--fphar.2026.1859926-qpcr-melt-curves.git
   cd Frontiers-in-Pharmacology-2026-PMC13586944-10.3389--fphar.2026.1859926-qpcr-melt-curves
   ```
3. **Install.** Python 3 with NumPy. The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy versions.
   ```
   pip install -r requirements.txt
   ```
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   NumPy legacy RandomState(314159), seeded once
   amplification: wells D4-F7 (27 wells x 40 cycles); melt: wells C3-D5 (18 wells x 71 temperatures)
     amplification Delta_Rn                 1080 of 1080 cells reproduced
     amplification Raw_Fluorescence_FAM     1080 of 1080 cells reproduced
     amplification Raw_Fluorescence_ROX     1080 of 1080 cells reproduced
     melt          Melt_Derivative_-dRn_dT  1278 of 1278 cells reproduced
     melt          Melt_Fluorescence        1278 of 1278 cells reproduced
   (state after the amplification wells = state after 1 uniform + 3,236 normals: True)
   (Melt_Fluorescence computed from the rounded derivative instead: 705 of 1278 cells)
   5796 of 5796 cells are also character-for-character equal to the rounded value
   5796 of 5796 published cells reproduced exactly
   ```
   Success is the last line `5796 of 5796 published cells reproduced exactly` and exit status 0. The script also writes `compare.csv`, with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain Python session:
   ```python
   import numpy as np
   rs = np.random.RandomState(314159)
   rs.uniform(-0.08, 0.02)              # well D4: plateau shift
   rs.normal(0, 0.008, 40)              # well D4: Delta_Rn noise
   rs.normal(0, 25, 40)                 # well D4: FAM noise
   rox = 9200 + rs.normal(0, 30, 40)    # well D4: Raw_Fluorescence_ROX
   print(np.round(rox[:5], 2))
   ```
   It prints `[9142.42 9215.73 9246.37 9210.33 9243.67]`. These are the first five `Raw_Fluorescence_ROX` values of well D4 (H1975-baseline-FERMT2-R1), cells K1082-K1086 of the amplification file: 9142.42, 9215.73, 9246.37, 9210.33 and 9243.67.

## Dataset

Section 2.11 of the Methods ("Orthogonal perturbation-based support in LUAD cell lines") says that "HCC827, H1975, and PC9 were used as signature-high models, whereas A549 and H1437 were used as signature-low models; BEAS-2B cells served as a non-malignant bronchial epithelial reference", and that "qRT-PCR was performed in triplicate for each condition". It continues: "The complete instrument-generated qRT-PCR source-data package, including SDS7500 raw export files, run metadata, log files, plate setup information, raw Ct tables, amplification and melt-curve outputs, QC summaries, and replicate-level DeltaCt/DeltaDeltaCt/RQ calculation files, has been deposited in the public GitHub repository at https://github.com/jizhang0114/DepPrior1 as qPCR_raw_data.zip."

The Data availability statement says: "Code, analysis materials, and the complete qRT-PCR source-data package (qPCR_raw_data.zip) are available at https://github.com/jizhang0114/DepPrior1." The same zip is the paper's supplementary DataSheet5.zip: `git hash-object` on DataSheet5.zip gives 0c530feeb0e250275548617610af0741554d03f6, the blob hash GitHub lists for `qPCR_raw_data.zip`.

The two files hold one SDS7500 run, `baseline_expression`, with 54 amplification wells (40 cycles each, FERMT2, CRKL and GAPDH) and 36 melt wells (71 temperatures from 60 to 95 °C in 0.5 °C steps, FERMT2 and CRKL). Every row's `Status` is `SDS7500_EXPORT`.

## Finding

The complete program below writes the 27 amplification wells and the 18 melt wells; its output equals rows 1082-2161 of the amplification file and rows 1280-2557 of the melt file byte for byte, every column included.

```python
import csv

import numpy as np

# One generator, seeded once, makes the random part of both baseline-expression files:
#   part 1: amplification curves of 27 wells (D4-F7), 40 cycles each
#   part 2: melt curves of 18 wells (C3-D5), 71 temperatures each
rs = np.random.RandomState(314159)

# ---------------------------------------------------------------- part 1: amplification
# (cell line, target gene, wells of replicates R1-R3, Ct of R1-R3 written in column Ct_Source)
AMP_GROUPS = [
    ("H1975", "FERMT2", ["D4", "E4", "F4"], [25.778, 25.678, 25.488]),
    ("H1975", "CRKL", ["G4", "H4", "A5"], [26.138, 26.038, 25.848]),
    ("H1975", "GAPDH", ["B5", "C5", "D5"], [18.06, 18.11, 18.01]),
    ("PC9", "FERMT2", ["E5", "F5", "G5"], [25.721, 25.621, 25.431]),
    ("PC9", "CRKL", ["H5", "A6", "B6"], [26.074, 25.974, 25.784]),
    ("PC9", "GAPDH", ["C6", "D6", "E6"], [18.06, 18.11, 18.01]),
    ("H1437", "FERMT2", ["F6", "G6", "H6"], [26.05, 25.95, 25.76]),
    ("H1437", "CRKL", ["A7", "B7", "C7"], [26.076, 25.976, 25.786]),
    ("H1437", "GAPDH", ["D7", "E7", "F7"], [18.06, 18.11, 18.01]),
]
PLATEAU = {"FERMT2": 1.15, "CRKL": 1.25, "GAPDH": 1.45}   # plateau height per gene
cycles = np.arange(1, 41)                                  # cycles 1-40

amp_rows = []
for line, gene, wells, cts in AMP_GROUPS:
    for r in range(3):
        midpoint = cts[r] + 1.6                            # curve midpoint, 1.6 cycles after Ct
        # Plateau of Delta_Rn: the gene's plateau moved by -0.08 to +0.02
        height = PLATEAU[gene] + rs.uniform(-0.08, 0.02)
        # Column Delta_Rn: logistic curve on a baseline of 0.03, plus noise of SD 0.008,
        # never below 0.01
        delta_rn = 0.03 + height / (1 + np.exp(-1.05 * (cycles - midpoint))) + rs.normal(0, 0.008, 40)
        delta_rn = np.maximum(delta_rn, 0.01)
        # Column Raw_Fluorescence_FAM: 300 + 2600 x plateau x logistic curve, plus noise of SD 25
        fam = 300 + 2600 * PLATEAU[gene] / (1 + np.exp(-(cycles - midpoint))) + rs.normal(0, 25, 40)
        # Column Raw_Fluorescence_ROX: 9200 plus noise of SD 30
        rox = 9200 + rs.normal(0, 30, 40)
        sample = f"{line}-baseline-{gene}-R{r + 1}"
        for i in range(40):
            amp_rows.append(["SDS7500_EXPORT", "baseline_expression", int(cycles[i]), wells[r], sample,
                             line, "baseline untreated", gene,
                             round(delta_rn[i], 6), round(fam[i], 2), round(rox[i], 2), cts[r]])

# ---------------------------------------------------------------- part 2: melt curves
# (cell line, target gene, wells of replicates R1-R3, melting temperature written in column Tm_C)
MELT_GROUPS = [
    ("H1975", "FERMT2", ["C3", "D3", "E3"], 87.1),
    ("H1975", "CRKL", ["F3", "G3", "H3"], 86.4),
    ("PC9", "FERMT2", ["A4", "B4", "C4"], 87.1),
    ("PC9", "CRKL", ["D4", "E4", "F4"], 86.4),
    ("H1437", "FERMT2", ["G4", "H4", "A5"], 87.1),
    ("H1437", "CRKL", ["B5", "C5", "D5"], 86.4),
]
temps = 60.0 + 0.5 * np.arange(71)                         # 60.0 to 95.0 degrees C in steps of 0.5

melt_rows = []
for line, gene, wells, tm in MELT_GROUPS:
    for r in range(3):
        # Peak centre: the target's Tm moved by up to 0.05 degrees C either way
        centre = tm + rs.uniform(-0.05, 0.05)
        # Peak height between 0.95 and 1.05
        height = rs.uniform(0.95, 1.05)
        # Column Melt_Derivative_-dRn_dT: Gaussian peak of SD 0.45 degrees C, plus noise of SD 0.004
        derivative = height * np.exp(-(temps - centre) ** 2 / (2 * 0.45 ** 2)) + rs.normal(0, 0.004, 71)
        # Column Melt_Fluorescence: running sum of the unrounded derivative, divided by its
        # largest value, written in reverse temperature order
        running = np.cumsum(derivative)
        fluorescence = running[::-1] / running.max()
        sample = f"{line}-baseline-{gene}-R{r + 1}"
        for i in range(71):
            melt_rows.append(["SDS7500_EXPORT", "baseline_expression", temps[i], wells[r], sample,
                              line, "baseline untreated", gene,
                              round(derivative[i], 6), round(fluorescence[i], 6), tm])

# ---------------------------------------------------------------- write both files
with open("generated_amplification_D4_to_F7.csv", "w", newline="") as fh:
    out = csv.writer(fh, lineterminator="\n")
    out.writerow(["Status", "Run_ID", "Cycle", "Well", "Sample_Name", "Cell_Line", "Condition",
                  "Target_Gene", "Delta_Rn", "Raw_Fluorescence_FAM", "Raw_Fluorescence_ROX", "Ct_Source"])
    out.writerows(amp_rows)
with open("generated_melt_C3_to_D5.csv", "w", newline="") as fh:
    out = csv.writer(fh, lineterminator="\n")
    out.writerow(["Status", "Run_ID", "Temperature_C", "Well", "Sample_Name", "Cell_Line", "Condition",
                  "Target_Gene", "Melt_Derivative_-dRn_dT", "Melt_Fluorescence", "Tm_C"])
    out.writerows(melt_rows)
```

- **Amplification, wells D4-F7 (27 wells, 3,240 cells).** For each well, in file order: one uniform draw sets the plateau (the gene's plateau 1.15, 1.25 or 1.45, moved by -0.08 to +0.02); then 40 normal draws of SD 0.008 are added to `Delta_Rn` (a logistic curve on a baseline of 0.03, midpoint 1.6 cycles after the well's `Ct_Source`, steepness 1.05 per cycle, with a floor of 0.01 that applies to 3 cells); then 40 draws of SD 25 to `Raw_Fluorescence_FAM` (300 + 2600 × plateau × logistic curve of steepness 1); then 40 draws of SD 30 to `Raw_Fluorescence_ROX` (9200).
- **Melt, wells C3-D5 (18 wells, 2,556 cells).** For each well, in file order: two uniform draws move the peak centre by up to ±0.05 °C from the target's `Tm_C` (87.1 for FERMT2, 86.4 for CRKL) and set the peak height between 0.95 and 1.05; then 71 normal draws of SD 0.004 are added to a Gaussian peak of SD 0.45 °C (`Melt_Derivative_-dRn_dT`).
- **Derived column.** `Melt_Fluorescence` is computed from the unrounded derivative: its running sum from 60 °C upwards, divided by the largest value of that sum, and written in reverse order (the value printed at 60 °C is the sum up to 95 °C). Computed from the rounded derivative, only 705 of the 1,278 cells would match.
- **Stream positions.** The amplification wells start at the very first draw after seeding; the melt wells follow directly after the last amplification well. No draw is unaccounted for.
- **Rounding.** Every value is rounded to the printed precision (6 decimals; 2 for FAM and ROX) and written as Python prints it, so the files' text, not only their numbers, is reproduced.
- The paper does not say that any of these values were simulated. The only seeds it names are "NumPy initialization (seed = 0), PCA and tree-based models where applicable (random_state = 0), train/test splitting (random_state = 42)" (Methods, "Software and reproducibility").

"How to reproduce" above shows how to run and check it.

## Published vs generated values

First and last rows of the generated block in each file, from `compare.csv` (generated values rounded as printed):

Amplification file (`amplification_baseline_expression.csv`):

<table>
<tr><th rowspan="2">row</th><th rowspan="2">well</th><th rowspan="2">Cycle</th><th colspan="2">Delta_Rn</th><th colspan="2">Raw_Fluorescence_FAM</th><th colspan="2">Raw_Fluorescence_ROX</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1082</td><td>D4</td><td>1</td><td>0.012609</td><td>0.012609</td><td>313.22</td><td>313.22</td><td>9142.42</td><td>9142.42</td></tr>
<tr><td>1121</td><td>D4</td><td>40</td><td>1.175183</td><td>1.175183</td><td>3341.07</td><td>3341.07</td><td>9184.51</td><td>9184.51</td></tr>
<tr><td>2122</td><td>F7</td><td>1</td><td>0.031025</td><td>0.031025</td><td>316.73</td><td>316.73</td><td>9254.19</td><td>9254.19</td></tr>
<tr><td>2161</td><td>F7</td><td>40</td><td>1.442363</td><td>1.442363</td><td>4094.24</td><td>4094.24</td><td>9186.74</td><td>9186.74</td></tr>
</table>

Melt file (`melt_derivative_baseline_expression.csv`):

<table>
<tr><th rowspan="2">row</th><th rowspan="2">well</th><th rowspan="2">Temperature_C</th><th colspan="2">Melt_Derivative_-dRn_dT</th><th colspan="2">Melt_Fluorescence</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1280</td><td>C3</td><td>60.0</td><td>0.002815</td><td>0.002815</td><td>0.9916</td><td>0.9916</td></tr>
<tr><td>1334</td><td>C3</td><td>87.0</td><td>1.007214</td><td>1.007214</td><td>0.002092</td><td>0.002092</td></tr>
<tr><td>1350</td><td>C3</td><td>95.0</td><td>-0.006681</td><td>-0.006681</td><td>0.001209</td><td>0.001209</td></tr>
<tr><td>2487</td><td>D5</td><td>60.0</td><td>-0.005386</td><td>-0.005386</td><td>0.999737</td><td>0.999737</td></tr>
<tr><td>2557</td><td>D5</td><td>95.0</td><td>-0.000588</td><td>-0.000588</td><td>-0.002403</td><td>-0.002403</td></tr>
</table>

`compare.csv` has all 5,796 cells.

## Supporting observations (`python checks.py`)

1. **The other melt wells of the run contain no random component.** The 18 BEAS-2B, A549 and HCC827 wells (A1-B3) equal `round(exp(-(T - Tm)^2 / (2 × 0.62^2)), 6)` in all 1,278 derivative cells and `round(1.25 - 0.011 (T - 60) + 0.045 × derivative, 6)` in all 1,278 fluorescence cells; the 9 wells of each target are identical in both columns, with 58 of 71 derivative values exactly 0.
2. **`Tm_C` is one constant per target**: 87.1 for FERMT2 and 86.4 for CRKL, in every row of all 36 melt wells.
3. **The melt "fluorescence" falls at the mirror image of the peak.** In each of the 18 generated wells the derivative peaks at 87.0 or 86.5 °C, while `Melt_Fluorescence` falls steeply at 68.25 or 68.75 °C. The two temperatures sum to 155.25 in every well, so they mirror each other about the middle of the 60-95 °C range.
4. In each generated melt well the fluorescence column contains exactly one value 1.0 (its maximum). Across these wells, 382 fluorescence values and 577 derivative values are negative.
5. **Noise level.** Away from the peak (below 84 or above 90 °C) the derivative's SD is 0.0032-0.0044 per well, consistent with the recipe's 0.004.
6. **The other amplification wells contain no random component.** The 27 wells A1-C4 (BEAS-2B, A549, HCC827) all start at `Delta_Rn` 0.036309 and end at 1.237775 or 1.237776 (FERMT2, CRKL) or 1.387776 (GAPDH). `Raw_Fluorescence_FAM` equals `round(250 + 10000 × Delta_Rn, 2)` in all 1,080 cells, and the 18 wells that have ROX values share one 40-value ROX sequence. The other 9 wells have empty ROX and `Ct_Source` cells.
7. **Generated amplification wells.** Their 9 GAPDH wells carry `Ct_Source` 18.06, 18.11, 18.01, the same three values in each of the three cell lines. `Delta_Rn` never goes below 0.01 and prints exactly 0.01 in 3 cells (B6 cycle 18, D6 cycle 11, C7 cycle 9).
8. **Same cell lines in both files.** The generated wells of both files are the H1975, PC9 and H1437 wells. The noise-free wells are the BEAS-2B, A549 and HCC827 wells.
9. **The paper's own Ct and RQ tables, and copies in the package.**
   - DataSheet2.csv (raw Ct table, 36 wells), DataSheet3.csv (18 rows) and DataSheet4.csv (6 rows) list only BEAS-2B, A549 and HCC827. None of them has rows for H1975, PC9 or H1437, the cell lines whose wells are generated.
   - For amplification wells A1-B3, `Ct_Source` equals the Ct of the same well in DataSheet2 in 18 of 18 wells, but the sample name agrees in only 6 of 18.
   - The `all_runs` folder's `..._amplification_all_wells.csv` and `..._melt_derivative_fluorescence_all_wells.csv` repeat the baseline rows of both files identically.
   - The five knockdown melt files (A549, H1437, H1975, HCC827, PC9; 36 wells each) and the 180 knockdown wells of the `all_wells` melt file contain only noise-free wells equal to the template of observation 1.

   Observation 9 needs DataSheet2-4.csv and DataSheet5.zip in `sources/` (download links in the docstring of `checks.py`); otherwise `checks.py` skips it.

## Figure comparison

No figure in the article plots amplification or melt curves. Figure 11 shows western blots and their densitometry, and the paper's qPCR summary values (DataSheet3.csv, DataSheet4.csv) cover BEAS-2B, A549 and HCC827 only, so there is no published panel to compare the generated wells with. The package itself contains PNG plots of these curves (for example `..._Dissociation_Melt_Curve_graphs_melt_dissociation_all_targets.png`); they are not part of the article and were not compared.

## Not explained

- **The noise-free wells.** The BEAS-2B, A549 and HCC827 wells of both files, and all wells of the five knockdown melt files, are smooth formula curves with no random component (observation 1). Their formulas are given in `checks.py`; how they were made is not known.
- **The other files of the package.** Only the two baseline-expression files were reproduced. `rngdetect screen` found no generator match in the HCC827 and A549 knockdown amplification files (`screen/amplification_knockdown_HCC827/`, `screen/amplification_knockdown_A549/`: 5 sequences tested in each, no hits). The remaining knockdown amplification files (H1975, H1437, PC9), the `.xlsx` workbooks (for example `..._Results_01_baseline_s_20260314_LUAD_Dissociation_Melt_Curve.xlsx`, which holds another melt table with a `Tm1_C` column) and the Ct and RQ tables were not screened.
- **The sample-name mismatch** between the amplification file and DataSheet2 for wells A1-B3 (observation 9) is not explained.

## Open checks

- Screen the remaining knockdown amplification files and the package's `.xlsx` workbooks against the same seed.
- Compare the package's own PNG curve plots with the CSV values.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper's source-data package.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- The legacy generator makes normal draws in pairs (polar method) and keeps the second of a pair for the next call; a uniform draw in between does not discard it. Each amplification well uses 1 uniform and 120 normals (an even number), each melt well 2 uniforms and 71 normals (an odd number), so the alignment of the pairs shifts from well to well. This is why the screen reported its blocks on two different "alignments" of the normal stream.
- The screen's stream positions are the same draws as in the program above. For the melt file it reported positions 3238-4522 on a normal stream that starts with one uniform draw; one uniform and 3,236 normals leave the generator in exactly the state that the 27 amplification wells leave it in (`replay.py` prints this check). For the amplification file (`screen/amplification_baseline_expression/`) it reported 53 blocks in the three value columns at positions 80-3235, alternating between the two alignments.
- The replay kit in `rngdetect_replay_kit/` (section "Generator details" below) maps each melt block as `a + b × z` only, without the Gaussian peak, so it reproduces just 307 of the 921 derivative values the screen claimed, mostly in blocks far from the peak. Adding the peak, as `replay.py` does, reproduces all 1,278 derivative cells; the kit's lower count does not indicate a mismatch.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(8.206069716354674e-06, 0.003999990128003237, 3360)` | — | 3296–3359 | 1 of 63 |
| F1B2 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(1.1747713054224484e-05, 0.003999973771514553, 3867)` | — | 3803–3866 | 0 of 62 |
| F1B3 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(1.344296977906354e-05, 0.004000168426447783, 3796)` | — | 3733–3795 | 1 of 62 |
| F1B4 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(1.3482455580641687e-05, 0.003999963065170627, 3289)` | — | 3238–3288 | 0 of 50 |
| F1B5 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(8.122945639129247e-06, 0.004000377398415654, 3433)` | — | 3382–3432 | 0 of 50 |
| F1B6 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(8.72144925826297e-06, 0.003999966898566813, 3725)` | — | 3674–3724 | 2 of 50 |
| F1B7 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(5.906639733324043e-06, 0.004000058131534582, 4159)` | — | 4108–4158 | 0 of 50 |
| F1B8 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(4.885204543871628e-06, 0.004000619074090949, 4305)` | — | 4254–4304 | 1 of 50 |
| F1B9 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(7.297206867348847e-06, 0.0039998312650825546, 4232)` | — | 4182–4231 | 0 of 49 |
| F1B10 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(3.9706964690352124e-07, 0.004000030703769867, 3577)` | — | 3528–3576 | 34 of 49 |
| F1B11 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(4.9870764472302636e-05, 0.004000001059791431, 3939)` | — | 3890–3938 | 2 of 49 |
| F1B12 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(0, 0.004, 4011)` | — | 3962–4010 | 49 of 49 |
| F1B13 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(0, 0.004, 4449)` | — | 4400–4448 | 49 of 49 |
| F1B14 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(5.164944360008184e-05, 0.004000004098857728, 4523)` | — | 4474–4522 | 0 of 48 |
| F1B15 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(1.5143477126105547e-07, 0.003999999624524343, 3504)` | — | 3456–3503 | 39 of 48 |
| F1B16 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(-1.1689968959550068e-08, 0.004000098718836453, 3650)` | — | 3602–3649 | 39 of 47 |
| F1B17 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(0, 0.004, 4084)` | — | 4036–4083 | 48 of 48 |
| F1B18 | , column 'Melt_Derivative_-dRn_dT' | `np.random.seed(314159)`, then `np.random.random_sample()`, then `np.random.normal(3.9232515236671976e-08, 0.0039999560015298264, 4376)` | — | 4328–4375 | 42 of 48 |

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
| `README.md` | this description |
| `amplification_baseline_expression.csv` | the paper's amplification file for the baseline run (copy, 2,160 rows) |
| `melt_derivative_baseline_expression.csv` | the paper's melt-curve file for the baseline run (copy, 2,556 rows) |
| `replay.py` | regenerates the 5,796 cells with NumPy and compares them; writes `compare.csv` |
| `compare.csv` | published, generated and diff for every reproduced cell |
| `checks.py` | generator-free observations 1-9 |
| `screen/` | `rngdetect screen` output for the baseline amplification file (input: `amplification_baseline_expression.csv`) and for the HCC827 and A549 knockdown amplification files (inputs: copies of the paper's files, in `screen/`) |
| `requirements.txt` | Python requirements |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declared that financial support was not received for this work and/or its publication."
