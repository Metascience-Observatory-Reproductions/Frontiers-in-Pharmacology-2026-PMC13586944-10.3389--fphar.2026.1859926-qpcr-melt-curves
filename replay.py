"""Regenerate the random part of the baseline-expression qPCR run with NumPy's legacy
RandomState(314159), seeded once, and compare every cell with the published files.

Published files (copies of two files in the paper's DataSheet5.zip, folder
SDS7500_exports_20260314_20260319/20260314_164605_baseline_expression/):
  amplification_baseline_expression.csv    <- ..._Amplification_Data_03_raw_per_cycle_fluorescence_
                                              tables_raw_per_cycle_amplification_baseline_expression.csv
  melt_derivative_baseline_expression.csv  <- ..._Dissociation_Melt_Curve_03_raw_per_cycle_fluorescence_
                                              tables_raw_melt_derivative_baseline_expression.csv

Draw order: amplification wells D4-F7 (27 wells x [1 uniform, 120 normals]), then melt wells
C3-D5 (18 wells x [2 uniforms, 71 normals]). Writes compare.csv (published, generated, diff for
every cell) and exits non-zero unless every published cell equals the generated value rounded to
the decimals the file prints.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AMP = HERE / "amplification_baseline_expression.csv"
MELT = HERE / "melt_derivative_baseline_expression.csv"
SEED = 314159

PLATEAU = {"FERMT2": 1.15, "CRKL": 1.25, "GAPDH": 1.45}
CYCLES = np.arange(1, 41)
TEMPS = 60.0 + 0.5 * np.arange(71)
AMP_FIRST = 27 * 40      # rows 0-1079: wells A1-C4 (BEAS-2B, A549, HCC827) take no draws
MELT_FIRST = 18 * 71     # rows 0-1277: wells A1-B3 take no draws


def read(path):
    return list(csv.DictReader(open(path, newline="")))


def generate(amp_rows, melt_rows):
    """Yield (file, row index, column, unrounded generated value, decimals), in draw order."""
    rs = np.random.RandomState(SEED)
    for k in range(27):
        first = AMP_FIRST + 40 * k
        gene = amp_rows[first]["Target_Gene"]
        midpoint = float(amp_rows[first]["Ct_Source"]) + 1.6
        height = PLATEAU[gene] + rs.uniform(-0.08, 0.02)
        drn = 0.03 + height / (1 + np.exp(-1.05 * (CYCLES - midpoint))) + rs.normal(0, 0.008, 40)
        drn = np.maximum(drn, 0.01)
        fam = 300 + 2600 * PLATEAU[gene] / (1 + np.exp(-(CYCLES - midpoint))) + rs.normal(0, 25, 40)
        rox = 9200 + rs.normal(0, 30, 40)
        for i in range(40):
            yield "amplification", first + i, "Delta_Rn", drn[i], 6
            yield "amplification", first + i, "Raw_Fluorescence_FAM", fam[i], 2
            yield "amplification", first + i, "Raw_Fluorescence_ROX", rox[i], 2
    # Bookkeeping for the screen's stream positions (see README, Technical notes): the state after
    # the 27 amplification wells equals the state after one uniform and 3,236 normal draws.
    ref = np.random.RandomState(SEED)
    ref.random_sample(1)
    ref.standard_normal(3236)
    a, b = rs.get_state(), ref.get_state()
    yield "state", 0, "", float(a[2] == b[2] and a[3] == b[3] and np.array_equal(a[1], b[1])), 0
    for k in range(18):
        first = MELT_FIRST + 71 * k
        tm = float(melt_rows[first]["Tm_C"])
        centre = tm + rs.uniform(-0.05, 0.05)
        height = rs.uniform(0.95, 1.05)
        deriv = height * np.exp(-(TEMPS - centre) ** 2 / (2 * 0.45 ** 2)) + rs.normal(0, 0.004, 71)
        running = np.cumsum(deriv)
        fluor = running[::-1] / running.max()
        running_r = np.cumsum(np.round(deriv, 6))       # alternative: from the rounded derivative
        fluor_r = running_r[::-1] / running_r.max()
        for i in range(71):
            yield "melt", first + i, "Melt_Derivative_-dRn_dT", deriv[i], 6
            yield "melt", first + i, "Melt_Fluorescence", fluor[i], 6
            yield "alt", first + i, "Melt_Fluorescence", fluor_r[i], 6


def main():
    rows = {"amplification": read(AMP), "melt": read(MELT)}
    names = {"amplification": AMP.name, "melt": MELT.name}
    table, counts, bad = [], {}, []
    n_text = 0
    n_alt = [0, 0]
    for f, idx, col, g, dec in generate(rows["amplification"], rows["melt"]):
        if f == "state":
            same_state = bool(g)
            continue
        if f == "alt":
            n_alt[0] += float(rows["melt"][idx][col]) == round(float(g), 6)
            n_alt[1] += 1
            continue
        r = rows[f][idx]
        g = float(g)
        p = float(r[col])
        x = r["Cycle"] if f == "amplification" else r["Temperature_C"]
        d = p - g
        table.append({"file": names[f], "file_row": idx + 2, "Well": r["Well"],
                      "Sample_Name": r["Sample_Name"], "cycle_or_temperature": x, "column": col,
                      "published": r[col], "generated": repr(g),
                      "diff": "0" if d == 0 else f"{d:.2e}"})
        key = (f, col)
        ok = p == round(g, dec)
        counts[key] = [counts.get(key, [0, 0])[0] + ok, counts.get(key, [0, 0])[1] + 1]
        n_text += r[col] == repr(round(g, dec))
        if not ok:
            bad.append((names[f], idx + 2, col, r[col], repr(g)))
    with open(HERE / "compare.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)

    print(f"NumPy legacy RandomState({SEED}), seeded once")
    print("amplification: wells D4-F7 (27 wells x 40 cycles); melt: wells C3-D5 (18 wells x 71 temperatures)")
    for (f, col), (ok, n) in counts.items():
        print(f"  {f:13s} {col:24s} {ok} of {n} cells reproduced")
    for b in bad[:20]:
        print("MISMATCH", *b)
    print(f"(state after the amplification wells = state after 1 uniform + 3,236 normals: {same_state})")
    print(f"(Melt_Fluorescence computed from the rounded derivative instead: {n_alt[0]} of {n_alt[1]} cells)")
    total_ok = sum(v[0] for v in counts.values())
    print(f"{n_text} of {len(table)} cells are also character-for-character equal to the rounded value")
    print(f"{total_ok} of {len(table)} published cells reproduced exactly")
    sys.exit(0 if total_ok == len(table) else 1)


if __name__ == "__main__":
    main()
