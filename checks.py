"""Consistency checks on the baseline-expression qPCR files that need no random-number generator.

Observations 1-5 use melt_derivative_baseline_expression.csv and 6-8 use
amplification_baseline_expression.csv (both in this repository). Observation 9 reads the paper's
DataSheet2.csv and DataSheet5.zip if they have been downloaded to sources/
(https://pmc-oa-opendata.s3.amazonaws.com/PMC13586944.1/DataSheet2.csv, and DataSheet3.csv,
DataSheet4.csv and DataSheet5.zip at the same address);
otherwise it is skipped.
"""

import csv
import io
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 71
TEMPS = 60.0 + 0.5 * np.arange(N)
DCOL, FCOL = "Melt_Derivative_-dRn_dT", "Melt_Fluorescence"


def wells_of(rows):
    out = []
    for k in range(len(rows) // N):
        w = rows[k * N:(k + 1) * N]
        out.append({
            "well": w[0]["Well"], "sample": w[0]["Sample_Name"],
            "tm": float(w[0]["Tm_C"]), "tms": {x["Tm_C"] for x in w},
            "temps": np.array([float(x["Temperature_C"]) for x in w]),
            "d": np.array([float(x[DCOL]) for x in w]),
            "f": np.array([float(x[FCOL]) for x in w]),
        })
    return out


def template_ok(w):
    """Noise-free well: derivative = Gaussian of height 1, centre Tm, SD 0.62 degrees C;
    fluorescence = 1.25 - 0.011 (T - 60) + 0.045 x derivative; both rounded to 6 decimals."""
    d = np.round(np.exp(-(TEMPS - w["tm"]) ** 2 / (2 * 0.62 ** 2)), 6)
    f = np.round(1.25 - 0.011 * (TEMPS - 60) + 0.045 * d, 6)
    return int((d == w["d"]).sum()), int((np.abs(f - w["f"]) < 1e-9).sum())


def main():
    rows = list(csv.DictReader(open(HERE / "melt_derivative_baseline_expression.csv", newline="")))
    W = wells_of(rows)
    print(f"File: {len(rows)} rows = {len(W)} wells x {N} temperatures (60.0-95.0 degrees C, 0.5 steps); "
          f"every row has Status '{rows[0]['Status']}'" if len({r['Status'] for r in rows}) == 1 else "")
    print()

    # 1. the first 18 wells are a noise-free template
    tmpl = W[:18]
    nd = sum(template_ok(w)[0] for w in tmpl)
    nf = sum(template_ok(w)[1] for w in tmpl)
    print("1. Wells A1-B3 (BEAS-2B, A549, HCC827; 18 wells, 1,278 rows) carry no random component:")
    print(f"   derivative = round(exp(-(T - Tm)^2 / (2 x 0.62^2)), 6) in {nd} of 1278 cells;")
    print(f"   fluorescence = round(1.25 - 0.011 (T - 60) + 0.045 x derivative, 6) in {nf} of 1278 cells.")
    for tm in sorted({w["tm"] for w in tmpl}):
        ws = [w for w in tmpl if w["tm"] == tm]
        same = all(np.array_equal(w["d"], ws[0]["d"]) and np.array_equal(w["f"], ws[0]["f"]) for w in ws)
        print(f"   Tm {tm}: {len(ws)} wells, all {'identical' if same else 'NOT identical'} in both columns "
              f"({int((ws[0]['d'] == 0).sum())} of 71 derivative values are exactly 0)")
    print()

    # 2. Tm_C is one constant per target
    print("2. Tm_C is a single constant per target gene in every row of every well:")
    for tm in sorted({w["tm"] for w in W}):
        ws = [w for w in W if w["tm"] == tm]
        genes = {x["Target_Gene"] for x in rows if float(x["Tm_C"]) == tm}
        print(f"   {', '.join(sorted(genes))}: Tm_C = {tm} in {len(ws)} wells "
              f"(distinct values within wells: {sorted(set().union(*[w['tms'] for w in ws]))})")
    print()

    gen = W[18:]
    # 3. derivative maximum location vs Tm in the generated wells
    print("3. Wells C3-D5 (H1975, PC9, H1437): the derivative peaks at the 0.5-degree step nearest Tm_C, but the")
    print("   fluorescence column falls steeply 18-19 degrees C lower:")
    for w in gen:
        t_peak = w["temps"][np.argmax(w["d"])]
        drop = np.diff(w["f"])
        t_drop = 0.5 * (w["temps"][np.argmin(drop)] + w["temps"][np.argmin(drop) + 1])
        print(f"   {w['well']:3s} {w['sample']:26s} Tm_C {w['tm']}  derivative max at {t_peak:.1f}  "
              f"steepest fluorescence fall at {t_drop:.2f}  (sum = {t_peak + t_drop:.2f})")
    print("   T(derivative max) + T(steepest fall) = 155.25 in every well, i.e. the mirror image about the middle")
    print("   of the 60-95 degrees C range (60 + 95 = 155; the fall is located at the midpoint of a 0.5-degree step).")
    print()

    # 4. fluorescence max = 1 and negative fluorescence
    nmax = sum(int((w["f"] == 1.0).sum() == 1) for w in gen)
    nneg = sum(int((w["f"] < 0).sum()) for w in gen)
    nnegd = sum(int((w["d"] < 0).sum()) for w in gen)
    print(f"4. In {nmax} of 18 generated wells the fluorescence column has exactly one value 1.0 (its maximum);")
    print(f"   {nneg} fluorescence values and {nnegd} derivative values in these wells are negative.")
    print()

    # 5. noise level away from the peak
    sds = [np.std(w["d"][(w["temps"] < 84) | (w["temps"] > 90)], ddof=1) for w in gen]
    print(f"5. Away from the peak (T < 84 or T > 90, 59 values per well) the derivative has SD "
          f"{min(sds):.4f}-{max(sds):.4f} across the 18 generated wells (the recipe's noise SD is 0.004).")
    print()

    # 6-8. amplification file
    amp = list(csv.DictReader(open(HERE / "amplification_baseline_expression.csv", newline="")))
    A = [amp[k * 40:(k + 1) * 40] for k in range(len(amp) // 40)]
    col = lambda w, c: [x[c] for x in w]
    first27 = A[:27]
    with_rox = [w for w in first27 if w[0]["Raw_Fluorescence_ROX"] != ""]
    same_r = all(col(w, "Raw_Fluorescence_ROX") == col(with_rox[0], "Raw_Fluorescence_ROX") for w in with_rox)
    d_all = np.array([float(v) for w in first27 for v in col(w, "Delta_Rn")])
    f_all = np.array([float(v) for w in first27 for v in col(w, "Raw_Fluorescence_FAM")])
    n_lin = int((np.round(250 + 10000 * d_all, 2) == f_all).sum())
    starts = sorted({w[0]["Delta_Rn"] for w in first27})
    ends = {}
    for w in first27:
        ends.setdefault(w[0]["Target_Gene"], set()).add(w[-1]["Delta_Rn"])
    print(f"6. Amplification file: {len(amp)} rows = {len(A)} wells x 40 cycles. The first 27 wells "
          f"({first27[0][0]['Well']}-{first27[-1][0]['Well']}: BEAS-2B, A549, HCC827) carry no random component:")
    print(f"   Delta_Rn at cycle 1 is {', '.join(starts)} in every one of them; at cycle 40 it is "
          + "; ".join(f"{g} {', '.join(sorted(v))}" for g, v in ends.items()) + ";")
    print(f"   Raw_Fluorescence_FAM = round(250 + 10000 x Delta_Rn, 2) in {n_lin} of {len(f_all)} cells;")
    print(f"   Raw_Fluorescence_ROX is the same 40-value sequence in all {len(with_rox)} wells that have it "
          f"({same_r}); {27 - len(with_rox)} wells have empty ROX and Ct_Source cells.")
    print()
    gen = A[27:]
    print(f"7. Wells {gen[0][0]['Well']}-{gen[-1][0]['Well']} (H1975, PC9, H1437; {len(gen)} wells) carry noise in all three value columns.")
    for gene in ("GAPDH",):
        g = [w for w in gen if w[0]["Target_Gene"] == gene]
        print(f"   Their {len(g)} {gene} wells have Ct_Source "
              f"{', '.join(w[0]['Ct_Source'] for w in g)}: the same three values (R1-R3) in every cell line.")
    low = [(w[0]["Well"], x["Cycle"]) for w in gen for x in w if float(x["Delta_Rn"]) < 0.0100005]
    print(f"   Delta_Rn has a floor of exactly 0.01: {len(low)} cells print 0.01 and none is lower "
          f"({', '.join(f'{a} cycle {b}' for a, b in low)}).")
    print()
    print("8. The melt file's generated wells (C3-D5) and the amplification file's generated wells (D4-F7)")
    mc = {w["sample"].split("-")[0] for w in W[18:]}
    ac = {w[0]["Cell_Line"] for w in gen}
    print(f"   cover the same cell lines: {sorted(mc)} vs {sorted(ac)}; the noise-free wells cover "
          f"{sorted({w['sample'].split(' ')[0] for w in W[:18]})} (melt) and "
          f"{sorted({w[0]['Cell_Line'] for w in first27})} (amplification).")
    print()

    # 9. the paper's other supplementary files
    print("9. The paper's DataSheet2-4.csv (Ct and RQ tables) and DataSheet5.zip (qPCR package):")
    d2 = HERE / "sources" / "DataSheet2.csv"
    if d2.exists():
        ct = list(csv.DictReader(open(d2, encoding="utf-8-sig", newline="")))
        lines = sorted({r["Sample"].split("-")[0] for r in ct if r["Sample"]})
        print(f"   DataSheet2.csv: {len(ct)} wells, cell lines {lines} (no H1975, PC9 or H1437 rows)")
        byw = {r["Well"]: r for r in ct}
        same_ct = same_name = n = 0
        for w in first27:
            r = byw.get(w[0]["Well"])
            if r is None or w[0]["Ct_Source"] == "":
                continue
            n += 1
            same_ct += float(r["Threshold Cycle( C(t) )"]) == float(w[0]["Ct_Source"])
            same_name += r["Sample"].replace("-", "") == w[0]["Sample_Name"].replace("-baseline", "").replace("-", "")
        print(f"   amplification wells A1-B3 vs DataSheet2 wells A1-B3: Ct equal in {same_ct} of {n}, "
              f"sample name equal in {same_name} of {n}")
    else:
        print("   DataSheet2.csv: skipped (download it to sources/)")
    for name, c in (("DataSheet3.csv", "Cell_line"), ("DataSheet4.csv", "Cell_line")):
        f = HERE / "sources" / name
        if f.exists():
            rr = list(csv.DictReader(open(f, encoding="utf-8-sig", newline="")))
            print(f"   {name}: {len(rr)} rows, cell lines {sorted({r[c] for r in rr})}")
        else:
            print(f"   {name}: skipped (download it to sources/)")
    z = HERE / "sources" / "DataSheet5.zip"
    if not z.exists():
        print("   DataSheet5.zip: skipped (download it to sources/)")
        return
    with zipfile.ZipFile(z) as zf:
        an = [n for n in zf.namelist() if n.endswith("raw_per_cycle_amplification_all_wells.csv")][0]
        ar = list(csv.DictReader(io.TextIOWrapper(zf.open(an), encoding="utf-8-sig", newline="")))
        ab = [r for r in ar if r["Run_ID"] == "baseline_expression"]
        print(f"   amplification_all_wells.csv: its {len(ab)} baseline_expression rows "
              f"{'are identical to' if ab == amp else 'DIFFER from'} the amplification file")
        names = sorted(n for n in zf.namelist() if "raw_melt_derivative" in n and n.endswith(".csv"))
        for n in names:
            rr = list(csv.DictReader(io.TextIOWrapper(zf.open(n), encoding="utf-8-sig", newline="")))
            short = n.split("raw_melt_derivative_")[-1]
            if "all_wells" in short:
                base = [r for r in rr if r["Run_ID"] == "baseline_expression"]
                same = base == rows
                runs = sorted({r["Run_ID"] for r in rr})
                print(f"   melt {short}: {len(rr)} rows, runs {', '.join(runs)}; its baseline_expression rows "
                      f"{'are identical to' if same else 'DIFFER from'} the baseline file")
                rr = [r for r in rr if r["Run_ID"] != "baseline_expression"]
            ww = wells_of(rr)
            n_t = sum(1 for w in ww if template_ok(w) == (N, N))
            print(f"   melt {short}: {len(ww)} wells{' (other runs)' if 'all_wells' in short else ''}, "
                  f"{n_t} equal the noise-free template of observation 1")


if __name__ == "__main__":
    main()
