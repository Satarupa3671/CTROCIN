#!/usr/bin/env python3
"""Build the manuscript's simulation tables from completed full-run CSVs.

Usage, from any directory:
    python3 reproduce_tables.py [--results results/full] [--main main.tex --supp supp.tex]

Reads results/full/simulation/ and results/full/allocation/ (written by
run_simulations.py full), checks that the runs are complete, and writes
publication/:
  tables/*.tex      LaTeX rows of main Table "Ranges of cross-fitted performance at
                    n=800" and of the supplementary simulation tables
  processed/*.csv   the numbers in those tables, unrounded
  check_report.txt  the completeness checks and, if --main/--supp are given, the
                    comparison of every table entry with the manuscript
It never simulates. With --main and --supp, each printed number in the manuscript
tables is recomputed from the CSVs at its printed precision; the script exits with
status 1 if any entry differs.

Tables covered (labels in the LaTeX sources):
  main  tab:sim-summary                 ranges over the six GPS-model settings at n = 800
  main  text after tab:sim-summary      IRMSE ranges of OR, IPW, DR and CF (distributions)
  main  text after Theorem allocation   33.04% (0.21) and 0.51%, also in Supplementary S4
  supp  tab:supp-estimator-comparison   IRMSE of OR, IPW, DR, CF under C/C
  supp  tab:sim-dist-dr, tab:supp-dist-300, tab:supp-spd-cf, tab:supp-spd-cf-800,
        tab:supp-comp-cf, tab:supp-comp-cf-800   cross-fitted results by geometry and n
  supp  tab:supp-overlap                overlap and truncation diagnostics
  supp  tab:record-allocation           measurement allocation
"""
import argparse
import csv
import math
import re
import statistics
import sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GEOMETRIES = ("dist", "spd", "comp")
GEOMETRY_NAMES = {"dist": "Distribution", "spd": "Positive-definite matrix", "comp": "Composition"}
REGIMES = ("CC", "CM", "MC", "MM")
ESTIMATORS = ("OR", "IPW", "DR", "CF")
CF_TABLES = {  # label -> (geometry, n)
    "tab:sim-dist-dr": ("dist", "800"), "tab:supp-dist-300": ("dist", "300"),
    "tab:supp-spd-cf": ("spd", "300"), "tab:supp-spd-cf-800": ("spd", "800"),
    "tab:supp-comp-cf": ("comp", "300"), "tab:supp-comp-cf-800": ("comp", "800"),
}
ALLOCATION_ROWS = {  # manuscript row label -> allocation rule in the CSV
    "Sum of the two profile risks": "separate",
    "Contrast using residual weights alone": "residual",
    "Contrast using the full fitted weights": "contrast",
}


class Report:
    """Collects check results; mismatches make the script fail at the end."""

    def __init__(self):
        self.lines, self.mismatches, self.checked = [], [], 0

    def note(self, text):
        print(text)
        self.lines.append(text)

    def compare(self, where, printed, expected):
        self.checked += 1
        if printed != expected:
            self.mismatches.append(f"{where}: manuscript {printed!r}, CSV {expected!r}")


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def regime_label(regime):
    return f"{regime[0]}/{regime[1]}"


# ---------------------------------------------------------------------------
# Loading and completeness checks
# ---------------------------------------------------------------------------
def load(results, report):
    sim, alloc = results / "simulation", results / "allocation"
    cf = read_rows(sim / "simulation_cf_summary.csv")
    est = read_rows(sim / "simulation_estimator_summary.csv")
    ovl = read_rows(sim / "simulation_overlap_diagnostics.csv")
    reps = read_rows(alloc / "record_allocation_replicates.csv")
    summ = read_rows(alloc / "record_allocation_summary.csv")
    for name, rows, n in (("cf", cf, 144), ("estimator", est, 576), ("overlap", ovl, 72),
                          ("allocation replicates", reps, 900), ("allocation summary", summ, 12)):
        if len(rows) != n:
            sys.exit(f"Incomplete input: {name} has {len(rows)} rows, expected {n}.")
    cf = {(r["geometry"], r["gps_scenario"], r["outcome_model"], r["n"], r["regime"]): r for r in cf}
    est = {(r["geometry"], r["gps_scenario"], r["outcome_model"], r["n"], r["regime"], r["estimator"]): r
           for r in est}
    if len(cf) != 144 or len(est) != 576:
        sys.exit("Duplicated design cells in the simulation CSVs.")
    for gap in ("0.5", "1.0", "2.0"):
        got = sorted(int(r["rep"]) for r in reps if r["gap"] == gap)
        if got != list(range(300)):
            sys.exit(f"Allocation replicates for gap {gap} are not 0, ..., 299.")
    # The archived summary must follow from the replicates (as in the paired-risk check).
    for r in summ:
        group = [x for x in reps if x["gap"] == r["gap"]]
        risk = [float(x[r["design"]]) for x in group]
        saving = [100 * (1 - float(x[r["design"]]) / float(x["equal"])) for x in group]
        recomputed = (statistics.mean(risk), statistics.mean(saving), statistics.stdev(saving) / math.sqrt(300))
        if any(not math.isclose(a, float(b), rel_tol=1e-12, abs_tol=1e-14)
               for a, b in zip(recomputed, (r["risk"], r["saving"], r["saving_se"]))):
            sys.exit(f"Allocation summary differs from its replicates at gap {r['gap']}, {r['design']}.")
    report.note("Inputs complete: 144 cross-fitted cells, 576 estimator rows, 72 overlap rows, "
                "900 allocation replicates; allocation summary agrees with its replicates.")
    return cf, est, ovl, reps


# ---------------------------------------------------------------------------
# Table builders: each returns rows of formatted cells and the unrounded numbers
# ---------------------------------------------------------------------------
def sci(value):
    """ISB format of main Table 1: two significant digits below 1e-4, three otherwise."""
    digits = 1 if value < 1e-4 else 2
    mantissa, exponent = f"{value:.{digits}e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def range_table(cf):
    rows, raw = [], []
    labels = {"dist": ("Distribution",), "spd": ("Positive-definite", "matrix"), "comp": ("Composition",)}
    for g in GEOMETRIES:
        for i, reg in enumerate(REGIMES):
            cells = [cf[g, s, m, "800", reg] for s in ("1", "2", "3") for m in ("A", "B")]
            entry = [labels[g][i] if i < len(labels[g]) else "", regime_label(reg)]
            for col, fmt in (("ISB", sci), ("IRMSE", lambda v: f"${v:.4f}$"),
                             ("pointwise", lambda v: f"${v:.3f}$"), ("finite_grid", lambda v: f"${v:.3f}$")):
                values = [float(c[col]) for c in cells]
                entry.append(f"{fmt(min(values))}--{fmt(max(values))}")
                raw.append(dict(geometry=g, regime=reg, measure=col, min=min(values), max=max(values)))
            rows.append(entry)
    return rows, raw


def estimator_table(est):
    rows, raw = [], []
    for g in GEOMETRIES:
        for s in ("1", "2", "3"):
            for m in ("A", "B"):
                values = [float(est[g, s, m, n, "CC", e]["IRMSE"]) for n in ("300", "800") for e in ESTIMATORS]
                rows.append([s, m] + [f"{v:.4f}" for v in values])
                raw.append(dict(geometry=g, gps=s, model=m, **{f"{e}_{n}": float(est[g, s, m, n, "CC", e]["IRMSE"])
                                                               for n in ("300", "800") for e in ESTIMATORS}))
    return rows, raw


def cf_table(cf, geometry, n):
    rows = []
    for s in ("1", "2", "3"):
        for m in ("A", "B"):
            for reg in REGIMES:
                r = cf[geometry, s, m, n, reg]
                rows.append([s if reg == "CC" else "", m if reg == "CC" else "", regime_label(reg),
                             f"{float(r['ISB']):.6f}", f"{float(r['IRMSE']):.4f}",
                             f"{float(r['pointwise']):.3f} ({float(r['point_se']):.3f})",
                             f"{float(r['finite_grid']):.3f} ({float(r['grid_se']):.3f})"])
    return rows


def overlap_table(ovl):
    rows, raw = [], []
    for s in ("1", "2", "3"):
        for n in ("300", "800"):
            for model in ("correct", "misspecified"):
                group = [r for r in ovl if (r["gps_scenario"], r["n"], r["density_model"]) == (s, n, model)]
                if len(group) != 6:
                    sys.exit(f"Expected six designs for GPS {s}, n={n}, {model}.")
                low = min(float(r["min_raw_density"]) for r in group)
                share = max(float(r["truncated_share"]) for r in group)
                ess = [float(r["mean_min_ess"]) for r in group]
                rows.append([s, n, model.capitalize(), f"{low:.6f}", f"{share:.6f}",
                             f"{min(ess):.1f}--{max(ess):.1f}"])
                raw.append(dict(gps=s, n=n, density_model=model, min_raw_density=low,
                                max_truncated_share=share, ess_min=min(ess), ess_max=max(ess)))
    return rows, raw


def paired(reps, gap, rule, reference):
    """Mean and Monte Carlo s.e. of 100 {1 - R(rule) / R(reference)} over the 300 designs."""
    values = [100 * (1 - float(r[rule]) / float(r[reference])) for r in reps if float(r["gap"]) == gap]
    return statistics.mean(values), statistics.stdev(values) / math.sqrt(len(values))


def allocation_table(reps):
    rows, raw = [], []
    for label, rule in ALLOCATION_ROWS.items():
        cells = [label]
        for gap in (0.5, 1.0, 2.0):
            mean, se = paired(reps, gap, rule, "equal")
            cells.append(f"{mean:.2f} ({se:.2f})")
            raw.append(dict(rule=rule, gap=gap, saving_vs_equal=mean, se=se))
        rows.append(cells)
    return rows, raw


# ---------------------------------------------------------------------------
# Manuscript parsing
# ---------------------------------------------------------------------------
def table_body(tex, label):
    """Data rows (lists of cells) between \\midrule and \\bottomrule of the table with this label."""
    at = tex.index(r"\label{" + label + "}")
    start = tex.rindex(r"\begin{table", 0, at)
    end = tex.index(r"\end{table}", at)
    block = tex[start:end]
    body = block.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    rows = []
    for raw in body.split(r"\\"):
        line = re.sub(r"\\addlinespace(\[[^]]*\])?|\\midrule", "", raw).strip()
        if not line or "&" not in line:
            if line.startswith(r"\multicolumn"):
                rows.append([line])
            continue
        rows.append([c.strip() for c in line.split("&")])
    return rows


def numbers_with_precision(cell):
    """Decimal values printed in a cell, including a times-ten exponent if present."""
    return [Decimal(m).scaleb(int(e or 0))
            for m, e in re.findall(r"(\d+\.\d+)(?:\\times10\^\{(-?\d+)\})?", cell)]


def check_range_table(tex, cf, report):
    printed = [r for r in table_body(tex, "tab:sim-summary") if len(r) == 6]
    if len(printed) != 12:
        sys.exit("Expected 12 rows in main Table tab:sim-summary.")
    names = {"Distribution": "dist", "Positive-definite": "spd", "Composition": "comp"}
    geometry = None
    for row in printed:
        geometry = names.get(row[0], geometry)
        regime = row[1].replace("/", "")
        cells = [cf[geometry, s, m, "800", regime] for s in ("1", "2", "3") for m in ("A", "B")]
        for col, cell in zip(("ISB", "IRMSE", "pointwise", "finite_grid"), row[2:]):
            given = numbers_with_precision(cell)
            values = [Decimal(c[col]) for c in cells]
            expected = [y.quantize(x) for x, y in zip(given, (min(values), max(values)))]
            report.compare(f"main tab:sim-summary {geometry} {row[1]} {col}", [str(x) for x in given],
                           [str(x) for x in expected])


def check_cells(tex, label, expected_rows, report, skip_headers=False):
    printed = [r for r in table_body(tex, label) if len(r) > 1]
    if len(printed) != len(expected_rows):
        report.mismatches.append(f"{label}: {len(printed)} rows in manuscript, {len(expected_rows)} expected")
        return
    for i, (p, e) in enumerate(zip(printed, expected_rows)):
        for j, (a, b) in enumerate(zip(p, e)):
            report.compare(f"{label} row {i + 1} column {j + 1}", a, b)


def check_text(main, supp, est, reps, report):
    # IRMSE ranges of the four estimators, distributions, C/C, n = 800 (main text).
    ranges = []
    for e in ESTIMATORS:
        v = [float(est["dist", s, m, "800", "CC", e]["IRMSE"]) for s in ("1", "2", "3") for m in ("A", "B")]
        ranges.append(f"${min(v):.4f}$--${max(v):.4f}$")
    sentence = re.search(r"have IRMSE ranges (.+?) for distributions", main)
    printed = re.findall(r"\$\d\.\d{4}\$--\$\d\.\d{4}\$", sentence.group(1)) if sentence else []
    report.compare("main text: IRMSE ranges of OR, IPW, DR, CF", printed, ranges)
    # Allocation: contrast rule versus the sum-of-risks rule at h/2 and 2h.
    m05, se05 = paired(reps, 0.5, "contrast", "separate")
    m2, se2 = paired(reps, 2.0, "contrast", "separate")
    report.note(f"Allocation, contrast versus separate profiles: gap h/2 {m05:.2f}% (s.e. {se05:.2f}); "
                f"gap 2h {m2:.2f}% (s.e. {se2:.2f}).")
    for name, tex in (("main", main), ("supp", supp)):
        found = re.search(r"error \$(\d+\.\d+)\\%\$ smaller \(Monte Carlo standard error \$(\d+\.\d+)\$", tex)
        report.compare(f"{name} text: allocation reduction at h/2",
                       found.groups() if found else None, (f"{m05:.2f}", f"{se05:.2f}"))
        found = re.search(r"the reduction is (?:only )?\$(\d+\.\d+)\\%\$", tex)
        report.compare(f"{name} text: allocation reduction at 2h", found.group(1) if found else None, f"{m2:.2f}")
    found = re.search(r"reduction is only \$\d+\.\d+\\%\$ \(\$(\d+\.\d+)\$ percentage points\)", supp)
    report.compare("supp text: s.e. of the reduction at 2h", found.group(1) if found else None, f"{se2:.2f}")


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_tex(path, rows, headers=None):
    lines = []
    for row in rows:
        if headers and row[0] in headers:
            lines.append(headers[row[0]])
        lines.append(" & ".join(row) + r"\\")
    path.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=ROOT / "results" / "full",
                        help="Folder with simulation/ and allocation/ subfolders (default: results/full).")
    parser.add_argument("--main", type=Path, help="Main manuscript LaTeX source, for the comparison.")
    parser.add_argument("--supp", type=Path, help="Supplement LaTeX source, for the comparison.")
    parser.add_argument("--output", type=Path, default=ROOT / "publication",
                        help="Output folder (default: publication).")
    args = parser.parse_args()
    report = Report()
    cf, est, ovl, reps = load(args.results, report)

    tables, processed = args.output / "tables", args.output / "processed"
    tables.mkdir(parents=True, exist_ok=True)
    processed.mkdir(parents=True, exist_ok=True)
    range_rows, range_raw = range_table(cf)
    write_tex(tables / "main_sim_summary.tex", range_rows)
    write_csv(processed / "main_sim_summary.csv", range_raw)
    est_rows, est_raw = estimator_table(est)
    est_tex = []
    for i, g in enumerate(GEOMETRIES):
        est_tex.append([r"\multicolumn{10}{@{}l}{\textit{" + GEOMETRY_NAMES[g] + "}}"])
        est_tex.extend(est_rows[6 * i:6 * i + 6])
    write_tex(tables / "supp_estimator_comparison.tex", est_tex)
    write_csv(processed / "supp_estimator_comparison.csv", est_raw)
    cf_rows = {}
    for label, (g, n) in CF_TABLES.items():
        cf_rows[label] = cf_table(cf, g, n)
        write_tex(tables / f"supp_cf_{g}_{n}.tex", cf_rows[label])
    write_csv(processed / "supp_cf_all.csv", [dict(r) for r in cf.values()])
    ovl_rows, ovl_raw = overlap_table(ovl)
    write_tex(tables / "supp_overlap.tex", ovl_rows)
    write_csv(processed / "supp_overlap.csv", ovl_raw)
    alloc_rows, alloc_raw = allocation_table(reps)
    write_tex(tables / "supp_record_allocation.tex", alloc_rows)
    write_csv(processed / "supp_record_allocation.csv", alloc_raw)
    report.note(f"Wrote LaTeX rows to {tables} and numbers to {processed}.")

    if args.main and args.supp:
        main_tex = args.main.read_text(encoding="utf-8")
        supp_tex = args.supp.read_text(encoding="utf-8")
        check_range_table(main_tex, cf, report)
        check_text(main_tex, supp_tex, est, reps, report)
        check_cells(supp_tex, "tab:supp-estimator-comparison",
                    [r for r in est_tex if len(r) > 1], report)
        for label in CF_TABLES:
            check_cells(supp_tex, label, cf_rows[label], report)
        check_cells(supp_tex, "tab:supp-overlap", ovl_rows, report)
        check_cells(supp_tex, "tab:record-allocation", alloc_rows, report)
        report.note(f"Compared {report.checked} manuscript entries with the CSVs; "
                    f"{len(report.mismatches)} differ.")
        for line in report.mismatches:
            report.note("  MISMATCH " + line)
    (args.output / "check_report.txt").write_text("\n".join(report.lines) + "\n")
    if report.mismatches:
        sys.exit(1)


if __name__ == "__main__":
    main()
