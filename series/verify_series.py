"""Recompute selected energy estimates and Fig. 7 statistics from derived series."""
import csv
from math import isclose
from pathlib import Path
from statistics import fmean, stdev

BASE = Path(__file__).resolve().parent
LIGANDS = ("ZINC000012213607", "FF")
RUNS = (1, 2, 3)
METHODS = ("GB", "PB")
KEYS = [(s, r) for s in LIGANDS for r in RUNS]


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def close(a, b, tol=1e-7):
    require(isclose(a, b, abs_tol=tol, rel_tol=0), f"Inconsistent values {a} and {b}")


def series(name, length, steps, methods=False):
    """Require a complete set of regularly spaced measurements for each run."""
    labels = [k + (m,) for k in KEYS for m in METHODS] if methods else KEYS
    grouped = {k: [] for k in labels}
    with (BASE / name).open(newline="", encoding="ascii") as src:
        for row in csv.DictReader(src):
            key = (row["ligand"], int(row["run"]))
            if methods:
                key += ({"MM-GBSA": "GB", "MM-PBSA": "PB"}[row["method"]],)
            grouped[key].append(row)
    for key, records in grouped.items():
        require(len(records) == length, f"Wrong record count in {name} for {key}")
        records.sort(key=lambda x: float(x["time_ns"]))
        for i, row in enumerate(records, 1):
            close(float(row["time_ns"]), i * steps)
    return grouped


def report(label, numbers, targets, places=2):
    got = [format(v, f".{places}f") for v in numbers]
    expected = [format(v, f".{places}f") for v in targets]
    require(got == expected, f"{label} produced {got}, expected {expected}")
    print(f"{label:<48} " + "  ".join(got))


def check_energy():
    endpoints = series("endpoints.csv", 1000, 0.1, methods=True)
    nma = series("nma.csv", 20, 5)
    means = {}
    for (ligand, run, method), records in endpoints.items():
        for i, row in enumerate(records, 1):
            require(int(row["late_subset"]) == int(i > 800 and i % 2 == 0), "Invalid late subset")
            require(int(row["matched_nma"]) == int(i % 50 == 0), "Invalid paired subset")
            close(float(row["gas"]), float(row["van_der_Waals"]) + float(row["electrostatic"]), 5e-4)
            close(float(row["solvation"]), float(row["polar"]) + float(row["nonpolar"]))
            close(float(row["endpoint"]), float(row["gas"]) + float(row["solvation"]))
        x = [float(row["endpoint"]) for row in records]
        corrected = []
        for i, row in enumerate(nma[ligand, run], 1):
            require(int(row["endpoint_index"]) == i * 50, "Incorrect endpoint index")
            ep = x[i * 50 - 1]
            close(ep, float(row[method + "_endpoint"]))
            correction = float(row["minus_T_delta_S"])
            components = [float(row["minus_T_delta_S_" + component])
                          for component in ("translational", "rotational", "vibrational")]
            close(correction, sum(components), 1e-3)
            close(ep + correction, float(row[method + "_corrected"]))
            corrected.append(ep + correction)
        means[ligand, run, method] = [fmean(x), fmean(x[801::2]), fmean(x[49::50]), fmean(corrected)]
    print("Candidate minus FF (kcal/mol) in MM-GBSA and MM-PBSA order")
    for k, (label, expected) in enumerate([
            ("Full set, 1000 snapshots", (4.93, 6.55)),
            ("Final 20 ns subset, 100 snapshots", (0.66, 1.01)),
            ("Matched set, 20 snapshots", (5.15, 6.97)),
            ("Matched set with entropy correction", (6.57, 8.39))]):
        result = []
        for method in METHODS:
            differences = [means[LIGANDS[0], r, method][k] - means[LIGANDS[1], r, method][k] for r in RUNS]
            if k == 3:
                require(min(differences) > 0, "Unexpected corrected ordering")
            result.append(fmean(differences))
        report(label, result, expected)


def check_fig7():
    data = series("fig7.csv", 10000, 0.01)
    print("\nFig. 7 measurements, mean and sample SD across three independent runs")
    for i, s in enumerate(LIGANDS):
        runs = [data[s, r] for r in RUNS]
        for records in runs:
            for row in records:
                require(float(row["complex_all_atom_rmsd_A"]) >= 0 and
                        int(row["direct_hbond_count"]) >= 0 and
                        int(row["contacting_protein_heavy_atom_count"]) >= 0,
                        "Invalid structural measurement")
        for name, field, start, rounded, places in [
                ("Full RMSD (A)", "complex_all_atom_rmsd_A", 0, [(2.70, .03), (2.53, .02)], 2),
                ("Late RMSD (A)", "complex_all_atom_rmsd_A", 8000, [(2.81, .05), (2.72, .05)], 2),
                ("Late H-bonds per frame", "direct_hbond_count", 8000, [(.985, .154), (.595, .121)], 3),
                ("Late contacts per frame", "contacting_protein_heavy_atom_count", 8000,
                 [(36.09, 3.25), (42.30, .21)], 2)]:
            values = [fmean(float(row[field]) for row in run[start:]) for run in runs]
            report(f"{s} {name}", (fmean(values), stdev(values)), rounded[i], places)
        fractions = [sum(int(row["direct_hbond_count"]) > 0 for row in run[8000:]) / 20 for run in runs]
        report(f"{s} Late H-bond occupancy (%)", (fmean(fractions), stdev(fractions)),
               [(88.57, 1.75), (52.62, 9.88)][i])


if __name__ == "__main__":
    check_energy()
    check_fig7()
    print("\nPASS. Verified 12000 endpoint records, 120 paired corrections and 60000 structural records.")
