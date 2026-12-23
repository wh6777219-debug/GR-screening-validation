"""Check the reported molecular dynamics summaries using three local CSVs.

Run with Python 3.9 or later. Only standard library modules are needed.
All data are derived replicate statistics. This checks arithmetic and
aggregation, without recomputing molecular dynamics or individual frames.
"""
import csv
import math
from pathlib import Path
from statistics import fmean, stdev

BASE = Path(__file__).resolve().parent
Z, FF = "ZINC000012213607", "FF"
SYSTEMS = (Z, FF)
RUNS = ("R1", "R2", "R3")
KEYS = [(s, r) for s in SYSTEMS for r in RUNS]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_csv(name, field, choices, keys=KEYS):
    rows = {}
    with (BASE / name).open(newline="", encoding="ascii") as f:
        for row in csv.DictReader(f):
            key = (row["ligand"], row["replicate"], row[field])
            require(key not in rows, f"Duplicate key in {name} {key}")
            rows[key] = row
    expected = {(s, r, str(c)) for s, r in keys for c in choices}
    require(set(rows) == expected, f"Unexpected or missing records in {name}")
    return rows


def check(label, results, reference, dp=2):
    actual = [f"{x:.{dp}f}" for x in results]
    expected = [f"{x:.{dp}f}" for x in reference]
    require(actual == expected, f"{label} produced {actual}, expected {expected}")
    print(f"{label:<49} " + "  ".join(actual))


def check_summary(label, values, expected, dp=2):
    check(label, [fmean(values), stdev(values)], expected, dp)


def check_windows():
    starts = (0, 20, 40, 60, 80)
    data = read_csv("md_windows.csv", "start_exclusive_ns", starts)
    for (s, r, start), row in data.items():
        require(int(row["end_inclusive_ns"]) == int(start) + 20 and
                int(row["frames"]) == 2000, "Unexpected window size")
        for field, value in row.items():
            if field.endswith("_frames"):
                require(0 <= int(value) <= 2000, f"Invalid count for {field}")
            if field.endswith("_sum") or field.endswith("_A"):
                require(0 <= float(value) < math.inf, f"Invalid value for {field}")
        require(int(row["direct_hbond_sum"]) >= int(row["any_direct_hbond_frames"]) >=
                max(int(row[f"{a}_specific_hbond_frames"]) for a in ("Asn564", "Tyr735")),
                f"Inconsistent hydrogen bond counts for {s} {r} {start}")

    def values(system, field, windows=(80,)):
        result = []
        for r in RUNS:
            rows = [data[system, r, str(start)] for start in windows]
            if field.endswith("_A"):
                value = fmean(float(t[field]) for t in rows)
            else:
                value = sum(int(t[field]) for t in rows) / sum(int(t["frames"]) for t in rows)
                if field.endswith("_frames"):
                    value *= 100
            result.append(value)
        return result

    print("Means and sample SDs across three independent runs per ligand")
    tests = [
        ("Full complex RMSD (A)", "mean_complex_rmsd_A", starts, (2.70, .03), (2.53, .02)),
        ("Full ligand RMSD (A)", "mean_ligand_rmsd_A", starts, (3.03, .69), (.69, .12)),
        ("Full any H-bond (%)", "any_direct_hbond_frames", starts, (51.83, 13.43), (58.68, 18.24)),
        ("60-80 ns any H-bond (%)", "any_direct_hbond_frames", (60,), (83.10, 4.62), (57.87, 17.09)),
        ("80-100 ns any H-bond (%)", "any_direct_hbond_frames", (80,), (88.57, 1.75), (52.62, 9.88)),
        ("80-100 ns complex RMSD (A)", "mean_complex_rmsd_A", (80,), (2.81, .05), (2.72, .05)),
        ("80-100 ns contacts/frame", "protein_contact_atom_sum", (80,), (36.09, 3.25), (42.30, .21)),
        ("80-100 ns H-bonds/frame", "direct_hbond_sum", (80,), (.985, .154), (.595, .121)),
    ]
    for name, field, windows, z, ff in tests:
        for s, expected in zip(SYSTEMS, (z, ff)):
            check_summary(f"{s} {name}", values(s, field, windows), expected,
                          3 if field == "direct_hbond_sum" else 2)
    print("\nFinal 20 ns occupancies (%) in R1, R2 and R3")
    check("Candidate Gln570 contacts", values(Z, "Gln570_contact_frames"), (79.05, 88.15, .70))
    check("Candidate Thr739 contacts", values(Z, "Thr739_contact_frames"), (84.10, 89.45, 86.65))
    check("FF Asn564 H-bond", values(FF, "Asn564_specific_hbond_frames"), (48.90, 51.80, 23.20))
    predominant = values(Z, "Asn564_specific_hbond_frames")[:2] + values(Z, "Tyr735_specific_hbond_frames")[2:]
    check("Candidate amide H-bond (Asn564, Asn564, Tyr735)", predominant, (88.30, 85.85, 85.40))
    return predominant


def check_rings(hb_pct):
    rows = read_csv("md_ring_contacts.csv", "cutoff_A", ("3.8", "4.0", "4.2"),
                    [(Z, r) for r in RUNS])
    for (_, r, c), v in rows.items():
        require((v["frames"], v["start_exclusive_ns"], v["end_inclusive_ns"]) ==
                ("2000", "80", "100"), "Invalid ring contact window")
        joint = int(v["both_rings_and_amide_hbond_frames"])
        require(0 <= joint <= int(v["both_rings_frames"]) <= 2000 and
                joint <= round(hb_pct[RUNS.index(r)] * 20), f"Invalid joint count {r} {c}")
    for cutoff, both, joint in [
        ("3.8", (91.50, 85.05, 77.80), (81.00, 73.55, 66.85)),
        ("4.0", (99.05, 98.50, 96.35), (87.35, 84.60, 82.20)),
        ("4.2", (99.95, 100, 99.65), (88.25, 85.85, 85.05)),
    ]:
        for field, expected in (("both_rings", both), ("both_rings_and_amide_hbond", joint)):
            vals = [int(rows[Z, r, cutoff][field + "_frames"]) / 20 for r in RUNS]
            check(f"{field.replace('_', ' ')} at {cutoff} A", vals, expected)
    for residue, expected in [("Phe623", (98.80, 98.30, .25)), ("Leu732", (0, 0, 85.75))]:
        check(f"3-methylbenzoyl ring with {residue} at 4.0 A",
              [int(rows[Z, r, "4.0"][f"methylbenzoyl_{residue}_frames"]) / 20 for r in RUNS], expected)


def check_energies():
    methods = ("MM-GBSA", "MM-PBSA")
    data = read_csv("md_energies.csv", "method", methods)
    for (s, r, m), row in data.items():
        require([int(row[k + "_n"]) for k in ("full", "late", "matched")] == [1000, 100, 20],
                f"Unexpected snapshot counts for {s} {r} {m}")
        diff = float(row["sensitivity_minus_T_delta_S_kcal_mol"]) - float(row["minus_T_delta_S_kcal_mol"])
        expected = (9555.202 - 9545.443) * 298.15 / 1000 / 20 if (s, r) == (FF, "R1") else 0
        require(math.isclose(diff, expected, abs_tol=1e-8), f"Inconsistent entropy change {s} {r}")

    print("\nMean energy differences in kcal/mol, candidate minus FF, MM-GBSA and MM-PBSA")
    for name, endpoint, term, expected in [
        ("Full 100 ns", "full", None, (4.93, 6.55)),
        ("Final 20 ns subset", "late", None, (.66, 1.01)),
        ("Matched snapshots before correction", "matched", None, (5.15, 6.97)),
        ("Matched snapshots after correction", "matched", "minus_T_delta_S", (6.57, 8.39)),
        ("Sensitivity, FF R1 at 90 ns", "matched", "sensitivity_minus_T_delta_S", (6.52, 8.34)),
    ]:
        differences = []
        for m in methods:
            energies = {}
            for s, r in KEYS:
                row = data[s, r, m]
                value = float(row[endpoint + "_endpoint_kcal_mol"])
                if term:
                    value += float(row[term + "_kcal_mol"])
                energies[s, r] = value
            gaps = [energies[Z, r] - energies[FF, r] for r in RUNS]
            if term:
                require(min(gaps) > 0, "Unexpected entropy-corrected ordering")
            if endpoint == "late":
                require([g < 0 for g in gaps] == [False, True, False], "Unexpected late ordering")
            differences.append(fmean(gaps))
        check(name, differences, expected)


def main():
    check_rings(check_windows())
    check_energies()
    print("\nPASS. All selected MD summaries agree at the displayed precision.")


if __name__ == "__main__":
    main()
