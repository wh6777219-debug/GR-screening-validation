"""Recompute ranking, docking and prediction summaries from the adjacent numerical tables."""
import csv
import math
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def near(x, y):
    return math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-10)


def table(name, count, *keys):
    with (HERE / (name + ".csv")).open(encoding="ascii", newline="") as stream:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(stream)]
    check(len(rows) == count and all(math.isfinite(x) for row in rows for x in row.values()), name)
    if not keys:
        return rows
    result = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        result[key[0] if len(key) == 1 else key] = row
    check(len(result) == count, "Duplicate key in " + name)
    return result


def permutation(rows, field):
    check(sorted(x[field] for x in rows.values()) == list(range(1, len(rows) + 1)), field)


def direction(x):
    return int(x > 1e-6) - int(x < -1e-6)


def rankings():
    initial = table("S5_initial_ranks", 2692, "baseline_rank")
    fixed = table("S5_fixed_ranks", 100, "final_rank")
    evidence = table("F5B_rank_changes", 59, "final_rank")
    for field in ("baseline_rank", "initial_consensus_rank"):
        permutation(initial, field)
    for field in ("final_rank", "initial_consensus_rank", "qsar_rank", "refined_baseline_rank"):
        permutation(fixed, field)
    check(all(q["refined_baseline_rank"] - i == q["local_rank_gain"] for i, q in fixed.items()), "Refined reranking")
    check([fixed[27][c] for c in ("qsar_rank", "initial_consensus_rank", "refined_baseline_rank")] == [73, 65, 27], "Candidate ranks")
    for i, q in evidence.items():
        check(q["qsar_rank"] == fixed[i]["qsar_rank"] == i + q["rank_gain"], "Rank difference")
    check(Counter(x["evidence_group"] for x in evidence.values()) == {1: 39, 2: 20}, "Evidence counts")
    gains = [x["rank_gain"] for x in evidence.values()]
    check(sum(x > 0 for x in gains) == 24 and sum(x < 0 for x in gains) == 35, "Rank direction")
    print("Figure 5B    59 compounds with evidence, 24 improved and 35 declined within the fixed 100.")

    pairs = table("S5_pairs", 5178)
    accepted, tested, sensitive = {}, set(), set()
    for row in pairs:
        a, b = row["baseline_rank_a"], row["baseline_rank_b"]
        pair = frozenset((a, b))
        check(a != b and a in initial and b in initial and pair not in tested, "Pair key")
        tested.add(pair)
        passes, means = True, []
        for state in (1, 2):
            x, y = row[f"forward_{state}"], row[f"reverse_{state}"]
            passes &= direction(x) == direction(y)
            means.append((x + y) / 2)
        reversal = passes and means[0] * means[1] < 0
        check(passes == row["qualifying"] and reversal == row["reversed_order"], "Bidirectional comparison")
        if passes:
            accepted[pair] = (a, b, *means)
        if reversal:
            sensitive.update(pair)
    members = set().union(*accepted)
    check(len(accepted) == 4708 and len(members) == 1465, "Qualifying neighbors")
    check(sum(x["reversed_order"] for x in pairs) == 2089, "Order reversals")
    for i, row in initial.items():
        status = 2 if i in sensitive else int(i in members)
        check(status == row["status"], "Compound category")
        check(row["rank_gain"] == i - row["initial_consensus_rank"], "Initial rank difference")
        check(status or row["rank_gain"] == 0, "Changed rank without neighbors")
    check(Counter(x["status"] for x in initial.values()) == {0: 1227, 1: 484, 2: 981}, "Neighborhood counts")
    check(sum(x["rank_gain"] != 0 for x in initial.values()) == 1054, "Changed initial ranks")
    print("Figure S5    4,708 of 5,178 pairs qualified, 2,089 reversed order and 1,054 compounds changed rank.")

    local = table("S6_local_ranks", 16, "node", "conformation")
    base = {i: local[i, 1]["baseline_rank"] for i in range(8)}
    check(len(set(base.values())) == 8 and initial[base[0]]["initial_consensus_rank"] == 65, "Local membership")
    similarities = table("S6_similarities", 28, "node_a", "node_b")
    for i, j in combinations(range(8), 2):
        r = similarities[i, j]
        check(0 <= r["tanimoto"] <= 1, "Tanimoto range")
        pair = frozenset((base[i], base[j]))
        check((r["tanimoto"] >= 0.6) == (pair in tested), "Neighbor threshold")
        check((pair in accepted) == r["qualifying"], "Qualifying local edge")
    neighbors = set(base.values())
    edges = [v for ends, v in accepted.items() if ends & neighbors]
    check(len(edges) == 11 and all({a, b} <= neighbors for a, b, *_ in edges), "Local edges")
    for state in (1, 2):
        scores = {base[i]: local[i, state]["relative_score"] for i in base}
        check(near(sum(scores.values()), 0), "Centered local scores")
        # Verify the normal equations for the least-squares fit on accepted edges.
        gradient = Counter()
        for a, b, *means in edges:
            residual = scores[a] - scores[b] - means[state - 1]
            gradient[a] += residual
            gradient[b] -= residual
        check(all(near(gradient[i], 0) for i in scores), "Local least-squares fit")
        for i, b in base.items():
            q = local[i, state]
            rank = 1 + sum(x > scores[b] for x in scores.values())
            check(q["baseline_rank"] == b and rank == q["local_rank"] and (9 - rank) / 8 == q["percentile"], "Local rank")
        check(local[0, state]["local_rank"] == 1, "Candidate local rank")
    print("Figure S6    11 qualifying edges among eight members. The candidate ranks first in each conformation.")
    return evidence


def docking():
    redock = table("S7_redocking", 4, "conformation", "protocol")
    for key, row in redock.items():
        check(1 <= row["rank_of_minimum"] <= row["poses"], "Pose count")
        check(0 <= row["min_rmsd_angstrom"] <= row["top_rmsd_angstrom"], "Redocking RMSD")
        check((row["rank_of_minimum"] == 1) == near(row["min_rmsd_angstrom"], row["top_rmsd_angstrom"]), "Best pose")
    check([round(redock[state, 2]["top_rmsd_angstrom"], 2) for state in (1, 2)] == [0.34, 0.29], "Refined redocking")
    print("Figure S7    Refined top-pose RMSD values round to 0.34 and 0.29 angstrom.")
    scores = table("S8_docking", 200, "final_rank", "conformation")
    for key, row in scores.items():
        check(median(row[f"score_{i}"] for i in (1, 2, 3)) == row["median_score"], "Median score")
        jac = []
        for pair in (12, 13, 23):
            x, y = row[f"intersect_{pair}"], row[f"union_{pair}"]
            check(0 <= x <= y and y > 0, "Fingerprint cardinalities")
            jac.append(x / y)
        check(near(sum(jac) / 3, row["mean_jaccard"]), "Mean Jaccard similarity")
    for state, candidate, reference, lower, tied in [(1, -10.0, -8.3, 8, 3), (2, -8.9, -12.1, 78, 2)]:
        vals = [scores[i, state]["median_score"] for i in range(1, 101)]
        check(vals[26] == candidate and vals[6] == reference, "Candidate and reference medians")
        check(sum(x < candidate for x in vals) == lower and vals.count(candidate) == tied, "Lower scores and ties")
        check(scores[27, state]["mean_jaccard"] == 1, "Candidate reproducibility")
    print("Figure S8    Across 600 scores, 8 and 78 compounds had lower medians than the candidate, with 3 and 2 tied including it.")

    edges = table("F6_S9_S10_contacts", 34, "final_rank", "conformation", "residue_number", "interaction")
    stamps = defaultdict(set)
    for (rank, state, residue, kind), row in edges.items():
        bits = [row[f"run_{i}"] for i in (1, 2, 3)]
        check(set(bits) <= {0, 1} and sum(bits) == row["run_count"] > 0, "Contact frequencies")
        for seed, bit in enumerate(bits, 1):
            if bit:
                stamps[rank, state, seed].add((residue, kind))
    for rank, state in product((7, 27), (1, 2)):
        record = scores[rank, state]
        for i, j in combinations((1, 2, 3), 2):
            x, y = stamps[rank, state, i], stamps[rank, state, j]
            check(len(x & y) == record[f"intersect_{i}{j}"] and len(x | y) == record[f"union_{i}{j}"], "Contact sets")
        if state == 2:
            check({(563, 2), (566, 2)} <= stamps[rank, state, 1], "Hydrophobic contacts")
    check(edges[27, 2, 623, 3]["run_count"] == 3 and (27, 1, 623, 3) not in edges, "Stacking recurrence")
    geometry, = table("F6_geometry", 1)
    check((geometry["residue_number"], 3) in stamps[geometry["final_rank"], geometry["conformation"], geometry["run"]], "Stacking contact")
    check(geometry["centroid_distance_angstrom"] == 4.59 and geometry["plane_angle_degrees"] == 87.28, "Reported geometry")
    print("Figures 6, S9 and S10    34 contact links. Stacking at residue 623 recurs in all three candidate runs in conformation 2.")


def predictions(evidence):
    dist = table("S13A_S14_distributions", 100, "final_rank")
    raw = table("S13B_predictions", 100, "final_rank")
    flags = table("S13B_flags", 100, "final_rank")
    permutation(dist, "final_rank")
    counts = Counter()
    affected = set()
    nonnegative = {"clearance_hepatocyte", "clearance_microsome", "half_life", "VDss"}
    unbounded = {"Caco2", "hydration_energy", "LD50", "lipophilicity", "solubility"}
    tox = ["hERG", "DILI", "AMES", "ClinTox", "carcinogenicity", "skin_reaction"]
    for rank, row in raw.items():
        check(len(row) == 42, "Endpoint count")
        summary = dist[rank]
        check(summary["evidence_group"] == evidence.get(rank, {}).get("evidence_group", 0), "GR classifications")
        check(all(near(row[t], summary[t]) for t in tox), "Toxicity scores")
        check(0 <= summary["QED"] <= 1 and summary["lipinski_violations"] in range(5), "Property range")
        for field, value in row.items():
            if field == "final_rank":
                continue
            if field in nonnegative:
                invalid = value < 0
            elif field in unbounded:
                invalid = False
            elif field == "protein_binding":
                invalid = not 0 <= value <= 100
            else:
                invalid = not 0 <= value <= 1
            check(invalid == flags[rank].get(field, 0), "Range flag for " + field)
            if invalid:
                counts[field] += 1
                affected.add(rank)
    check(counts == {"half_life": 63, "VDss": 31, "clearance_microsome": 5, "protein_binding": 5} and len(affected) == 79, "Range totals")
    check([t for t in tox if dist[27][t] >= 0.5] == ["hERG", "DILI", "ClinTox"], "Candidate flags")
    for rank, weight, qed, violations in [(27, 483.61, 0.550, 0), (7, 538.58, 0.544, 1)]:
        row = dist[rank]
        check(round(row["molecular_weight_g_mol"], 2) == weight and round(row["QED"], 3) == qed and row["lipinski_violations"] == violations, "Reported properties")
    print("Figures S13A and S14    900 distribution values. Three candidate scores reach 0.50 and 39 + 20 compounds have GR evidence.")
    print("Figure S13B    104 of 4,100 predictions fall outside the recorded ranges, affecting 79 compounds.")


if __name__ == "__main__":
    groups = rankings()
    docking()
    predictions(groups)
