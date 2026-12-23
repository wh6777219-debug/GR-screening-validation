"""Verify the published screening summaries using the included numeric records."""
import csv
from collections import Counter, defaultdict
from math import isclose, sqrt
from pathlib import Path
from statistics import correlation, fmean, median


BASE = Path(__file__).resolve().parent
BANDS = ("lt_030", "030_to_lt_050", "050_to_lt_070", "ge_070")
LIMITS = (10, 20, 50, 100)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(name, expected_rows):
    with (BASE / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == expected_rows, f"{name} has {len(rows)} rows")
    return rows


def compare(label, reference, **actual):
    for key, v in actual.items():
        expected = reference[key]
        ok = (expected == v if isinstance(v, str) else
              isclose(float(expected), v, rel_tol=1e-10, abs_tol=1e-10))
        require(ok, f"{label}, {key} expected {expected}, calculated {v}")


def midranks(values):
    """Average the one-based positions of tied observations."""
    places = defaultdict(list)
    for rank, value in enumerate(sorted(values), start=1):
        places[value].append(rank)
    ranks = {value: fmean(indices) for value, indices in places.items()}
    return [ranks[v] for v in values]


def metrics(group, correlations=False):
    y = [float(r["observed_activity"]) for r in group]
    p = [float(r["predicted_activity"]) for r in group]
    mean = fmean(y)
    errors = [a - b for a, b in zip(y, p)]
    sse = sum(e * e for e in errors)
    results = dict(R2=1 - sse / sum((a - mean)**2 for a in y),
                   RMSE=sqrt(sse / len(y)), MAE=fmean(abs(e) for e in errors))
    if correlations:
        results["PearsonR"] = correlation(y, p)
        results["SpearmanR"] = correlation(midranks(y), midranks(p))
    return results


def predictions():
    data = table("qsar_predictions", 2830)
    oof = [r for r in data if r["split"] == "training"]
    test = [r for r in data if r["split"] == "test"]
    require(len(oof) == 2264 and len(test) == 566, "Model split")
    fold_by_group = defaultdict(set)
    for r in data:
        fold_by_group[r["scaffold_group"]].add((r["split"], r["outer_fold"]))
    require(all(len(x) == 1 for x in fold_by_group.values()), "Scaffold split across sets or folds")
    require(Counter(r["outer_fold"] for r in oof) ==
            dict(zip("12345", [453, 453, 453, 453, 452])), "Fold sizes")
    groups = {"OOF": oof, "test": test, "AD_in": [], "AD_out": [], **{k: [] for k in BANDS}}
    threshold, = {float(r["domain_threshold"]) for r in test}
    require(round(threshold, 6) == 0.690949, "Domain threshold")
    for r in test:
        x = float(r["max_tanimoto"])
        require(0 <= x <= 1 and not r["outer_fold"], "Test data")
        require(r["in_domain"] == str(x >= threshold), "Domain flag")
        groups["AD_in" if x >= threshold else "AD_out"].append(r)
        groups[BANDS[sum(x >= b for b in (0.30, 0.50, 0.70))]].append(r)
    for r in table("table1_performance", 4):
        key = r["set"]
        group = groups[key]
        values = metrics(group)
        compare(key, r, n=len(group), scaffolds=len({x["scaffold_group"] for x in group}), **values)
        print(f"{key:8} n={len(group):4} R2={values['R2']:.4f} "
              f"RMSE={values['RMSE']:.4f} MAE={values['MAE']:.4f}")
    for r in table("fig4_domain_metrics", 7):
        group = groups[r["Subset"]]
        compare(r["Subset"], r, N=len(group), **metrics(group, correlations=True))
    for r in table("figs_s2_s3_folds", 5):
        compare(r["model"], r, mean_RMSE=fmean(float(r[f"fold{i}"]) for i in range(1, 6)))
        if r["model"] == "ScaffoldFusion locked ensemble":
            for i in range(1, 6):
                subset = [p for p in oof if p["outer_fold"] == str(i)]
                compare("Ensemble", r, **{f"fold{i}": metrics(subset)["RMSE"]})
    print("Table 1, Figure 4 and fold summaries passed.")
    return groups


def library(groups):
    bins = table("library_counts", 38)
    zinc = Counter()
    for r in table("table_s3b_overlap", 3):
        source = r["source"]
        rows = [x for x in bins if x["source"] == source]
        n = sum(int(x["n"]) for x in rows)
        training, test = (sum(int(x["n"]) for x in rows if x["overlap"] == code)
                          for code in ("training", "test"))
        high = [x for x in rows if x["predicted_ge7"] == "1"]
        compare(source, r, n=n, train=training, test=test, combined=training+test,
                percentage=100*(training+test)/n, predicted_ge7=sum(int(x["n"]) for x in high),
                ge7_outside_domain=sum(int(x["n"]) for x in high if x["in_domain"] == "0"))
        if source == "ZINC15":
            for x in high:
                zinc[x["similarity"]] += int(x["n"])
                zinc["AD_in" if x["in_domain"] == "1" else "AD_out"] += int(x["n"])
    total = sum(zinc[b] for b in BANDS)
    require(total == 2529, "ZINC15 threshold count")
    for r in table("table_s11_strata", 6):
        k = r["group"]
        compare(k, r, n=len(groups[k]), ZINC15_ge7=zinc[k], percentage=100*zinc[k]/total,
                **metrics(groups[k]))
    print("Tables S3b and S11 passed.")


def evidence(group):
    count = Counter(r["evidence"] for r in group)
    return count["direct"], count["mechanism"], count["direct"] + count["mechanism"]


def counts(rows):
    full = sorted(rows, key=lambda x: int(x["qsar2692"]))[:100]
    fixed = sorted((x for x in rows if x["consensus100"]), key=lambda x: int(x["consensus100"]))
    methods = {"QSAR": full, "consensus": fixed}
    require([int(x["qsar2692"]) for x in full] == list(range(1, 101)), "QSAR ranks")
    require(len({x["qsar2692"] for x in rows}) == 125, "Union of rankings")
    require(sum(bool(x["consensus100"]) for x in full) == 75, "List overlap")
    figure = {(x["ranking"], int(x["top_k"])): x for x in table("fig5a_coverage", 8)}
    summaries = {(x["method"], int(x["top"])): x for x in table("table2_s3a_s3c_counts", 8)}
    for method, ordered in methods.items():
        label = "QSAR_same2692" if method == "QSAR" else "Final_consensus"
        for k in LIMITS:
            g = ordered[:k]
            direct, mech, covered = evidence(g)
            # Select first, then exclude model overlaps without replacing the removed rows.
            non = [x for x in g if x["nonoverlap"] == "1"]
            nd, nm, nc = evidence(non)
            off = [x for x in g if x["sterane"] == "0"]
            scaffold_count = len({x["scaffold_group"] for x in g})
            source = Counter(x["source"] for x in g)
            compare(f"{method} top {k}", summaries[method, k], DrugBank=source["DrugBank"],
                    ZINC15=source["ZINC15"], sterane=k-len(off), nonsterane=len(off),
                    nonsterane_with_evidence=evidence(off)[2], scaffolds=scaffold_count,
                    matched_scaffolds=len({x["scaffold_group"] for x in g if x["sterane"] == "1"}),
                    unmatched_scaffolds=len({x["scaffold_group"] for x in off}),
                    direct=direct, mechanism=mech, GR_evidence=covered, pct=100*covered/k,
                    overlap=k-len(non), nonoverlap=len(non), nonoverlap_direct=nd,
                    nonoverlap_mechanism=nm, nonoverlap_with_evidence=nc, nonoverlap_pct=100*nc/len(non))
            compare("Figure 5A", figure[label, k], denominator=k, direct_count=direct,
                    mechanism_count=mech, evidenced_count=covered, evidenced_percentage=100*covered/k,
                    starting_pool_n=2692)
            print(f"{method:9} top {k:3} GR evidence {covered}/{k}, after exclusions {nc}/{len(non)}")
    top20 = fixed[:20]
    mechanisms = [x for x in top20 if x["nonoverlap"] == "1" and x["evidence"] == "mechanism"]
    require(len(mechanisms) == 7 and sum(int(x["qsar2692"]) > 20 for x in mechanisms) == 4,
            "Table S3d counts")
    require(evidence(top20)[0] == 8, "Table S3e count")
    print("Table 2, Figure 5A and Tables S3a, S3c and S3d-e counts passed.")
    return fixed


def fixed_set(rows):
    candidate, = [r for r in rows if r["candidate"] == "1"]
    for ref in table("table_s12_ranking", 4):
        key = ref["sort"]
        ordered = sorted(rows, key=lambda x: int(x[key]))
        require([int(r[key]) for r in ordered] == list(range(1, 101)), key)
        compare(key, ref, candidate_rank=int(candidate[key]),
                **{f"top_{k}": evidence(ordered[:k])[2] for k in (10, 20, 50)})
    changes = {int(x["final_rank_same100"]): x for x in table("fig5b_changes", 59)}
    direction = Counter()
    for r in rows:
        if r["evidence"] == "unconfirmed":
            continue
        final, original = int(r["consensus100"]), int(r["qsar100"])
        diff = original - final
        sign = "UP" if diff > 0 else "DOWN" if diff < 0 else "TIED"
        direction[sign] += 1
        compare("Figure 5B", changes[final], qsar_rank_same100=original, rank_gain=diff, direction=sign,
                evidence_category={"direct": "DIRECT_BINDING", "mechanism": "CURATED_MECHANISM"}[r["evidence"]])
    require(direction == {"UP": 24, "DOWN": 35}, "Fixed list rank changes")
    print("Figure 5B and Table S12 passed. Of 59 compounds with evidence, 24 rose and 35 fell.")
    return candidate["consensus100"]


def docking(candidate):
    data = table("docking_scores", 200)
    for r in table("fig_s8_medians", 2):
        group = {row["consensus100"]: median(float(row[f"search_{i}"]) for i in (1, 2, 3))
                 for row in data if row["receptor"] == r["receptor"]}
        require(set(group) == {str(i) for i in range(1, 101)}, "Refined docking membership")
        ref = group[candidate]
        compare(r["receptor"], r, n=len(group), candidate_median_kcal_mol=ref,
                strictly_lower=sum(x < ref for x in group.values()),
                tied_including_candidate=sum(x == ref for x in group.values()),
                strictly_higher=sum(x > ref for x in group.values()))
    print("Figure S8 median score comparisons passed.")


if __name__ == "__main__":
    library(predictions())
    docking(fixed_set(counts(table("screening_ranks", 125))))
    print("All screening checks passed.")
