"""Phase 1: count-matched sensitivity analysis of the existing fixed inventory.

Prepare is read-only on project inputs and never fits models. Pilot reproduces
the original combined gene-boundary results. Run evaluates a prespecified plan.
This is NOT training-only variant ascertainment, an LD-controlled analysis,
ranking-stability analysis, or independent validation.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import sys
import time
import warnings

CLASSES = ["AFR", "AMR", "EAS", "EUR", "SAS"]
BOUNDS = {"BRCA1": ("17", 43044295, 43170327),
          "BRCA2": ("13", 32315077, 32400268)}
QUOTAS = {"BRCA1": 579, "BRCA2": 298}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, records):
    records = list(records)
    require(bool(records), "Cannot write empty table")
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    temp.replace(path)


def put_json(path, value):
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def prepare(project, output):
    """Verify immutable inputs, sample identities, coordinates and panel plan."""
    genodir = project / "analysis/ML/genotypes"
    provenance = genodir / "genotype_export_provenance.json"
    source_hashes = {}
    for old_path, expected in json.loads(provenance.read_text())["source_SHA256"].items():
        prefix = "/mnt/c/BRCA_October26/"
        require(old_path.startswith(prefix), "Unrecognised manifest path")
        relative = old_path[len(prefix):]
        path = project / relative
        actual = sha(path)
        require(actual == expected, "Source hash mismatch: " + relative)
        source_hashes[relative] = actual
    source_hashes[provenance.relative_to(project).as_posix()] = sha(provenance)
    split = rows(project / "metadata/ML/splits/sample_split_assignments.tsv")
    lookup = {r["IID"]: r for r in split}
    require(len(split) == len(lookup) == 2503, "Participant count/uniqueness")
    require("NA20318" not in lookup and "NA20317" in lookup, "Pedigree exclusion")
    require(sum(r["PARTITION"] == "train" for r in split) == 2002, "Training count")
    require(sum(r["PARTITION"] == "test" for r in split) == 501, "Test count")
    require({r["PARTITION"] for r in split} == {"train", "test"}, "Partition labels")
    require({c: sum(r["SUPERPOP"] == c for r in split) for c in CLASSES}
            == dict(zip(CLASSES, [660, 347, 504, 503, 489])), "Population counts")
    group_partitions, group_folds = {}, {}
    for r in split:
        group_partitions.setdefault(r["FAMILY_GROUP"], set()).add(r["PARTITION"])
        if r["PARTITION"] == "train":
            group_folds.setdefault(r["FAMILY_GROUP"], set()).add(r["TRAINING_VALIDATION_FOLD"])
    require(all(len(v) == 1 for v in group_partitions.values()), "Family crosses train/test")
    require(all(len(v) == 1 for v in group_folds.values()), "Family crosses CV folds")
    gene = rows(genodir / "combined_gene_ALT.features.tsv")
    extended = rows(genodir / "combined_flank1Mb_ALT.features.tsv")
    require(len(gene) == 877 and len(extended) == 20943, "Inventory counts")
    gene_by_id = {r["variant_ID"]: r for r in gene}
    extended_by_id = {r["variant_ID"]: r for r in extended}
    require(len(gene_by_id) == 877 and len(extended_by_id) == 20943, "Duplicate variants")
    require(set(gene_by_id) <= set(extended_by_id), "Gene inventory not nested")
    for i, r in enumerate(extended):
        chrom, start, end = BOUNDS[r["gene_region"]]
        position = int(r["position"])
        require(str(r["chromosome"]).removeprefix("chr") == chrom, "Chromosome mismatch")
        require(start - 1000000 <= position <= end + 1000000, "Variant outside extended bounds")
        inside = start <= position <= end
        require(inside == (r["within_gene_boundaries"] == "1"), "Gene-boundary flag mismatch")
        require(inside == (r["variant_ID"] in gene_by_id), "Coordinate/set membership mismatch")
        require(int(r["feature_index_zero_based"]) == i, "Feature-order mismatch")
        if inside:
            g = gene_by_id[r["variant_ID"]]
            require(all(g[k] == r[k] for k in ["chromosome", "position", "REF", "ALT", "raw_column"]),
                    "Allele identity differs between inventories")
    for scope, features in [("gene", gene), ("flank1Mb", extended)]:
        with (genodir / ("combined_" + scope + "_ALT.raw")).open() as handle:
            header = next(handle).split()
            require(header[6:] == [r["raw_column"] for r in features], "Dosage-column mismatch")
            seen = set()
            for line in handle:
                fid, iid, _ = line.split(None, 2)
                require(iid in lookup and iid not in seen, "Missing/duplicate genotype identity")
                require(fid == lookup[iid]["FID"], "FID mismatch")
                seen.add(iid)
            require(seen == set(lookup), "Genotype participant set mismatch")
    counts = {}
    for locus in QUOTAS:
        counts[locus] = {
            "gene": sum(r["gene_region"] == locus for r in gene),
            "extended": sum(r["gene_region"] == locus for r in extended),
            "flank_only": sum(r["gene_region"] == locus and r["within_gene_boundaries"] == "0" for r in extended)}
        require(counts[locus]["gene"] == QUOTAS[locus], "Gene quota mismatch")
    selection = project / "analysis/ML/training_CV/CV_selected_configurations.tsv"
    selected = rows(selection)
    for scope in ["combined_gene", "combined_flank1Mb"]:
        chosen = {r["model"]: r["configuration"] for r in selected if r["dataset"] == scope}
        require(chosen == {"logistic": "LR_C0.1", "xgboost": "XGB_d3_n250"}, "Original configurations changed")
    source_hashes[selection.relative_to(project).as_posix()] = sha(selection)
    baseline = project / "analysis/ML/heldout/heldout_model_metrics.tsv"
    source_hashes[baseline.relative_to(project).as_posix()] = sha(baseline)
    protocol = {
        "script_sha256": sha(Path(__file__)), "sources": source_hashes,
        "participants": 2503, "training": 2002, "test": 501, "inventory_counts": counts,
        "quotas": QUOTAS, "draws": 30, "panel_seed": 20261203, "model_seed": 20261009,
        "models": {"logistic": {"C": 0.1, "solver": "lbfgs", "max_iter": 3000, "tol": 1e-4},
                   "xgboost": {"max_depth": 3, "n_estimators": 250, "learning_rate": 0.05}},
        "scope": "First-stage fixed-inventory count-matched sensitivity analysis; combined loci only.",
        "sampling": "30 uniform draws without replacement within each locus and panel; sampled once before fitting; no outcome-based panel selection. Gene panel is fixed. Extended pools include gene variants; flank-only pools exclude them.",
        "preprocessing": "Remove constant features and fit logistic scaling using training participants only. Record retained counts and training-derived MAF. No retuning: freeze the settings previously selected for both combined inventories.",
        "limitations": ["Starting pooled MAF/missingness-filtered inventory was ascertained using the full cohort.",
                        "The original test set has already been inspected; this is sensitivity analysis, not independent validation.",
                        "Identical candidate counts do not guarantee identical nonconstant counts, allele-frequency distributions or LD.",
                        "This stage does not control LD, repeat participant splits, or assess ranking stability.",
                        "Across-panel spread describes sampling variation, not a confidence interval. Paired family-bootstrap uncertainty is a subsequent analysis of saved predictions."]}
    output.mkdir(parents=True, exist_ok=True)
    policy_path = output / "protocol.json"
    if policy_path.exists():
        require(json.loads(policy_path.read_text()) == protocol, "Existing protocol differs; use a new output folder")
    else:
        put_json(policy_path, protocol)
    gene_columns = [i for i, r in enumerate(extended) if r["variant_ID"] in gene_by_id]
    panels = [("gene_fixed", "gene", 0, gene_columns)]
    for draw in range(1, 31):
        for code, kind in [(1, "extended"), (2, "flank_only")]:
            rng = random.Random(20261203 + draw * 10 + code)
            columns = []
            for locus, quota in QUOTAS.items():
                eligible = [i for i, r in enumerate(extended) if r["gene_region"] == locus
                            and (kind == "extended" or r["within_gene_boundaries"] == "0")]
                columns.extend(rng.sample(eligible, quota))
            panels.append((f"{kind}_{draw:03d}", kind, draw, sorted(columns)))
    for panel_id, kind, draw, columns in panels:
        require(len(columns) == len(set(columns)) == 877, "Panel size/uniqueness")
        require({l: sum(extended[i]["gene_region"] == l for i in columns) for l in QUOTAS} == QUOTAS,
                "Panel locus quotas")
        if kind == "flank_only":
            require(all(extended[i]["variant_ID"] not in gene_by_id for i in columns), "Flank/gene overlap")
    write_tsv(output / "panel_variants.tsv", (
        dict(panel_id=pid, panel_type=kind, draw=draw, extended_column=i,
             variant_ID=extended[i]["variant_ID"], locus=extended[i]["gene_region"])
        for pid, kind, draw, cols in panels for i in cols))
    print("PASS: source hashes, sample identities, family boundaries, coordinates and alleles.", flush=True)
    print("PASS: 61 planned panels; each has 579 BRCA1 + 298 BRCA2 variants.", flush=True)
    print("PREPARATION COMPLETE. No models fitted during preparation.", flush=True)
    return split, extended, gene, panels


def execute(project, output, prepared, pilot):
    for key in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
        os.environ[key] = "4"
    import numpy as np
    from importlib.metadata import version
    from sklearn.pipeline import make_pipeline
    from sklearn.feature_selection import VarianceThreshold
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
    from xgboost import XGBClassifier
    from threadpoolctl import threadpool_limits
    split, features, gene, panels = prepared
    lookup = {r["IID"]: r for r in split}
    ids, matrix = [], []
    raw = project / "analysis/ML/genotypes/combined_flank1Mb_ALT.raw"
    with raw.open() as handle:
        next(handle)
        for line in handle:
            values = line.split()
            require(len(values) == len(features) + 6, "Malformed dosage row")
            x = np.asarray(values[6:], dtype=np.float32)
            require(np.isfinite(x).all() and np.isin(x, [0, 1, 2]).all(), "Invalid/missing ALT dosage")
            ids.append(values[1])
            matrix.append(x)
    X = np.stack(matrix)
    del matrix
    train = np.array([lookup[i]["PARTITION"] == "train" for i in ids])
    y = np.array([CLASSES.index(lookup[i]["SUPERPOP"]) for i in ids])
    test = ~train
    # Independently compare every gene-boundary dosage with its original export.
    ext_index = {r["variant_ID"]: j for j, r in enumerate(features)}
    gene_cols = [ext_index[r["variant_ID"]] for r in gene]
    sample_index = {iid: i for i, iid in enumerate(ids)}
    with (project / "analysis/ML/genotypes/combined_gene_ALT.raw").open() as handle:
        next(handle)
        for line in handle:
            values = line.split()
            require(np.array_equal(X[sample_index[values[1]], gene_cols], np.asarray(values[6:], dtype=np.float32)),
                    "Gene/extended dosages disagree")
    directory = output / ("pilot" if pilot else "full_run")
    directory.mkdir(exist_ok=True)
    environment = {"python": sys.version, "executable": sys.executable,
                   "packages": {n: version(n) for n in ["numpy", "scikit-learn", "xgboost", "threadpoolctl"]}}
    if (directory / "environment.json").exists():
        require(json.loads((directory / "environment.json").read_text()) == environment, "Environment changed")
    put_json(directory / "environment.json", environment)
    baselines = {r["model"]: r for r in rows(project / "analysis/ML/heldout/heldout_model_metrics.tsv")
                 if r["dataset"] == "combined_gene"}
    if not pilot:
        require((output / "pilot/PILOT_PASSED.json").exists(), "Run and verify the pilot first")
    metrics = []
    for pid, kind, draw, cols in (panels[:1] if pilot else panels):
        data = X[:, cols]
        af = data[train].mean(axis=0) / 2
        maf = np.minimum(af, 1-af)
        for family in ["logistic", "xgboost"]:
            target = directory / f"{pid}_{family}.json"
            predictions_path = directory / f"{pid}_{family}_predictions.tsv"
            if target.exists():
                require(predictions_path.exists(), "Incomplete checkpoint")
                cached = json.loads(target.read_text())
                require(cached["predictions_sha256"] == sha(predictions_path), "Prediction checkpoint changed")
                metrics.append(cached)
                print("RESUME:", pid, family, flush=True)
                continue
            if family == "logistic":
                model = make_pipeline(VarianceThreshold(), StandardScaler(), LogisticRegression(
                    C=0.1, solver="lbfgs", max_iter=3000, tol=1e-4))
            else:
                model = make_pipeline(VarianceThreshold(), XGBClassifier(
                    max_depth=3, n_estimators=250, learning_rate=0.05, subsample=1.0,
                    colsample_bytree=1.0, reg_lambda=1.0, objective="multi:softprob", num_class=5,
                    eval_metric="mlogloss", tree_method="hist", device="cpu", n_jobs=4,
                    random_state=20261009))
            start = time.monotonic()
            print("FITTING:", pid, family, flush=True)
            with warnings.catch_warnings(), threadpool_limits(limits=4):
                warnings.simplefilter("error", ConvergenceWarning)
                model.fit(data[train], y[train])
                probabilities = model.predict_proba(data[test])
            require(np.array_equal(model.classes_, np.arange(5)), "Class ordering")
            require(probabilities.shape == (501, 5) and np.isfinite(probabilities).all()
                    and np.allclose(probabilities.sum(axis=1), 1, atol=1e-5), "Invalid probabilities")
            pred = probabilities.argmax(axis=1)
            score = dict(panel_id=pid, panel_type=kind, draw=draw, model=family,
                         candidate_features=877, retained_features=int(model[0].get_support().sum()),
                         training_MAF_mean=float(maf.mean()), training_MAF_median=float(np.median(maf)),
                         training_MAF_min=float(maf.min()), training_MAF_max=float(maf.max()),
                         accuracy=float(accuracy_score(y[test], pred)),
                         balanced_accuracy=float(balanced_accuracy_score(y[test], pred)),
                         macro_F1=float(f1_score(y[test], pred, average="macro", zero_division=0)),
                         elapsed_seconds=round(time.monotonic()-start, 2))
            if kind == "gene":
                for metric in ["accuracy", "macro_F1"]:
                    require(abs(score[metric] - float(baselines[family][metric])) < 1e-10,
                            f"Original gene baseline did not reproduce: {family} {metric}")
            test_ids = [iid for iid, keep in zip(ids, test) if keep]
            write_tsv(predictions_path, (
                dict(IID=iid, FAMILY_GROUP=lookup[iid]["FAMILY_GROUP"],
                     true_label=CLASSES[int(y[test][j])], predicted_label=CLASSES[int(pred[j])],
                     **{"prob_"+c: float(probabilities[j, k]) for k, c in enumerate(CLASSES)})
                for j, iid in enumerate(test_ids)))
            score["predictions_sha256"] = sha(predictions_path)
            put_json(target, score)
            metrics.append(score)
            write_tsv(directory / "metrics.tsv", metrics)
            print(f"PASS: {pid} {family}; accuracy={score['accuracy']:.6f}; macro F1={score['macro_F1']:.6f}", flush=True)
    write_tsv(directory / "metrics.tsv", metrics)
    if pilot:
        put_json(directory / "PILOT_PASSED.json", {"gene_models_reproduced": True,
                 "protocol_sha256": sha(output / "protocol.json"), "models": 2})
        print("PILOT PASSED: both original combined gene-boundary results reproduced.", flush=True)
    else:
        write_tsv(directory / "paired_point_differences.tsv", (
            dict(panel_id=r["panel_id"], model=r["model"], draw=r["draw"],
                 accuracy_minus_gene=r["accuracy"]-float(baselines[r["model"]]["accuracy"]),
                 macro_F1_minus_gene=r["macro_F1"]-float(baselines[r["model"]]["macro_F1"]))
            for r in metrics if r["panel_type"] != "gene"))
        print("POINT-ESTIMATE RUN COMPLETE. Paired uncertainty, LD controls and ranking analysis remain outstanding.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--stage", choices=["prepare", "pilot", "run"], default="prepare")
    args = parser.parse_args()
    project, output = args.project.resolve(), args.out.resolve()
    require(project != output and project not in output.parents,
            "Choose an output folder outside the original project to preserve original results")
    prepared = prepare(project, output)
    if args.stage != "prepare":
        execute(project, output, prepared, pilot=args.stage == "pilot")


if __name__ == "__main__":
    main()
