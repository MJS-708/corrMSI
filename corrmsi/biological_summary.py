"""Explicit animal/donor-level summaries, replacing pixel/ROI treatment tests.

Example (paths may be absolute):
python biological_summary.py --pixels pixels_with_annotation_combined.csv \
  --features desi_features.csv --metadata sample_metadata.csv --design unpaired \
  --reference Ctrl --treatment Treated --adjust-sex --out-dir results

No automatic condition/animal inference from sample names. Tissue mask must have
already been applied by the pipeline. Equal section means are averaged within each
bio_id x condition x compartment before log2 transformation. Optional annotation
map CSV: annotation,compartment. Without one, only whole-tissue contrasts are made.
"""
from __future__ import annotations
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import t as student_t


def bh(values):
    p = np.asarray(values, float)
    result = np.full(len(p), np.nan)
    ii = np.flatnonzero(np.isfinite(p))
    order = ii[np.argsort(p[ii])]
    if len(order):
        raw = p[order] * len(order) / np.arange(1, len(order)+1)
        result[order] = np.minimum(1, np.minimum.accumulate(raw[::-1])[::-1])
    return result


def validate_metadata(meta, samples, design):
    needed = {"sample", "bio_id", "condition", "sex"}
    if not needed.issubset(meta) or meta[sorted(needed)].isna().any().any():
        raise ValueError("Metadata needs non-missing sample,bio_id,condition,sex")
    if meta[sorted(needed)].astype(str).apply(lambda x: x.str.strip().eq("")).any().any():
        raise ValueError("Metadata identifiers cannot be empty")
    if meta["sample"].duplicated().any() or not set(samples).issubset(set(meta["sample"])):
        raise ValueError("Each input sample must have exactly one metadata row")
    meta = meta.loc[meta["sample"].isin(samples)].copy()
    if (meta.groupby("bio_id")["sex"].nunique() > 1).any():
        raise ValueError("An animal/donor cannot change sex across sections")
    if design == "unpaired" and (meta.groupby("bio_id")["condition"].nunique() > 1).any():
        raise ValueError("Unpaired design requires independent bio_ids across conditions")
    if design not in {"paired", "unpaired"}:
        raise ValueError("design must be paired or unpaired")
    return meta


def aggregate_biological(pixels, features, meta, design, annotation_map=None):
    meta = validate_metadata(meta, pixels["sample"].unique(), design)
    if not set(features).issubset(pixels):
        raise ValueError("Requested features are absent from the pixel table")
    g = pixels[["sample", *features]].copy()
    g["compartment"] = "tissue"
    if annotation_map is not None:
        if not {"annotation", "compartment"}.issubset(annotation_map) or annotation_map["annotation"].duplicated().any():
            raise ValueError("Annotation map needs unique annotation and compartment columns")
        if annotation_map["compartment"].eq("tissue").any():
            raise ValueError("'tissue' is reserved for the whole-tissue summary")
        labels = pixels["annotation"].fillna("").astype(str)
        mapper = annotation_map.set_index("annotation")["compartment"]
        mapped = labels.map(mapper)
        if mapped.isna().any():
            raise ValueError("Map every annotation, including blank/outside; do not assume parenchyma")
        by_comp = pixels[["sample", *features]].copy()
        by_comp["compartment"] = mapped
        g = pd.concat([g, by_comp], ignore_index=True)
    section = g.groupby(["sample", "compartment"], as_index=False)[features].mean()
    section = section.merge(meta, on="sample", validate="many_to_one")
    biological = section.groupby(["bio_id", "condition", "sex", "compartment"], as_index=False)[features].mean()
    nsec = section.groupby(["bio_id", "condition", "sex", "compartment"]).size().rename("n_sections")
    biological = biological.merge(nsec, on=["bio_id", "condition", "sex", "compartment"], validate="one_to_one")
    return section, biological


def contrast(d, reference, treatment, design, adjust_sex=False):
    d = d.loc[d["condition"].isin([reference, treatment]) & np.isfinite(d["log_signal"])].copy()
    n_ref = d.loc[d.condition == reference, "bio_id"].nunique()
    n_trt = d.loc[d.condition == treatment, "bio_id"].nunique()
    answer = dict(n_reference=n_ref, n_treatment=n_trt, n_pairs=0,
                  log2_effect=np.nan, se=np.nan, df=np.nan, p=np.nan,
                  ci_low_log2=np.nan, ci_high_log2=np.nan, method="not_estimable")
    if design == "paired":
        wide = d.pivot(index="bio_id", columns="condition", values="log_signal")
        if not {reference, treatment}.issubset(wide):
            return answer
        delta = (wide[treatment] - wide[reference]).dropna()
        n = len(delta); answer["n_pairs"] = n
        if n:
            answer["log2_effect"] = float(delta.mean())
        if n < 2:
            return answer
        effect = delta.mean(); se = delta.std(ddof=1)/np.sqrt(n); df = n-1
        method = "paired donor mean difference; t interval"
    else:
        if n_ref < 2 or n_trt < 2:
            if n_ref and n_trt:
                answer["log2_effect"] = float(d.loc[d.condition == treatment, "log_signal"].mean() - d.loc[d.condition == reference, "log_signal"].mean())
            return answer
        x = [np.ones(len(d)), (d["condition"] == treatment).to_numpy(float)]
        if adjust_sex:
            if d["sex"].astype(str).str.lower().isin(["unknown", "na", ""]).any():
                raise ValueError("Sex adjustment requires verified sex values")
            dummy = pd.get_dummies(d["sex"].astype(str), drop_first=True, dtype=float)
            x.extend([dummy[c].to_numpy() for c in dummy])
        X = np.column_stack(x); y = d["log_signal"].to_numpy(float)
        rank = np.linalg.matrix_rank(X); df = len(y)-rank
        if rank != X.shape[1] or df < 1:
            return answer
        bread = np.linalg.inv(X.T @ X); beta = bread @ X.T @ y
        residual = y-X@beta; leverage = np.sum((X @ bread)*X, axis=1)
        if (leverage >= 1-1e-10).any():
            return answer
        # HC3 robust covariance; residual df is biological n minus model rank.
        z = X * (residual / (1-leverage))[:, None]
        V = bread @ z.T @ z @ bread
        effect = beta[1]; se = np.sqrt(max(0, V[1,1]))
        method = "animal-level OLS + sex; HC3 t interval" if adjust_sex else "animal-level OLS; HC3 t interval"
    answer.update(log2_effect=float(effect), se=float(se), df=int(df), method=method)
    if se > 0 and np.isfinite(se):
        answer.update(p=float(2*student_t.sf(abs(effect/se), df)),
                      ci_low_log2=float(effect-student_t.ppf(.975, df)*se),
                      ci_high_log2=float(effect+student_t.ppf(.975, df)*se))
    return answer


def biological_contrasts(bio, features, reference, treatment, design, adjust_sex=False, offset=0., reference_compartment=None):
    if reference == treatment or not {reference, treatment}.issubset(set(bio["condition"])):
        raise ValueError("Reference and treatment must be different observed conditions")
    if offset < 0 or not np.isfinite(offset):
        raise ValueError("offset must be finite and non-negative, fixed before testing")
    rows=[]
    for feature in features:
        for compartment, g in bio.groupby("compartment"):
            d = g[["bio_id", "condition", "sex"]].copy()
            raw = g[feature].to_numpy(float) + offset
            with np.errstate(divide="ignore", invalid="ignore"):
                d["log_signal"] = np.where(raw > 0, np.log2(raw), np.nan)
            rows.append(dict(feature=feature, compartment=compartment, contrast="treatment",
                             **contrast(d, reference, treatment, design, adjust_sex)))
            if reference_compartment and compartment not in {reference_compartment, "tissue"}:
                r = bio.loc[bio.compartment == reference_compartment, ["bio_id", "condition", feature]]
                if r.empty:
                    raise ValueError("Reference compartment not present; do not infer parenchyma")
                r = r.rename(columns={feature:"ref_signal"})
                d = d.merge(r, on=["bio_id", "condition"], validate="one_to_one")
                with np.errstate(divide="ignore", invalid="ignore"):
                    d["log_signal"] -= np.where(d.ref_signal+offset > 0, np.log2(d.ref_signal+offset), np.nan)
                rows.append(dict(feature=feature, compartment=compartment, contrast="treatment_x_compartment",
                                 **contrast(d, reference, treatment, design, adjust_sex)))
    result=pd.DataFrame(rows)
    result["q"] = bh(result.p)
    result["fold"] = 2.**result.log2_effect
    result["design"] = design
    result["reference"] = reference; result["treatment"] = treatment
    result["offset"] = offset
    result["fdr_family"] = "all requested features x compartments x contrasts in this run"
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["pixels", "features", "metadata", "out-dir", "reference", "treatment"]:
        p.add_argument("--"+key, required=True)
    p.add_argument("--design", required=True, choices=["paired","unpaired"])
    p.add_argument("--adjust-sex", action="store_true")
    p.add_argument("--annotation-map")
    p.add_argument("--reference-compartment")
    p.add_argument("--offset", type=float, default=0.)
    p.add_argument("--exploratory-unmasked", action="store_true",
                   help="Allow an unmasked legacy input, but suppress all inferential p-values and intervals")
    p.add_argument("--show-p-values", action="store_true",
                   help="Keep p-values and intervals whether or not the run has a tissue mask "
                        "(stats-report YAML p_values: true)")
    args=p.parse_args()
    manifest_path=Path(args.pixels).parent/'run_manifest.json'
    manifest=json.loads(manifest_path.read_text(encoding='utf-8')) if manifest_path.exists() else {}
    masked=bool(manifest.get('mask',{}).get('applied',False))
    if args.show_p_values and args.exploratory_unmasked:
        raise ValueError("--show-p-values and --exploratory-unmasked contradict each other")
    if not masked and not args.exploratory_unmasked and not args.show_p_values:
        raise ValueError("A tissue-masked pipeline manifest, --show-p-values or --exploratory-unmasked is required.")
    pixels=pd.read_csv(args.pixels); features=pd.read_csv(args.features)["feature"].tolist()
    meta=pd.read_csv(args.metadata, dtype=str)
    annotation_map=pd.read_csv(args.annotation_map,keep_default_na=False) if args.annotation_map else None
    section,bio=aggregate_biological(pixels,features,meta,args.design,annotation_map)
    contrasts=biological_contrasts(bio,features,args.reference,args.treatment,args.design,args.adjust_sex,args.offset,args.reference_compartment)
    if args.exploratory_unmasked:
        contrasts[['p','q','se','df','ci_low_log2','ci_high_log2']]=np.nan
        contrasts['method']='descriptive unmasked exploration; inference suppressed'
    out=Path(args.out_dir);out.mkdir(parents=True,exist_ok=True)
    section.to_csv(out/"section_summary.csv",index=False)
    bio.to_csv(out/"biological_summary.csv",index=False)
    contrasts.to_csv(out/"biological_contrasts.csv",index=False)
    sources={str(Path(v).resolve()):hashlib.sha256(Path(v).read_bytes()).hexdigest()
             for v in [args.pixels,args.features,args.metadata]+([args.annotation_map] if args.annotation_map else [])}
    (out/"biological_analysis_manifest.json").write_text(json.dumps({"arguments":vars(args),"input_sha256":sources,
        "aggregation":"equal section means per bio_id x condition x compartment, then log2",
        "inference_unit":"independent animal/donor; paired conditions share bio_id",
        "limitations":"Small n intervals rely on model assumptions; randomisation tests on maps do not validate cellular source or diffusion."},indent=2),encoding="utf-8")
    print(f"Wrote {len(bio)} biological summaries and {len(contrasts)} contrasts to {out}")


if __name__=="__main__":
    main()
