"""Assign priority tiers to peptide-HLA pairs and summarise them by peptide."""

import argparse
import re
from pathlib import Path

import pandas as pd

from mimicneoai.config import template_path


THRESHOLDS = Path(__file__).resolve().parents[1] / "config" / "epitope_tiering.tsv"
ORDER = ["High", "Moderate", "Weak", "Subthreshold"]
SOURCES = ("microbial", "cryptic", "mutation-derived")
CLASSES = ("HLA-I", "HLA-II")
PEPTIDE = ["hla_class", "peptide"]


def load_thresholds(path=THRESHOLDS):
    table = pd.read_csv(path, sep="\t").set_index(["source", "hla_class", "tier"])
    expected = pd.MultiIndex.from_product([SOURCES, CLASSES, ORDER[:3]])
    if not table.index.is_unique or not table.index.sort_values().equals(expected.sort_values()):
        raise ValueError("Expected one row per source, HLA class and priority tier")
    common = ["immunogenicity_score_gt", "best_ic50_nm_lt", "median_ic50_nm_lt",
              "best_percentile_lt", "median_percentile_lt"]
    specific = {
        "microbial": ["microbial_abundance_gt"],
        "cryptic": ["tumor_tpm_ge", "matched_control_tpm_le", "tumor_control_log2fc_ge"],
        "mutation-derived": ["best_mt_wt_fold_change_gt", "median_mt_wt_fold_change_gt", "gene_expression_gt"],
    }
    for source in SOURCES:
        if table.xs(source)[common + specific[source]].isna().any().any():
            raise ValueError(f"Incomplete tier thresholds for {source}")
    return table.to_dict("index")


def rank_microbial(df, cutoff):
    if "PathSeq Abundance" in df:
        return df["PathSeq Abundance"] > cutoff["microbial_abundance_gt"]
    return df["Fragment Support per Million"] > cutoff["microbial_abundance_gt"]


def rank_cryptic(df, cutoff):
    return (
        (df["TPM_tumor"] >= cutoff["tumor_tpm_ge"])
        & (df["TPM_ctrl"] <= cutoff["matched_control_tpm_le"])
        & (df["log2FC"] >= cutoff["tumor_control_log2fc_ge"])
    )


def rank_mutation(df, cutoff):
    return (
        (df["Corresponding Fold Change"] > cutoff["best_mt_wt_fold_change_gt"])
        & (df["Median Fold Change"] > cutoff["median_mt_wt_fold_change_gt"])
        & (df["Gene Expression"] > cutoff["gene_expression_gt"])
    )


def binding_columns(source):
    prefix = "MT " if source == "mutation-derived" else ""
    return [f"{stat} {prefix}{metric}" for metric in ("IC50 Score", "Percentile")
            for stat in ("Best", "Median")]


def assign_tiers(df, source, thresholds):
    """Use the highest tier passing both binding estimates and source-specific criteria."""
    check_source = {"microbial": rank_microbial, "cryptic": rank_cryptic,
                    "mutation-derived": rank_mutation}[source]
    best, median, best_rank, median_rank = binding_columns(source)
    df = df.copy()
    df["Tier"] = "Subthreshold"
    for hla_class, rows in df.groupby("hla_class", sort=False):
        for tier in ("Weak", "Moderate", "High"):
            cutoff = thresholds[source, hla_class, tier]
            passed = (
                (rows["Immunogenicity Score"] > cutoff["immunogenicity_score_gt"])
                & (rows[best] < cutoff["best_ic50_nm_lt"])
                & (rows[median] < cutoff["median_ic50_nm_lt"])
                & (rows[best_rank] < cutoff["best_percentile_lt"])
                & (rows[median_rank] < cutoff["median_percentile_lt"])
                & check_source(rows, cutoff)
            )
            if "immunogenicity_status" in rows:
                passed &= rows["immunogenicity_status"].eq("ok")
            df.loc[rows.index[passed], "Tier"] = tier

    df["Tier"] = pd.Categorical(df["Tier"], categories=ORDER, ordered=True)
    return df


def read_table(path, columns):
    return pd.read_csv(path, sep="\t", usecols=columns, dtype=str, keep_default_na=False)


def hla_class(values):
    classes = values.str.upper().str.replace("_", "-").replace(
        {"MHC-I": "HLA-I", "MHC-II": "HLA-II"}
    )
    if not classes.isin(CLASSES).all():
        raise ValueError("Unrecognised MHC class")
    return classes


def pathseq_abundance(pathseq, ranked):
    scores = read_table(pathseq, ["tax_id", "score_normalized"])
    scores["tax_id"] = scores["tax_id"].str.strip()
    scores["score_normalized"] = pd.to_numeric(scores["score_normalized"])
    scores = scores.drop_duplicates().set_index("tax_id")["score_normalized"]
    if not scores.index.is_unique:
        raise ValueError("Conflicting PathSeq scores for the same taxon")

    # Average distinct taxa within each protein match before comparing matches.
    def mean_score(taxa):
        ids = dict.fromkeys(t.strip() for t in re.split(r"[,;|]", taxa) if t.strip())
        return scores.reindex(list(ids)).mean()

    groups = read_table(ranked, ["source_group_id", "ctaxa_ids"])
    return groups.set_index("source_group_id")["ctaxa_ids"].map(mean_score)


def get_microbial_abundance(pathseq, ranked, selection, fragment_support=False):
    if fragment_support:
        if pathseq is not None:
            raise ValueError("Choose either PathSeq scores or fragment support")
        column = "Fragment Support per Million"
        groups = read_table(ranked, ["source_group_id", "tumor_abundance_per_million"])
        groups["tumor_abundance_per_million"] = pd.to_numeric(groups["tumor_abundance_per_million"])
        abundance = groups.groupby("source_group_id")["tumor_abundance_per_million"].max()
    else:
        column = "PathSeq Abundance"
        abundance = pathseq_abundance(pathseq, ranked)
    peptides = read_table(selection, ["mhc_class", "peptide", "selection_status", "source_group_id"])
    peptides = peptides.loc[peptides["selection_status"] == "selected_for_binding"].copy()
    peptides["hla_class"] = hla_class(peptides["mhc_class"])
    peptides[column] = peptides["source_group_id"].map(abundance)
    return peptides.groupby(PEPTIDE, sort=False, as_index=False)[column].max()


def get_cryptic_expression(sidecar, thresholds):
    fields = ["TPM_tumor", "TPM_ctrl", "log2FC"]
    df = read_table(sidecar, ["peptide_record_id", "mhc_class", "peptide"] + fields)
    df["hla_class"] = hla_class(df["mhc_class"])
    for col in fields:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # All three expression cutoffs must be met by the same parent transcript.
    df["expression_rank"] = 0
    for cls, rows in df.groupby("hla_class", sort=False):
        for rank, tier in enumerate(("Weak", "Moderate", "High"), start=1):
            passed = rank_cryptic(rows, thresholds["cryptic", cls, tier])
            df.loc[rows.index[passed], "expression_rank"] = rank

    df = df.sort_values(["expression_rank", "TPM_tumor", "log2FC", "TPM_ctrl"],
                        ascending=[False, False, False, True])
    df = df.drop_duplicates(["peptide_record_id"] + PEPTIDE)
    return df.rename(columns={"peptide_record_id": "upstream_record_id"}).drop(
        columns=["mhc_class", "expression_rank"]
    )


def get_gene_expression(expression):
    genes = read_table(expression, ["gene_id", "TPM"])
    genes["gene_id"] = genes["gene_id"].str.split(".").str[0]
    genes["TPM"] = pd.to_numeric(genes["TPM"], errors="coerce")
    return genes.drop_duplicates("gene_id").set_index("gene_id")["TPM"]


def read_predictions(binding, annotated, source, classical_hla_i_only=False):
    """Match the scoring output to its original rows in the merged binding table."""
    cols = ["sample", "antigen_class", "source_row_index", "upstream_record_id",
            "peptide", "hla", "mhc_class", "immunogenicity_score", "immunogenicity_status"]
    if source == "mutation-derived":
        cols.append("peptide_role")
    df = read_table(annotated, cols)
    if df["sample"].nunique() > 1 or not df["antigen_class"].str.replace("_", "-").eq(source).all():
        raise ValueError("Expected predictions from one sample and the specified antigen source")
    if source == "mutation-derived":
        df = df.loc[df["peptide_role"] == "MT"].copy()
    df["hla_class"] = hla_class(df["mhc_class"])
    if classical_hla_i_only:
        df = df.loc[(df["hla_class"] == "HLA-II") | df["hla"].str.match(r"HLA-[ABC]\*")].copy()

    peptide = "MT Epitope Seq" if source == "mutation-derived" else "Epitope Seq"
    metrics = binding_columns(source)
    cols = [peptide, "HLA Allele"]
    if source == "mutation-derived":
        metrics += ["Corresponding Fold Change", "Median Fold Change"]
        cols += ["Ensembl Gene ID", "Variant Type", "WT Epitope Seq"]
    # Older binding tables do not include the optional WT control field.
    fields = set(cols + metrics)
    results = read_table(binding, lambda col: col in fields or col == "WT Control Status")
    missing = fields.difference(results.columns)
    if missing:
        raise ValueError(f"Missing binding columns: {sorted(missing)}")
    idx = pd.to_numeric(df["source_row_index"], errors="raise")
    if not (idx.between(0, len(results) - 1) & (idx % 1 == 0)).all():
        raise ValueError("Invalid source_row_index in immunogenicity table")
    results = results.iloc[idx.astype(int)].reset_index(drop=True)
    df = df.reset_index(drop=True)
    if not (df["peptide"].eq(results[peptide]) & df["hla"].eq(results["HLA Allele"])).all():
        raise ValueError("Peptide or HLA mismatch between binding and immunogenicity tables")
    df["Immunogenicity Score"] = pd.to_numeric(df.pop("immunogenicity_score"), errors="coerce")
    for col in metrics:
        results[col] = pd.to_numeric(results[col], errors="coerce")

    if source == "mutation-derived":
        # A frameshift context peptide is not a matched wild-type control.
        matched = ~results["WT Epitope Seq"].isin(["", "NA", "."]) & results["Variant Type"].ne("FS")
        if "WT Control Status" in results:
            status = results["WT Control Status"]
            matched &= status.isin(["", "matched_WT"])
        results.loc[~matched, ["Corresponding Fold Change", "Median Fold Change"]] = float("nan")
    return df.join(results.drop(columns=[peptide, "HLA Allele"]))


def summarize_peptides(candidates, pairs):
    """Include the full candidate set, even peptides that did not pass Stage 1."""
    candidates = candidates[PEPTIDE].drop_duplicates()
    best = pairs.groupby(PEPTIDE, sort=False)["Tier"].min()
    supported = pairs.loc[pairs["Tier"] != "Subthreshold"]
    alleles = supported.groupby(PEPTIDE, sort=False)["hla"].agg(
        lambda group: ";".join(sorted(set(group)))
    )
    summary = candidates.join(best, on=PEPTIDE)
    summary = summary.join(alleles.rename("supporting_hla_alleles"), on=PEPTIDE)
    summary["Tier"] = summary["Tier"].fillna("Subthreshold")
    summary["supporting_hla_alleles"] = summary["supporting_hla_alleles"].fillna("")
    return summary


def tier_sample(source, binding, annotated, thresholds, *, pathseq=None, ranked=None,
                selection=None, sidecar=None, expression=None, candidate_peptides=None,
                classical_hla_i_only=False, fragment_support=False):
    df = read_predictions(binding, annotated, source, classical_hla_i_only)
    if source == "microbial":
        candidates = get_microbial_abundance(pathseq, ranked, selection, fragment_support)
        keys = PEPTIDE
    elif source == "cryptic":
        candidates = get_cryptic_expression(sidecar, thresholds)
        keys = ["upstream_record_id"] + PEPTIDE
    else:
        genes = get_gene_expression(expression)
        df["Gene Expression"] = df["Ensembl Gene ID"].str.split(".").str[0].map(genes)
        candidates = read_table(candidate_peptides, ["source_types", "mhc_class", "peptide"])
        candidates = candidates.loc[candidates["source_types"].str.contains(r"(?:^|,)MT(?:,|$)")].copy()
        candidates["hla_class"] = hla_class(candidates["mhc_class"])
        candidates = candidates[PEPTIDE].drop_duplicates()
        keys = PEPTIDE

    df = df.merge(candidates, on=keys, how="left", validate="many_to_one", indicator=True)
    if df.pop("_merge").ne("both").any():
        raise ValueError("Prediction rows do not match the candidate records")
    df = assign_tiers(df, source, thresholds)
    # Keep one record per peptide-HLA pair, then summarise across HLA alleles.
    df = df.sort_values(["Tier", "Immunogenicity Score", binding_columns(source)[0]],
                        ascending=[True, False, True])
    pairs = df.drop_duplicates(PEPTIDE + ["hla"])
    return pairs, summarize_peptides(candidates, pairs)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mimicneoai tiering", description=__doc__)
    parser.add_argument("-s", "--sample", required=True, help="Sample ID for output files")
    parser.add_argument("--antigen-class", required=True, choices=SOURCES)
    parser.add_argument("--binding", required=True, help="Merged all_epitopes TSV")
    parser.add_argument("--annotated", required=True, help="Immunogenicity annotated TSV")
    parser.add_argument("-o", "--outdir", required=True, type=Path)
    parser.add_argument("--thresholds", type=template_path, default=THRESHOLDS)
    parser.add_argument("--classical-hla-i-only", action="store_true",
                        help="Restrict HLA-I predictions to HLA-A, -B and -C")
    evidence = parser.add_mutually_exclusive_group()
    evidence.add_argument("--pathseq", help="PathSeq taxon scores for microbial candidates")
    evidence.add_argument("--fragment-support", action="store_true",
                          help="Use tumour fragment support per million instead of PathSeq scores")
    parser.add_argument("--ranked", help="Ranked microbial source table")
    parser.add_argument("--selection", help="Microbial peptide selection evidence")
    parser.add_argument("--sidecar", help="Final cryptic peptide-parent table")
    parser.add_argument("--expression", help="Tumour RSEM genes.results")
    parser.add_argument("--candidate-peptides", help="Mutation prediction_peptides.tsv")
    args = parser.parse_args(argv)
    if not args.sample or Path(args.sample).name != args.sample:
        parser.error("Expected a sample ID, not a path")
    required = {
        "microbial": ["ranked", "selection"],
        "cryptic": ["sidecar"],
        "mutation-derived": ["expression", "candidate_peptides"],
    }
    inputs = {}
    if args.antigen_class == "microbial":
        if not (args.pathseq or args.fragment_support):
            parser.error("Provide --pathseq or --fragment-support for microbial candidates")
        inputs.update(pathseq=args.pathseq, fragment_support=args.fragment_support)
    elif args.pathseq or args.fragment_support:
        parser.error("--pathseq and --fragment-support apply only to microbial candidates")
    for arg in required[args.antigen_class]:
        if not getattr(args, arg):
            parser.error(f"--{arg.replace('_', '-')} is required for {args.antigen_class}")
        inputs[arg] = getattr(args, arg)

    pairs, peptides = tier_sample(args.antigen_class, args.binding, args.annotated,
                                  load_thresholds(args.thresholds),
                                  classical_hla_i_only=args.classical_hla_i_only, **inputs)
    args.outdir.mkdir(parents=True, exist_ok=True)
    prefix = f"{args.sample}.{args.antigen_class}"
    pairs.to_csv(args.outdir / f"{prefix}.peptide_hla.tsv", sep="\t", index=False)
    peptides.to_csv(args.outdir / f"{prefix}.peptides.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
