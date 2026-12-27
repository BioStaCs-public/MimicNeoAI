import unittest
from io import StringIO

import pandas as pd

from mimicneoai.functions import epitope_tiering as et


def table(text):
    return StringIO(text.replace(" ", "\t"))


class TestTiering(unittest.TestCase):
    def setUp(self):
        self.thresholds = et.load_thresholds()

    def test_strict_cutoffs(self):
        df = pd.DataFrame({
            "hla_class": ["HLA-I"] * 5 + ["HLA-II"] * 2,
            "Immunogenicity Score": [0.81, 0.8, 0.6, 0.5, 0.9, 0.9, 0.91],
            "Best IC50 Score": 10, "Median IC50 Score": [15, 15, 15, 15, 50, 15, 15],
            "Best Percentile": 0.01, "Median Percentile": 0.04, "PathSeq Abundance": 6,
        })
        result = et.assign_tiers(df, "microbial", self.thresholds)
        self.assertEqual(list(result.Tier),
                         ["High", "Moderate", "Weak", "Subthreshold", "Moderate", "Moderate", "High"])

    def test_pathseq_taxa_and_multiple_sources(self):
        scores = table("tax_id score_normalized\n1 2\n2 8\n3 4\n")
        groups = table("source_group_id ctaxa_ids\nA 1,1,2,9\nB 3\nC 9\n")
        selected = table("mhc_class peptide selection_status source_group_id\n"
                         "MHC-I PEP1 selected_for_binding A\n"
                         "MHC-I PEP1 selected_for_binding B\n"
                         "MHC-I PEP2 selected_for_binding C\n")
        result = et.get_microbial_abundance(scores, groups, selected)
        self.assertEqual(result.loc[0, "PathSeq Abundance"], 5)
        self.assertTrue(pd.isna(result.loc[1, "PathSeq Abundance"]))

    def test_cryptic_expression_must_come_from_one_transcript(self):
        parents = table("peptide_record_id mhc_class peptide TPM_tumor TPM_ctrl log2FC\n"
                        "a HLA-I PEP1 5 1 4\n"
                        "a HLA-I PEP1 2 0.5 2\n"
                        "b HLA-I PEP2 5 0.5 4\n")
        df = et.get_cryptic_expression(parents, self.thresholds)
        high = et.rank_cryptic(df, self.thresholds["cryptic", "HLA-I", "High"])
        self.assertEqual(list(df.loc[high, "peptide"]), ["PEP2"])
        self.assertTrue(et.rank_cryptic(df, self.thresholds["cryptic", "HLA-I", "Weak"]).all())

    def test_mutant_wt_and_missing_expression(self):
        binding = StringIO(
            "MT Epitope Seq\tWT Epitope Seq\tHLA Allele\tEnsembl Gene ID\tVariant Type\t"
            "Best MT IC50 Score\tMedian MT IC50 Score\tBest MT Percentile\tMedian MT Percentile\t"
            "Corresponding Fold Change\tMedian Fold Change\n"
            "MUT1\tWT1\tA\tgene1.1\tmissense\t2\t5\t0.1\t0.2\t15\t12\n"
            "MUT2\tWT2\tB\tgene1.1\tFS\t2\t5\t0.1\t0.2\t15\t12\n"
            "MUT3\tWT3\tC\tgene2\tmissense\t2\t5\t0.1\t0.2\t15\t12\n"
        )
        annotated = table("sample antigen_class source_row_index upstream_record_id peptide "
                          "hla mhc_class immunogenicity_score immunogenicity_status peptide_role\n"
                          "s mutation_derived 0 a MUT1 A MHC-I 0.9 ok MT\n"
                          "s mutation_derived 0 a WT1 A MHC-I 0.9 ok WT\n"
                          "s mutation_derived 1 b MUT2 B MHC-I 0.9 ok MT\n"
                          "s mutation_derived 2 c MUT3 C MHC-I 0.9 ok MT\n")
        candidates = table("source_types mhc_class peptide\nMT MHC-I MUT1\nWT MHC-I WT1\n"
                           "MT MHC-I MUT2\nMT MHC-I MUT3\nMT MHC-I MUT4\n")
        expression = table("gene_id TPM\ngene1.2 12\n")
        pairs, summary = et.tier_sample(
            "mutation-derived", binding, annotated, self.thresholds,
            candidate_peptides=candidates, expression=expression
        )
        self.assertEqual(len(pairs), 3)
        self.assertEqual(summary.set_index("peptide").Tier.to_dict(),
                         {"MUT1": "High", "MUT2": "Subthreshold",
                          "MUT3": "Subthreshold", "MUT4": "Subthreshold"})

    def test_peptide_summary(self):
        pairs = pd.DataFrame({
            "peptide": "PEP1", "hla_class": ["HLA-I"] * 3, "hla": ["A", "B", "C"],
            "Tier": pd.Categorical(["Weak", "High", "Subthreshold"], et.ORDER, ordered=True)
        })
        result = et.summarize_peptides(pairs, pairs)
        self.assertEqual(list(result.Tier), ["High"])
        self.assertEqual(list(result.supporting_hla_alleles), ["A;B"])

    def test_fragment_support_and_missing_scores(self):
        ranked = table("source_group_id tumor_abundance_per_million\na 8\nb 5\n")
        selected = table("mhc_class peptide selection_status source_group_id\n"
                         "MHC-I PEP1 selected_for_binding a\n"
                         "MHC-I PEP1 selected_for_binding b\n")
        abundance = et.get_microbial_abundance(None, ranked, selected, fragment_support=True)
        self.assertEqual(list(abundance["Fragment Support per Million"]), [8])
        df = pd.DataFrame({
            "hla_class": "HLA-I", "Immunogenicity Score": [0.9, None, 0.9],
            "immunogenicity_status": ["ok", "missing_hla_pseudoseq", "failed"],
            "Best IC50 Score": 10, "Median IC50 Score": 15,
            "Best Percentile": 0.01, "Median Percentile": 0.04, "Fragment Support per Million": 8,
        })
        result = et.assign_tiers(df, "microbial", self.thresholds)
        self.assertEqual(list(result.Tier), ["High", "Subthreshold", "Subthreshold"])
        self.assertTrue(pd.isna(result.loc[1, "Immunogenicity Score"]))

    def test_refuse_misaligned_binding_input(self):
        binding = StringIO(
            "Epitope Seq\tHLA Allele\tBest IC50 Score\tMedian IC50 Score\t"
            "Best Percentile\tMedian Percentile\nPEP1\tA\t10\t15\t0.1\t0.2\n"
        )
        annotated = table("sample antigen_class source_row_index upstream_record_id peptide "
                          "hla mhc_class immunogenicity_score immunogenicity_status\n"
                          "s microbial 0 a PEP2 A MHC-I 0.9 ok\n")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            et.read_predictions(binding, annotated, "microbial")


if __name__ == "__main__":
    unittest.main()
