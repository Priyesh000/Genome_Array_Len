"""Synthetic regressions for distinct-allele and gene review order."""
import unittest

from tertiary_review import key, rank_genes, rank_variants


def match(pos, gene="TEST:1", category="pathogenic", stars="2", **kwargs):
    row = dict(chrom="chr1", pos=str(pos), ref="A", alt="G", gt="0/1", alt_dosage="1",
               categories=category, review_stars=stars, GENEINFO=gene, input_id="rs1",
               clinvar_variation_id=str(pos), CLNSIG="", CLNREVSTAT="", CLNSIGCONF="",
               CLNDN="", MC="", clinvar_url="", acmg_sf_gene="", acmg_inheritance="",
               acmg_screen_status="")
    return {**row, **kwargs}


def site(record, **kwargs):
    qc = dict(copy_model="diploid", gnomad_status="found", gnomad_filter="PASS",
              gnomad_af="0.00001", gnomad_nhomalt="0", gnomad_af_xy=".", palindromic="False")
    return {**record, **qc, **kwargs}


class ReviewTests(unittest.TestCase):
    def test_evidence_and_ties(self):
        rows = [match(1, category="benign", stars="4"), match(2, category="uncertain"),
                match(3, category="conflicting|risk"), match(4, gene="B:2", stars=""),
                match(5, category="likely_pathogenic", stars="0"), match(11, gene="B:2"),
                match(9, gene="A:1"), match(8, gene="A:1|B:2"), match(6, gene="PANEL:3")]
        qc = [site(r) for r in rows]
        def rank(records):
            return rank_variants(records, qc, {"PANEL"}, {}, {})
        result = rank(rows)
        self.assertEqual(result, rank(reversed(rows)))
        self.assertEqual([r["pos"] for r in result], [6, 9, 11, 8, 5, 4, 3, 2, 1])
        self.assertEqual(result[1]["priority_group"], result[2]["priority_group"])
        self.assertNotEqual(result[0]["priority_group"], result[1]["priority_group"])

    def test_duplicate_and_multigene_alleles(self):
        first = match(12, "A:1|B:2|A:1", "pathogenic|likely_pathogenic")
        second = match(13, "B:2", "benign", "4")
        third = match(14, ".", "other")
        rows = [first, second, third, first, {**first, "clinvar_variation_id": "99"}]
        variants = rank_variants(rows, [site(r) for r in rows[:3]], {"B"}, {}, {})
        self.assertEqual(len(variants), 3)
        self.assertEqual(variants[0]["clinvar_variation_id"], "12|99")
        self.assertIn("multiple_genes", variants[0]["review_flags"])
        genes = rank_genes(variants, {}, {"B"}, {})
        self.assertEqual([g["gene"] for g in genes], ["B", "A"])
        self.assertEqual([g["matched_alleles"] for g in genes], [2, 1])
        self.assertEqual([g["plp_alleles"] for g in genes], [1, 1])
        self.assertEqual(genes[0]["lead_gene_count"], 2)
        self.assertEqual(genes[0]["plp_snv_called"], "")
        self.assertEqual([g["gene"] for g in rank_genes(variants, {}, set(), {})], ["A", "B"])

    def test_mixed_assertions_are_not_promoted(self):
        a = match(10)
        b = match(10, category="benign", stars="4")
        result = rank_variants([a, b], [site(a)], set(), {}, {})[0]
        self.assertEqual(result["tier"], "conflicting")
        self.assertEqual(result["review_stars"], "")

    def test_frequency_and_copy_model_never_raise_priority(self):
        rows = [match(i, gt="1/1", alt_dosage="2") for i in range(1, 6)]
        sites = [site(rows[0]), site(rows[1], copy_model="hemizygous"),
                 site(rows[2], gnomad_filter="FILTERED"), site(rows[3], gnomad_status="absent"),
                 site(rows[4], gnomad_af=".")]
        result = rank_variants(rows, sites, set(), {"chr1": [(2, 3)]}, {key(rows[0]): {"TEST:cis_excluded"}})
        self.assertEqual({r["priority_group"] for r in result}, {1})
        self.assertTrue(all("confirm_array_call" in r["review_flags"] for r in result))
        self.assertEqual([r["roh_intervals"] for r in result], ["", "2-3", "2-3", "", ""])
        self.assertEqual(result[0]["pair_statuses"], "TEST:cis_excluded")
        self.assertEqual(result[1]["pair_statuses"], "")
        self.assertEqual(["rare_diploid" in r["review_flags"] for r in result], [True, False, False, False, False])
        for i, flag in enumerate(("gnomad_filtered", "gnomad_absent", "missing_frequency"), 2):
            self.assertIn(flag, result[i]["review_flags"])

    def test_exact_join_and_empty(self):
        row = match(1)
        for qc in ([], [site(row, ref="C")], [site(row, alt="T")], [site(row, gt="1/1")],
                   [site(row), site(row)]):
            with self.assertRaises(ValueError):
                rank_variants([row], qc, set(), {}, {})
        self.assertEqual(rank_variants([], [], set(), {}, {}), [])
        self.assertEqual(rank_genes([], {}, set(), {}), [])
