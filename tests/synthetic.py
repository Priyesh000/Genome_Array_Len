"""Generate synthetic inputs in an isolated test directory."""
import csv
import gzip
from pathlib import Path
from annotate_clinvar import CLINVAR_FIELDS

# Synthetic: only the first 3 Mb of each indexed contig are used by this fixture.
with open("reference.fa", "wb") as fa, open("reference.fa.fai", "w") as index:
    for chrom, length in [("chr21", 46709983), ("chrX", 156040895), ("chrY", 57227415)]:
        fa.write(f">{chrom}\n".encode())
        index.write(f"{chrom}\t{length}\t{fa.tell()}\t60\t61\n")
        fa.write((b"ACGT" * 15 + b"\n") * 50_000)

markers = [("21", 1000*i + 1, "AG" if i % 3 == 0 else "AA") for i in range(2400)]
markers += [("X", 10001 + 4*i, "AG") for i in range(20)]
markers += [(chrom, 2800001 + 4*i, "AA") for chrom in ("X", "Y") for i in range(200)]
for role in ("child", "mother", "father"):
    with Path(role, "export.txt").open("w") as out:
        out.write("# rsid\tchromosome\tposition\tgenotype\n")
        for i, (chrom, pos, gt) in enumerate(markers, 1):
            if role == "mother" and chrom == "Y":
                gt = "--"
            elif role == "mother" and chrom == "X" and i % 2:
                gt = "AG"
            elif role == "father" and chrom == "21" and i == 2:
                gt = "AG"
            out.write(f"rs{i}\t{chrom}\t{pos}\t{gt}\n")

header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
with gzip.open("clinvar.vcf.gz", "wt") as out:
    out.write("##fileformat=VCFv4.2\n##reference=GRCh38\n" + header + "\n")
    for i, (chrom, pos, gt) in enumerate(markers[:120], 1):
        sig = "Pathogenic" if i in (1, 4) else "Benign"
        gene = "DEMO:123" if i in (1, 4) else "TEST:1"
        out.write(f"{chrom}\t{pos}\t{i}\tA\tG\t.\tPASS\tRS={i};CLNSIG={sig};GENEINFO={gene};"
                  "CLNVC=single_nucleotide_variant\n")
fields = ("chrom pos ref alt input_id gt alt_dosage clinvar_variation_id categories review_stars "
          "clinvar_url").split() + list(CLINVAR_FIELDS)
rows = []
with Path("genotypes.grch38.vcf").open("w") as vcf:
    vcf.write("##fileformat=VCFv4.2\n" + header + "\tFORMAT\tchild\n")
    for i in (1, 4):
        pos = markers[i-1][1]
        vcf.write(f"chr21\t{pos}\trs{i}\tA\tG\t.\tPASS\t.\tGT\t0/1\n")
        rows.append(dict(chrom="chr21", pos=pos, ref="A", alt="G", input_id=f"rs{i}", gt="0/1",
                         alt_dosage=1, clinvar_variation_id=i, categories="pathogenic", review_stars=2,
                         RS=i, GENEINFO="DEMO:123", CLNSIG="Pathogenic", CLNREVSTAT="criteria_provided",
                         CLNDN="Fixture", MC="SO:0001583|missense_variant", CLNVC="single_nucleotide_variant"))
for directory, content in [("analysis", rows), ("previous", rows[:1])]:
    with Path(directory, "clinvar_matches.tsv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fields, delimiter="\t", restval=".", lineterminator="\n")
        writer.writeheader()
        writer.writerows(content)
    Path(directory, "clinvar_summary.json").write_text('{"clinvar_release": "' + directory + '"}')
Path("evidence.json").write_text('{"DEMO": {}}')
with gzip.open("gnomad.tsv.gz", "wt") as out:
    out.write("chrom\tpos\tref\talt\tstatus\tfilter\tAC_joint\tAN_joint\tAF_joint\tnhomalt_joint\t"
              "AC_joint_XY\tAN_joint_XY\tAF_joint_XY\tgrpmax_joint\n"
              "chr21\t1\tA\tG\tfound\tPASS\t2\t100\t0.02\t0\t1\t50\t0.02\t.\n")
with gzip.open("bands.txt.gz", "wt") as out:
    out.write("chr21\t0\t46709983\tq1\tgneg\n")
Path("imprinted.tsv").write_text("region\tchrom\tband_prefixes\tloci_dmrs\tupd_types_in_source\n"
                                "fixture\t21\tq1\tTEST\tfixture\n")
Path("acmg.tsv").write_text("gene\tcategory\tinheritance\treporting_rule\trule_note\n"
                           "TEST\tfixture\tAD\tall_plp\t.\n")
