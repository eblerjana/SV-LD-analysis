#!/usr/bin/env python3
"""
Create summary plots from a VEP output TSV file (plain or gzipped).

Plots:
  1) Distribution of Consequence terms across all lines of the TSV.
     Entries combining several terms (e.g. "intron_variant&NMD_transcript_variant")
     are split at "&" and each term is counted separately.
  2) Number of variants per IMPACT class. If a variant was assigned several
     classes, only the most severe one is counted (HIGH > MODERATE > LOW > MODIFIER).

  3) Table of all HIGH impact variants, one row per affected transcript
     (only transcripts annotated with HIGH impact are listed).
  4) Allele frequency distribution of all variants in the input VCF, with
     the HIGH impact variants marked and labelled with the affected genes.

  5) Most severe consequence per variant (each variant counted once), split
     by SV type (DEL/INS/COMPLEX, taken from the variant ID).
  6) Distance of each variant to the closest transcription start site (TSS),
     based on the TSSDistance column. Intergenic variants have no TSSDistance;
     for them, the distance to the nearest gene (NearestGene column) is used.
  7) Optional, only if the LD hits file of the pipeline (LD-SV-hits.tsv, plink
     --r2 output) is given: r2 with the target SNP vs. SV length, coloured by
     the consequence category of each SV. If an SV is in LD with several
     target SNPs, the highest r2 is used.

All plots are written to a single PDF file, one plot per page.

Usage:
  python VEP-summary-plots.py <VEP.tsv[.gz]> <VEP-input.vcf[.gz]> <output.pdf> [LD-SV-hits.tsv]
"""

import sys
import gzip
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

IMPACT_ORDER = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
SV_TYPES = ["DEL", "INS", "COMPLEX"]
SV_COLORS = {"DEL": "tab:red", "INS": "tab:blue", "COMPLEX": "tab:green"}

# VEP consequence terms, most severe first (Ensembl severity ranking)
CONSEQUENCE_ORDER = [
	"transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
	"frameshift_variant", "stop_lost", "start_lost", "transcript_amplification",
	"feature_elongation", "feature_truncation", "inframe_insertion", "inframe_deletion",
	"missense_variant", "protein_altering_variant", "splice_donor_5th_base_variant",
	"splice_region_variant", "splice_donor_region_variant", "splice_polypyrimidine_tract_variant",
	"incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant",
	"synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant",
	"3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
	"NMD_transcript_variant", "non_coding_transcript_variant", "coding_transcript_variant",
	"upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
	"TF_binding_site_variant", "regulatory_region_ablation", "regulatory_region_amplification",
	"regulatory_region_variant", "intergenic_variant", "sequence_variant",
]

# broader categories used for colouring, most severe first
CATEGORIES = [
	("coding / ablation", "tab:red"),
	("splice", "tab:orange"),
	("UTR", "tab:olive"),
	("non-coding exon", "tab:purple"),
	("intron", "tab:blue"),
	("up/downstream", "tab:cyan"),
	("regulatory", "tab:pink"),
	("intergenic", "tab:gray"),
	("other", "black"),
]

CODING_TERMS = CONSEQUENCE_ORDER[:CONSEQUENCE_ORDER.index("mature_miRNA_variant")]


def severity(term):
	return CONSEQUENCE_ORDER.index(term) if term in CONSEQUENCE_ORDER else len(CONSEQUENCE_ORDER)


def category(term):
	if "splice" in term:
		return "splice"
	if "UTR" in term:
		return "UTR"
	if term in ("non_coding_transcript_exon_variant", "mature_miRNA_variant"):
		return "non-coding exon"
	if "intron" in term or term in ("NMD_transcript_variant", "non_coding_transcript_variant", "coding_transcript_variant"):
		return "intron"
	if term in ("upstream_gene_variant", "downstream_gene_variant"):
		return "up/downstream"
	if "TF" in term or "regulatory" in term:
		return "regulatory"
	if term == "intergenic_variant":
		return "intergenic"
	if term in CODING_TERMS:
		return "coding / ablation"
	return "other"


def sv_type(var_id):
	for t in SV_TYPES:
		if var_id.startswith(t):
			return t
	return "other"


def read_ld_hits(filename, variant_ids):
	"""Return {SV ID: highest r2} from the plink --r2 output of the pipeline."""
	best_r2 = {}
	with open(filename, "r") as f:
		for line in f:
			fields = line.split()
			if not fields or fields[0] == "CHR_A":
				continue
			# plink columns: CHR_A BP_A SNP_A [MAF_A] CHR_B BP_B SNP_B [MAF_B] R2
			r2 = float(fields[-1])
			for var_id in fields:
				if var_id in variant_ids:
					best_r2[var_id] = max(r2, best_r2.get(var_id, 0.0))
	return best_r2


def read_vep_tsv(filename):
	opener = gzip.open if filename.endswith(".gz") else open
	header = None
	with opener(filename, "rt") as f:
		for line in f:
			if line.startswith("##"):
				continue
			fields = line.rstrip("\n").split("\t")
			if header is None:
				header = [h.lstrip("#") for h in fields]
				continue
			yield dict(zip(header, fields))


def read_vcf(filename):
	"""
	Return {variant ID: (chrom, pos, length, AF)}. The length is taken from the
	variant ID assigned by the pipeline (e.g. DEL390776-4672), falling back to
	|len(ALT) - len(REF)| if the ID does not contain it.
	"""
	opener = gzip.open if filename.endswith(".gz") else open
	variants = {}
	with opener(filename, "rt") as f:
		for line in f:
			if line.startswith("#"):
				continue
			fields = line.split("\t", 8)
			chrom, pos, var_id, ref, alt, info = fields[0], fields[1], fields[2], fields[3], fields[4].split(",")[0], fields[7]
			af = None
			for entry in info.split(";"):
				if entry.startswith("AF="):
					af = float(entry[3:].split(",")[0])
			length = var_id.split("-")[-1]
			length = int(length) if length.isdigit() else abs(len(alt) - len(ref))
			variants[var_id] = (chrom, pos, length, af)
	return variants


def main():
	if len(sys.argv) not in (4, 5):
		sys.stderr.write(__doc__)
		sys.exit(1)
	tsv, vcf, outfile = sys.argv[1], sys.argv[2], sys.argv[3]
	ld_hits = sys.argv[4] if len(sys.argv) == 5 else None
	vcf_variants = read_vcf(vcf)

	consequence_counts = Counter()
	most_severe = {}
	most_severe_term = {}
	most_severe_gene = {}  # gene of the VEP line giving the most severe term
	tss_distance = {}      # closest TSS per variant (genic / flanking variants)
	gene_distance = {}     # distance to nearest gene (intergenic variants)
	high_records = []
	for record in read_vep_tsv(tsv):
		variant = record["Uploaded_variation"]
		if record["IMPACT"] == "HIGH":
			high_records.append(record)
		for term in record["Consequence"].split("&"):
			if variant not in most_severe_term or severity(term) < severity(most_severe_term[variant]):
				most_severe_term[variant] = term
				most_severe_gene[variant] = record["SYMBOL"] if record["SYMBOL"] not in ("", "-") else record["Gene"]
		if record.get("TSSDistance", "") not in ("", "-"):
			d = abs(int(record["TSSDistance"]))
			tss_distance[variant] = min(d, tss_distance.get(variant, d))
		if record.get("NearestGene", "") not in ("", "-"):
			# format: GENE:distance:direction&GENE:distance:direction
			d = min(int(g.split(":")[1]) for g in record["NearestGene"].split("&"))
			gene_distance[variant] = min(d, gene_distance.get(variant, d))
		for term in record["Consequence"].split("&"):
			consequence_counts[term] += 1
		impact = record["IMPACT"]
		if variant not in most_severe or IMPACT_ORDER.index(impact) < IMPACT_ORDER.index(most_severe[variant]):
			most_severe[variant] = impact

	pdf = PdfPages(outfile)

	# plot 1: consequence terms
	terms = [t for t, _ in consequence_counts.most_common()]
	counts = [consequence_counts[t] for t in terms]
	fig, ax = plt.subplots(figsize=(8, 0.35 * len(terms) + 1.5))
	ax.barh(terms[::-1], counts[::-1], color="tab:blue")
	for y, c in enumerate(counts[::-1]):
		ax.text(c, y, " " + str(c), va="center", fontsize=8)
	ax.set_xlabel("Number of lines in VEP output")
	ax.set_title("Consequence terms")
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 2: most severe impact per variant
	impact_counts = Counter(most_severe.values())
	counts = [impact_counts.get(i, 0) for i in IMPACT_ORDER]
	fig, ax = plt.subplots(figsize=(6, 4))
	ax.bar(IMPACT_ORDER, counts, color=["tab:red", "tab:orange", "tab:olive", "tab:gray"])
	for x, c in enumerate(counts):
		ax.text(x, c, str(c), ha="center", va="bottom")
	ax.set_ylabel("Number of variants")
	ax.set_title("Most severe IMPACT per variant (n=" + str(len(most_severe)) + ")")
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 3: table of HIGH impact variants (one row per affected transcript)
	columns = ["SV ID", "Location", "Length", "AF", "Gene", "Transcript", "Biotype", "Canonical", "Exons", "Most severe consequence"]
	rows = []
	high_genes = {}
	for r in high_records:
		var_id = r["Uploaded_variation"]
		chrom, pos, length, af = vcf_variants.get(var_id, ("NA", "NA", "NA", None))
		gene = r["SYMBOL"] if r["SYMBOL"] not in ("", "-") else r["Gene"]
		high_genes.setdefault(var_id, [])
		if gene not in high_genes[var_id]:
			high_genes[var_id].append(gene)
		rows.append([
			var_id,
			chrom + ":" + pos,
			str(length),
			"NA" if af is None else "%.3f" % af,
			gene,
			r["Feature"],
			r["BIOTYPE"],
			"yes" if r["CANONICAL"] == "YES" else "",
			r["EXON"] if r["EXON"] not in ("", "-") else "",
			r["Consequence"].split("&")[0],  # VEP lists the most severe term first
		])
	fig, ax = plt.subplots(figsize=(16, 0.3 * len(rows) + 1.5))
	ax.axis("off")
	ax.set_title("HIGH impact variants (" + str(len(high_genes)) + " variants, " + str(len(rows)) + " transcripts)")
	if rows:
		table = ax.table(cellText=rows, colLabels=columns, loc="center", cellLoc="left")
		table.auto_set_font_size(False)
		table.set_fontsize(8)
		table.auto_set_column_width(list(range(len(columns))))
		for j in range(len(columns)):
			table[0, j].set_text_props(weight="bold")
	else:
		ax.text(0.5, 0.5, "No HIGH impact variants found.", ha="center", va="center")
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 4: AF distribution of all variants with HIGH impact variants marked
	all_afs = [v[3] for v in vcf_variants.values() if v[3] is not None]
	high_afs = sorted((vcf_variants[v][3], genes) for v, genes in high_genes.items() if v in vcf_variants and vcf_variants[v][3] is not None)
	fig, ax = plt.subplots(figsize=(8, 4.5))
	ax.hist(all_afs, bins=[i / 50 for i in range(51)], color="lightgray", edgecolor="gray")
	ymax = ax.get_ylim()[1]
	for i, (af, genes) in enumerate(high_afs):
		ax.axvline(af, color="tab:red", linestyle="--", linewidth=1)
		# stagger labels vertically to reduce overlap
		ax.text(af, ymax * (0.95 - 0.08 * (i % 5)), " " + ", ".join(genes), color="tab:red", fontsize=8, va="top")
	ax.set_xlim(0, 1)
	ax.set_xlabel("Allele frequency (input VCF)")
	ax.set_ylabel("Number of variants")
	ax.set_title("AF of all variants (n=" + str(len(all_afs)) + "), HIGH impact variants in red")
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 5: most severe consequence per variant, stacked by SV type
	terms = sorted(set(most_severe_term.values()), key=severity)
	types = [t for t in SV_TYPES + ["other"] if any(sv_type(v) == t for v in most_severe_term)]
	fig, ax = plt.subplots(figsize=(8, 0.35 * len(terms) + 1.8))
	left = [0] * len(terms)
	for t in types:
		counts = [sum(1 for v, term in most_severe_term.items() if term == c and sv_type(v) == t) for c in terms]
		ax.barh(terms[::-1], counts[::-1], left=left[::-1], label=t, color=SV_COLORS.get(t, "tab:gray"))
		left = [l + c for l, c in zip(left, counts)]
	for y, total in enumerate(left[::-1]):
		ax.text(total, y, " " + str(total), va="center", fontsize=8)
	ax.set_xlabel("Number of variants")
	ax.set_title("Most severe consequence per variant (n=" + str(len(most_severe_term)) + ")")
	ax.legend(title="SV type")
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 6: distance to closest TSS (or nearest gene for intergenic variants)
	bins = [10 ** (i / 4) for i in range(25)]  # 1 bp .. 1 Mb, log-spaced
	genic = [max(d, 1) for d in tss_distance.values()]
	intergenic = [max(d, 1) for v, d in gene_distance.items() if v not in tss_distance]
	fig, ax = plt.subplots(figsize=(8, 4.5))
	ax.hist([genic, intergenic], bins=bins, stacked=True, color=["tab:blue", "tab:gray"],
		label=["distance to closest TSS (n=" + str(len(genic)) + ")",
		       "intergenic: distance to nearest gene (n=" + str(len(intergenic)) + ")"])
	ax.set_xscale("log")
	ax.set_xlabel("Distance (bp)")
	ax.set_ylabel("Number of variants")
	n_missing = len([v for v in most_severe_term if v not in tss_distance and v not in gene_distance])
	ax.set_title("Distance of variants to the closest TSS / gene\n(" + str(n_missing) + " variants without distance information not shown)", fontsize=10)
	ax.legend(fontsize=8)
	fig.tight_layout()
	pdf.savefig(fig)
	plt.close(fig)

	# plot 7: r2 with target SNP vs SV length, coloured by consequence category
	if ld_hits is not None:
		best_r2 = read_ld_hits(ld_hits, set(most_severe_term))
		fig, ax = plt.subplots(figsize=(8, 5.5))
		for cat, color in CATEGORIES:
			points = [(r2, vcf_variants[v][2]) for v, r2 in best_r2.items()
			          if category(most_severe_term[v]) == cat and v in vcf_variants]
			if points:
				ax.scatter([p[0] for p in points], [p[1] for p in points], color=color,
				           label=cat + " (" + str(len(points)) + ")", alpha=0.7, s=25, edgecolors="none")
		# label variants with a coding, splice or UTR consequence by the affected gene
		for v, r2 in best_r2.items():
			if category(most_severe_term[v]) in ("coding / ablation", "splice", "UTR") and v in vcf_variants:
				ax.annotate(most_severe_gene[v], (r2, vcf_variants[v][2]), fontsize=7, xytext=(4, 2), textcoords="offset points")
		ax.set_yscale("log")
		ax.set_xlabel("Highest r2 with a target SNP")
		ax.set_ylabel("SV length (bp)")
		ax.set_title("LD vs. SV length (n=" + str(len(best_r2)) + " SVs)")
		ax.legend(title="Most severe consequence", fontsize=8, title_fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
		fig.tight_layout()
		pdf.savefig(fig)
		plt.close(fig)
	pdf.close()


if __name__ == "__main__":
	main()
