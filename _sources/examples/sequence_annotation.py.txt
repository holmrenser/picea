# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Sequence annotation
#
# Gene models are read from GFF3 (or GTF) into a {class}`~picea.SequenceAnnotation`: a directed acyclic graph of
# {class}`~picea.SequenceInterval` objects (genes, mRNAs, exons, CDSs, ...) linked by their `Parent` attributes.

# %%
from picea import SequenceAnnotation, SequenceInterval

# %% [markdown]
# ## Single intervals
#
# One GFF3 line corresponds to one interval. The first eight columns are Python attributes. The attributes in
# the ninth column are accessed by their exact name with `interval["Name"]`, and their values are always lists.
# Attributes that are predefined by GFF3 also have a lowercase shortcut, such as `interval.name`.

# %%
interval = SequenceInterval.from_gff_line("ctg123\t.\tgene\t1000\t9000\t.\t+\t.\tID=gene00001;Name=EDEN")
interval

# %%
interval.seqid, interval.start, interval.end, interval.strand, interval.name

# %%
interval["geneID"] = "EDEN1"
interval.attributes

# %%
interval.to_gff_line()

# %% [markdown]
# ## Gene models
#
# This file contains a single gene from the *Medicago truncatula* genome annotation.

# %%
annotation = SequenceAnnotation.from_gff(filename="data/genemodel.gff3")
len(annotation)

# %% [markdown]
# Every interval has a `feature_id`: the GFF3 `ID` of its line, or `None`. `annotation["x"]` returns the one interval
# named `x`. Intervals can be selected by their columns, or grouped and filtered with any function of an interval.

# %%
annotation["gene:MtrunA17Chr1g0184451"]

# %%
[interval.feature_id for interval in annotation.select(interval_type="exon", seqid="MtrunA17Chr1")][:3]

# %%
by_type = annotation.groupby(lambda interval: interval.interval_type)
{interval_type: len(intervals) for interval_type, intervals in by_type.items()}

# %%
long_exons = annotation.filter(
    lambda interval: interval.interval_type == "exon" and interval.end - interval.start > 500
)
[(exon.feature_id, exon.end - exon.start) for exon in long_exons]

# %% [markdown]
# `children` and `parents` are the direct children and parents of an interval; `descendants` and `ancestors` are all
# of them, depth first. `child_ids` and `parent_ids` are their names.
#
# `select`, `filter`, `groupby` and these four return *selections*: annotations that hold some of the
# intervals of the annotation they come from. The intervals are the same objects, and selections can be selected,
# filtered and grouped again.

# %%
gene = annotation["gene:MtrunA17Chr1g0184451"]
for child in gene.descendants:
    print(f"{child.interval_type:16}{child.start:>10}{child.end:>10}  {child.feature_id}")

# %%
cds = by_type["CDS"].elements[0]
[(parent.interval_type, parent.feature_id) for parent in cds.ancestors]

# %%
gene.descendants.groupby(lambda interval: interval.interval_type)["exon"].elements

# %% [markdown]
# ## Features with several lines
#
# In GFF3, the lines of a feature such as a CDS that spans several exons share their `ID`. Each line is an interval,
# and they share their `feature_id`. `annotation["cds1"]` raises, because it is not one interval: use `select`.
# A child is linked to every line of its parent.

# %%
gff = (
    "ctg1\t.\tmRNA\t1\t90\t.\t+\t.\tID=mRNA1\n"
    "ctg1\t.\tCDS\t1\t30\t.\t+\t0\tID=cds1;Parent=mRNA1\n"
    "ctg1\t.\tCDS\t61\t90\t.\t+\t0\tID=cds1;Parent=mRNA1\n"
    "ctg1\t.\tpolypeptide\t1\t90\t.\t+\t.\tDerives_from=cds1\n"
)
small = SequenceAnnotation.from_gff(string=gff)
[(cds.start, cds.end) for cds in small.select(feature_id="cds1")]

# %% [markdown]
# ## Editing
#
# Attributes are edited on the interval. Names and links are part of the annotation, and are edited through it:
# `rename` renames all lines of a feature and updates the `Parent` attributes of its children, `set_feature_id` names a
# single line, `set_parents` and `set_children` replace links, `replace` puts a new interval in the place of one
# (keeping its links), and `add` and `pop` add and remove intervals. Every edit is checked, and changes nothing if it
# fails. `copy` makes an independent copy to edit.

# %%
edited = small.copy()
edited.rename("cds1", "protein1")
(polypeptide,) = edited.select(interval_type="polypeptide")
edited.set_feature_id(polypeptide, "polypeptide1")
edited.add(
    SequenceInterval(feature_id="utr1", seqid="ctg1", interval_type="five_prime_UTR", start=91, end=99, parents="mRNA1")
)
print(edited.to_gff())

# %%
(polypeptide,) = edited.select(interval_type="polypeptide")
edited.set_parents(polypeptide, ["protein1"])
edited.replace("utr1", SequenceInterval(feature_id="utr1", seqid="ctg1", interval_type="five_prime_UTR", start=91, end=95))
[(interval.feature_id, interval.parent_ids) for interval in edited]

# %%
try:
    edited.pop("mRNA1")
except ValueError as error:
    print(error)

# %% [markdown]
# ## Annotations on sequences
#
# A sequence collection has one annotation for all its sequences, and `collection["chr1"].annotation` is the
# selection of its intervals on `chr1`. Intervals then have bases: `.sequence` is the string of an interval, or of the
# lines of a selection joined by position, reverse complemented on the `-` strand. `.sequences("CDS")` gives a
# collection with one sequence per feature, joining its children of that type, which reads like the task: here, the
# proteins of all mRNAs.

# %%
from picea import SequenceCollection

genome_gff = (
    "chr1\t.\tgene\t1\t21\t.\t+\t.\tID=gene1\n"
    "chr1\t.\tmRNA\t1\t21\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
    "chr1\t.\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=mRNA1\n"
    "chr1\t.\tCDS\t13\t21\t.\t+\t0\tID=cds1;Parent=mRNA1\n"
    "chr1\t.\tgene\t25\t33\t.\t-\t.\tID=gene2\n"
    "chr1\t.\tmRNA\t25\t33\t.\t-\t.\tID=mRNA2;Parent=gene2\n"
    "chr1\t.\tCDS\t25\t33\t.\t-\t0\tID=cds2;Parent=mRNA2\n"
)
genome = SequenceCollection(
    [("chr1", "ATGAAACCCGGGTTTAAATAGCCCTTACCCCATCCC")], annotation=SequenceAnnotation.from_gff(string=genome_gff)
)
mRNA1 = genome.annotation["mRNA1"]
mRNA1.sequence, mRNA1.children.select("CDS").sequence

# %%
proteins = genome.annotation.select("mRNA").sequences("CDS").translate()
print(proteins.to_fasta())

# %% [markdown]
# A simple check of every gene model: does the CDS translate to a protein with a start codon, a stop codon, and no
# stop codons in between?

# %%
{
    protein.header: protein.sequence.startswith("M") and protein.sequence.endswith("*") and "*" not in protein.sequence[:-1]
    for protein in proteins
}

# %% [markdown]
# Sequences derived from an annotated sequence get their own copy of the annotation, with new coordinates. A slice
# shifts the intervals and clips those that cross its ends (`partial` says which ends were clipped, and the phase of a
# clipped CDS is updated); a reverse complement moves them to the other strand. Derivations that can't keep the
# annotation, such as `translate()`, warn, and their `annotation` raises.

# %%
part = genome["chr1"][4:30]
[(interval.feature_id, interval.start, interval.end, interval.phase, interval.partial) for interval in part.annotation.select("CDS")]

# %%
flipped = genome["chr1"].reverse_complement
[(interval.feature_id, interval.start, interval.end, interval.strand) for interval in flipped.annotation.select("gene")]

# %% [markdown]
# Renaming a sequence renames the `seqid` of its intervals. A sequence with intervals can't change length by
# assignment; `replace` replaces a sequence together with its intervals.

# %%
genome.rename_inplace(lambda header: header.replace("chr", "Chr"))
{interval.seqid for interval in genome.annotation}

# %%
try:
    genome["Chr1"] = "ACGT"
except ValueError as error:
    print(error)

# %% [markdown]
# ## Output
#
# Intervals and annotations can be written to GFF3, GTF, and json.

# %%
gene.to_gff_line()

# %%
print(gene.to_json(indent=2)[:300])

# %% [markdown]
# `annotation.to_json()` writes the whole annotation, with its header and comments, as a
# [betula](https://github.com/holmrenser/betula) `annotation-collection`: every line once, nested under its parent.
# Reading it back gives the same json, but GFF3 or GTF written from it has its lines in nesting order, which is not
# always file order. Here the repeat region, which has no parent, sat between the exons of the gene, and moves to after
# the whole gene (with any comments before it). The file is sorted by position, so sorting the output by position again
# gives the original order back; only lines with the same start in different trees can't be told apart this way.

# %%
from_json = SequenceAnnotation.from_json(string=annotation.to_json())
from_json.to_json() == annotation.to_json(), [interval.interval_type for interval in from_json][-2:]


# %%
def by_position(gff):
    lines = [line for line in gff.splitlines() if not line.startswith("#")]
    return sorted(lines, key=lambda line: (line.split("\t")[0], int(line.split("\t")[3])))


from_json.to_gff() == annotation.to_gff(), by_position(from_json.to_gff()) == by_position(annotation.to_gff())

# %% [markdown]
# GTF files have no `ID` or `Parent` attributes: lines are linked by their `gene_id` and `transcript_id` attributes
# instead. Genes and transcripts are named by these IDs; other lines are unnamed. When a GFF3 annotation is written as
# GTF, lines get a `gene_id` and `transcript_id` from their links.

# %%
gtf = annotation.to_gtf()
print("\n".join(gtf.split("\n")[:3]))

# %%
from_gtf = SequenceAnnotation.from_gtf(string=gtf)
[(interval.interval_type, interval.feature_id) for interval in from_gtf["gene:MtrunA17Chr1g0184451"].descendants][:4]

# %% [markdown]
# Reading GTF keeps comments and the quoting of values, so `to_gtf` writes the file as it was read. A gene or
# transcript that has no line of its own is created from its lines, and marked `implied`: `to_gtf` leaves it out.

# %%
exons = 'ctg1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; exon_number 1;\n'
implied = SequenceAnnotation.from_gtf(string=exons)
[(interval.interval_type, interval.feature_id, interval.implied) for interval in implied], implied.to_gtf() == exons
