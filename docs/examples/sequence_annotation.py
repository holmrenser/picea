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
# `children` and `parents` are **transitive**: they contain all descendants and all ancestors of an interval.
#
# `select`, `filter`, `groupby`, `children` and `parents` return *selections*: annotations that hold some of the
# intervals of the annotation they come from. The intervals are the same objects, and selections can be selected,
# filtered and grouped again.

# %%
gene = annotation["gene:MtrunA17Chr1g0184451"]
for child in gene.children:
    print(f"{child.interval_type:16}{child.start:>10}{child.end:>10}  {child.feature_id}")

# %%
cds = by_type["CDS"].elements[0]
[(parent.interval_type, parent.feature_id) for parent in cds.parents]

# %%
gene.children.groupby(lambda interval: interval.interval_type)["exon"].elements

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
# single line, and `add` and `pop` add and remove intervals. Every edit is checked, and changes nothing if it fails.
# `copy` makes an independent copy to edit.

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
try:
    edited.pop("mRNA1")
except ValueError as error:
    print(error)

# %% [markdown]
# ## Output
#
# Intervals and annotations can be written to GFF3, GTF, and json.

# %%
gene.to_gff_line()

# %%
print(gene.to_json(indent=2))

# %% [markdown]
# GTF files have no interval IDs or `Parent` attributes: intervals are linked by their `gene_id` and `transcript_id`
# attributes instead. Reading GTF recreates the gene model.

# %%
gtf = annotation.to_gtf()
print("\n".join(gtf.split("\n")[:3]))

# %%
from_gtf = SequenceAnnotation.from_gtf(string=gtf)
[(interval.interval_type, interval.feature_id) for interval in from_gtf["gene:MtrunA17Chr1g0184451"].children][:4]
