"""Annotations linked to sequences (0.1.0 PR 3)"""

import warnings
from unittest import TestCase

from picea import (
    MultipleSequenceAlignment,
    Sequence,
    SequenceAnnotation,
    SequenceCollection,
    SequenceInterval,
    alphabets,
)

# chr1: a + strand gene with a two-line CDS, exons in reverse file order
#   1-9 ATGAAACCC, 10-12 GGG (intron), 13-21 TTTAAATAG, 22-30 C
# chr2: a - strand gene, unnamed exons; the CDS reads ATG (10-12) and TAA (4-6)
CHR1 = "ATGAAACCCGGGTTTAAATAGCCCCCCCCC"
CHR2 = "CCCTTACCCCATCCC"
GFF = """##gff-version 3
##sequence-region chr1 1 30
chr1\t.\tgene\t1\t21\t.\t+\t.\tID=g1
chr1\t.\tmRNA\t1\t21\t.\t+\t.\tID=m1;Parent=g1
chr1\t.\texon\t13\t21\t.\t+\t.\tID=e2;Parent=m1
chr1\t.\texon\t1\t9\t.\t+\t.\tID=e1;Parent=m1
chr1\t.\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=m1
chr1\t.\tCDS\t13\t21\t.\t+\t0\tID=cds1;Parent=m1
chr2\t.\tgene\t4\t12\t.\t-\t.\tID=g2
chr2\t.\tmRNA\t4\t12\t.\t-\t.\tID=m2;Parent=g2
chr2\t.\texon\t4\t6\t.\t-\t.\tParent=m2
chr2\t.\texon\t10\t12\t.\t-\t.\tParent=m2
# comment before cds2
chr2\t.\tCDS\t10\t12\t.\t-\t0\tID=cds2;Parent=m2
chr2\t.\tCDS\t4\t6\t.\t-\t0\tID=cds2;Parent=m2
"""


def collection() -> SequenceCollection:
    return SequenceCollection([("chr1", CHR1), ("chr2", CHR2)], annotation=SequenceAnnotation.from_gff(string=GFF))


def lines(annotation) -> list:
    return [interval.to_gff_line() for interval in annotation]


def located(annotation) -> list:
    return [(iv.feature_id, iv.interval_type, iv.start, iv.end, iv.strand, iv.phase) for iv in annotation]


def interval(seqid="a", start=1, end=2, **kwargs) -> SequenceInterval:
    return SequenceInterval(seqid=seqid, start=start, end=end, **kwargs)


def annotation_of(*intervals) -> SequenceAnnotation:
    annotation = SequenceAnnotation()
    for iv in intervals:
        annotation.add(iv)
    return annotation


class Quiet:
    def assert_no_warning(self, func):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            return func()


class OwnershipTests(TestCase):
    def test_default_and_constructor(self):
        self.assertEqual(len(SequenceCollection([("a", "ACGT")]).annotation), 0)
        self.assertIsInstance(SequenceCollection().annotation, SequenceAnnotation)
        coll = collection()
        self.assertEqual(len(coll.annotation), 12)

    def test_old_names_removed(self):
        with self.assertRaises(TypeError):
            SequenceCollection([("a", "ACGT")], sequence_annotation=SequenceAnnotation())
        with self.assertRaises(TypeError):
            SequenceAnnotation(sequence=Sequence("a", "ACGT"))
        for reader in ("from_gff", "from_gtf", "from_json"):
            with self.subTest(reader=reader), self.assertRaises(TypeError):
                getattr(SequenceAnnotation, reader)(string="", sequence=Sequence("a", "ACGT"))

    def test_setter(self):
        coll = SequenceCollection([("chr1", CHR1), ("chr2", CHR2)])
        annotation = SequenceAnnotation.from_gff(string=GFF)
        coll.annotation = annotation
        self.assertIs(coll.annotation, annotation)

    def test_attach_twice_raises(self):
        coll = collection()
        with self.assertRaises(ValueError):
            SequenceCollection([("chr1", CHR1)], annotation=coll.annotation)
        other = SequenceCollection([("chr1", CHR1)])
        with self.assertRaises(ValueError):
            other.annotation = coll.annotation
        self.assertEqual(len(other.annotation), 0)
        with self.assertRaises(ValueError):
            Sequence("chr1", CHR1, annotation=coll.annotation)

    def test_replaced_annotation_is_released(self):
        coll = collection()
        old = coll.annotation
        coll.annotation = SequenceAnnotation()
        other = SequenceCollection([("chr1", CHR1), ("chr2", CHR2)], annotation=old)
        self.assertIs(other.annotation, old)

    def test_out_of_bounds_raises(self):
        annotation = annotation_of(interval("chr1", 25, 31))
        with self.assertRaises(ValueError):
            SequenceCollection([("chr1", CHR1)], annotation=annotation)
        coll = SequenceCollection([("chr1", CHR1)])
        with self.assertRaises(ValueError):
            coll.annotation = annotation
        self.assertIsNot(coll.annotation, annotation)
        # not left attached
        longer = SequenceCollection([("chr1", CHR1 * 2)], annotation=annotation)
        self.assertIs(longer.annotation, annotation)

    def test_unmatched_seqid_is_fine(self):
        coll = SequenceCollection([("chr1", CHR1)], annotation=annotation_of(interval("chr9", 1, 1000)))
        self.assertEqual(len(coll.annotation), 1)

    def test_add_checks_bounds(self):
        coll = collection()
        with self.assertRaises(ValueError):
            coll.annotation.add(interval("chr1", 25, 31))
        self.assertEqual(len(coll.annotation), 12)
        coll.annotation.add(interval("chr1", 25, 30))
        coll.annotation.add(interval("chr9", 1, 1000))
        self.assertEqual(len(coll.annotation), 14)

    def test_sequence_checks(self):
        with self.assertRaises(ValueError):
            Sequence("a", "ACGT", annotation=annotation_of(interval("b", 1, 2)))
        with self.assertRaises(ValueError):
            Sequence("a", "ACGT", annotation=annotation_of(interval("a", 1, 5)))
        annotation = annotation_of(interval("a", 1, 4))
        seq = Sequence("a", "ACGT", annotation=annotation)
        self.assertIs(seq.annotation, annotation)
        with self.assertRaises(ValueError):
            seq.annotation.add(interval("a", 2, 5))
        self.assertEqual(len(seq.annotation), 1)

    def test_sequence_annotation_is_selection(self):
        coll = collection()
        chr1 = coll["chr1"].annotation
        self.assertEqual(len(chr1), 6)
        self.assertEqual({iv.seqid for iv in chr1}, {"chr1"})
        self.assertIs(chr1.select(feature_id="g1").elements[0], coll.annotation["g1"])
        with self.assertRaises(TypeError):
            chr1.add(interval("chr1", 1, 2))

    def test_alignment_has_no_annotation(self):
        msa = MultipleSequenceAlignment([("a", "AC-T"), ("b", "ACGT")])
        with self.assertRaises(TypeError):
            _ = msa.annotation
        with self.assertRaises(TypeError):
            _ = msa["a"].annotation
        with self.assertRaises(TypeError):
            MultipleSequenceAlignment([("a", "ACGT")], annotation=SequenceAnnotation())


class IntervalSequenceTests(TestCase):
    def setUp(self):
        self.coll = collection()
        self.ann = self.coll.annotation

    def test_single_line(self):
        self.assertEqual(self.ann["g1"].sequence, CHR1[:21])
        self.assertEqual(self.ann["g2"].sequence, "ATGGGGTAA")

    def test_spliced(self):
        self.assertEqual(self.ann["m1"].children.select("exon").sequence, CHR1[:9] + CHR1[12:21])
        self.assertEqual(self.ann["m2"].children.select("CDS").sequence, "ATGTAA")
        self.assertEqual(self.ann.select(feature_id="cds1").sequence, "ATGAAACCCTTTAAATAG")

    def test_translate_cds(self):
        cds = self.ann["m1"].children.select("CDS").sequence
        self.assertEqual(Sequence("m1", cds).translate().sequence, "MKPFK*")

    def test_errors(self):
        with self.assertRaises(ValueError):
            _ = self.ann.select("gene").sequence  # two seqids
        with self.assertRaises(ValueError):
            _ = self.ann["m1"].children.sequence  # exons and CDS overlap
        coll = SequenceCollection(
            [("a", "ACGTACGT")], annotation=annotation_of(interval(strand="+"), interval(start=5, end=6, strand="-"))
        )
        with self.assertRaises(ValueError):
            _ = coll.annotation.sequence  # two strands

    def test_needs_an_owner_and_a_sequence(self):
        annotation = SequenceAnnotation.from_gff(string=GFF)
        with self.assertRaises(ValueError):
            _ = annotation["g1"].sequence
        coll = SequenceCollection([("chr1", CHR1)], annotation=annotation)
        self.assertEqual(annotation["g1"].sequence, CHR1[:21])
        with self.assertRaises(KeyError):
            _ = coll.annotation["g2"].sequence

    def test_standalone_sequence(self):
        seq = Sequence("a", "AACCGGTT", annotation=annotation_of(interval(feature_id="x", start=3, end=6, strand="-")))
        self.assertEqual(seq.annotation["x"].sequence, "CCGG")

    def test_sequences_of_parts(self):
        cds = self.ann.select("mRNA").sequences("CDS")
        self.assertIsInstance(cds, SequenceCollection)
        self.assertEqual(cds.headers, ["m1", "m2"])
        self.assertEqual(cds.sequences, ["ATGAAACCCTTTAAATAG", "ATGTAA"])
        self.assertEqual(cds.alphabet, self.coll.alphabet)
        self.assertEqual(cds.translate().sequences, ["MKPFK*", "M*"])

    def test_sequences_per_feature(self):
        cds = self.ann.select("CDS").sequences()
        self.assertEqual(cds.headers, ["cds1", "cds2"])
        self.assertEqual(cds.sequences, ["ATGAAACCCTTTAAATAG", "ATGTAA"])
        exons = self.ann.select("exon", seqid="chr2").sequences()
        self.assertEqual(exons.headers, ["chr2:4-6", "chr2:10-12"])
        self.assertEqual(exons.sequences, ["TAA", "ATG"])

    def test_select_by_type(self):
        self.assertEqual(len(self.ann.select("CDS", "exon")), 8)
        self.assertEqual(len(self.ann.select("CDS", seqid="chr2")), 2)
        self.assertEqual(len(self.ann.select()), 12)


class DerivedTests(Quiet, TestCase):
    def setUp(self):
        self.coll = collection()

    def test_slice_shifts(self):
        chr1 = self.coll["chr1"]
        part = chr1[12:21]
        self.assertIsInstance(part.annotation, SequenceAnnotation)
        self.assertEqual(
            located(part.annotation.select("CDS", "exon")),
            [("e2", "exon", 1, 9, "+", "."), ("cds1", "CDS", 1, 9, "+", 0)],
        )
        self.assertEqual(part.annotation["e2"].sequence, "TTTAAATAG")
        self.assertEqual({iv.seqid for iv in part.annotation}, {"chr1"})

    def test_slice_is_independent(self):
        part = self.coll["chr1"][0:30]
        self.assertIsNot(part.annotation["g1"], self.coll.annotation["g1"])
        part.annotation.rename("g1", "x")
        self.assertIn("g1", self.coll.annotation)
        part.annotation.add(interval("chr1", 1, 2))
        self.assertEqual(len(self.coll.annotation), 12)

    def test_index_and_negative_indices(self):
        first = self.coll["chr1"][0]
        self.assertEqual(
            located(first.annotation.select("gene", "CDS")),
            [("g1", "gene", 1, 1, "+", "."), ("cds1", "CDS", 1, 1, "+", 0)],
        )
        self.assertEqual(len(self.coll["chr1"][-1].annotation), 0)
        self.assertEqual(located(self.coll["chr1"][-18:-9].annotation.select("exon")), [("e2", "exon", 1, 9, "+", ".")])

    def test_clip_plus_strand(self):
        part = self.coll["chr1"][4:15]  # GFF 5..15
        ann = part.annotation
        self.assertEqual(ann["g1"].partial, (True, True))
        self.assertEqual((ann["e1"].start, ann["e1"].end, ann["e1"].partial), (1, 5, (True, False)))
        self.assertEqual((ann["e2"].start, ann["e2"].end, ann["e2"].partial), (9, 11, (False, True)))
        left, right = ann.select(feature_id="cds1")
        self.assertEqual((left.start, left.end, left.phase), (1, 5, 2))
        self.assertEqual((right.start, right.end, right.phase), (9, 11, 0))
        self.assertEqual(self.coll.annotation["g1"].partial, (False, False))

    def test_clip_minus_strand(self):
        ann = self.coll["chr2"][0:11].annotation  # GFF 1..11, cuts base 12: the 5' end of cds2
        five_prime, three_prime = ann.select(feature_id="cds2")
        self.assertEqual((five_prime.start, five_prime.end, five_prime.phase), (10, 11, 2))
        self.assertEqual(five_prime.partial, (False, True))
        self.assertEqual((three_prime.start, three_prime.end, three_prime.phase), (4, 6, 0))

    def test_partial_is_kept_by_copy_and_not_written(self):
        ann = self.coll["chr1"][4:15].annotation
        self.assertEqual(ann.copy()["g1"].partial, (True, True))
        self.assertNotIn("partial", ann.to_gff())
        with self.assertRaises(AttributeError):
            ann["g1"].partial = (False, False)

    def test_dropped_links_warn(self):
        annotation = annotation_of(
            interval("x", 1, 5, feature_id="g"), interval("x", 10, 15, feature_id="e", parents=["g"])
        )
        seq = Sequence("x", "A" * 20, annotation=annotation)
        with self.assertWarns(UserWarning):
            part = seq[8:20]
        self.assertEqual(part.annotation["e"].parent_ids, [])
        self.assertNotIn("g", part.annotation)
        self.assertEqual(seq.annotation["e"].parent_ids, ["g"])

    def test_outside_lines_dropped_quietly(self):
        part = self.assert_no_warning(lambda: self.coll["chr1"][21:30])
        self.assertEqual(len(part.annotation), 0)

    def test_comments_kept_headers_dropped(self):
        gff = self.coll["chr2"][0:15].annotation.to_gff()
        self.assertIn("# comment before cds2", gff)
        self.assertNotIn("##sequence-region", gff)

    def test_reverse_complement(self):
        rc = self.coll["chr2"].reverse_complement
        ann = rc.annotation
        self.assertEqual((ann["g2"].start, ann["g2"].end, ann["g2"].strand), (4, 12, "+"))
        self.assertEqual(
            located(ann.select(feature_id="cds2")), [("cds2", "CDS", 4, 6, "+", 0), ("cds2", "CDS", 10, 12, "+", 0)]
        )
        self.assertEqual(ann["g2"].sequence, self.coll.annotation["g2"].sequence)
        self.assertEqual(ann["m2"].children.select("CDS").sequence, "ATGTAA")
        self.assertEqual(rc.reverse_complement.annotation["g2"].strand, "-")

    def test_reverse_complement_swaps_partial(self):
        ann = self.coll["chr1"][4:30].reverse_complement.annotation
        self.assertEqual(ann["e1"].partial, (False, True))
        self.assertEqual(ann["e1"].strand, "-")

    def test_unrepresentable(self):
        chr1 = self.coll["chr1"]
        for name, derive in (
            ("step", lambda s: s[::2]),
            ("reverse", lambda s: s.reverse),
            ("complement", lambda s: s.complement),
            ("translate", lambda s: s.translate()),
        ):
            with self.subTest(name=name):
                with self.assertWarns(UserWarning):
                    derived = derive(chr1)
                self.assertTrue(derived.sequence)
                with self.assertRaises(ValueError):
                    _ = derived.annotation

    def test_unannotated_source_quiet(self):
        seq = Sequence("a", "ACGTAC")
        for derived in self.assert_no_warning(
            lambda: (seq[::2], seq.reverse, seq.complement, seq.translate(), self.coll["chr1"][21:30].reverse)
        ):
            self.assertEqual(len(derived.annotation), 0)

    def test_case_copies(self):
        upper = self.coll["chr1"].lowercase.uppercase
        self.assertEqual(lines(upper.annotation), lines(self.coll["chr1"].annotation))
        self.assertIsNot(upper.annotation["g1"], self.coll.annotation["g1"])

    def test_replace(self):
        annotation = annotation_of(interval("a", 1, 4, feature_id="x"))
        seq = Sequence("a", "ACGT", annotation=annotation)
        renamed = seq.replace(header="b")
        self.assertEqual(renamed.annotation["x"].seqid, "b")
        self.assertEqual(annotation["x"].seqid, "a")
        same_length = seq.replace(sequence="TTTT")
        self.assertIsNot(same_length.annotation, annotation)
        self.assertEqual(lines(same_length.annotation), lines(annotation))

    def test_from_standalone_sequence(self):
        annotation = annotation_of(interval("a", 2, 4, feature_id="x"))
        seq = Sequence("a", "ACGT", annotation=annotation)
        self.assertEqual(seq[1:].annotation["x"].sequence, "CGT")
        self.assertIs(seq.annotation, annotation)

    def test_amino_acids_renamed(self):
        self.assertFalse(hasattr(Sequence("a", "ATG"), "amino_acids"))
        with self.assertRaises(TypeError):
            Sequence("p", "MKLLE*").translate()


class CollectionEditTests(Quiet, TestCase):
    def setUp(self):
        self.coll = collection()

    def test_rename_updates_seqids(self):
        self.coll.rename_inplace(str.upper)
        self.assertEqual({iv.seqid for iv in self.coll.annotation}, {"CHR1", "CHR2"})
        self.assertEqual(len(self.coll["CHR1"].annotation), 6)

    def test_failed_rename_changes_nothing(self):
        with self.assertRaises(ValueError):
            self.coll.rename_inplace(lambda header: "x")
        with self.assertRaises(ZeroDivisionError):
            self.coll.modify_inplace(lambda header, sequence: (header.upper(), sequence[1 / 0 :]))
        self.assertEqual({iv.seqid for iv in self.coll.annotation}, {"chr1", "chr2"})

    def test_modify_inplace_length_change(self):
        with self.assertRaises(ValueError):
            self.coll.modify_inplace(lambda header, sequence: (header, sequence + "A"))
        self.assertEqual(self.coll["chr1"].sequence, CHR1)

    def test_setitem_keeps_intervals(self):
        self.coll["chr1"] = self.coll["chr1"].lowercase
        self.assertEqual(self.coll["chr1"].sequence, CHR1.lower())
        self.coll["chr1"] = self.coll["chr1"][0:30]
        self.coll["chr1"] = Sequence("chr1", "A" * 30)
        self.coll["chr1"] = "C" * 30
        self.assertEqual(len(self.coll["chr1"].annotation), 6)
        self.assertEqual(len(self.coll.annotation), 12)

    def test_setitem_raises(self):
        with self.assertRaises(ValueError):
            self.coll["chr1"] = "A" * 29
        with self.assertRaises(ValueError):
            self.coll["chr1"] = Sequence("chr1", "A" * 30, annotation=annotation_of(interval("chr1", 1, 2)))
        changed = self.coll["chr1"][0:30]
        changed.annotation.rename("g1", "x")
        with self.assertRaises(ValueError):
            self.coll["chr1"] = changed
        self.assertEqual(self.coll["chr1"].sequence, CHR1)
        self.coll["chr3"] = "ACGT"
        self.assertEqual(len(self.coll), 3)

    def test_setitem_without_intervals_may_change_length(self):
        coll = SequenceCollection([("a", "ACGT")])
        coll["a"] = "AC"
        self.assertEqual(coll["a"].sequence, "AC")

    def test_replace(self):
        self.coll.replace("chr1", Sequence("chr1", "ACG"), annotation=None)
        self.assertEqual(self.coll["chr1"].sequence, "ACG")
        self.assertEqual(len(self.coll.annotation), 6)
        new = Sequence("chr1", "ACGTA", annotation=annotation_of(interval("chr1", 1, 5, feature_id="n")))
        self.coll.replace("chr1", new)
        self.assertEqual(len(self.coll["chr1"].annotation), 1)
        self.assertIsNot(self.coll.annotation["n"], new.annotation["n"])
        self.assertEqual(self.coll.annotation["n"].sequence, "ACGTA")
        self.assertEqual(len(new.annotation), 1)
        other = annotation_of(interval("chr1", 2, 3, feature_id="o"))
        self.coll.replace("chr1", Sequence("chr1", "ACG"), annotation=other)
        self.assertEqual([iv.feature_id for iv in self.coll["chr1"].annotation], ["o"])

    def test_failed_replace_changes_nothing(self):
        with self.assertRaises(KeyError):
            self.coll.replace("chr9", Sequence("chr9", "A"))
        with self.assertRaises(ValueError):
            self.coll.replace("chr1", Sequence("chr1", "ACG"), annotation=annotation_of(interval("chr1", 1, 4)))
        with self.assertRaises(ValueError):
            self.coll.replace("chr1", Sequence("chr2", "ACG"))
        self.assertEqual(self.coll["chr1"].sequence, CHR1)
        self.assertEqual(len(self.coll.annotation), 12)

    def test_pop_copies(self):
        popped = self.coll.pop("chr1")
        self.assertEqual(len(popped.annotation), 6)
        self.assertIsNot(popped.annotation["g1"], self.coll.annotation["g1"])
        popped.annotation.add(interval("chr1", 1, 2))
        self.assertEqual(len(self.coll.annotation), 12)
        self.assertNotIn("chr1", self.coll.headers)

    def test_collection_transforms(self):
        for name in ("uppercase", "lowercase", "reverse_complement"):
            with self.subTest(name=name):
                new = getattr(self.coll, name)
                self.assertIsInstance(new, SequenceCollection)
                self.assertEqual(new.sequences, [getattr(seq, name).sequence for seq in self.coll])
                self.assertEqual(len(new.annotation), 12)
                self.assertIsNot(new.annotation, self.coll.annotation)
        self.assertEqual(self.coll.reverse_complement.annotation["g2"].strand, "+")

    def test_collection_transforms_without_annotation(self):
        for name in ("complement", "translate"):
            with self.subTest(name=name):
                with self.assertWarns(UserWarning):
                    new = self.coll.complement if name == "complement" else self.coll.translate()
                with self.assertRaises(ValueError):
                    _ = new.annotation
        self.assertEqual(SequenceCollection([("a", "ATGTAA")]).translate().alphabet, alphabets.AminoAcid)


class NewSequenceTests(TestCase):
    def setUp(self):
        self.coll = collection()
        self.new = Sequence("chr3", "ACGTACGT", annotation=annotation_of(interval("chr3", 2, 5, feature_id="n")))

    def test_new_header_adds_copies(self):
        self.coll["chr3"] = self.new
        self.assertEqual(self.coll.annotation["n"].sequence, "CGTA")
        self.assertIsNot(self.coll.annotation["n"], self.new.annotation["n"])
        other = collection()
        other.add(self.new)
        self.assertEqual(len(other.annotation), 13)

    def test_taken_name_raises(self):
        clash = Sequence("chr3", "ACGTACGT", annotation=annotation_of(interval("chr3", 2, 5, feature_id="g1")))
        with self.assertRaises(ValueError):
            self.coll.add(clash)
        self.assertNotIn("chr3", self.coll.headers)
        self.assertEqual(len(self.coll.annotation), 12)

    def test_constructor_and_add(self):
        coll = SequenceCollection([self.new, ("chr4", "AC")])
        self.assertEqual(coll.annotation["n"].sequence, "CGTA")
        combined = self.coll + coll
        self.assertEqual(len(combined.annotation), 13)
        self.assertEqual(len(self.coll.annotation), 12)

    def test_iloc_copies_selected(self):
        subset = self.coll.iloc[1]
        self.assertEqual(subset.headers, ["chr2"])
        self.assertEqual(len(subset.annotation), 6)
        self.assertIsNot(subset.annotation["g2"], self.coll.annotation["g2"])
        self.assertEqual(subset.annotation["g2"].sequence, "ATGGGGTAA")


class GtfSliceTests(TestCase):
    def test_slice_writes_gtf(self):
        gtf = (
            'chr1\tsrc\texon\t1\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            'chr1\tsrc\texon\t13\t21\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        )
        coll = SequenceCollection([("chr1", CHR1)], annotation=SequenceAnnotation.from_gtf(string=gtf))
        part = coll["chr1"][12:30]
        self.assertEqual(
            part.annotation.to_gtf(), 'chr1\tsrc\texon\t1\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        )
