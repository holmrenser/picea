"""Annotation identity (feature_id), selections, edits and GFF3 round-trip (specs/0.1.0.md, PR 2a-2)"""

import warnings
from copy import deepcopy
from unittest import TestCase

from picea import Ontology, SequenceAnnotation, SequenceInterval

# Canonical gene from the GFF3 specification: CDS lines share their ID
# https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md
CANONICAL_ROWS = """##gff-version 3.1.26
##sequence-region ctg123 1 1497228
ctg123 . gene 1000 9000 . + . ID=gene00001;Name=EDEN
ctg123 . TF_binding_site 1000 1012 . + . ID=tfbs00001;Parent=gene00001
ctg123 . mRNA 1050 9000 . + . ID=mRNA00001;Parent=gene00001;Name=EDEN.1
ctg123 . mRNA 1050 9000 . + . ID=mRNA00002;Parent=gene00001;Name=EDEN.2
ctg123 . mRNA 1300 9000 . + . ID=mRNA00003;Parent=gene00001;Name=EDEN.3
ctg123 . exon 1300 1500 . + . ID=exon00001;Parent=mRNA00003
ctg123 . exon 1050 1500 . + . ID=exon00002;Parent=mRNA00001,mRNA00002
ctg123 . exon 3000 3902 . + . ID=exon00003;Parent=mRNA00001,mRNA00003
ctg123 . exon 5000 5500 . + . ID=exon00004;Parent=mRNA00001,mRNA00002,mRNA00003
ctg123 . exon 7000 9000 . + . ID=exon00005;Parent=mRNA00001,mRNA00002,mRNA00003
ctg123 . CDS 1201 1500 . + 0 ID=cds00001;Parent=mRNA00001;Name=edenprotein.1
ctg123 . CDS 3000 3902 . + 0 ID=cds00001;Parent=mRNA00001;Name=edenprotein.1
ctg123 . CDS 5000 5500 . + 0 ID=cds00001;Parent=mRNA00001;Name=edenprotein.1
ctg123 . CDS 7000 7600 . + 0 ID=cds00001;Parent=mRNA00001;Name=edenprotein.1
ctg123 . CDS 1201 1500 . + 0 ID=cds00002;Parent=mRNA00002;Name=edenprotein.2
ctg123 . CDS 5000 5500 . + 0 ID=cds00002;Parent=mRNA00002;Name=edenprotein.2
ctg123 . CDS 7000 7600 . + 0 ID=cds00002;Parent=mRNA00002;Name=edenprotein.2
ctg123 . CDS 3301 3902 . + 0 ID=cds00003;Parent=mRNA00003;Name=edenprotein.3
ctg123 . CDS 5000 5500 . + 1 ID=cds00003;Parent=mRNA00003;Name=edenprotein.3
ctg123 . CDS 7000 7600 . + 1 ID=cds00003;Parent=mRNA00003;Name=edenprotein.3
ctg123 . CDS 3391 3902 . + 0 ID=cds00004;Parent=mRNA00003;Name=edenprotein.4
ctg123 . CDS 5000 5500 . + 1 ID=cds00004;Parent=mRNA00003;Name=edenprotein.4
ctg123 . CDS 7000 7600 . + 1 ID=cds00004;Parent=mRNA00003;Name=edenprotein.4
"""
CANONICAL = "".join(
    line if line.startswith("#") else "\t".join(line.split(" ")) for line in CANONICAL_ROWS.splitlines(True)
)


def row(attributes, interval_type="gene", start=1, end=9, strand="+", seqid="c", phase="."):
    return f"{seqid}\tx\t{interval_type}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}\n"


def read(gff):
    """Read GFF, returning the annotation and the warning messages"""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ann = SequenceAnnotation.from_gff(string=gff)
    return ann, [str(w.message) for w in caught]


def read_quietly(gff):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return SequenceAnnotation.from_gff(string=gff)


def ids(selection):
    return [interval.feature_id for interval in selection]


# a small gene model: g -> t1, t2 -> exons; e2 is shared by t1 and t2
MODEL = (
    row("ID=g", "gene", 1, 90)
    + row("ID=t1;Parent=g", "mRNA", 1, 90)
    + row("ID=t2;Parent=g", "mRNA", 1, 50)
    + row("ID=e1;Parent=t1", "exon", 1, 10)
    + row("ID=e2;Parent=t1,t2", "exon", 20, 30)
    + row("Parent=t1", "exon", 80, 90)
)


class MultiLineFeatureTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(CANONICAL)

    def test_one_element_per_line(self):
        self.assertEqual(len(self.ann), 23)

    def test_round_trip_with_headers(self):
        self.assertEqual(self.ann.to_gff(), CANONICAL)

    def test_feature_id(self):
        cds = self.ann.select(feature_id="cds00001")
        self.assertEqual(len(cds), 4)
        self.assertEqual([iv.start for iv in cds], [1201, 3000, 5000, 7000])
        self.assertEqual({iv.feature_id for iv in cds}, {"cds00001"})

    def test_lookup_of_multi_line_feature_raises(self):
        self.assertIn("cds00001", self.ann)
        with self.assertRaisesRegex(ValueError, "select"):
            self.ann["cds00001"]

    def test_lookup(self):
        self.assertEqual(self.ann["gene00001"].name, ["EDEN"])
        self.assertNotIn("nothing", self.ann)
        with self.assertRaises(KeyError):
            self.ann["nothing"]

    def test_children_of_multi_line_parent(self):
        mrna = self.ann["mRNA00001"]
        self.assertEqual(len(mrna.children), 8)
        self.assertEqual(ids(mrna.children).count("cds00001"), 4)

    def test_parent_links_to_every_line(self):
        gff = row("ID=c", start=1, end=5) + row("ID=c", start=7, end=9) + row("ID=x;Parent=c", "exon")
        ann = read_quietly(gff)
        self.assertEqual(len(ann["x"].parents), 2)
        self.assertEqual(ann["x"].parent_ids, ["c"])
        self.assertEqual(ann.to_gff(), gff)

    def test_duplicate_id_and_real_suffix(self):
        gff = row("ID=c", start=1) + row("ID=c", start=2) + row("ID=c_1", start=3)
        ann = read_quietly(gff)
        self.assertEqual(ann.to_gff(), gff)
        self.assertEqual(len(ann.select(feature_id="c")), 2)
        self.assertEqual(ann["c_1"].start, 3)


class UnnamedTests(TestCase):
    def test_unnamed_lines_stay_unnamed(self):
        ann = read_quietly(MODEL)
        unnamed = ann.select(feature_id=None)
        self.assertEqual(len(unnamed), 1)
        (exon,) = unnamed
        self.assertIsNone(exon.feature_id)
        self.assertNotIn("ID", exon.attributes)
        self.assertEqual(ann.to_gff(), MODEL)
        self.assertEqual(len(ann["t1"].children), 3)
        self.assertNotIn(None, ann)


class MalformedGffTests(TestCase):
    def assert_round_trip(self, gff, n_warnings=1):
        ann, messages = read(gff)
        self.assertEqual(len(messages), n_warnings, messages)
        self.assertEqual(ann.to_gff(), gff)
        return ann, messages

    def test_two_ids(self):
        ann, _ = self.assert_round_trip(row("ID=a,b"))
        (iv,) = ann
        self.assertEqual(iv.feature_id, "a")
        self.assertEqual(iv.attributes["ID"], ("a", "b"))
        self.assertIn("a", ann)
        self.assertNotIn("b", ann)

    def test_unknown_parent(self):
        ann, messages = self.assert_round_trip(row("ID=a") + row("ID=b;Parent=a,x", "exon"))
        self.assertRegex(messages[0], "Parent")
        self.assertEqual(ann["b"].parent_ids, ["a", "x"])
        self.assertEqual(ids(ann["b"].parents), ["a"])

    def test_cycle(self):
        ann, messages = self.assert_round_trip(row("ID=a;Parent=b") + row("ID=b;Parent=a"))
        self.assertRegex(messages[0], "cycle")
        self.assertEqual(ids(ann["a"].parents), ["b"])
        self.assertEqual(ids(ann["b"].parents), [])
        self.assertEqual(ann["b"].parent_ids, ["a"])

    def test_self_parent(self):
        ann, _ = self.assert_round_trip(row("ID=a;Parent=a"))
        self.assertEqual(len(ann["a"].parents), 0)

    def test_invalid_strand_and_phase(self):
        self.assert_round_trip(row("ID=a", strand="x"))
        self.assert_round_trip(row("ID=a", phase="5"))
        self.assert_round_trip(row("ID=a", strand="?"), n_warnings=0)

    def test_start_after_end(self):
        ann, _ = self.assert_round_trip(row("ID=a", start=9, end=1))
        self.assertEqual((ann["a"].start, ann["a"].end), (9, 1))

    def test_non_numeric_start_raises(self):
        with self.assertRaises(ValueError):
            read(row("ID=a", start="x"))

    def test_shared_id_with_different_columns(self):
        for other in (
            row("ID=a", seqid="d"),
            row("ID=a", "mRNA"),
            row("ID=a", strand="-"),
            row("ID=a;Parent=p"),
        ):
            with self.subTest(other=other):
                gff = row("ID=p", "region") + row("ID=a") + other
                ann, messages = self.assert_round_trip(gff)
                self.assertRegex(messages[0], "differ")
                self.assertEqual(len(ann.select(feature_id="a")), 2)

    def test_fasta_is_dropped(self):
        gff = "##gff-version 3\n" + row("ID=a") + "##FASTA\n>c\nACGT\n"
        ann, messages = read(gff)
        self.assertEqual(ann.to_gff(), "##gff-version 3\n" + row("ID=a"))
        self.assertEqual(len(messages), 1, messages)
        self.assertRegex(messages[0], "round-trip")


class CommentTests(TestCase):
    def setUp(self):
        # two genes separated by ###, with comments in between and at the end
        self.gff = (
            "##gff-version 3\n"
            + row("ID=g1", start=1, end=50)
            + row("ID=e1;Parent=g1", "exon", 1, 50)
            + "###\n# second gene\n"
            + row("ID=g2", start=60, end=90)
            + row("ID=e2;Parent=g2", "exon", 60, 90)
            + "# end\n"
        )
        self.ann = read_quietly(self.gff)

    def test_round_trip(self):
        self.assertEqual(self.ann.to_gff(), self.gff)
        self.assertEqual(self.ann.copy().to_gff(), self.gff)

    def test_pop_moves_comments_to_the_next_line(self):
        self.ann.pop("e2")
        self.ann.pop("g2")
        self.assertEqual(
            self.ann.to_gff(),
            self.gff.replace(row("ID=g2", start=60, end=90), "").replace(row("ID=e2;Parent=g2", "exon", 60, 90), ""),
        )

    def test_added_lines_go_after_trailing_comments(self):
        self.ann.add(
            SequenceInterval(feature_id="g3", seqid="c", source="x", interval_type="gene", start=95, end=99, strand="+")
        )
        self.assertTrue(self.ann.to_gff().endswith("# end\n" + row("ID=g3", start=95, end=99)))

    def test_broken_sync_directive_is_left_out(self):
        self.ann.add(
            SequenceInterval(seqid="c", source="x", interval_type="exon", start=5, end=9, strand="+", parents="g1")
        )
        gff = self.ann.to_gff()
        self.assertNotIn("###", gff)
        self.assertIn("# second gene", gff)

    def test_selection(self):
        exons = self.ann.select(interval_type="exon")
        self.assertEqual(
            exons.to_gff(),
            "##gff-version 3\n" + row("ID=e1;Parent=g1", "exon", 1, 50) + row("ID=e2;Parent=g2", "exon", 60, 90),
        )
        genes = self.ann.select(interval_type="gene")
        self.assertIn("###\n# second gene\n", genes.to_gff())


class ItemAssignmentTests(TestCase):
    def test_no_item_assignment(self):
        ann = read_quietly(MODEL)
        with self.assertRaises(TypeError):
            ann["x"] = SequenceInterval(feature_id="x")

    def test_feature_id_is_read_only(self):
        ann = read_quietly(MODEL)
        with self.assertRaises(AttributeError):
            ann["g"].feature_id = "x"
        with self.assertRaises(AttributeError):
            ann["t1"].parent_ids = ["t2"]


class SelectTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL + row("ID=r", "repeat", 1, 90, strand="-", seqid="d"))

    def test_and(self):
        self.assertEqual(ids(self.ann.select(interval_type="mRNA", start=1)), ["t1", "t2"])
        self.assertEqual(ids(self.ann.select(interval_type="mRNA", end=50)), ["t2"])
        self.assertEqual(ids(self.ann.select(seqid="d", strand="-")), ["r"])
        self.assertEqual(len(self.ann.select()), len(self.ann))

    def test_empty(self):
        empty = self.ann.select(interval_type="CDS")
        self.assertEqual(len(empty), 0)
        self.assertIsInstance(empty, SequenceAnnotation)

    def test_unknown_keyword_raises(self):
        with self.assertRaises(TypeError):
            self.ann.select(type="gene")


class RenameTests(TestCase):
    def test_rename(self):
        ann = read_quietly(MODEL)
        ann.rename("t1", "transcript1")
        self.assertNotIn("t1", ann)
        self.assertEqual(ann["e1"].parent_ids, ["transcript1"])
        self.assertEqual(ann["e2"].parent_ids, ["transcript1", "t2"])
        self.assertEqual(ids(ann["transcript1"].children), ["e1", "e2", None])
        self.assertEqual(ann.to_gff(), MODEL.replace("t1", "transcript1"))

    def test_rename_multi_line_feature(self):
        ann = read_quietly(CANONICAL)
        ann.rename("cds00001", "cds1")
        self.assertEqual(len(ann.select(feature_id="cds1")), 4)
        self.assertEqual(ann.to_gff(), CANONICAL.replace("cds00001", "cds1"))

    def test_rename_raises(self):
        gff = MODEL + row("ID=s", "gene") + row("ID=s", "mRNA")
        ann, _ = read(gff)
        for old, new, error in (
            ("t1", "t2", ValueError),  # taken
            ("t1", "e1", ValueError),  # taken
            ("s", "z", ValueError),  # several types
            ("nothing", "z", KeyError),
            ("t1", "", ValueError),
            ("t1", None, TypeError),
        ):
            with self.subTest(old=old, new=new), self.assertRaises(error):
                ann.rename(old, new)
            self.assertEqual(ann.to_gff(), gff)

    def test_rename_links_waiting_children(self):
        ann, _ = read(row("ID=a") + row("ID=b;Parent=x", "exon"))
        ann.rename("a", "x")
        self.assertEqual(ids(ann["x"].children), ["b"])


class CycleTests(TestCase):
    def setUp(self):
        # a waits for its parent x; b is a child of a
        self.gff = row("ID=a;Parent=x") + row("ID=b;Parent=a", "exon")
        self.ann, _ = read(self.gff)

    def test_rename_closing_a_cycle_raises(self):
        with self.assertRaisesRegex(ValueError, "cycle"):
            self.ann.rename("b", "x")
        self.assertEqual(self.ann.to_gff(), self.gff)
        self.assertEqual(ids(self.ann["a"].children), ["b"])

    def test_add_closing_a_cycle_raises(self):
        with self.assertRaisesRegex(ValueError, "cycle"):
            self.ann.add(SequenceInterval(feature_id="x", seqid="c", interval_type="gene", parents="b"))
        self.assertEqual(self.ann.to_gff(), self.gff)
        self.assertEqual(len(self.ann), 2)


class SetFeatureIdTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_name_a_line(self):
        (exon,) = self.ann.select(feature_id=None)
        self.ann.set_feature_id(exon, "e3")
        self.assertIs(self.ann["e3"], exon)
        self.assertEqual(exon.attributes["ID"], ("e3",))

    def test_rename_a_line(self):
        self.ann.set_feature_id(self.ann["t2"], "x")
        self.assertEqual(self.ann["e2"].parent_ids, ["t1", "x"])

    def test_unname_a_leaf(self):
        e1 = self.ann["e1"]
        self.ann.set_feature_id(e1, None)
        self.assertIsNone(e1.feature_id)
        self.assertNotIn("e1", self.ann)
        self.assertNotIn("ID", e1.attributes)

    def test_unname_a_parent_raises(self):
        with self.assertRaisesRegex(ValueError, "children"):
            self.ann.set_feature_id(self.ann["t1"], None)
        self.assertEqual(self.ann.to_gff(), MODEL)

    def test_taken_raises(self):
        with self.assertRaises(ValueError):
            self.ann.set_feature_id(self.ann["e1"], "t1")
        self.assertEqual(self.ann.to_gff(), MODEL)

    def test_line_of_multi_line_feature_raises(self):
        ann = read_quietly(CANONICAL)
        cds = ann.select(feature_id="cds00001").elements[0]
        with self.assertRaises(ValueError):
            ann.set_feature_id(cds, "x")
        self.assertEqual(ann.to_gff(), CANONICAL)

    def test_separate_types_sharing_a_name(self):
        ann, _ = read(row("ID=s", "gene") + row("ID=s;Parent=s", "mRNA") + row("ID=e;Parent=s", "exon"))
        gene = ann.select(feature_id="s", interval_type="gene").elements[0]
        mrna = ann.select(feature_id="s", interval_type="mRNA").elements[0]
        ann.set_feature_id(mrna, "t")
        self.assertEqual(mrna.parent_ids, ["s"])
        self.assertEqual(ann["e"].parent_ids, ["s", "t"])
        self.assertEqual(ids(gene.children), ["t", "e"])

    def test_element_of_another_annotation_raises(self):
        other = read_quietly(MODEL)
        with self.assertRaises(KeyError):
            self.ann.set_feature_id(other["e1"], "x")


class AddTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_add(self):
        exon = SequenceInterval(feature_id="e4", seqid="c", interval_type="exon", start=40, end=45, parents=["t2"])
        self.ann.add(exon)
        self.assertIs(self.ann["e4"], exon)
        self.assertEqual(ids(self.ann["t2"].children), ["e2", "e4"])
        self.assertEqual(self.ann.to_gff().splitlines()[-1].split("\t")[-1], "ID=e4;Parent=t2")

    def test_add_unnamed(self):
        self.ann.add(SequenceInterval(seqid="c", interval_type="exon", start=40, end=45, parents="t2"))
        self.assertEqual(len(self.ann.select(feature_id=None)), 2)

    def test_add_line_of_existing_feature(self):
        ann = read_quietly(row("ID=c", start=1, end=5) + row("ID=x;Parent=c", "exon"))
        ann.add(SequenceInterval(feature_id="c", seqid="c", interval_type="gene", start=7, end=9, strand="+"))
        self.assertEqual(len(ann["x"].parents), 2)

    def test_add_raises(self):
        added = self.ann["e1"]
        for element, error in (
            (SequenceInterval(feature_id="x", parents=["nothing"]), KeyError),
            (SequenceInterval(feature_id="t1", seqid="c", interval_type="exon", strand="+"), ValueError),
            (SequenceInterval(feature_id="t1", seqid="c", interval_type="mRNA", strand="+"), ValueError),
            (added, ValueError),
            ("x", TypeError),
        ):
            with self.subTest(element=element), self.assertRaises(error):
                self.ann.add(element)
            self.assertEqual(self.ann.to_gff(), MODEL)

    def test_add_links_waiting_children(self):
        ann, _ = read(row("ID=b;Parent=x", "exon"))
        ann.add(SequenceInterval(feature_id="x", seqid="c", interval_type="gene", start=1, end=9))
        self.assertEqual(ids(ann["x"].children), ["b"])


class PopTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_pop_leaf(self):
        e1 = self.ann.pop("e1")
        self.assertNotIn("e1", self.ann)
        self.assertEqual(len(self.ann), 5)
        self.assertEqual(ids(self.ann["t1"].children), ["e2", None])
        self.ann.add(e1)
        self.assertEqual(ids(self.ann["t1"].children), ["e2", None, "e1"])

    def test_pop_by_element(self):
        (exon,) = self.ann.select(feature_id=None)
        self.assertIs(self.ann.pop(exon), exon)
        self.assertEqual(len(self.ann), 5)

    def test_orphans_raise(self):
        with self.assertRaisesRegex(ValueError, "e1"):
            self.ann.pop("t1")
        self.assertEqual(self.ann.to_gff(), MODEL)

    def test_child_with_other_parent_loses_link(self):
        self.ann.pop("e1")
        self.ann.pop(self.ann.select(feature_id=None).elements[0])
        self.ann.pop("t1")
        self.assertEqual(self.ann["e2"].parent_ids, ["t2"])
        self.assertEqual(ids(self.ann["g"].descendants), ["t2", "e2"])

    def test_pop_raises(self):
        ann = read_quietly(CANONICAL)
        with self.assertRaises(ValueError):
            ann.pop("cds00001")
        with self.assertRaises(KeyError):
            ann.pop("nothing")
        self.assertEqual(ann.to_gff(), CANONICAL)


class SelectionTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_selections_hold_the_same_elements(self):
        exons = self.ann.select(interval_type="exon")
        self.assertIs(exons["e1"], self.ann["e1"])
        self.assertIs(self.ann.filter(lambda iv: iv.start == 1)["g"], self.ann["g"])
        self.assertIs(self.ann.groupby(lambda iv: iv.interval_type)["gene"]["g"], self.ann["g"])
        self.assertIs(self.ann["g"].children["t1"], self.ann["t1"])

    def test_chaining(self):
        exons = self.ann["g"].descendants.select(interval_type="exon").filter(lambda iv: iv.start > 1)
        self.assertEqual(ids(exons), ["e2", None])

    def test_edits_go_to_the_owner(self):
        exons = self.ann.select(interval_type="exon")
        exons.rename("e1", "x")
        self.assertIn("x", self.ann)
        self.assertIn("x", exons)
        exons.set_feature_id(exons["x"], "y")
        self.assertEqual(self.ann["t1"].children.elements[0].feature_id, "y")

    def test_add_and_pop_raise(self):
        exons = self.ann.select(interval_type="exon")
        with self.assertRaises(TypeError):
            exons.add(SequenceInterval(feature_id="x"))
        with self.assertRaises(TypeError):
            exons.pop("e1")
        self.assertEqual(self.ann.to_gff(), MODEL)

    def test_membership_is_fixed(self):
        exons = self.ann.select(interval_type="exon")
        self.ann.add(SequenceInterval(feature_id="e4", seqid="c", interval_type="exon", parents="t2"))
        self.assertNotIn("e4", exons)
        self.assertEqual(len(exons), 3)

    def test_removed_element(self):
        exons = self.ann.select(interval_type="exon")
        self.ann.pop("e1")
        with self.assertRaisesRegex(KeyError, "removed"):
            exons["e1"]
        self.assertEqual(ids(exons), ["e2", None])
        self.assertEqual(len(exons), 2)

    def test_lookup_in_selection(self):
        exons = self.ann.select(interval_type="exon")
        self.assertNotIn("g", exons)
        with self.assertRaises(KeyError):
            exons["g"]

    def test_write_selection(self):
        exons = self.ann.select(interval_type="exon")
        self.assertEqual(exons.to_gff(), "".join(MODEL.splitlines(True)[3:]))


class CopyTests(TestCase):
    def test_copy(self):
        ann = read_quietly("##gff-version 3\n" + MODEL)
        new = ann.copy()
        self.assertEqual(new.to_gff(), ann.to_gff())
        new.rename("t1", "x")
        new["e1"]["Note"] = "changed"
        self.assertIn("t1", ann)
        self.assertNotIn("Note", ann["e1"].attributes)
        self.assertIsNot(new["g"], ann["g"])
        self.assertIs(new["g"].children["x"], new["x"])

    def test_copy_of_selection_raises(self):
        ann = read_quietly(MODEL)
        with self.assertRaises(TypeError):
            ann.select(interval_type="exon").copy()

    def test_deepcopy_of_element_is_detached(self):
        ann = read_quietly(MODEL)
        new = deepcopy(ann["e1"])
        self.assertEqual(new.parent_ids, ["t1"])
        ann.add(new)
        self.assertEqual(len(ann.select(feature_id="e1")), 2)


class OntologyRenameTests(TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(
            string="format-version: 1.2\n\n[Term]\nid: A:1\nname: one\n\n[Term]\nid: A:2\nname: two\n"
            "is_a: A:1 ! one\n\n[Term]\nid: A:3\nname: three\nrelationship: part_of A:1 ! one\n"
        )

    def test_rename(self):
        self.ontology.rename("A:1", "A:5")
        self.assertNotIn("A:1", self.ontology)
        self.assertEqual(self.ontology["A:5"]["id"], ("A:5",))
        self.assertEqual(self.ontology["A:2"]["is_a"], ("A:5 ! one",))
        self.assertEqual(self.ontology["A:3"]["relationship"], ("part_of A:5 ! one",))
        self.assertEqual([term.ID for term in self.ontology["A:5"].children], ["A:2", "A:3"])

    def test_rename_raises(self):
        with self.assertRaises(ValueError):
            self.ontology.rename("A:1", "A:2")
        with self.assertRaises(KeyError):
            self.ontology.rename("A:9", "A:8")
        self.assertIn("A:1", self.ontology)

    def test_id_is_read_only(self):
        with self.assertRaises(AttributeError):
            self.ontology["A:1"].ID = "A:5"
