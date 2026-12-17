"""Traversal and edits: direct links, set_parents, set_children, replace (specs/0.1.0.md, PR 2b)"""

from unittest import TestCase

from feature_tests import CANONICAL, MODEL, ids, read_quietly, row
from gtf_json_tests import ENSEMBL, EQUAL_IDS, gtf_quietly, tabs

from picea import Ontology, OntologyTerm, SequenceAnnotation, SequenceInterval

OBO = (
    "format-version: 1.2\n\n[Term]\nid: A:1\nname: one\n\n[Term]\nid: A:2\nname: two\nis_a: A:1 ! one\n\n"
    "[Term]\nid: A:3\nname: three\nrelationship: part_of A:1 ! one\nrelationship: regulates A:2 ! two\n"
)

# two genes, for moving transcripts between them
TWO_GENES = tabs(
    """c src gene 1 90 . + . gene_id "G1";
c src transcript 1 90 . + . gene_id "G1"; transcript_id "T1";
c src exon 1 10 . + . gene_id "G1"; transcript_id "T1"; exon_number "1";
c src transcript 1 50 . + . gene_id "G1"; transcript_id "T2";
c src gene 100 190 . + . gene_id "G2";
"""
)


def exon(ann, start):
    (interval,) = ann.select(interval_type="exon", start=start)
    return interval


class Unchanged:
    """Assert that a failed edit raises and changes nothing"""

    def assert_unchanged(self, ann, error, edit, *args):
        before = self.state(ann)
        with self.assertRaises(error):
            edit(*args)
        self.assertEqual(self.state(ann), before)

    @staticmethod
    def state(ann):
        # GFF3 can't hold a gene and a transcript with the same ID
        return ann.to_gtf() if any(line._read_from_gtf for line in ann) else ann.to_gff()


class TraversalTests(TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_direct(self):
        self.assertEqual(ids(self.ann["g"].children), ["t1", "t2"])
        self.assertEqual(ids(self.ann["e2"].parents), ["t1", "t2"])
        self.assertEqual(ids(self.ann["g"].parents), [])

    def test_transitive(self):
        self.assertEqual(ids(self.ann["g"].descendants), ["t1", "e1", "e2", None, "t2"])
        self.assertEqual(ids(self.ann["e2"].ancestors), ["t1", "g", "t2"])

    def test_selections(self):
        children = self.ann["g"].children
        self.assertIsInstance(children, SequenceAnnotation)
        self.assertIs(children["t1"], self.ann["t1"])
        self.assertIsInstance(self.ann["g"].descendants, SequenceAnnotation)

    def test_ids(self):
        self.assertEqual(self.ann["g"].child_ids, ["t1", "t2"])
        self.assertEqual(self.ann["t1"].child_ids, ["e1", "e2"])
        self.assertEqual(self.ann["e2"].parent_ids, ["t1", "t2"])
        ann = read_quietly(CANONICAL)
        self.assertEqual(ann["mRNA00001"].child_ids, ["exon00002", "exon00003", "exon00004", "exon00005", "cds00001"])

    def test_parent_ids_include_unresolved(self):
        from feature_tests import read

        ann, _ = read(row("ID=a") + row("ID=b;Parent=a,x"))
        self.assertEqual(ann["b"].parent_ids, ["a", "x"])
        self.assertEqual(ids(ann["b"].parents), ["a"])
        self.assertEqual(ann["b"]["Parent"], ("a", "x"))

    def test_parent_is_removed(self):
        self.assertFalse(hasattr(self.ann["t1"], "parent"))

    def test_ontology(self):
        ontology = Ontology.from_obo(string=OBO + "\n[Term]\nid: A:4\nis_a: A:2 ! two\n")
        self.assertEqual([term.ID for term in ontology["A:1"].children], ["A:2", "A:3"])
        self.assertEqual([term.ID for term in ontology["A:1"].descendants], ["A:2", "A:4", "A:3"])
        self.assertEqual([term.ID for term in ontology["A:4"].ancestors], ["A:2", "A:1"])
        self.assertEqual(ontology["A:4"].parent_ids, ["A:2"])


class SetParentsTests(Unchanged, TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_by_name(self):
        self.ann.set_parents("e1", ["t2"])
        self.assertEqual(self.ann["e1"].parent_ids, ["t2"])
        self.assertEqual(self.ann["t1"].child_ids, ["e2"])
        self.assertEqual(self.ann["t2"].child_ids, ["e2", "e1"])
        self.assertIn(row("ID=e1;Parent=t2", "exon", 1, 10), self.ann.to_gff())

    def test_by_element_and_mixed(self):
        unnamed = exon(self.ann, 80)
        self.ann.set_parents(unnamed, [self.ann["t2"], "t1"])
        self.assertEqual(unnamed.parent_ids, ["t2", "t1"])
        self.assertEqual(ids(unnamed.parents), ["t2", "t1"])

    def test_detach(self):
        self.ann.set_parents("t2", [])
        self.assertEqual(self.ann["t2"].parent_ids, [])
        self.assertEqual(self.ann["g"].child_ids, ["t1"])
        self.assertIn(row("ID=t2", "mRNA", 1, 50), self.ann.to_gff())

    def test_multi_line_feature(self):
        ann = read_quietly(CANONICAL)
        ann.set_parents("cds00001", ["mRNA00002"])
        self.assertEqual([line.parent_ids for line in ann.select(feature_id="cds00001")], [["mRNA00002"]] * 4)
        self.assertNotIn("cds00001", ann["mRNA00001"].child_ids)
        (line, *_) = ann.select(feature_id="cds00002")
        self.assert_unchanged(ann, ValueError, ann.set_parents, line, ["mRNA00001"])

    def test_parent_with_several_lines(self):
        ann = read_quietly(CANONICAL)
        ann.set_parents("exon00001", ["cds00001"])
        self.assertEqual(len(ann["exon00001"].parents), 4)
        self.assertIn("Parent=cds00001\n", ann.to_gff())

    def test_raises(self):
        ann = self.ann
        self.assert_unchanged(ann, KeyError, ann.set_parents, "e1", ["nope"])
        self.assert_unchanged(ann, KeyError, ann.set_parents, "nope", ["t1"])
        self.assert_unchanged(ann, ValueError, ann.set_parents, "e1", [exon(ann, 80)])
        self.assert_unchanged(ann, ValueError, ann.set_parents, "g", ["e1"])
        self.assert_unchanged(ann, ValueError, ann.set_parents, "g", ["g"])
        self.assert_unchanged(ann, TypeError, ann.set_parents, "e1", [1])
        self.assert_unchanged(ann, TypeError, ann.set_parents, "e1", "t2")
        other = read_quietly(MODEL)
        self.assert_unchanged(ann, KeyError, ann.set_parents, "e1", [other["t2"]])
        self.assert_unchanged(ann, KeyError, ann.set_parents, other["e1"], ["t2"])

    def test_name_shared_by_several_types_raises(self):
        ann = gtf_quietly(EQUAL_IDS)
        (transcript,) = ann.select(interval_type="transcript")
        first = exon(ann, 1)
        self.assert_unchanged(ann, ValueError, ann.set_parents, first, ["g"])
        self.assert_unchanged(ann, ValueError, ann.set_parents, "g", [])

    def test_through_selection(self):
        exons = self.ann.select(interval_type="exon")
        exons.set_parents("e1", ["t2"])
        self.assertEqual(self.ann["e1"].parent_ids, ["t2"])

    def test_waiting_children_unaffected(self):
        from feature_tests import read

        ann, _ = read(MODEL + row("ID=x;Parent=later", "exon"))
        ann.set_parents("e1", ["t2"])
        self.assertEqual(ann["x"].parent_ids, ["later"])


class SetChildrenTests(Unchanged, TestCase):
    def setUp(self):
        self.ann = read_quietly(MODEL)

    def test_set_children(self):
        self.ann.set_children("t2", ["e1", "e2"])
        self.assertEqual(self.ann["e1"].parent_ids, ["t1", "t2"])
        self.assertEqual(sorted(self.ann["t2"].child_ids), ["e1", "e2"])

    def test_other_children_lose_the_link(self):
        self.ann.set_children("t2", ["e1"])
        self.assertEqual(self.ann["e2"].parent_ids, ["t1"])
        self.assertEqual(self.ann["t2"].child_ids, ["e1"])

    def test_unnamed_child_by_element(self):
        unnamed = exon(self.ann, 80)
        self.ann.set_children("t2", [unnamed, "e2"])
        self.assertEqual(unnamed.parent_ids, ["t1", "t2"])

    def test_orphans_raise(self):
        with self.assertRaisesRegex(ValueError, "e1"):
            self.ann.set_children("t1", ["e2"])
        self.assert_unchanged(self.ann, ValueError, self.ann.set_children, "t1", [])

    def test_raises(self):
        ann = self.ann
        self.assert_unchanged(ann, ValueError, ann.set_children, exon(ann, 80), ["e1"])
        self.assert_unchanged(ann, ValueError, ann.set_children, "e1", ["g"])
        self.assert_unchanged(ann, ValueError, ann.set_children, "t1", ["t1", "e1", "e2", exon(ann, 80)])
        self.assert_unchanged(ann, KeyError, ann.set_children, "t2", ["nope"])
        self.assert_unchanged(ann, TypeError, ann.set_children, "t2", [None])

    def test_multi_line_child(self):
        ann = read_quietly(CANONICAL)
        ann.set_children("mRNA00002", ["exon00002", "exon00004", "exon00005", "cds00002", "cds00001"])
        self.assertEqual(
            [line.parent_ids for line in ann.select(feature_id="cds00001")], [["mRNA00001", "mRNA00002"]] * 4
        )
        (line, *_) = ann.select(feature_id="cds00001")
        self.assert_unchanged(ann, ValueError, ann.set_children, "mRNA00003", [line])


class GtfEditTests(Unchanged, TestCase):
    def test_move_exon(self):
        ann = gtf_quietly(ENSEMBL)
        moved = exon(ann, 500)
        ann.set_parents(moved, ["T2"])
        self.assertIn('gene_id "G1"; transcript_id "T2"; exon_number "2";', ann.to_gtf())
        again = gtf_quietly(ann.to_gtf())
        self.assertEqual(len(again["T2"].children), 2)

    def test_move_transcript(self):
        ann = gtf_quietly(TWO_GENES)
        ann.set_parents("T1", ["G2"])
        gtf = ann.to_gtf()
        self.assertIn('gene_id "G2"; transcript_id "T1";\n', gtf)
        self.assertIn('gene_id "G2"; transcript_id "T1"; exon_number "1";', gtf)
        self.assertEqual(ids(gtf_quietly(gtf)["G2"].descendants), ["T1", None])

    def test_set_children(self):
        ann = gtf_quietly(TWO_GENES)
        ann.set_parents("T2", [])
        ann.set_children("G2", ["T2"])
        self.assertIn('gene_id "G2"; transcript_id "T2";', ann.to_gtf())

    def test_exon_under_gene(self):
        ann = gtf_quietly(TWO_GENES)
        ann.set_parents(exon(ann, 1), ["G2"])
        self.assertIn('gene_id "G2"; exon_number "1";', ann.to_gtf())

    def test_detach_transcript(self):
        ann = gtf_quietly(TWO_GENES)
        ann.set_parents("T2", [])
        self.assertIn('transcript_id "T2";\n', ann.to_gtf())
        self.assertNotIn('gene_id "G1"; transcript_id "T2"', ann.to_gtf())

    def test_what_gtf_can_not_hold_raises(self):
        ann = gtf_quietly(TWO_GENES)
        self.assert_unchanged(ann, ValueError, ann.set_parents, "G2", ["G1"])
        self.assert_unchanged(ann, ValueError, ann.set_parents, "T2", ["T1"])
        self.assert_unchanged(ann, ValueError, ann.set_parents, exon(ann, 1), ["T1", "T2"])
        self.assert_unchanged(ann, ValueError, ann.set_children, "T2", [exon(ann, 1)])
        self.assert_unchanged(ann, ValueError, ann.set_children, "G2", ["T2"])

    def test_copy_after_relink(self):
        ann = gtf_quietly(EQUAL_IDS)
        (gene,) = ann.select(interval_type="gene")
        ann.set_parents(exon(ann, 80), [gene])
        self.assertEqual(ann.copy().to_gtf(), ann.to_gtf())

    def test_element_picks_the_line(self):
        ann = gtf_quietly(EQUAL_IDS)
        (gene,) = ann.select(interval_type="gene")
        (transcript,) = ann.select(interval_type="transcript")
        ann.set_parents(exon(ann, 80), [gene])
        self.assertEqual(ids(exon(ann, 80).parents), ["g"])
        self.assertIs(exon(ann, 80).parents.elements[0], gene)
        self.assertEqual(len(transcript.children), 1)
        self.assertEqual(exon(ann, 80).to_gtf_line().split("\t")[8], 'gene_id "g";')


class OntologyEditTests(Unchanged, TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(string=OBO)

    def test_set_parents(self):
        self.ontology.set_parents("A:3", ["A:1", "A:2"])
        term = self.ontology["A:3"]
        self.assertEqual(term.parent_ids, ["A:1", "A:2"])
        self.assertEqual(term["relationship"], ("part_of A:1 ! one", "regulates A:2 ! two"))
        self.assertEqual(term["is_a"], ("A:2 ! two",))

    def test_removed_parent(self):
        self.ontology.set_parents("A:2", [])
        self.assertNotIn("is_a", self.ontology["A:2"].attributes)
        self.ontology.set_parents("A:3", [])
        self.assertEqual(self.ontology["A:3"]["relationship"], ("regulates A:2 ! two",))

    def test_set_children(self):
        self.ontology.set_children("A:2", ["A:3"])
        self.assertEqual(self.ontology["A:3"].parent_ids, ["A:1", "A:2"])
        self.assertEqual(self.ontology["A:3"]["is_a"], ("A:2 ! two",))
        with self.assertRaisesRegex(ValueError, "A:3"):
            Ontology.from_obo(string=OBO).set_children("A:1", ["A:2"])

    def test_cycle_raises(self):
        with self.assertRaises(ValueError):
            self.ontology.set_parents("A:1", ["A:2"])
        self.assertEqual(self.ontology["A:1"].parent_ids, [])

    def test_no_item_assignment(self):
        with self.assertRaises(TypeError):
            self.ontology["A:4"] = OntologyTerm("A:4")
        self.assertNotIn("A:4", self.ontology)

    def test_parser_renames_duplicates(self):
        with self.assertWarns(UserWarning):
            ontology = Ontology.from_obo(string=OBO + "\n[Term]\nid: A:1\nname: again\n")
        self.assertEqual(ontology["A:1_1"].name, ["again"])

    def test_replace(self):
        old = self.ontology["A:2"]
        new = OntologyTerm("A:2", attributes={"name": "deux"})
        self.assertIs(self.ontology.replace("A:2", new), old)
        self.assertIs(self.ontology["A:2"], new)
        self.assertEqual(new.parent_ids, ["A:1"])
        self.assertEqual(new["is_a"], ("A:1 ! one",))
        self.assertIs(self.ontology["A:1"].children["A:2"], new)
        with self.assertRaises(ValueError):
            self.ontology.replace("A:3", OntologyTerm("A:4"))


class ReplaceTests(Unchanged, TestCase):
    def setUp(self):
        self.ann = read_quietly(
            "##gff-version 3\n"
            + MODEL.replace(row("ID=t2;Parent=g", "mRNA", 1, 50), "# t2\n" + row("ID=t2;Parent=g", "mRNA", 1, 50))
        )

    def new(self, feature_id, interval_type="mRNA", start=1, end=50, parents=None):
        return SequenceInterval(
            seqid="c",
            source="x",
            interval_type=interval_type,
            start=start,
            end=end,
            strand="+",
            feature_id=feature_id,
            parents=parents,
        )

    def test_replace(self):
        old = self.ann["t2"]
        before = self.ann.to_gff()
        new = self.new("t2", end=60)
        self.assertIs(self.ann.replace("t2", new), old)
        self.assertIsNone(old._container)
        self.assertIs(self.ann["t2"], new)
        self.assertEqual(new.parent_ids, ["g"])
        self.assertEqual(ids(new.children), ["e2"])
        self.assertEqual(self.ann.to_gff(), before.replace("mRNA\t1\t50", "mRNA\t1\t60"))
        self.assertIn("# t2\n", self.ann.to_gff())

    def test_same_parents(self):
        new = self.new("t2", parents=["g"])
        self.ann.replace("t2", new)
        self.assertIs(self.ann["g"].children["t2"], new)

    def test_new_name(self):
        new = self.new("t3")
        self.ann.replace("t2", new)
        self.assertEqual(self.ann["e2"].parent_ids, ["t1", "t3"])
        self.assertNotIn("t2", self.ann)

    def test_raises(self):
        ann = self.ann
        self.assert_unchanged(ann, ValueError, ann.replace, "t2", self.new("t2", parents=["t1"]))
        self.assert_unchanged(ann, ValueError, ann.replace, "t2", self.new("t1"))
        self.assert_unchanged(ann, ValueError, ann.replace, "t2", self.new(None))
        self.assert_unchanged(ann, ValueError, ann.replace, "t2", ann["t1"])
        self.assert_unchanged(ann, KeyError, ann.replace, "nope", self.new("x"))
        self.assert_unchanged(ann, TypeError, ann.replace, "t2", OntologyTerm("t2"))

    def test_unnamed_leaf(self):
        unnamed = exon(self.ann, 80)
        new = self.new(None, "exon", 80, 95)
        self.assertIs(self.ann.replace(unnamed, new), unnamed)
        self.assertEqual(new.parent_ids, ["t1"])

    def test_multi_line_feature(self):
        ann = read_quietly(CANONICAL)
        (line, *_) = ann.select(feature_id="cds00002")
        self.assert_unchanged(ann, ValueError, ann.replace, "cds00002", self.new("cds00002", "CDS"))
        self.assert_unchanged(ann, ValueError, ann.replace, line, self.new("cds00009", "CDS"))
        new = SequenceInterval(
            seqid="ctg123", interval_type="CDS", start=1210, end=1500, strand="+", phase=0, feature_id="cds00002"
        )
        ann.replace(line, new)
        self.assertEqual(ann.select(feature_id="cds00002").elements[0], new)
        self.assertEqual(new.parent_ids, ["mRNA00002"])
        self.assert_unchanged(
            ann,
            ValueError,
            ann.replace,
            new,
            SequenceInterval(seqid="ctg123", interval_type="exon", feature_id="cds00002"),
        )

    def test_selections_see_the_new_line(self):
        transcripts = self.ann.select(interval_type="mRNA")
        new = self.new("t2", end=60)
        transcripts.replace("t2", new)
        self.assertIs(transcripts["t2"], new)
        self.assertEqual([line.end for line in transcripts], [90, 60])
