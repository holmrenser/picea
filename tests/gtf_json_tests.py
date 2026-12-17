"""GTF and JSON (specs/0.1.0.md, PR 2a-3)"""

import json
import warnings
from unittest import TestCase

from betula_schema import Annotation, AnnotationCollection, parse_json
from feature_tests import CANONICAL, MODEL, ids, row

from picea import SequenceAnnotation, SequenceInterval


def tabs(rows):
    """Rows with single spaces between the first eight columns, as tab-separated lines"""
    return "".join(line if line.startswith("#") else "\t".join(line.split(" ", 8)) for line in rows.splitlines(True))


# Ensembl style: header comments, gene and transcript lines, a comment between lines, a non-coding transcript
ENSEMBL = tabs(
    """#!genome-build GRCh38.p14
#!genome-version GRCh38
1 ensembl_havana gene 100 900 . + . gene_id "G1"; gene_version "5"; gene_name "DDX"; gene_biotype "protein_coding";
1 ensembl_havana transcript 100 900 . + . gene_id "G1"; transcript_id "T1"; tag "basic"; tag "Ensembl_canonical";
1 ensembl_havana exon 100 300 . + . gene_id "G1"; transcript_id "T1"; exon_number "1";
1 ensembl_havana CDS 150 300 . + 0 gene_id "G1"; transcript_id "T1"; exon_number "1";
# a comment between lines
1 ensembl_havana exon 500 900 . + . gene_id "G1"; transcript_id "T1"; exon_number "2";
1 havana transcript 100 700 . + . gene_id "G1"; transcript_id "T2"; transcript_biotype "lncRNA";
1 havana exon 100 700 . + . gene_id "G1"; transcript_id "T2"; exon_number "1";
"""
)

# GENCODE style: unquoted numbers
GENCODE = tabs(
    """##description: evidence-based annotation
##format: gtf
chr1 HAVANA gene 11869 14409 . + . gene_id "ENSG1.5"; gene_type "pseudogene"; level 2; hgnc_id "HGNC:37102";
chr1 HAVANA transcript 11869 14409 . + . gene_id "ENSG1.5"; transcript_id "ENST1.1"; level 2; tag "basic";
chr1 HAVANA exon 11869 12227 . + . gene_id "ENSG1.5"; transcript_id "ENST1.1"; exon_number 1; level 2;
"""
)

# no gene and transcript lines: both are implied
IMPLIED = tabs(
    """ctg1 src exon 100 200 . + . gene_id "g1"; transcript_id "t1";
ctg1 src CDS 150 200 . + 0 gene_id "g1"; transcript_id "t1";
ctg1 src exon 300 400 . + . gene_id "g1"; transcript_id "t1";
ctg1 src exon 50 250 . + . gene_id "g1"; transcript_id "t2";
"""
)

# a gene and a transcript with the same ID
EQUAL_IDS = tabs(
    """c src gene 1 90 . + . gene_id "g";
c src transcript 1 90 . + . gene_id "g"; transcript_id "g";
c src exon 1 10 . + . gene_id "g"; transcript_id "g";
c src exon 80 90 . + . gene_id "g"; transcript_id "g";
"""
)


# MODEL with every line after its first parent: JSON keeps this order
NESTED_MODEL = "".join(MODEL.splitlines(True)[i] for i in (0, 1, 3, 4, 5, 2))


def gtf(*attributes, interval_type="exon", seqid="c", start=1, end=9):
    return "".join(f"{seqid}\tsrc\t{interval_type}\t{start}\t{end}\t.\t+\t.\t{a}\n" for a in attributes)


def read_gtf(string):
    """Read GTF, returning the annotation and the warning messages"""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ann = SequenceAnnotation.from_gtf(string=string)
    return ann, [str(w.message) for w in caught]


def quietly(reader, string):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return reader(string=string)


def gtf_quietly(string):
    return quietly(SequenceAnnotation.from_gtf, string)


def gff_quietly(string):
    return quietly(SequenceAnnotation.from_gff, string)


def one(ann, **criteria):
    (interval,) = ann.select(**criteria)
    return interval


class GtfReadTests(TestCase):
    def test_feature_ids(self):
        ann = gtf_quietly(ENSEMBL)
        self.assertEqual(ids(ann), ["G1", "T1", None, None, None, "T2", None])

    def test_types_stay_as_written(self):
        ann = gtf_quietly(ENSEMBL)
        self.assertEqual(ann["T1"].interval_type, "transcript")
        self.assertEqual(ann["T1"].parent_ids, ["G1"])

    def test_links(self):
        ann = gtf_quietly(ENSEMBL)
        self.assertEqual(len(ann["T1"].children), 3)
        self.assertEqual(len(ann["T2"].children), 1)
        self.assertEqual(len(ann["G1"].descendants), 6)

    def test_no_ids_are_invented(self):
        ann = gtf_quietly(IMPLIED)
        self.assertEqual(len(ann.select(feature_id=None)), 4)
        self.assertNotIn("t1.exon_0", ann)

    def test_line_with_only_gene_id_links_to_gene(self):
        ann = gtf_quietly(gtf('gene_id "g";', interval_type="gene") + gtf('gene_id "g";'))
        self.assertEqual(ids(ann["g"].children), [None])

    def test_line_without_gene_id(self):
        ann = gtf_quietly(gtf('note "x";', interval_type="repeat_region"))
        (interval,) = ann
        self.assertEqual((interval.feature_id, interval.parent_ids, interval.implied), (None, [], False))

    def test_equal_gene_and_transcript_ids(self):
        ann = gtf_quietly(EQUAL_IDS)
        self.assertEqual(len(ann), 4)
        transcript = one(ann, feature_id="g", interval_type="transcript")
        self.assertEqual(len(transcript.children), 2)
        with self.assertRaises(ValueError):
            ann["g"]
        with self.assertRaises(ValueError):
            ann.rename("g", "h")
        # the exons are linked only to the transcript: removing it would orphan them
        with self.assertRaisesRegex(ValueError, "without parent"):
            ann.pop(transcript)

    def test_set_feature_id_separates_equal_ids(self):
        ann = gtf_quietly(EQUAL_IDS)
        ann.set_feature_id(one(ann, feature_id="g", interval_type="gene"), "g_gene")
        self.assertEqual(ann["g"].interval_type, "transcript")
        self.assertEqual(ann["g"].parent_ids, ["g_gene"])
        self.assertEqual(len(ann["g"].children), 2)
        self.assertEqual(ann["g_gene"]["gene_id"], ["g_gene"])
        self.assertIn("ID=g;Parent=g_gene", ann.to_gff())

    def test_two_genes_with_one_id_are_one_feature(self):
        ann = gtf_quietly(gtf('gene_id "g";', 'gene_id "g";', interval_type="gene"))
        self.assertEqual(len(ann.select(feature_id="g")), 2)
        with self.assertRaises(ValueError):
            ann["g"]
        ann.rename("g", "h")
        self.assertEqual(ids(ann), ["h", "h"])

    def test_two_genes_with_one_id_on_different_seqids_warn(self):
        string = gtf('gene_id "g";', interval_type="gene") + gtf('gene_id "g";', interval_type="gene", seqid="d")
        ann, messages = read_gtf(string)
        self.assertEqual(len(ann), 2)
        self.assertEqual(len(messages), 1)
        self.assertRegex(messages[0], "differ")
        self.assertEqual(ann.to_gtf(), string)


class ImpliedTests(TestCase):
    def setUp(self):
        self.ann = gtf_quietly(IMPLIED)

    def test_created_and_marked(self):
        implied = self.ann.filter(lambda interval: interval.implied)
        self.assertEqual(
            [(i.interval_type, i.feature_id) for i in implied],
            [("gene", "g1"), ("transcript", "t1"), ("transcript", "t2")],
        )
        self.assertEqual((self.ann["g1"].start, self.ann["g1"].end), (50, 400))
        self.assertEqual((self.ann["t1"].start, self.ann["t1"].end), (100, 400))
        self.assertEqual(self.ann["t2"].parent_ids, ["g1"])
        self.assertEqual(len(self.ann["g1"].descendants), 6)

    def test_read_only(self):
        with self.assertRaises(AttributeError):
            self.ann["g1"].implied = False
        self.assertFalse(SequenceInterval().implied)

    def test_to_gtf_skips_them(self):
        self.assertEqual(self.ann.to_gtf(), IMPLIED)

    def test_to_gff_writes_them(self):
        gff = self.ann.to_gff()
        self.assertIn("\tgene\t50\t400\t.\t+\t.\tID=g1;gene_id=g1\n", gff)
        self.assertIn("\ttranscript\t100\t400\t.\t+\t.\tID=t1;Parent=g1;gene_id=g1;transcript_id=t1\n", gff)
        self.assertEqual(len(gff_quietly(gff)), 7)


class GtfRoundTripTests(TestCase):
    def test_exact(self):
        for string in (ENSEMBL, GENCODE, IMPLIED, EQUAL_IDS):
            with self.subTest(string=string[:30]):
                self.assertEqual(gtf_quietly(string).to_gtf(), string)

    def test_comments(self):
        string = "#h\n" + gtf('gene_id "g";', interval_type="gene") + "#c\n" + gtf('gene_id "g";') + "#end\n"
        self.assertEqual(gtf_quietly(string).to_gtf(), string)

    def test_quoting(self):
        ann = gtf_quietly(GENCODE)
        self.assertEqual(ann["ENSG1.5"]["level"], ["2"])
        ann["ENSG1.5"]["level"] = "3"
        ann["ENSG1.5"]["hgnc_id"] = "HGNC:1"
        self.assertIn('level 3; hgnc_id "HGNC:1";', ann.to_gtf())

    def test_unusual_spacing_warns(self):
        for attributes in ('gene_id "g";transcript_id "t";', 'gene_id "g"; transcript_id "t"', 'gene_id  "g";'):
            with self.subTest(attributes=attributes):
                ann, messages = read_gtf(gtf(attributes))
                self.assertEqual(len(messages), 1)
                self.assertRegex(messages[0], "round-trip")

    def test_separated_repeated_keys_warn(self):
        _, messages = read_gtf(gtf('gene_id "g"; tag "a"; level 2; tag "b";'))
        self.assertEqual(len(messages), 1)

    def test_score(self):
        string = gtf('gene_id "g";', interval_type="gene").replace("\t.\t+", "\t1\t+")
        ann = gtf_quietly(string)
        self.assertEqual(ann["g"].score, 1.0)
        self.assertEqual(ann.to_gtf(), string)
        ann["g"].score = 2.5
        self.assertIn("\t2.5\t+", ann.to_gtf())

    def test_gff_score(self):
        line = row("ID=g").replace("\t.\t+", "\t1\t+")
        self.assertEqual(gff_quietly(line).to_gff(), line)

    def test_mrna_written_as_transcript(self):
        ann = gtf_quietly(gtf('gene_id "g"; transcript_id "t";', interval_type="mRNA"))
        self.assertEqual(ann["t"].interval_type, "mRNA")
        self.assertIn("\ttranscript\t", ann.to_gtf())

    def test_id_and_parent_attributes(self):
        string = gtf('gene_id "g"; ID "x"; transcript_id "t"; Parent "p";')
        ann, messages = read_gtf(string)
        self.assertEqual(len(messages), 1)
        self.assertRegex(messages[0], "ID")
        (exon,) = ann.select(interval_type="exon")
        # attributes shows the graph: the exon has no ID, and its parent is its transcript
        self.assertNotIn("ID", exon.attributes)
        self.assertEqual(exon["Parent"], ("t",))
        self.assertEqual(exon.parent_ids, ["t"])
        self.assertEqual(ann.to_gtf(), string)
        with self.assertRaisesRegex(ValueError, "ID"):
            ann.to_gff()
        with self.assertRaisesRegex(ValueError, "ID"):
            ann.to_json()


class GtfWriteTests(TestCase):
    def test_fills_ids_from_links(self):
        ann = gff_quietly(MODEL)
        lines = ann.to_gtf().splitlines()
        self.assertTrue(lines[0].endswith('gene_id "g";'))
        self.assertTrue(lines[1].endswith('gene_id "g"; transcript_id "t1";'))
        self.assertTrue(lines[3].endswith('gene_id "g"; transcript_id "t1";'))
        self.assertNotIn("Parent", ann.to_gtf())
        self.assertNotIn("mRNA_id", ann.to_gtf())

    def test_stored_ids_are_kept(self):
        ann = gff_quietly(row("ID=gene:X;gene_id=X"))
        self.assertTrue(ann.to_gtf().endswith('gene_id "X";\n'))

    def test_other_types_get_no_type_id(self):
        ann = gff_quietly(row("ID=g") + row("ID=r;Parent=g", "lnc_RNA") + row("Parent=r", "exon"))
        gtf_string = ann.to_gtf()
        self.assertNotIn("lnc_RNA_id", gtf_string)
        self.assertNotIn("transcript_id", gtf_string)

    def test_gff_with_equal_gene_and_transcript_ids_raises(self):
        with self.assertRaisesRegex(ValueError, "set_feature_id"):
            gtf_quietly(EQUAL_IDS).to_gff()


class StoredIdTests(TestCase):
    def test_rename_gene(self):
        ann = gtf_quietly(ENSEMBL)
        ann.rename("G1", "G9")
        self.assertNotIn('"G1"', ann.to_gtf())
        self.assertEqual(ann.to_gtf().count('gene_id "G9"'), 7)

    def test_rename_transcript(self):
        ann = gtf_quietly(ENSEMBL)
        ann.rename("T1", "T9")
        self.assertEqual(ann.to_gtf().count('transcript_id "T9"'), 4)
        self.assertEqual(ann.to_gtf().count('transcript_id "T2"'), 2)

    def test_only_equal_values_change(self):
        ann = gff_quietly(row("ID=gene:X;gene_id=X") + row("Parent=gene:X;gene_id=X", "mRNA"))
        ann.rename("gene:X", "gene:Y")
        self.assertEqual(ann.to_gff().count("gene_id=X"), 2)

    def test_set_feature_id(self):
        ann = gtf_quietly(ENSEMBL)
        ann.set_feature_id(ann["T2"], "T3")
        self.assertEqual(ann.to_gtf().count('transcript_id "T3"'), 2)


class JsonTests(TestCase):
    def collection(self, ann):
        string = ann.to_json()
        parse_json(AnnotationCollection, string)
        return json.loads(string)

    def test_validates_against_betula(self):
        for ann in (gff_quietly(CANONICAL), gff_quietly(MODEL), gtf_quietly(ENSEMBL), gtf_quietly(IMPLIED)):
            self.collection(ann)

    def test_shape(self):
        data = self.collection(gff_quietly(CANONICAL + "###\n"))
        self.assertEqual(data["headers"], ["##gff-version 3.1.26", "##sequence-region ctg123 1 1497228"])
        self.assertEqual(data["trailing_comments"], ["###"])
        (gene,) = data["features"]
        self.assertEqual(gene["ID"], "gene00001")
        self.assertEqual(
            [child["ID"] for child in gene["children"]], ["tfbs00001", "mRNA00001", "mRNA00002", "mRNA00003"]
        )
        self.assertNotIn("implied", gene)
        self.assertNotIn("ID", gene["attributes"])

    def test_line_order_is_nesting_order(self):
        def by_position(gff):
            lines = [line for line in gff.splitlines() if not line.startswith("#")]
            return sorted(lines, key=lambda line: (line.split("\t")[0], int(line.split("\t")[3])))

        def through_json(gff):
            ann = gff_quietly(gff)
            return ann.to_gff(), SequenceAnnotation.from_json(string=ann.to_json()).to_gff()

        # a repeat between the exons of a gene moves to after the gene; sorting by position restores the order
        sorted_file = tabs(
            """##gff-version 3
c s gene 100 900 . + . ID=g
c s mRNA 100 900 . + . ID=m;Parent=g
c s exon 100 300 . + . Parent=m
# before the repeat
c s repeat_region 400 450 . + . ID=r
c s exon 500 900 . + . Parent=m
"""
        )
        original, back = through_json(sorted_file)
        self.assertNotEqual(back, original)
        self.assertEqual(
            back.splitlines()[-2:], ["# before the repeat", "c\ts\trepeat_region\t400\t450\t.\t+\t.\tID=r"]
        )
        self.assertEqual(by_position(back), by_position(original))
        # except between lines with the same start in different trees
        tie = tabs(
            """##gff-version 3
c s gene 100 900 . + . ID=g
c s repeat_region 100 450 . + . ID=r
c s mRNA 100 900 . + . ID=m;Parent=g
c s exon 100 300 . + . Parent=m
"""
        )
        original, back = through_json(tie)
        self.assertNotEqual(by_position(back), by_position(original))

    def test_several_parents_nested_once(self):
        data = self.collection(gff_quietly(MODEL))
        t1, t2 = data["features"][0]["children"]
        self.assertEqual([c.get("ID") for c in t1["children"]], ["e1", "e2", None])
        self.assertEqual(t2["children"], [])
        self.assertEqual(t1["children"][1]["attributes"]["Parent"], ["t1", "t2"])
        ann = SequenceAnnotation.from_json(string=json.dumps(data))
        self.assertEqual(ids(ann["t2"].children), ["e2"])

    def test_round_trip(self):
        for ann in (gff_quietly(CANONICAL), gff_quietly(MODEL), gtf_quietly(ENSEMBL), gtf_quietly(EQUAL_IDS)):
            string = ann.to_json()
            with self.subTest(string=string[:40]), warnings.catch_warnings():
                warnings.simplefilter("error")
                self.assertEqual(SequenceAnnotation.from_json(string=string).to_json(), string)

    def test_gff_through_json(self):
        string = "##gff-version 3\n" + NESTED_MODEL.replace("ID=t2;Parent=g", "ID=t2;Parent=g;Note=a%2Cb") + "#end\n"
        ann = SequenceAnnotation.from_json(string=gff_quietly(string).to_json())
        self.assertEqual(ann.to_gff(), string)

    def test_lines_come_back_in_nesting_order(self):
        ann = SequenceAnnotation.from_json(string=gff_quietly(CANONICAL).to_json())
        self.assertEqual(sorted(ann.to_gff().splitlines()), sorted(CANONICAL.splitlines()))
        self.assertEqual(ids(ann)[:4], ["gene00001", "tfbs00001", "mRNA00001", "exon00002"])

    def test_gtf_through_json(self):
        for string in (ENSEMBL, IMPLIED, EQUAL_IDS):
            with self.subTest(string=string[:30]):
                ann = SequenceAnnotation.from_json(string=gtf_quietly(string).to_json())
                self.assertEqual(ann.to_gtf(), string)

    def test_implied(self):
        data = self.collection(gtf_quietly(IMPLIED))
        (gene,) = data["features"]
        self.assertTrue(gene["implied"])
        ann = SequenceAnnotation.from_json(string=json.dumps(data))
        self.assertTrue(ann["g1"].implied)
        self.assertFalse(ann.select(interval_type="CDS").elements[0].implied)

    def test_unnamed_lines_stay_unnamed(self):
        data = self.collection(gtf_quietly(IMPLIED))
        exon = data["features"][0]["children"][0]["children"][0]
        self.assertNotIn("ID", exon)
        ann = SequenceAnnotation.from_json(string=json.dumps(data))
        self.assertEqual(len(ann.select(feature_id=None)), 4)

    def test_equal_gene_and_transcript_ids(self):
        data = self.collection(gtf_quietly(EQUAL_IDS))
        (gene,) = data["features"]
        (transcript,) = gene["children"]
        self.assertEqual(len(transcript["children"]), 2)
        ann = SequenceAnnotation.from_json(string=json.dumps(data))
        with self.assertRaisesRegex(ValueError, "without parent"):
            ann.pop(one(ann, feature_id="g", interval_type="transcript"))

    def test_several_ids(self):
        with self.assertWarns(UserWarning):
            ann = SequenceAnnotation.from_gff(string=row("ID=a,b"))
        node = self.collection(ann)["features"][0]
        self.assertEqual((node["ID"], node["attributes"]["ID"]), ("a", ["a", "b"]))
        self.assertEqual(SequenceAnnotation.from_json(string=ann.to_json()).to_gff(), row("ID=a,b"))

    def test_comments(self):
        string = "#h\n" + row("ID=g") + "#c\n" + row("Parent=g", "exon")
        data = self.collection(gff_quietly(string))
        self.assertEqual(data["features"][0]["children"][0]["comments"], ["#c"])
        self.assertEqual(SequenceAnnotation.from_json(string=json.dumps(data)).to_gff(), string)

    def test_selection(self):
        ann = gff_quietly("#h\n" + MODEL + "#end\n")
        data = json.loads(ann["t2"].children.to_json())
        self.assertEqual((data["headers"], data.get("trailing_comments", [])), (["#h"], []))
        self.assertEqual([node["ID"] for node in data["features"]], ["e2"])

    def test_score_and_values(self):
        ann = gff_quietly(row("ID=g").replace("\t.\t+", "\t1\t+"))
        ann["g"]["n"] = 3
        data = self.collection(ann)
        self.assertEqual((data["features"][0]["score"], data["features"][0]["attributes"]["n"]), (1, ["3"]))
        self.assertIn("\t1\t+", SequenceAnnotation.from_json(string=json.dumps(data)).to_gff())

    def test_flat_list(self):
        nodes = [
            {
                "ID": "g",
                "seqid": "c",
                "source": ".",
                "interval_type": "gene",
                "start": 1,
                "end": 9,
                "score": ".",
                "strand": "+",
                "phase": ".",
                "attributes": {},
                "children": [],
            },
            {
                "seqid": "c",
                "source": ".",
                "interval_type": "exon",
                "start": 1,
                "end": 9,
                "score": ".",
                "strand": "+",
                "phase": ".",
                "attributes": {"Parent": ["g"]},
                "children": [],
            },
        ]
        ann = quietly(SequenceAnnotation.from_json, json.dumps(nodes))
        self.assertEqual(ids(ann["g"].children), [None])

    def test_nested_list(self):
        ann = gff_quietly(MODEL)
        string = json.dumps([ann["g"].to_dict(include_children=True)])
        new = quietly(SequenceAnnotation.from_json, string)
        self.assertEqual(new.to_gff(), NESTED_MODEL)

    def test_unwritable_lines_raise(self):
        for change in (
            lambda iv: setattr(iv, "strand", "x"),
            lambda iv: setattr(iv, "phase", 5),
            lambda iv: setattr(iv, "start", 0),
            lambda iv: setattr(iv, "end", 0),
            lambda iv: setattr(iv, "seqid", None),
        ):
            ann = gff_quietly(row("ID=g"))
            change(ann["g"])
            with self.subTest(change=change), self.assertRaises(ValueError):
                ann.to_json()


class ToDictTests(TestCase):
    def test_nests_each_line_once(self):
        ann = gff_quietly(CANONICAL)
        node = ann["gene00001"].to_dict(include_children=True)
        parse_json(Annotation, json.dumps(node))
        lines = []

        def walk(n):
            lines.append(n.get("ID"))
            for child in n["children"]:
                walk(child)

        walk(node)
        self.assertEqual(len(lines), 23)

    def test_subtree_nests_under_present_parent(self):
        ann = gff_quietly(MODEL)
        node = ann["t2"].to_dict(include_children=True)
        self.assertEqual([child["ID"] for child in node["children"]], ["e2"])

    def test_detached(self):
        node = SequenceInterval(feature_id="g", seqid="c", interval_type="gene", start=1, end=9).to_dict()
        parse_json(Annotation, json.dumps(node))
        self.assertEqual(SequenceInterval.from_dict(node).to_gff_line(), "c\t.\tgene\t1\t9\t.\t.\t.\tID=g")
