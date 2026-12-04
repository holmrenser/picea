import json
import warnings
from copy import deepcopy
from unittest import TestCase

from picea import Ontology, OntologyTerm, SequenceAnnotation, SequenceInterval

COLUMNS = ("seqid", "source", "interval_type", "start", "end", "score", "strand", "phase")


def gff_line(attributes, start=1):
    return f"c\tx\tgene\t{start}\t{start + 8}\t.\t+\t.\t{attributes}"


def interval(attributes):
    return SequenceInterval.from_gff_line(gff_line(attributes))


class IntervalAttributeTests(TestCase):
    def test_valid_attributes_round_trip(self):
        for attributes in (
            "ID=g;geneID=x;Gbkey=Gene",
            "ID=g;Note=a;note=b",
            "ID=g;start=5;score=7;interval_type=z",
            "ID=g;children=x;container=y;parents=z;attributes=w;ID_=q;_ID=p;_children=c",
            "ID=g;self=a;class=b;def=c",
            "ID=g;Is_circular=true;Dbxref=A:1,B:2;Name=a%2Cb",
            "ID=g;a%3Db=c%3Bd",
            "ID=g;empty=",
        ):
            with self.subTest(attributes=attributes), warnings.catch_warnings():
                warnings.simplefilter("error")
                line = gff_line(attributes)
                self.assertEqual(SequenceInterval.from_gff_line(line).to_gff_line(), line)
                ann = SequenceAnnotation.from_gff(string=line)
                self.assertEqual(ann.to_gff(), line + "\n")
                self.assertEqual(SequenceAnnotation.from_json(string=ann.to_json()).to_gff(), line + "\n")

    def test_exact_names(self):
        iv = interval("ID=g;geneID=x;tag=a,b")
        self.assertEqual(iv["geneID"], ["x"])
        self.assertEqual(iv.attributes["tag"], ["a", "b"])
        for name in ("geneid", "missing", 0):
            with self.assertRaises(KeyError):
                iv[name]
        self.assertNotIn("geneid", iv.attributes)
        with self.assertRaisesRegex(AttributeError, "geneID"):
            _ = iv.geneID

    def test_assignment(self):
        iv = interval("ID=g")
        for value, stored in (("abc", ["abc"]), (["a", "b"], ["a", "b"]), (("a",), ["a"]), (3, [3])):
            iv["x"] = value
            self.assertEqual(iv.attributes["x"], stored)
            iv.attributes["y"] = value
            self.assertEqual(iv["y"], stored)
        iv.attributes.update(z="q")
        self.assertEqual(iv["z"], ["q"])
        iv["z"].append("r")
        self.assertTrue(iv.to_gff_line().endswith("ID=g;x=3;y=3;z=q,r"))
        del iv["z"]
        self.assertEqual(iv.attributes.pop("y"), [3])
        self.assertEqual(list(iv.attributes), ["ID", "x"])

    def test_assigned_list_is_copied(self):
        iv, values = interval("ID=g"), ["a"]
        iv["x"] = values
        values.append("b")
        self.assertEqual(iv["x"], ["a"])

    def test_invalid_assignment(self):
        iv = interval("ID=g")
        for name, value, error in (
            ("x", None, TypeError),
            ("x", [], ValueError),
            (3, "a", TypeError),
            ("", "a", ValueError),
        ):
            with self.subTest(name=name, value=value), self.assertRaises(error):
                iv[name] = value
        self.assertEqual(list(iv.attributes), ["ID"])

    def test_columns_are_reserved(self):
        iv = interval("ID=g;start=5")
        for column in COLUMNS:
            with self.assertRaisesRegex(KeyError, f"element.{column}"):
                iv[column]
            with self.assertRaises(KeyError):
                iv[column] = "1"
            with self.assertRaises(KeyError):
                del iv[column]
        self.assertEqual(iv.start, 1)
        self.assertEqual(iv.attributes["start"], ["5"])
        iv.attributes["start"] = "6"
        self.assertEqual((iv.start, iv.attributes["start"]), (1, ["6"]))

    def test_read_only(self):
        iv = interval("ID=g;Parent=a,b")
        self.assertEqual((iv["ID"], iv["Parent"]), (("g",), ("a", "b")))
        for name in ("ID", "Parent"):
            with self.assertRaises(KeyError):
                iv[name] = "x"
            with self.assertRaises(KeyError):
                del iv.attributes[name]
        self.assertNotIn("Parent", interval("ID=g").attributes)

    def test_shortcuts(self):
        iv = interval("ID=g;Name=N;name=n;Derives_from=d;Is_circular=true")
        self.assertEqual((iv.name, iv["name"]), (["N"], ["n"]))
        self.assertEqual((iv.derives_from, iv.is_circular, iv.note), (["d"], ["true"], None))
        iv.name = "M"
        self.assertEqual(iv["Name"], ["M"])
        iv.name = None
        self.assertNotIn("Name", iv.attributes)
        iv.name = None

    def test_undeclared_python_attribute_raises(self):
        iv = interval("ID=g")
        with self.assertRaisesRegex(AttributeError, "geneID"):
            iv.geneID = "x"
        iv.start = 3
        self.assertEqual(iv.start, 3)

    def test_constructor(self):
        iv = SequenceInterval(feature_id="g", attributes={"Name": "N", "start": ["5"]}, start=1)
        self.assertEqual((iv.name, iv.start, iv.attributes["start"]), (["N"], 1, ["5"]))
        with self.assertRaises(TypeError):
            SequenceInterval(feature_id="g", geneID="x")
        with self.assertRaises(KeyError):
            SequenceInterval(feature_id="g", attributes={"Parent": ["x"]})
        self.assertEqual(dict(SequenceInterval().attributes), {})

    def test_deepcopy(self):
        iv = interval("ID=g;Parent=p;x=1")
        new = deepcopy(iv)
        new["x"].append("2")
        self.assertEqual((iv["x"], new["x"], new["Parent"]), (["1"], ["1", "2"], ("p",)))

    def test_to_dict(self):
        iv = interval("ID=g;Name=N;start=5")
        self.assertEqual(json.loads(iv.to_json())["attributes"], {"Name": ["N"], "start": ["5"]})


class MalformedAttributeTests(TestCase):
    def read(self, *attributes):
        gff = "\n".join(gff_line(a, start=i + 1) for i, a in enumerate(attributes))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            ann = SequenceAnnotation.from_gff(string=gff)
        return ann, [str(w.message) for w in caught]

    def test_repeated_name(self):
        ann, messages = self.read("ID=g;Note=a;Note=b")
        self.assertEqual(ann["g"].note, ["a", "b"])
        self.assertEqual(len(messages), 1)
        self.assertRegex(messages[0], "round-trip")

    def test_fragment(self):
        ann, messages = self.read("ID=g;junk;x=1")
        self.assertEqual(dict(ann["g"].attributes), {"ID": ("g",), "x": ["1"]})
        self.assertEqual(len(messages), 1)

    def test_separators_are_fine(self):
        ann, messages = self.read("ID=g; x=1 ;", "ID=h;;y=2")
        self.assertEqual((ann["g"]["x"], ann["h"]["y"], messages), (["1 "], ["2"], []))

    def test_case_variants_of_id_and_parent(self):
        ann, messages = self.read("ID=g", "ID=h;parent=g")
        self.assertEqual(len(ann["g"].children), 0)
        self.assertEqual(ann["h"]["parent"], ["g"])
        self.assertEqual(len(messages), 1)
        self.assertEqual(len(self.read("ID=g;id=x")[1]), 0)

    def test_summarised(self):
        _, messages = self.read(*(f"ID=g{i};junk" for i in range(50)))
        self.assertEqual(len(messages), 1)
        self.assertRegex(messages[0], "50")

    def test_single_line_warns(self):
        with self.assertWarns(UserWarning):
            interval("ID=g;junk")


class TermAttributeTests(TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(
            string="format-version: 1.2\n\n[Term]\nid: A:1\nname: one\n\n[Term]\nid: A:2\nalt_id: A:9\nname: two\n"
            'def: "a def"\nnamespace: ns\nsynonym: "x"\nsynonym: "y"\nis_a: A:1 ! one\nrelationship: part_of A:1 ! one\n'
        )
        self.term = self.ontology["A:2"]

    def test_access(self):
        self.assertEqual(self.term["def"], ['"a def"'])
        self.assertEqual(self.term.attributes["synonym"], ['"x"', '"y"'])
        self.assertEqual(self.term.name, ["two"])
        self.assertEqual(self.term["id"], ("A:2",))
        self.assertIsNone(OntologyTerm("A:3").name)
        with self.assertRaises(KeyError):
            self.ontology["A:1"]["def"]
        with self.assertRaisesRegex(AttributeError, "namespace"):
            _ = self.term.namespace

    def test_assignment(self):
        self.term["def"] = "new"
        self.assertEqual(self.term["def"], ["new"])
        self.assertEqual(self.ontology["A:9"]["def"], ['"a def"'])
        self.term["start"] = "x"
        for name in ("id", "is_a", "relationship"):
            with self.assertRaises(KeyError):
                self.term[name] = "x"
        self.assertEqual(self.term["is_a"], ("A:1 ! one",))

    def test_alt_id(self):
        self.ontology["A:9"]

    def test_deepcopy(self):
        self.assertEqual(deepcopy(self.term)["def"], self.term["def"])
