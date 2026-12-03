import dataclasses
import warnings
from unittest import TestCase

from picea import (
    BatchSequenceReader,
    MultipleSequenceAlignment,
    Sequence,
    SequenceAnnotation,
    SequenceCollection,
    SequenceInterval,
    SequenceReader,
    alphabets,
    guess_alphabet,
)

COLLECTIONS = (SequenceCollection, MultipleSequenceAlignment)


def make(cls, *records, **kwargs):
    return cls([Sequence(h, s) for h, s in records], **kwargs)


class CollectionEditTests(TestCase):
    def each(self, *records):
        for cls in COLLECTIONS:
            with self.subTest(cls=cls.__name__):
                yield make(cls, *(records or [("a", "ACGT"), ("b", "GGCC"), ("c", "TTAA")]))

    def assertUnchanged(self, seqs):
        self.assertEqual(seqs.headers, ["a", "b", "c"])
        self.assertEqual(seqs.sequences, ["ACGT", "GGCC", "TTAA"])
        self.assertEqual(seqs.n_seqs, 3)

    def test_setitem_replaces_in_position(self):
        for seqs in self.each():
            for value in ("CCCC", Sequence("b", "CCCC")):
                with warnings.catch_warnings():
                    warnings.simplefilter("error")
                    seqs["b"] = value
                self.assertEqual(seqs.headers, ["a", "b", "c"])
                self.assertEqual(seqs.sequences, ["ACGT", "CCCC", "TTAA"])

    def test_setitem_new_header(self):
        for seqs in self.each():
            seqs["d"] = Sequence("d", "AAAA")
            self.assertEqual(seqs.headers, ["a", "b", "c", "d"])
            self.assertEqual(seqs["d"].sequence, "AAAA")

    def test_setitem_bad_values(self):
        for seqs in self.each():
            with self.assertRaises(ValueError):
                seqs["a"] = Sequence("z", "AAAA")
            with self.assertRaises(TypeError):
                seqs["a"] = 3
            self.assertUnchanged(seqs)

    def test_msa_replace_lengths(self):
        msa = make(MultipleSequenceAlignment, ("a", "ACGT"), ("b", "GGCC"))
        msa["a"] = "AC"
        self.assertEqual(msa.sequences, ["AC--", "GGCC"])
        msa["b"] = "GGCCGG"
        self.assertEqual(msa.sequences, ["AC----", "GGCCGG"])
        self.assertEqual(msa.shape, (2, 6))

    def test_msa_pads_constructor(self):
        msa = make(MultipleSequenceAlignment, ("a", "A"), ("b", "ACG"))
        self.assertEqual(msa.sequences, ["A--", "ACG"])

    def test_duplicates_raise(self):
        for seqs in self.each():
            with self.assertRaises(ValueError):
                seqs.add(Sequence("a", "AAAA"))
            with self.assertRaises(ValueError):
                seqs + seqs
            with self.assertRaises(ValueError):
                type(seqs)([("a", "A"), ("a", "C")])
            with self.assertRaises(ValueError):
                type(seqs).from_sequence_iter([Sequence("a", "A"), Sequence("a", "C")])
            with self.assertRaises(ValueError):
                seqs.iloc[[0, 0]]
            self.assertUnchanged(seqs)

    def test_parsers_rename_duplicates(self):
        fasta = ">c\nA\n>c\nC\n>c_1\nG\n>c\nT"
        json = '[{"header": "c", "sequence": "A"}, {"header": "c", "sequence": "C"}]'
        for cls in COLLECTIONS:
            with self.assertWarnsRegex(UserWarning, "c"):
                seqs = cls.from_fasta(string=fasta)
            # a real header is never taken by a renamed duplicate
            self.assertEqual(seqs.headers, ["c", "c_2", "c_1", "c_3"])
            self.assertEqual(seqs.sequences, ["A", "C", "G", "T"])
            with self.assertWarns(UserWarning):
                self.assertEqual(cls.from_json(string=json).headers, ["c", "c_1"])

    def test_parser_warnings_are_summarised(self):
        fasta = "\n".join(">c\nACGT" for _ in range(50))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            SequenceCollection.from_fasta(string=fasta)
        self.assertEqual(len(caught), 1)
        self.assertIn("49", str(caught[0].message))

    def test_empty_fasta_records(self):
        for fasta, records in (
            (">a\n>b\nAC", [("a", ""), ("b", "AC")]),
            (">a\nAC\n>b", [("a", "AC"), ("b", "")]),
            (">a\n\n>b\n\n>c\nAC\n\nGT", [("a", ""), ("b", ""), ("c", "ACGT")]),
            (">a", [("a", "")]),
        ):
            with self.subTest(fasta=fasta):
                with self.assertWarnsRegex(UserWarning, "empty"):
                    seqs = SequenceCollection.from_fasta(string=fasta)
                self.assertEqual([(seq.header, seq.sequence) for seq in seqs], records)
                with self.assertWarns(UserWarning):
                    again = SequenceCollection.from_fasta(string=seqs.to_fasta())
                self.assertEqual(again.sequences, seqs.sequences)
                with self.assertWarns(UserWarning):
                    msa = MultipleSequenceAlignment.from_fasta(string=fasta)
                self.assertEqual(msa.headers, seqs.headers)

    def test_batch_reader_renames_duplicates(self):
        with self.assertWarns(UserWarning):
            (batch,) = BatchSequenceReader(string=">a\nA\n>a\nC", filetype="fasta", batchsize=2)
        self.assertEqual(batch.headers, ["a", "a_1"])

    def test_rename_swap(self):
        for seqs in self.each():
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                seqs.rename_inplace(lambda h: {"a": "b", "b": "a", "c": "c"}[h])
            self.assertEqual(seqs.headers, ["b", "a", "c"])
            self.assertEqual(seqs.sequences, ["ACGT", "GGCC", "TTAA"])

    def test_rename_collision(self):
        for seqs in self.each():
            with self.assertRaises(ValueError):
                seqs.rename_inplace(lambda h: "x")
            self.assertUnchanged(seqs)

    def test_modify_error_leaves_unchanged(self):
        def fail_on_b(header, sequence):
            if header == "b":
                raise RuntimeError
            return header, sequence

        for seqs in self.each():
            with self.assertRaises(RuntimeError):
                seqs.modify_inplace(fail_on_b)
            with self.assertRaises(ValueError):
                seqs.modify_inplace(lambda h, s: (h, "!!!!"))
            self.assertUnchanged(seqs)

    def test_msa_modify_lengths(self):
        msa = make(MultipleSequenceAlignment, ("a", "ACGT"), ("b", "GGCC"))
        msa.modify_inplace(lambda h, s: (h, s[:2]))
        self.assertEqual(msa.shape, (2, 2))

    def test_pop_and_delete(self):
        for seqs in self.each():
            self.assertEqual(seqs.pop("b").sequence, "GGCC")
            del seqs["a"]
            self.assertEqual(seqs.sequences, ["TTAA"])
            with self.assertRaises(KeyError):
                seqs.pop("b")

    def test_msa_emptied_and_refilled(self):
        msa = make(MultipleSequenceAlignment, ("a", "ACGT"))
        msa.pop("a")
        msa["b"] = "AC"
        self.assertEqual(msa.shape, (1, 2))


class AlphabetTests(TestCase):
    def test_guess(self):
        for sequence, alphabet in (
            ("GATTACA", alphabets.DNA),
            ("acgtn", alphabets.DNA),
            ("--ACGT??", alphabets.DNA),
            ("ACGTACGTACGTACGTACGR", alphabets.DNA),
            ("ACGU", alphabets.RNA),
            ("acgu", alphabets.RNA),
            ("MKVSTWRKH", alphabets.AminoAcid),
            ("MKV", alphabets.AminoAcid),
            ("ACGTLLLL", alphabets.AminoAcid),
            ("ACGT" * 100 + "L", alphabets.DNA),
            ("", alphabets.DNA),
            ("---", alphabets.DNA),
        ):
            with self.subTest(sequence=sequence[:20]):
                self.assertEqual(guess_alphabet(sequence), alphabet)

    def test_guess_uses_whole_sequence(self):
        self.assertEqual(guess_alphabet("A" * 100 + "MKVLLE" * 20), alphabets.AminoAcid)

    def test_guess_t_and_u_raises(self):
        with self.assertRaises(ValueError):
            guess_alphabet("ACGTU")
        with self.assertRaises(ValueError):
            Sequence("a", "ACGTU")

    def test_load_t_and_u_warns(self):
        for cls in COLLECTIONS:
            with self.assertWarns(UserWarning):
                seqs = cls.from_fasta(string=">a\nACGT\n>b\nACGU")
            self.assertEqual(seqs.alphabet, alphabets.DNA)
            self.assertEqual(seqs.sequences, ["ACGT", "ACGU"])
        with self.assertWarns(UserWarning):
            list(SequenceReader(string=">a\nACGTU", filetype="fasta"))
        with self.assertWarns(UserWarning):
            Sequence.from_fasta(">a\nACGTU")

    def test_pooled(self):
        fasta = ">p\nMKVLAAGIVGLL\n>q\nGATTACA"
        for cls in COLLECTIONS:
            seqs = cls.from_fasta(string=fasta)
            self.assertEqual(seqs.alphabet, alphabets.AminoAcid)
            self.assertEqual(seqs["q"].alphabet, alphabets.AminoAcid)
            self.assertEqual(seqs.iloc[[1]].alphabet, alphabets.AminoAcid)
            reader = SequenceReader(string=fasta, filetype="fasta")
            self.assertEqual(cls.from_sequence_iter(reader).alphabet, alphabets.AminoAcid)
        for batch in BatchSequenceReader(string=fasta, filetype="fasta", batchsize=1):
            self.assertEqual(batch.alphabet, alphabets.AminoAcid)

    def test_guessed_sequence_alphabets_are_pooled(self):
        for cls in COLLECTIONS:
            seqs = cls([Sequence("p", "MKVLAAGIVGLL"), Sequence("q", "GATTACA")])
            self.assertEqual(seqs.alphabet, alphabets.AminoAcid)
            seqs.add(Sequence("r", "GATTACA"))
            seqs.add(Sequence("s", "GATTACA")[1:].replace(header="s2"))
            self.assertEqual(seqs["r"].alphabet, alphabets.AminoAcid)

    def test_explicit(self):
        for cls in COLLECTIONS:
            protein = cls(alphabet=alphabets.AminoAcid)
            protein["q"] = "GATTACA"
            self.assertEqual(protein["q"].alphabet, alphabets.AminoAcid)
            self.assertEqual(protein.pop("q").alphabet, alphabets.AminoAcid)
            loaded = cls.from_fasta(string=">q\nGATTACA", alphabet=alphabets.AminoAcid)
            self.assertEqual(loaded.alphabet, alphabets.AminoAcid)
            again = cls.from_json(string=loaded.to_json(), alphabet=alphabets.AminoAcid)
            self.assertEqual(again.alphabet, alphabets.AminoAcid)

    def test_add_keeps_explicit_alphabet(self):
        for cls in COLLECTIONS:
            seqs = cls()
            self.assertIsNone(seqs.alphabet)
            seqs.add(Sequence("q", "ACGT", alphabet=alphabets.AminoAcid))
            self.assertEqual(seqs["q"].alphabet, alphabets.AminoAcid)

    def test_first_insert_fixes_alphabet(self):
        for cls in COLLECTIONS:
            seqs = cls()
            seqs["a"] = "GATTACA"
            with self.assertRaisesRegex(ValueError, "alphabet="):
                seqs["b"] = "MKLLE"
            self.assertEqual(seqs.headers, ["a"])

    def test_conflicts_raise(self):
        protein = Sequence("q", "ACGT", alphabet=alphabets.AminoAcid)
        for cls in COLLECTIONS:
            seqs = make(cls, ("a", "ACGT"))
            with self.assertRaises(ValueError):
                seqs.add(protein)
            with self.assertRaises(ValueError):
                seqs + cls([protein])
            with self.assertRaises(ValueError):
                cls([protein, Sequence("d", "ACGT", alphabet=alphabets.DNA)])
            self.assertEqual(seqs.headers, ["a"])

    def test_outliers(self):
        fasta = ">a\n" + "ACGT" * 100 + "\n>odd\nACGJ"
        for cls in COLLECTIONS:
            with self.assertWarnsRegex(UserWarning, "odd"):
                seqs = cls.from_fasta(string=fasta)
            self.assertEqual(seqs.alphabet, alphabets.DNA)
            with self.assertRaises(ValueError):
                _ = seqs["odd"].complement
            with self.assertRaisesRegex(ValueError, "new"):
                seqs["new"] = "ACGJ"
            seqs.rename_inplace(str.upper)  # unchanged sequences are not validated
            self.assertEqual(seqs.headers, ["A", "ODD"])
            self.assertEqual(len(seqs + make(cls, ("z", "ACGT"))), 3)

    def test_iupac(self):
        dna = Sequence("d", "ACGTNRYSWKMBDHV", alphabet=alphabets.DNA)
        self.assertTrue(alphabets.DNA.validate(dna.sequence))
        self.assertEqual(dna.complement.sequence, "TGCANYRSWMKVHDB")
        self.assertEqual(dna.lowercase.complement.sequence, "tgcanyrswmkvhdb")
        rna = Sequence("r", "ACGUR", alphabet=alphabets.RNA)
        self.assertEqual(rna.reverse_complement.sequence, "YACGU")
        self.assertTrue(alphabets.AminoAcid.validate("BZJUObzjuo"))
        with self.assertRaises(TypeError):
            alphabets.AminoAcid.complement("MK")

    def test_rna_translation(self):
        self.assertEqual(Sequence("r", "AUGACUUAA").amino_acids.sequence, "MT*")
        self.assertEqual(alphabets.DNA.translate("ACR"), "X")

    def test_nexus_datatype(self):
        for sequence, datatype in (("ACGT", "dna"), ("ACGU", "rna"), ("MKLLE", "protein")):
            self.assertIn(f"datatype={datatype} ", make(MultipleSequenceAlignment, ("a", sequence)).to_nexus())


class FrozenSequenceTests(TestCase):
    def setUp(self):
        self.annotation = SequenceAnnotation()
        self.annotation.add(SequenceInterval(ID="x", seqid="a", start=1, end=4, container=self.annotation))

    def test_frozen(self):
        for attribute in ("header", "sequence", "alphabet", "annotation"):
            with self.assertRaises(dataclasses.FrozenInstanceError):
                setattr(Sequence("a", "ACGT"), attribute, None)

    def test_equality_and_hash(self):
        self.assertEqual(Sequence("a", "ACGT"), Sequence("a", "ACGT", annotation=self.annotation))
        self.assertEqual(len({Sequence("a", "ACGT"), Sequence("a", "ACGT")}), 1)
        self.assertNotEqual(Sequence("a", "ACGT"), Sequence("a", "ACGT", alphabet=alphabets.AminoAcid))

    def test_replace(self):
        seq = Sequence("a", "ACGT", alphabet=alphabets.AminoAcid)
        self.assertEqual(seq.replace(sequence="GG"), Sequence("a", "GG", alphabet=alphabets.AminoAcid))
        self.assertEqual(seq.replace(header="b").header, "b")
        self.assertEqual(seq.sequence, "ACGT")

    def test_replace_annotation(self):
        seq = Sequence("a", "ACGT", annotation=self.annotation)
        self.assertIs(seq.replace(sequence="TTTT").annotation, self.annotation)
        with self.assertRaises(ValueError):
            seq.replace(sequence="TT")
        self.assertEqual(len(seq.replace(sequence="TT", annotation=None).annotation), 0)
        other = SequenceAnnotation()
        self.assertIs(seq.replace(sequence="TT", annotation=other).annotation, other)

    def test_annotation_sequence_link(self):
        seq = Sequence("a", "ACGT")
        self.assertIs(SequenceAnnotation(sequence=seq).sequence, seq)
