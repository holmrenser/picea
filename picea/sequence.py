import json
import re
from abc import ABCMeta, abstractmethod
from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import dataclass, field
from functools import partial
from itertools import chain
from subprocess import PIPE, Popen
from types import MappingProxyType
from typing import Any, Callable, Dict, FrozenSet, Iterable, List, Mapping, Optional, Set, Tuple, TypeVar, Union
from urllib.parse import unquote
from warnings import warn

import numpy as np
import numpy.typing as npt

from .dag import DAGElement, DirectedAcyclicGraph, attribute_shortcut

SequenceType = TypeVar("SequenceType")  # Used for multiple dispatch


# Characters that must be percent-encoded in gff3 attribute values: percent, control characters (including tab,
# newline and carriage return), and the column 9 separators. No other characters may be encoded.
# https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
GFF3_ENCODE_PATTERN = re.compile(r"[%;=&,\x00-\x1f\x7f]")

# A single GTF attribute: key, followed by a quoted value (that can contain ';') or an unquoted value
GTF_ATTRIBUTE_PATTERN = re.compile(r'\s*([^\s;"]+)\s+("[^"]*"|[^;"]*?)\s*(?:;|$)')
# a GTF attribute value that can be written without quotes
GTF_UNQUOTED_VALUE = re.compile(r'[^\s";]+')
# GTF types whose transcript_id is their feature_id
GTF_TRANSCRIPT_TYPES = ("transcript", "mRNA")

# Watson-crick pairs, including IUPAC ambiguity codes
COMPLEMENT = dict(
    DNA=str.maketrans("ACGTNRYSWKMBDHVacgtnryswkmbdhv", "TGCANYRSWMKVHDBtgcanyrswmkvhdb"),
    RNA=str.maketrans("ACGUNRYSWKMBDHVacgunryswkmbdhv", "UGCANYRSWMKVHDBugcanyrswmkvhdb"),
)

# Used to guess alphabets: characters that are never nucleotides, and unambiguous nucleotides
PROTEIN_ONLY = "EFILPQJOXZ*"
NUCLEOTIDES = "ACGTUN"
MAX_PROTEIN_ONLY_FRACTION = 0.01
MIN_NUCLEOTIDE_FRACTION = 0.9

UNSET = object()  # Default of arguments for which None is a valid value

# Translate dna codons to amino acids
TRANSLATION = dict(
    ACC="T",
    ACA="T",
    ACG="T",
    AGG="R",
    AGC="S",
    GTA="V",
    AGA="R",
    ACT="T",
    GTG="V",
    AGT="S",
    CCA="P",
    CCC="P",
    GGT="G",
    CGA="R",
    CGC="R",
    TAT="Y",
    CGG="R",
    CCT="P",
    GGG="G",
    GGA="G",
    GGC="G",
    TAA="*",
    TAC="Y",
    CGT="R",
    TAG="*",
    ATA="I",
    CTT="L",
    ATG="M",
    CTG="L",
    ATT="I",
    CTA="L",
    TTT="F",
    GAA="E",
    TTG="L",
    TTA="L",
    TTC="F",
    GTC="V",
    AAG="K",
    AAA="K",
    AAC="N",
    ATC="I",
    CAT="H",
    AAT="N",
    GTT="V",
    CAC="H",
    CAA="Q",
    CAG="Q",
    CCG="P",
    TCT="S",
    TGC="C",
    TGA="*",
    TGG="W",
    TCG="S",
    TCC="S",
    TCA="S",
    GAG="E",
    GAC="D",
    TGT="C",
    GCA="A",
    GCC="A",
    GCG="A",
    GCT="A",
    CTC="L",
    GAT="D",
)


@dataclass(frozen=True)
class Alphabet(set):
    """Alphabet of arbitrary biological sequences

    Examples:
        >>> DNA = Alphabet('DNA', 'ACGT')
        >>> DNA
        Alphabet(name='DNA', members='ACGT')

        >>> Protein = Alphabet('AminoAcid', '*-?ACDEFGHIKLMNPQRSTVWXY')
        >>> Protein
        Alphabet(name='AminoAcid', members='*-?ACDEFGHIKLMNPQRSTVWXY')


    Args:
        name (str): Alphabet name
        members (Iterable[str]): Letters of the alphabet
    """

    name: str
    members: Iterable[str]

    def __post_init__(self) -> None:
        super().__init__(self.members)

    def __deepcopy__(self, memo) -> "Alphabet":
        return Alphabet(self.name, self.members)

    def score(
        self,
        sequence: str,
        match: float = 1.0,
        mismatch: float = -1.0,
        n_chars: int = 100,
    ) -> float:
        """Scores how well a sequence matches an alphabet by summing \
        (mis)matches of sequence letters that are not in the alphabet \
        and (mis)matches of alphabet letters that are not in the sequence.

        Args:
            sequence (str): Sequence string for which to determine how well \
                it fits the alphabet
            match (float, optional): match score. Defaults to 1.0.
            mismatch (float, optional): mismatch score. Defaults to -1.0.
            n_chars (int, optional): number of sequence characters to use in \
                scoring. Large numbers incur a significant computational cost.

        Returns:
            (float): Score of how well a sequence matches the alphabet
        """
        return sum(match if s in self else mismatch for s in sequence[:n_chars]) + sum(
            match if s in sequence[:n_chars] else mismatch for s in self
        )

    def validate(self, sequence: str) -> bool:
        """Determine whether a sequence strictly fits an alphabet

        Args:
            sequence (str): Sequence string

        Returns:
            bool: true if all characters in sequence are in the alphabet
        """
        return not self._unknown_characters(sequence)

    def _unknown_characters(self, sequence: str) -> List[str]:
        """Sorted unique characters of a sequence that are not in the alphabet"""
        return sorted(char for char in set(sequence) if char not in self)

    def complement(self, sequence: str) -> str:
        """Returns complementary strand of DNA or RNA sequence strings

        Examples:
            >>> DNA = Alphabet('DNA', 'ACGT')
            >>> DNA.complement('AACTACG')
            'TTGATGC'

        Args:
            sequence (str): Sequence string

        Returns:
            str: complementary strand sequence string

        Raises:
            TypeError: If the alphabet is not DNA or RNA
            ValueError: If the sequence has characters without a complement
        """
        if self.name not in COMPLEMENT:
            raise TypeError("Cannot complement non-DNA or non-RNA alphabet")
        table = COMPLEMENT[self.name]
        unknown = [char for char in sorted(set(sequence)) if ord(char) not in table and char not in "-?"]
        if unknown:
            raise ValueError(f"Cannot complement {self.name} characters {unknown}")
        return sequence.translate(table)

    def translate(self, sequence: str) -> str:
        """Translate DNA or RNA sequence string to amino acid string

        Examples:
            >>> DNA = Alphabet('DNA', 'ACGT')
            >>> DNA.translate('ATGACGACGTAA')
            'MTT*'

        Args:
            sequence (str): Sequence string (sequence length must be multiple of 3)

        Returns:
            str: Amino acid string
        """
        if self.name not in ("DNA", "RNA"):
            raise TypeError("Cannot translate non-DNA or non-RNA alphabet")
        codons = re.findall("...", sequence.upper().replace("U", "T"))
        return "".join(TRANSLATION.get(codon, "X") for codon in codons)


def alphabet_factory(alphabet):
    """
    Factory function that returns a specific alphabet
    """
    return dict(
        DNA=lambda: Alphabet("DNA", "-?acgtnryswkmbdhvACGTNRYSWKMBDHV"),
        RNA=lambda: Alphabet("RNA", "-?acgunryswkmbdhvACGUNRYSWKMBDHV"),
        AminoAcid=lambda: Alphabet("AminoAcid", "*-?abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"),
    )[alphabet]


@dataclass(frozen=True)
class Alphabets:
    """
    Immutable container with commonly used biological sequence alphabets
    """

    DNA: Alphabet = field(default_factory=alphabet_factory("DNA"))
    RNA: Alphabet = field(default_factory=alphabet_factory("RNA"))
    AminoAcid: Alphabet = field(default_factory=alphabet_factory("AminoAcid"))

    def __iter__(self):
        return iter(self.__dict__.values())


alphabets = Alphabets()


def guess_alphabet(sequence: Union[str, Iterable[str]]) -> Alphabet:
    """Guess the alphabet of a sequence string, or the shared alphabet of multiple sequence strings. Gaps and case are
    ignored. Sequences with more than 1% characters that only occur in proteins are amino acids. Other sequences are
    DNA or RNA if at least 90% of the characters are ``ACGTUN``, and amino acids otherwise.

    Short peptides can look like DNA (e.g. ``GATTACA``), these need an explicit alphabet.

    Examples:
        >>> guess_alphabet('ACGTTGCA').name
        'DNA'
        >>> guess_alphabet('MKVLAAGIVGLL').name
        'AminoAcid'
        >>> guess_alphabet(['ACGU', 'GGCC']).name
        'RNA'

    Args:
        sequence (Union[str, Iterable[str]]): Sequence string(s)

    Returns:
        Alphabet: Best matching alphabet

    Raises:
        ValueError: If nucleotide sequences have both T and U
    """
    return _guess_alphabet([sequence] if isinstance(sequence, str) else sequence, strict=True) or alphabets.DNA


def _guess_alphabet(sequences: Iterable[str], strict: bool) -> Optional[Alphabet]:
    """Guess the shared alphabet of sequences, None if there are only gaps. Nucleotides with both T and U raise if
    ``strict``, and are DNA with a warning otherwise (for sequences read from a file)."""
    counts = Counter()
    for sequence in sequences:
        for char in set(sequence):
            counts[char.upper()] += sequence.count(char)
    for gap in "-?":
        del counts[gap]
    total = sum(counts.values())
    if not total:
        return None
    if sum(counts[char] for char in PROTEIN_ONLY) > MAX_PROTEIN_ONLY_FRACTION * total:
        return alphabets.AminoAcid
    if sum(counts[char] for char in NUCLEOTIDES) < MIN_NUCLEOTIDE_FRACTION * total:
        return alphabets.AminoAcid
    if counts["T"] and counts["U"]:
        message = "Nucleotide sequences have both T and U, use alphabet= to set the alphabet"
        if strict:
            raise ValueError(message)
        warn(f"{message}. Using DNA.", stacklevel=2)
    return alphabets.RNA if counts["U"] and not counts["T"] else alphabets.DNA


def quote_gff3(attribute_value: Union[int, str, float]) -> str:
    """Percent-encode characters that have a special meaning in GFF3 attribute values

    Args:
        attribute_value (Union[int, str, float]): Attribute value

    Returns:
        str: Encoded attribute value
    """
    return GFF3_ENCODE_PATTERN.sub(lambda match: f"%{ord(match.group()):02X}", str(attribute_value))


def encode_attribute_value(attribute_value: Iterable[Union[int, str, float]]) -> str:
    """Encode one or more GFF3 attribute values as a comma-separated string

    Args:
        attribute_value (Iterable[Union[int, str, float]]): Single value, or list/tuple of values

    Returns:
        str: Comma-separated, percent-encoded values
    """
    if not isinstance(attribute_value, (list, tuple)):
        attribute_value = [attribute_value]
    return ",".join(quote_gff3(v) for v in attribute_value)


def format_gtf_attribute_string(attributes: Dict[str, Iterable[Union[int, str, float]]]) -> str:
    """Format attributes as a GTF column 9 string (``key "value";``). Attributes with multiple values are written
    as repeated keys.

    Args:
        attributes (Dict[str, Iterable[Union[int, str, float]]]): Attribute names and values

    Returns:
        str: GTF attribute string
    """
    parts = []
    for key, value in attributes.items():
        values = value if isinstance(value, (list, tuple)) else [value]
        parts.extend(f'{key} "{v}";' for v in values)
    return " ".join(parts) if parts else "."


def format_gff_attribute_string(attributes: Dict[str, Iterable[Union[int, str, float]]]) -> str:
    """Format attributes as a GFF3 column 9 string (``key=value;``). ``ID`` and ``Parent`` are written first.

    Args:
        attributes (Dict[str, Iterable[Union[int, str, float]]]): Attribute names and values

    Returns:
        str: GFF3 attribute string
    """
    names = sorted(attributes, key=lambda name: {"ID": 0, "Parent": 1}.get(name, 2))
    return ";".join(f"{quote_gff3(name)}={encode_attribute_value(attributes[name])}" for name in names) or "."


def unquote_gff3(attribute_value: str) -> str:
    """Decode percent-encoded characters in a GFF3 attribute value

    Args:
        attribute_value (str): Encoded attribute value

    Returns:
        str: Decoded attribute value
    """
    return unquote(attribute_value)


def decode_attribute_value(attribute_value: str) -> List[str]:
    """Split a comma-separated GFF3 attribute value and decode every part

    Args:
        attribute_value (str): Encoded attribute value

    Returns:
        List[str]: Decoded values
    """
    return [unquote_gff3(v) for v in attribute_value.split(",")]


def parse_gtf_attribute_string(gtf_attribute_string: str) -> Dict[str, List[str]]:
    """Parse a GTF column 9 string (``key "value";``) into a dictionary. Values are lists: repeated keys are
    collected in the same list.

    Examples:
        >>> dict(parse_gtf_attribute_string('gene_id "g1"; tag "basic"; tag "a;b"; exon_number 2;'))
        {'gene_id': ['g1'], 'tag': ['basic', 'a;b'], 'exon_number': ['2']}

    Args:
        gtf_attribute_string (str): GTF attribute string

    Returns:
        Dict[str, List[str]]: Attribute names and values

    Raises:
        ValueError: If the attribute string can not be parsed
    """
    attributes = defaultdict(list)
    string = gtf_attribute_string.strip()
    if string == ".":
        return attributes
    position = 0
    while position < len(string):
        match = GTF_ATTRIBUTE_PATTERN.match(string, position)
        if not match:
            raise ValueError(f"Error parsing GTF attribute string at position {position}: {gtf_attribute_string}")
        key, value = match.groups()
        attributes[key].append(value[1:-1] if value.startswith('"') else value)
        position = match.end()
    return attributes


def parse_gtf_attribute_items(gtf_attribute_string: str) -> List[Tuple[str, str, bool]]:
    """Parse a GTF column 9 string into its items, in order

    Examples:
        >>> parse_gtf_attribute_items('gene_id "g1"; level 2;')
        [('gene_id', 'g1', True), ('level', '2', False)]

    Args:
        gtf_attribute_string (str): GTF attribute string

    Returns:
        List[Tuple[str, str, bool]]: Name, value, and whether the value was quoted

    Raises:
        ValueError: If the attribute string can not be parsed
    """
    items = []
    string = gtf_attribute_string.strip()
    if string == ".":
        return items
    position = 0
    while position < len(string):
        match = GTF_ATTRIBUTE_PATTERN.match(string, position)
        if not match:
            raise ValueError(f"Error parsing GTF attribute string at position {position}: {gtf_attribute_string}")
        key, value = match.groups()
        quoted = value.startswith('"')
        items.append((key, value[1:-1] if quoted else value, quoted))
        position = match.end()
    return items


def format_gtf_attribute_items(items: Iterable[Tuple[str, Iterable[Any]]], unquoted: Iterable[str] = ()) -> str:
    """Format attributes as a GTF column 9 string: ``key "value";`` separated by one space

    Args:
        items (Iterable[Tuple[str, Iterable[Any]]]): Attribute names and values. Several values are written as
            repeated keys.
        unquoted (Iterable[str]): Names of attributes whose values are written without quotes, where possible

    Returns:
        str: GTF attribute string
    """
    unquoted = set(unquoted)
    parts = []
    for name, values in items:
        for value in values:
            value = str(value)
            if name in unquoted and GTF_UNQUOTED_VALUE.fullmatch(value):
                parts.append(f"{name} {value};")
            else:
                parts.append(f'{name} "{value}";')
    return " ".join(parts) if parts else "."


class FileProblems:
    """Collects problems in a file, to warn once per kind of problem"""

    def __init__(self) -> None:
        self._lines: Dict[str, List[Optional[int]]] = defaultdict(list)

    def add(self, kind: str, line_number: Optional[int] = None) -> None:
        """Add a problem

        Args:
            kind (str): Description of the problem
            line_number (Optional[int]): Line number (0-based)
        """
        self._lines[kind].append(line_number)

    def warn(self, n_lines: int = 5) -> None:
        """Warn about all problems

        Args:
            n_lines (int): Number of line numbers to mention
        """
        for kind, line_numbers in self._lines.items():
            numbers = [str(number + 1) for number in line_numbers[:n_lines] if number is not None]
            where = f" (line {', '.join(numbers)}{', ...' if len(line_numbers) > n_lines else ''})" if numbers else ""
            warn(f"{kind}: {len(line_numbers)} time(s){where}", stacklevel=3)


def parse_gff_attribute_string(
    gff_attribute_string: str, problems: Optional[FileProblems] = None, line_number: Optional[int] = None
) -> Dict[str, List[str]]:
    """Parse a GFF3 column 9 string (``key=value;``) into a dictionary.

    Names are case sensitive. Values are split on commas, so every value is a list. Names and values are
    percent-decoded. See "Column 9: Attributes" in
    https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md

    Examples:
        >>> dict(parse_gff_attribute_string('ID=g1;geneID=x;Note=a%2Cb,c'))
        {'ID': ['g1'], 'geneID': ['x'], 'Note': ['a,b', 'c']}

    Args:
        gff_attribute_string (str): GFF3 attribute string
        problems (Optional[FileProblems]): Collects problems. Problems are immediately warned about when not given.
        line_number (Optional[int]): Line number, used to describe problems

    Returns:
        Dict[str, List[str]]: Attribute names and values
    """
    attributes = dict()
    if gff_attribute_string.strip() == ".":
        return attributes
    found = problems if problems is not None else FileProblems()
    for fragment in gff_attribute_string.split(";"):
        if not fragment.strip():
            continue
        name, separator, value = fragment.lstrip().partition("=")
        name = unquote_gff3(name)
        if not separator or not name:
            found.add("Dropped GFF attribute without name or value, the file will not round-trip", line_number)
            continue
        if name in attributes:
            found.add("Merged repeated GFF attribute, the file will not round-trip", line_number)
        attributes.setdefault(name, []).extend(decode_attribute_value(value))
    for name in attributes:
        for reserved in ("ID", "Parent"):
            if name != reserved and name.lower() == reserved.lower() and reserved not in attributes:
                found.add(f'GFF attribute "{name}" is not "{reserved}": names are case sensitive', line_number)
    if problems is None:
        found.warn()
    return attributes


class SequenceAnnotation(DirectedAcyclicGraph):
    """Sequence annotation: a collection of :class:`SequenceInterval` objects (genes, mRNAs, exons, ...), one per GFF3
    line, linked into a directed acyclic graph by their ``Parent`` attributes.

    The GFF3 ``ID`` of a line is its :attr:`~SequenceInterval.feature_id`. Lines with the same ``feature_id`` and type
    are one feature (such as a CDS split over several lines), and a child is linked to every line of its parent.
    Lines without an ``ID`` are unnamed: they can't be parents, and are reached by object, not by name.

    ``annotation["x"]`` returns the one interval named ``x``, and raises if several lines have that name: use
    :meth:`select` to get all of them. Selections (from :meth:`select`, :meth:`filter`, :meth:`groupby` and the
    ``children`` and ``parents`` of intervals) hold the same interval objects as the annotation they come from.

    Examples:
        >>> gff = (
        ...     "ctg1\\t.\\tgene\\t1\\t90\\t.\\t+\\t.\\tID=gene1\\n"
        ...     "ctg1\\t.\\tmRNA\\t1\\t90\\t.\\t+\\t.\\tID=mRNA1;Parent=gene1\\n"
        ...     "ctg1\\t.\\tCDS\\t1\\t30\\t.\\t+\\t0\\tID=cds1;Parent=mRNA1\\n"
        ...     "ctg1\\t.\\tCDS\\t61\\t90\\t.\\t+\\t0\\tID=cds1;Parent=mRNA1\\n"
        ... )
        >>> annotation = SequenceAnnotation.from_gff(string=gff)
        >>> len(annotation)
        4
        >>> annotation["mRNA1"].parent_ids
        ['gene1']
        >>> [interval.feature_id for interval in annotation["gene1"].descendants]
        ['mRNA1', 'cds1', 'cds1']
        >>> [interval.start for interval in annotation.select(feature_id="cds1")]
        [1, 61]
        >>> annotation.rename("cds1", "protein1")
        >>> annotation["mRNA1"].children.select(feature_id="protein1").elements[0].end
        30

    An annotation belongs to at most one owner, a sequence collection (:attr:`SequenceCollection.annotation`) or a
    :class:`Sequence`, which gives intervals their bases: :attr:`sequence` and :meth:`sequences`.
    """

    _copied_state = ("_gff_headers", "_comments", "_trailing_comments")
    _parent_label = "Parent"
    _selectable = ("feature_id", "seqid", "start", "end", "strand", "interval_type")
    # the collection or Sequence this annotation belongs to
    _attached: Optional[Any] = None

    def __init__(self) -> None:
        super().__init__()
        # comments and directives before the first line
        self._gff_headers: List[str] = list()
        # comments and directives after the first line: by the key of the line they precede, or at the end
        self._comments: Dict[int, List[str]] = dict()
        self._trailing_comments: List[str] = list()

    @property
    def intervals(self) -> List["SequenceInterval"]:
        """List of all intervals"""
        return list(self)

    def _check_element(self, element: Any) -> None:
        if not isinstance(element, SequenceInterval):
            raise TypeError(f"Can only add SequenceInterval objects, not {type(element).__name__}")

    def _may_link(self, parent: "SequenceInterval", child: "SequenceInterval", name: str) -> bool:
        # lines read from GTF (or nested in json) name a parent of a given type: a gene and a transcript can share an ID
        types = child._parent_types.get(name)
        return types is None or parent.interval_type in types

    def _parent_keys_for(self, element: "SequenceInterval", name: str) -> List[int]:
        if name not in element._parent_types:
            return list(self._names.get(name, ()))
        return super()._parent_keys_for(element, name)

    def _change_name(self, elements: List["SequenceInterval"], new: Optional[str]) -> None:
        old = elements[0].feature_id
        super()._change_name(elements, new)
        if old is None or new is None:
            return
        # stored GTF IDs of the renamed lines and their descendants, where they are equal to the old name
        for element in elements:
            if element.interval_type == "gene":
                name = "gene_id"
            elif element.interval_type in GTF_TRANSCRIPT_TYPES:
                name = "transcript_id"
            else:
                continue
            for line in self._traverse([element._key], "_child_keys"):
                values = line._attributes.get(name)
                if values and old in values:
                    line._attributes[name] = [new if value == old else value for value in values]

    def _check_new_line(self, element: "SequenceInterval", same_name: List["SequenceInterval"]) -> None:
        for other in same_name:
            if other._line_key() != element._line_key():
                raise ValueError(
                    f"{element.feature_id} is taken by an interval with a different seqid, type, strand or parents"
                )

    def _check_rename(self, name: str, elements: List["SequenceInterval"]) -> None:
        types = sorted({str(element.interval_type) for element in elements})
        if len(types) > 1:
            raise ValueError(f"{name} names intervals of several types ({', '.join(types)}), use set_feature_id")

    def _lines_named(self, name: str) -> List["SequenceInterval"]:
        lines = super()._lines_named(name)
        types = sorted({str(line.interval_type) for line in lines})
        if len(types) > 1:
            raise ValueError(f"{name} names intervals of several types ({', '.join(types)}), give the interval")
        return lines

    def _same_feature(self, element: "SequenceInterval") -> List["SequenceInterval"]:
        if element.feature_id is None:
            return [element]
        return [line for line in self._owner._find(element.feature_id) if line.interval_type == element.interval_type]

    def _check_relink(self, element: "SequenceInterval", plan: Dict[str, List[int]]) -> None:
        if not element._read_from_gtf:
            return
        # a line read from GTF names its parent by gene_id or transcript_id
        if element.interval_type == "gene":
            allowed: Tuple[str, ...] = ()
        elif element.interval_type in GTF_TRANSCRIPT_TYPES:
            allowed = ("gene",)
        else:
            allowed = ("gene", *GTF_TRANSCRIPT_TYPES)
        types = {self._elements[key].interval_type for keys in plan.values() for key in keys}
        if len(plan) > 1 or not types <= set(allowed):
            expected = f"one parent of type {' or '.join(allowed)}" if allowed else "no parent"
            raise ValueError(f"{element._describe()} was read from GTF, which can only give it {expected}")

    def _relinked(self, elements: Dict[int, "SequenceInterval"], plans: Dict[int, Dict[str, List[int]]]) -> None:
        for key, element in elements.items():
            roles = dict()
            for name, keys in plans[key].items():
                types = tuple(dict.fromkeys(self._elements[parent_key].interval_type for parent_key in keys))
                if not keys:
                    if name in element._parent_types:
                        roles[name] = element._parent_types[name]
                elif element._read_from_gtf:
                    roles[name] = GTF_TRANSCRIPT_TYPES if types[0] in GTF_TRANSCRIPT_TYPES else ("gene",)
                elif len({line.interval_type for line in self._find(name)}) > 1:
                    roles[name] = types
            if roles or "_parent_types" in element.__dict__:
                element._parent_types = roles
        # stored GTF IDs follow the new links
        for line in self._traverse(elements, "_child_keys"):
            if line._read_from_gtf and line.interval_type != "gene":
                if line.interval_type not in GTF_TRANSCRIPT_TYPES:
                    line._set_gtf_id("transcript_id", line._nearest_ancestor_id(GTF_TRANSCRIPT_TYPES))
                line._set_gtf_id("gene_id", line._nearest_ancestor_id(("gene",)))

    def _check_replace(self, old: "SequenceInterval", new: "SequenceInterval") -> None:
        same_feature = self._same_feature(old)
        if new.feature_id != old.feature_id:
            if len(same_feature) > 1:
                raise ValueError(
                    f"{old._describe()} is one line of a feature with several lines: its replacement must have the "
                    "same feature_id, use rename to rename all lines"
                )
            if new.feature_id is not None:
                self._check_name(new.feature_id)
        elif len(same_feature) > 1:
            columns = (new.seqid, new.interval_type, new.strand)
            if columns != (old.seqid, old.interval_type, old.strand):
                raise ValueError(
                    f"{old._describe()} is one line of a feature with several lines: its replacement must have the "
                    "same seqid, type and strand"
                )

    def _take_over(self, old: "SequenceInterval", new: "SequenceInterval") -> None:
        new.__dict__.pop("_parent_types", None)
        if "_parent_types" in old.__dict__:
            new._parent_types = old._parent_types

    def select(self, *interval_types: str, **criteria: Any) -> "SequenceAnnotation":
        """Select the intervals of any of the given types that match all criteria. Every criterion is a value that
        must be equal.

        Examples:
            >>> gff = "ctg1\\t.\\tgene\\t1\\t90\\t.\\t+\\t.\\tID=gene1\\nctg1\\t.\\texon\\t1\\t30\\t.\\t+\\t.\\tParent=gene1\\n"
            >>> annotation = SequenceAnnotation.from_gff(string=gff)
            >>> [interval.interval_type for interval in annotation.select(start=1, strand="+")]
            ['gene', 'exon']
            >>> len(annotation.select("exon"))
            1
            >>> len(annotation.select(feature_id=None))
            1

        Args:
            *interval_types (str): Types, such as ``"CDS"`` or ``"exon"``: all types when none are given
            **criteria: Any of ``feature_id``, ``seqid``, ``start``, ``end``, ``strand`` and ``interval_type``

        Returns:
            SequenceAnnotation: Selection, empty if no interval matches

        Raises:
            TypeError: For other keywords
        """
        unknown = set(criteria) - set(self._selectable)
        if unknown:
            raise TypeError(f"Can not select by {', '.join(sorted(unknown))}, only by {', '.join(self._selectable)}")
        intervals = self
        if isinstance(criteria.get("feature_id"), str):
            intervals = self._find(criteria["feature_id"])
        return self._select(
            interval
            for interval in intervals
            if (not interval_types or interval.interval_type in interval_types)
            and all(getattr(interval, name) == value for name, value in criteria.items())
        )

    # Sequences of intervals

    @property
    def sequence(self) -> str:
        """Bases of the intervals: their lines sorted by position and joined, reverse complemented on the ``-``
        strand. Phase is not used.

        Examples:
            >>> gff = (
            ...     "ctg1\\t.\\tmRNA\\t1\\t9\\t.\\t-\\t.\\tID=mRNA1\\n"
            ...     "ctg1\\t.\\tCDS\\t1\\t3\\t.\\t-\\t0\\tID=cds1;Parent=mRNA1\\n"
            ...     "ctg1\\t.\\tCDS\\t7\\t9\\t.\\t-\\t0\\tID=cds1;Parent=mRNA1\\n"
            ... )
            >>> seqs = SequenceCollection([("ctg1", "TTAGGGCAT")], annotation=SequenceAnnotation.from_gff(string=gff))
            >>> seqs.annotation["mRNA1"].children.select("CDS").sequence
            'ATGTAA'

        Raises:
            ValueError: If the annotation belongs to no collection or sequence, if there are no intervals, or if they
                are on several sequences or strands, overlap, or lie outside their sequence
            KeyError: If the sequence of the intervals is not in the collection
        """
        return self._owner._joined(list(self))

    def sequences(self, *parts: str) -> "SequenceCollection":
        """Sequences of the features in this annotation: one per feature (the lines of a multi-line feature are
        joined, see :attr:`sequence`), or, with ``parts``, the joined children of those types of each feature.

        Examples:
            >>> gff = (
            ...     "ctg1\\t.\\tmRNA\\t1\\t9\\t.\\t+\\t.\\tID=mRNA1\\n"
            ...     "ctg1\\t.\\tCDS\\t1\\t3\\t.\\t+\\t0\\tParent=mRNA1\\n"
            ...     "ctg1\\t.\\tCDS\\t7\\t9\\t.\\t+\\t0\\tParent=mRNA1\\n"
            ... )
            >>> seqs = SequenceCollection([("ctg1", "ATGCCCTAA")], annotation=SequenceAnnotation.from_gff(string=gff))
            >>> proteins = seqs.annotation.select("mRNA").sequences("CDS").translate()
            >>> proteins.to_fasta()
            '>mRNA1\\nM*'

        Args:
            *parts (str): Types of children, such as ``"CDS"`` or ``"exon"``

        Returns:
            SequenceCollection: Sequences named by ``feature_id``, or ``seqid:start-end`` for unnamed lines

        Raises:
            ValueError: As :attr:`sequence`, and if headers are not unique
            KeyError: As :attr:`sequence`
        """
        owner = self._owner
        features: Dict[Any, List[SequenceInterval]] = dict()
        for interval in self:
            key = interval._key if interval.feature_id is None else (interval.feature_id, interval.interval_type)
            features.setdefault(key, []).append(interval)
        records = []
        for lines in features.values():
            first = lines[0]
            header = first.feature_id or f"{first.seqid}:{first.start}-{first.end}"
            if parts:
                keys = dict.fromkeys(key for line in lines for key in line._child_keys)
                lines = [owner._elements[key] for key in keys if owner._elements[key].interval_type in parts]
                if not lines:
                    raise ValueError(f"{first._describe()} has no children of type {' or '.join(parts)}")
            records.append((header, owner._joined(lines)))
        return SequenceCollection(records, alphabet=owner._bases_owner()._alphabet_of())

    def _bases_owner(self) -> Any:
        attached = self._owner._attached
        if attached is None:
            raise ValueError("The annotation belongs to no sequence collection or sequence, so it has no bases")
        return attached

    def _joined(self, intervals: List["SequenceInterval"]) -> str:
        if not intervals:
            raise ValueError("There are no intervals to get bases of")
        attached = self._bases_owner()
        seqids = {interval.seqid for interval in intervals}
        strands = {interval.strand for interval in intervals}
        if len(seqids) > 1:
            raise ValueError(f"The intervals are on several sequences: {', '.join(sorted(map(str, seqids)))}")
        if len(strands) > 1:
            raise ValueError(f"The intervals are on several strands: {', '.join(sorted(map(str, strands)))}")
        intervals = sorted(intervals, key=lambda interval: (interval.start, interval.end))
        (seqid,) = seqids
        bases = attached._bases_of(seqid)
        for index, interval in enumerate(intervals):
            if index and interval.start <= intervals[index - 1].end:
                raise ValueError(f"{intervals[index - 1]._describe()} and {interval._describe()} overlap")
            if interval.start < 1 or interval.end > len(bases):
                raise ValueError(f"{interval._describe()} lies outside {seqid} (length {len(bases)})")
        joined = "".join(bases[interval.start - 1 : interval.end] for interval in intervals)
        if strands == {"-"}:
            joined = attached._alphabet_of().complement(joined[::-1])
        return joined

    # Owners

    def _attach(self, owner: Any) -> None:
        """Make ``owner`` (a collection or Sequence) the owner, after checking the intervals"""
        if self._is_selection:
            raise TypeError("A selection can not be attached, attach the annotation it was selected from")
        if self._attached is not None and self._attached is not owner:
            raise ValueError("The annotation already belongs to a collection or sequence, attach a copy (copy())")
        owner._check_intervals(self)
        self._attached = owner

    def add(self, element: "SequenceInterval") -> None:
        if self._attached is not None and isinstance(element, SequenceInterval) and not self._is_selection:
            self._attached._check_intervals([element])
        super().add(element)
        # new lines go after the comments at the end of the file
        if self._trailing_comments:
            self._comments[element._key] = self._trailing_comments
            self._trailing_comments = []

    def copy(self) -> "SequenceAnnotation":
        new = super().copy()
        new._attached = None
        return new

    copy.__doc__ = DirectedAcyclicGraph.copy.__doc__

    def _derived(self, change: Optional[Callable[["SequenceInterval"], bool]] = None) -> "SequenceAnnotation":
        """New annotation with copies of the intervals, changed by ``change`` (which returns ``False`` to leave a line
        out), and the comments of the lines, without file headers. Links to lines that are left out are dropped with a
        warning."""
        owner = self._owner
        kept: Dict[int, SequenceInterval] = dict()
        for interval in self:
            line = deepcopy(interval)
            if change is None or change(line) is not False:
                kept[interval._key] = line
        n_dropped = 0
        for key, line in kept.items():
            parent_keys = owner._elements[key]._parent_keys
            lost = [
                name
                for name in dict.fromkeys(line._parents)
                if any(owner._elements[parent]._name == name for parent in parent_keys)
                and not any(parent in kept and owner._elements[parent]._name == name for parent in parent_keys)
            ]
            if lost:
                n_dropped += 1
                line._parents = [name for name in line._parents if name not in lost]
                if any(name in line._parent_types for name in lost):
                    line._parent_types = {name: types for name, types in line._parent_types.items() if name not in lost}
        new = SequenceAnnotation()
        for key, line in kept.items():
            new._insert_line(line, owner._comments.get(key))
        new._link_all(FileProblems())
        if n_dropped:
            warn(f"{n_dropped} interval(s) lost links to parents that are left out", stacklevel=4)
        return new

    def _remove_lines(self, keys: Iterable[int]) -> Callable[[], None]:
        """Check that the lines can be removed together, and return a function that removes them"""
        keys = set(keys)
        orphans = [
            self._elements[child]
            for key in keys
            for child in self._elements[key]._child_keys
            if child not in keys and set(self._elements[child]._parent_keys) <= keys
        ]
        if orphans:
            raise ValueError(
                f"Would leave intervals without parent: {', '.join(child._describe() for child in orphans)}"
            )

        def remove() -> None:
            remaining = set(keys)
            while remaining:
                leaves = [key for key in sorted(remaining) if not set(self._elements[key]._child_keys) & remaining]
                for key in leaves:
                    self.pop(self._elements[key])
                    remaining.discard(key)

        return remove

    def _merge(self, other: "SequenceAnnotation", removed: Iterable[int] = ()) -> Callable[[], None]:
        """Check that copies of the lines of ``other`` can be added, once the lines with keys in ``removed`` are gone,
        and return a function that adds them, with their comments"""
        removed = set(removed)
        lines = [(deepcopy(line), other._owner._comments.get(line._key)) for line in other]
        for line, _ in lines:
            if line.feature_id is not None:
                same_name = [element for element in self._find(line.feature_id) if element._key not in removed]
                self._check_new_line(line, same_name)

        def merge() -> None:
            new_keys: Dict[int, None] = dict()
            for line, comments in lines:
                self._insert_line(line, comments)
                new_keys[line._key] = None
            new_names = {line._name for line, _ in lines if line._name is not None}
            declaring = [key for name in new_names for key in self._declared.get(name, ()) if key not in new_keys]
            for key in dict.fromkeys([*new_keys, *declaring]):
                element = self._elements[key]
                for name in element._parents:
                    if key not in new_keys and name not in new_names:
                        continue
                    descendants = self._descendant_keys([key])
                    for parent_key in self._parent_keys_for(element, name):
                        if parent_key not in descendants and parent_key not in element._parent_keys:
                            self._link(parent_key, key)

        return merge

    def set_feature_id(self, interval: "SequenceInterval", feature_id: Optional[str]) -> None:
        """Set the ``feature_id`` (the GFF3 ``ID``) of a single line, and update the ``Parent`` attributes of its
        children. Use :meth:`rename` to rename a feature that spans several lines.

        Args:
            interval (SequenceInterval): Interval in this annotation
            feature_id (Optional[str]): New name, ``None`` to remove it

        Raises:
            KeyError: If the interval is not in this annotation
            ValueError: If the name is taken, if the interval is one line of a feature with several lines, or if it
                has children and ``feature_id`` is ``None``
        """
        owner = self._owner
        interval = owner._resolve(interval)
        old = interval.feature_id
        if feature_id == old:
            return
        if old is not None and any(
            other is not interval and other.interval_type == interval.interval_type for other in owner._find(old)
        ):
            raise ValueError(f"This interval is one line of the feature {old}, use rename to rename all its lines")
        if feature_id is not None:
            owner._check_name(feature_id)
        owner._change_name([interval], feature_id)

    @staticmethod
    def _read_lines(
        string: str, problems: "FileProblems", parse_line: Callable[[str, int], "SequenceInterval"]
    ) -> Tuple[List[str], List[Tuple["SequenceInterval", List[str]]], List[str]]:
        """Read the lines of a GFF3 or GTF file: the header, every interval with the comments before it, and the
        comments at the end"""
        headers: List[str] = []
        lines: List[Tuple[SequenceInterval, List[str]]] = []
        comments: List[str] = []
        for line_number, line in enumerate(string.split("\n")):
            line = line.strip()
            if not line:
                continue
            if line == "##FASTA":
                problems.add("Dropped ##FASTA section, the file will not round-trip", line_number)
                break
            if line[0] == "#":
                (comments if lines else headers).append(line)
                continue
            interval = parse_line(line, line_number)
            interval._line_number = line_number
            lines.append((interval, comments))
            comments = []
        return headers, lines, comments

    def _insert_line(self, interval: "SequenceInterval", comments: Optional[List[str]] = None) -> None:
        self._insert(interval)
        if comments:
            self._comments[interval._key] = list(comments)

    @staticmethod
    def _read_string(filename: Optional[str], string: Optional[str]) -> str:
        assert filename or string is not None
        assert not (filename and string)
        if filename:
            with open(filename) as filehandle:
                return filehandle.read()
        return string

    @classmethod
    def from_gtf(
        cls,
        filename: Optional[str] = None,
        string: Optional[str] = None,
    ) -> "SequenceAnnotation":
        """Read a GTF formatted file or string. Exactly one of ``filename`` or ``string`` must be given.

        The :attr:`~SequenceInterval.feature_id` of a gene line is its ``gene_id``, that of a transcript or mRNA line
        its ``transcript_id``. Other lines are unnamed. Lines are linked by role: a line with a ``transcript_id``
        to the transcript, a transcript (or a line without ``transcript_id``) to the gene, so a gene and a transcript
        can share an ID. Genes and transcripts without a line of their own are created, spanning their lines, and
        marked :attr:`~SequenceInterval.implied`: :meth:`to_gtf` leaves them out.

        Comments, the quoting of values, and attributes named ``ID`` or ``Parent`` are kept, so that :meth:`to_gtf`
        writes the file as it was read. Lines written differently, such as with other spacing, are warned about.

        Examples:
            >>> gtf = (
            ...     'ctg1\\t.\\texon\\t100\\t200\\t.\\t+\\t.\\tgene_id "g1"; transcript_id "t1";\\n'
            ...     'ctg1\\t.\\texon\\t300\\t400\\t.\\t+\\t.\\tgene_id "g1"; transcript_id "t1";\\n'
            ... )
            >>> annotation = SequenceAnnotation.from_gtf(string=gtf)
            >>> gene = annotation["g1"]
            >>> gene.start, gene.end, gene.implied
            (100, 400, True)
            >>> [(interval.interval_type, interval.feature_id) for interval in gene.descendants]
            [('transcript', 't1'), ('exon', None), ('exon', None)]
            >>> annotation.to_gtf() == gtf
            True

        Args:
            filename (Optional[str]): GTF filename
            string (Optional[str]): GTF formatted string

        Returns:
            SequenceAnnotation: Sequence annotation

        Raises:
            ValueError: If a line does not have 9 columns, a start or end that is not an integer, or column 9 can not be
                parsed
        """
        string = cls._read_string(filename, string)
        problems = FileProblems()
        headers, lines, trailing = cls._read_lines(
            string,
            problems,
            lambda line, line_number: SequenceInterval.from_gtf_line(line, line_number, problems=problems),
        )

        def first_value(interval: "SequenceInterval", name: str) -> Optional[str]:
            values = interval._attributes.get(name)
            return values[0] if values else None

        gene_lines = {first_value(iv, "gene_id") for iv, _ in lines if iv.interval_type == "gene"}
        transcript_lines = {
            first_value(iv, "transcript_id") for iv, _ in lines if iv.interval_type in GTF_TRANSCRIPT_TYPES
        }
        implied_genes: Dict[str, SequenceInterval] = dict()
        implied_transcripts: Dict[str, SequenceInterval] = dict()
        ordered: List[Tuple[SequenceInterval, List[str]]] = []
        for interval, comments in lines:
            gene_id, transcript_id = first_value(interval, "gene_id"), first_value(interval, "transcript_id")
            is_gene = interval.interval_type == "gene"
            is_transcript = interval.interval_type in GTF_TRANSCRIPT_TYPES
            if gene_id and not is_gene and gene_id not in gene_lines and gene_id not in implied_genes:
                implied_genes[gene_id] = SequenceInterval._implied_line(interval, "gene", gene_id, None)
                ordered.append((implied_genes[gene_id], []))
            if (
                transcript_id
                and not (is_gene or is_transcript)
                and transcript_id not in transcript_lines
                and transcript_id not in implied_transcripts
            ):
                implied_transcripts[transcript_id] = SequenceInterval._implied_line(
                    interval, "transcript", transcript_id, gene_id
                )
                ordered.append((implied_transcripts[transcript_id], []))
            ordered.append((interval, comments))

        # implied lines span the lines that name them
        for interval, _ in lines:
            spanning = []
            if interval.interval_type != "gene":
                spanning.append(implied_genes.get(first_value(interval, "gene_id")))
                if interval.interval_type not in GTF_TRANSCRIPT_TYPES:
                    spanning.append(implied_transcripts.get(first_value(interval, "transcript_id")))
            for implied in spanning:
                if implied is not None:
                    implied.start = min(implied.start, interval.start)
                    implied.end = max(implied.end, interval.end)

        sequence_annotation = cls()
        sequence_annotation._gff_headers = headers
        for interval, comments in ordered:
            sequence_annotation._insert_line(interval, comments)
        sequence_annotation._trailing_comments = trailing
        sequence_annotation._check_shared_ids(problems, by_type=True)
        sequence_annotation._link_all(problems)
        problems.warn()
        return sequence_annotation

    def to_gtf(self) -> str:
        """GTF formatted string with the comments that were read and all intervals, except
        :attr:`~SequenceInterval.implied` ones. A selection is written with the header and the comments before its
        lines. ``mRNA`` is written as ``transcript``.

        Lines read from GTF are written as they were read. Other lines get a ``gene_id`` and ``transcript_id`` from
        their links where they don't have one, see :attr:`SequenceInterval.gtf_attributes`.

        Returns:
            str: GTF formatted string
        """
        return self._write_lines(lambda interval: interval.to_gtf_line(), skip=lambda interval: interval.implied)

    @classmethod
    def from_gff(
        cls,
        filename: Optional[str] = None,
        string: Optional[str] = None,
    ) -> "SequenceAnnotation":
        """Read a GFF3 formatted file or string. Exactly one of ``filename`` or ``string`` must be given.

        Comments and directives are kept, and written by :meth:`to_gff`. Reading stops at a ``##FASTA`` line.
        Problems in the file are warned about, see ``specs/0.1.0.md``: lines are kept as they are whenever possible,
        so that they can be written unchanged.

        Args:
            filename (Optional[str]): GFF3 filename
            string (Optional[str]): GFF3 formatted string

        Returns:
            SequenceAnnotation: Sequence annotation

        Raises:
            ValueError: If a line does not have 9 columns, or a start or end that is not an integer
        """
        string = cls._read_string(filename, string)
        problems = FileProblems()
        headers, lines, trailing = cls._read_lines(
            string,
            problems,
            lambda line, line_number: SequenceInterval.from_gff_line(
                gff_line=line,
                line_number=line_number,
                attribute_parser=partial(parse_gff_attribute_string, problems=problems, line_number=line_number),
                problems=problems,
            ),
        )
        sequence_annotation = cls()
        sequence_annotation._gff_headers = headers
        for interval, comments in lines:
            sequence_annotation._insert_line(interval, comments)
        sequence_annotation._trailing_comments = trailing
        sequence_annotation._check_shared_ids(problems)
        sequence_annotation._link_all(problems)
        problems.warn()
        return sequence_annotation

    def _check_shared_ids(self, problems: "FileProblems", by_type: bool = False) -> None:
        """Warn about lines that share an ID but differ. With by_type, lines of different types may share an ID, as
        a gene and a transcript in GTF."""
        for keys in self._names.values():
            groups: Dict[Any, List[SequenceInterval]] = dict()
            for key in keys:
                line = self._elements[key]
                groups.setdefault(line.interval_type if by_type else None, []).append(line)
            for lines in groups.values():
                if len({line._line_key() for line in lines}) > 1:
                    for line in lines:
                        problems.add("Lines sharing an ID differ in seqid, type, strand or Parent", line._line_number)

    def pop(self, item: Union[str, "SequenceInterval"]) -> "SequenceInterval":
        interval = self._resolve(item) if not self._is_selection else item
        key = getattr(interval, "_key", None)
        popped = super().pop(item)
        # comments before the removed line move to the next line
        comments = self._comments.pop(key, None)
        if comments:
            next_key = next((other for other in self._elements if other > key), None)
            if next_key is None:
                self._trailing_comments = comments + self._trailing_comments
            else:
                self._comments[next_key] = comments + self._comments.get(next_key, [])
        return popped

    add.__doc__ = DirectedAcyclicGraph.add.__doc__
    pop.__doc__ = DirectedAcyclicGraph.pop.__doc__

    def to_gff(self) -> str:
        """GFF3 formatted string with the comments and directives that were read, and all intervals. A selection is
        written with the header and the comments before its lines.

        A ``###`` directive promises that no later line refers to an earlier one. It is left out where an edit broke
        that promise.

        Returns:
            str: GFF3 formatted string

        Raises:
            ValueError: If a ``Parent`` would be ambiguous (a gene and a transcript from GTF with the same ID), or a line
                read from GTF has attributes named ``ID`` or ``Parent``
        """
        owner = self._owner
        for interval in self:
            for name, types in interval._parent_types.items():
                if name not in interval._parents:
                    continue
                others = sorted({str(other.interval_type) for other in owner._find(name)} - set(map(str, types)))
                if others:
                    raise ValueError(
                        f"Parent={name} would be ambiguous in GFF3: {name} names a {interval._describe_parent(name)} "
                        f"and a {', '.join(others)}. Use set_feature_id to give one of them another ID"
                    )
        return self._write_lines(lambda interval: interval.to_gff_line())

    def _write_lines(
        self, line_writer: Callable[["SequenceInterval"], str], skip: Callable[["SequenceInterval"], bool] = None
    ) -> str:
        """Write the header, the intervals (except skipped ones) with the comments before them, and, if this is not a
        selection, the comments at the end"""
        owner = self._owner
        intervals = list(self)
        position = {interval._key: index for index, interval in enumerate(intervals)}
        # crossing[i] counts the links between a line before line i and a line from line i onward
        crossing = [0] * (len(intervals) + 1)
        for index, interval in enumerate(intervals):
            for parent_key in interval._parent_keys:
                other = position.get(parent_key)
                if other is not None and other != index:
                    first, last = sorted((index, other))
                    crossing[first + 1] += 1
                    crossing[last + 1] -= 1
        lines = list(owner._gff_headers)
        crossed = 0
        for index, interval in enumerate(intervals):
            crossed += crossing[index]
            lines.extend(
                comment for comment in owner._comments.get(interval._key, ()) if not (comment == "###" and crossed)
            )
            if skip is None or not skip(interval):
                lines.append(line_writer(interval))
        if not self._is_selection:
            lines.extend(owner._trailing_comments)
        return "".join(f"{line}\n" for line in lines)

    @classmethod
    def from_json(
        cls,
        filename: Optional[str] = None,
        string: Optional[str] = None,
    ) -> "SequenceAnnotation":
        """Read a json formatted file or string, as written by :meth:`to_json`: a betula ``annotation-collection``
        (https://github.com/holmrenser/betula). Exactly one of ``filename`` or ``string`` must be given.

        A list of betula ``annotation`` nodes is read too, flat or nested (see :meth:`SequenceInterval.to_dict`). A
        line is linked to the line it is nested in, and by name to the other parents in its ``Parent`` attribute.

        Args:
            filename (Optional[str]): json filename
            string (Optional[str]): json formatted string

        Returns:
            SequenceAnnotation: Sequence annotation

        Raises:
            ValueError: If the json is not an annotation collection, an annotation, or a list of annotations
        """
        data = json.loads(cls._read_string(filename, string))
        sequence_annotation = cls()
        if isinstance(data, dict) and "features" in data:
            sequence_annotation._gff_headers = list(data.get("headers", []))
            nodes = data["features"]
            sequence_annotation._trailing_comments = list(data.get("trailing_comments", []))
        elif isinstance(data, dict):
            nodes = [data]
        elif isinstance(data, list):
            nodes = data
        else:
            raise ValueError("json annotations must be an annotation collection, an annotation, or a list of them")
        problems = FileProblems()

        def visit(node: Dict[str, Any], enclosing: Optional[SequenceInterval]) -> None:
            interval = SequenceInterval.from_dict(node)
            if enclosing is not None:
                name = enclosing.feature_id
                if name is None:
                    problems.add("Nested under a line without ID, not linked")
                else:
                    if name not in interval._parents:
                        problems.add("Nested under a line that Parent does not name, added to Parent")
                        interval._parents.insert(0, name)
                    # nesting says which line it belongs to, also when lines of several types share the name
                    interval._parent_types = {**interval._parent_types, name: (enclosing.interval_type,)}
            sequence_annotation._insert_line(interval, node.get("comments"))
            for child in node.get("children") or ():
                visit(child, interval)

        for node in nodes:
            visit(node, None)
        sequence_annotation._check_shared_ids(problems, by_type=True)
        sequence_annotation._link_all(problems)
        problems.warn()
        return sequence_annotation

    def to_json(self, indent: Optional[int] = None) -> str:
        """json formatted string: a betula ``annotation-collection`` (https://github.com/holmrenser/betula), with the
        header and comments, and the intervals as nested ``annotation`` nodes. Every line appears once, nested under
        the first of its parents that is present. A selection is written with the header and the comments before its
        lines.

        Line order: json keeps the lines in nesting order (each line after its parent), not file order. Reading the
        json back and writing GFF3 or GTF gives the same lines, but a line moves when it sits between the lines of a
        tree it does not belong to, such as a ``repeat_region`` between the exons of a gene: it then comes after the
        whole tree, with the comments before it. For a file sorted by position, sorting the output the same way gives
        the original order back, except between lines with the same start that belong to different trees. json
        written by :meth:`to_json` and read back gives the same json.

        Args:
            indent (Optional[int]): Indentation, passed to :func:`json.dumps`

        Returns:
            str: json formatted string

        Raises:
            ValueError: If a line can not be written in the betula schema, see :meth:`SequenceInterval.to_dict`
        """
        owner = self._owner
        intervals = list(self)
        present = {interval._key for interval in intervals}
        nodes = {interval._key: interval._node(owner._comments.get(interval._key)) for interval in intervals}
        features = []
        for interval in intervals:
            parent_key = interval._nesting_parent(present)
            (features if parent_key is None else nodes[parent_key]["children"]).append(nodes[interval._key])
        collection = dict(type="annotation-collection", headers=list(owner._gff_headers), features=features)
        if not self._is_selection:
            collection["trailing_comments"] = list(owner._trailing_comments)
        return json.dumps(collection, indent=indent)


class SequenceInterval(DAGElement):
    """Single annotated interval on a sequence, such as a gene, mRNA, exon or CDS. Corresponds to one line in a
    GFF3 or GTF file.

    The eight fixed GFF3 columns are stored as attributes (``seqid``, ``source``, ``interval_type``, ``start``,
    ``end``, ``score``, ``strand``, ``phase``). Column 9 attributes are accessed by their exact name and have list
    values: ``interval["geneID"]``, or ``interval.attributes`` for all attributes. Predefined GFF3 attributes are also
    available in lowercase (``interval.name`` for ``Name``), and are ``None`` when missing.

    The ``ID`` and ``Parent`` attributes are read-only: they are part of the graph, and changed through the
    :class:`SequenceAnnotation` (``rename``, ``set_feature_id``). The first ``ID`` is :attr:`feature_id`.

    Examples:
        >>> interval = SequenceInterval.from_gff_line("ctg1\\t.\\tgene\\t1000\\t9000\\t.\\t+\\t.\\tID=gene1;Name=EDEN")
        >>> interval.interval_type, interval.start, interval.end, interval.strand
        ('gene', 1000, 9000, '+')
        >>> interval.name
        ['EDEN']
        >>> interval["geneID"] = "x"
        >>> interval.attributes
        {'ID': ('gene1',), 'Name': ['EDEN'], 'geneID': ['x']}

    Args:
        feature_id (Optional[str]): Name (the GFF3 ``ID``), ``None`` for an unnamed interval
        seqid (Optional[str]): Name of the sequence the interval is on (e.g. a chromosome)
        source (Optional[str]): Program or database that produced the interval
        interval_type (Optional[str]): Feature type, e.g. ``gene``, ``mRNA``, ``exon`` or ``CDS``
        start (Optional[int]): Start position (as in GFF3: 1-based, inclusive)
        end (Optional[int]): End position (as in GFF3: 1-based, inclusive)
        score (Optional[float]): Score
        strand (Optional[str]): ``+``, ``-``, ``.`` or ``?``
        phase (Optional[str]): Phase of CDS intervals: ``0``, ``1``, ``2`` or ``.``
        parents (Optional[Union[List[str], str]]): Names of parent intervals (the GFF3 ``Parent``)
        attributes (Optional[Mapping[str, Any]]): Column 9 attributes, other than ``ID`` and ``Parent``
    """

    _fields = (
        "seqid",
        "source",
        "interval_type",
        "start",
        "end",
        "score",
        "strand",
        "phase",
    )
    _read_only_attributes = ("ID", "Parent")
    _gtf_interval_types = dict(mRNA="transcript")

    # Rarely used state, as class defaults that lines replace (never change in place) when they need it, which keeps
    # reading and copying fast.
    # Types a parent must have, by parent name: set for lines read from GTF, or nested in json
    _parent_types: Mapping[str, Tuple[str, ...]] = MappingProxyType({})
    _implied = False
    # score as read, written while the score is unchanged
    _score_text: Optional[str] = None
    # GTF: read from GTF, names of attributes written without quotes, and attributes named ID or Parent, kept with
    # their position
    _read_from_gtf = False
    _gtf_unquoted: FrozenSet[str] = frozenset()
    _gtf_reserved: Tuple[Tuple[int, str, List[str]], ...] = ()
    # clipped at the start or end by slicing a sequence
    _partial: Tuple[bool, bool] = (False, False)

    name = attribute_shortcut("Name")
    alias = attribute_shortcut("Alias")
    target = attribute_shortcut("Target")
    gap = attribute_shortcut("Gap")
    derives_from = attribute_shortcut("Derives_from")
    note = attribute_shortcut("Note")
    dbxref = attribute_shortcut("Dbxref")
    ontology_term = attribute_shortcut("Ontology_term")
    is_circular = attribute_shortcut("Is_circular")

    def __init__(
        self,
        feature_id: Optional[str] = None,
        seqid: Optional[str] = None,
        source: Optional[str] = None,
        interval_type: Optional[str] = None,
        start: Optional[int] = None,
        end: Optional[int] = None,
        score: Optional[float] = None,
        strand: Optional[str] = None,
        phase: Optional[str] = None,
        parents: Optional[Union[List[str], str]] = None,
        attributes: Optional[Mapping[str, Any]] = None,
    ):
        if feature_id is not None and (not isinstance(feature_id, str) or not feature_id):
            raise TypeError("feature_id must be a non-empty string or None")
        # values of the GFF3 ID attribute: the first is the feature_id
        self._ids: List[str] = [] if feature_id is None else [feature_id]
        super().__init__(parents=parents, attributes=attributes)

        # Standard gff fields
        self.seqid = seqid
        self.source = source
        self.interval_type = interval_type
        self.start = start
        self.end = end
        self.score = score
        self.strand = strand
        self.phase = phase

    def _graph_attributes(self) -> Dict[str, List[str]]:
        return dict(ID=self._ids, Parent=self._parents)

    def __repr__(self):
        return (
            f"<SequenceInterval type={self.interval_type} "
            f"feature_id={self.feature_id} "
            f"loc={self.seqid}..{self.start}..{self.end}..{self.strand} "
            f"at {hex(id(self))}>"
        )

    def _describe(self) -> str:
        if self.feature_id is not None:
            return self.feature_id
        return f"unnamed {self.interval_type} at {self.seqid}:{self.start}-{self.end}"

    @property
    def feature_id(self) -> Optional[str]:
        """Name of the interval: the first value of the GFF3 ``ID`` attribute, or ``None``. Lines with the same
        ``feature_id`` and type are one feature. Change it with :meth:`SequenceAnnotation.rename` or
        :meth:`SequenceAnnotation.set_feature_id`.
        """
        return self._ids[0] if self._ids else None

    @property
    def _name(self) -> Optional[str]:
        return self.feature_id

    def _set_name(self, name: Optional[str]) -> None:
        if name is None:
            self._ids = []
        elif self._ids:
            self._ids = [name] + self._ids[1:]
        else:
            self._ids = [name]

    @property
    def partial(self) -> Tuple[bool, bool]:
        """Whether the interval was clipped at its start and at its end, in sequence coordinates, by slicing a sequence
        (:meth:`Sequence.__getitem__`). Not written to files."""
        return self._partial

    @property
    def sequence(self) -> str:
        """Bases of the interval, reverse complemented on the ``-`` strand (see :attr:`SequenceAnnotation.sequence`)

        Raises:
            ValueError: If the interval belongs to no annotation, or its annotation to no collection or sequence
            KeyError: If the sequence of the interval is not in the collection
        """
        if self._container is None:
            raise ValueError(f"{self._describe()} belongs to no annotation, so it has no bases")
        return self._container._joined([self])

    def _clip(self, low: int, high: int) -> bool:
        """Clip to the window ``low..high`` (GFF coordinates) and shift it to start at 1. ``False`` if the interval lies
        outside it."""
        start, end = self.start, self.end
        if start is None or end is None:
            return True
        if start > high or end < low:
            return False
        new_start, new_end = max(start, low), min(end, high)
        left, right = new_start - start, end - new_end
        if left or right:
            self._partial = (self._partial[0] or bool(left), self._partial[1] or bool(right))
            five_prime = {"+": left, "-": right}.get(self.strand, 0)
            if five_prime and self.interval_type == "CDS" and isinstance(self.phase, int):
                self.phase = (self.phase - five_prime) % 3
        self.start, self.end = new_start - low + 1, new_end - low + 1
        return True

    def _reverse_complement(self, length: int) -> None:
        if self.start is not None and self.end is not None:
            self.start, self.end = length - self.end + 1, length - self.start + 1
        self.strand = {"+": "-", "-": "+"}.get(self.strand, self.strand)
        if self._partial != (False, False):
            self._partial = self._partial[::-1]

    @property
    def implied(self) -> bool:
        """Whether the interval is not a line of the file it was read from, but follows from it: a GTF gene or
        transcript known only from the ``gene_id`` or ``transcript_id`` of other lines. :meth:`SequenceAnnotation.to_gtf`
        leaves it out."""
        return self._implied

    def _parent_renamed(self, old: str, new: str) -> None:
        super()._parent_renamed(old, new)
        if old in self._parent_types:
            parent_types = dict(self._parent_types)
            types = parent_types.pop(old)
            parent_types[new] = tuple(dict.fromkeys(parent_types.get(new, ()) + types))
            self._parent_types = parent_types

    def _describe_parent(self, name: str) -> str:
        return " or ".join(self._parent_types.get(name, ("line",)))

    def _line_key(self) -> Tuple[Any, ...]:
        """What the lines of one feature must share"""
        return (self.seqid, self.interval_type, self.strand, tuple(self._parents))

    @property
    def gff_attributes(self) -> Dict[str, List[str]]:
        """Column 9 attributes as a dictionary of lists, including ``ID`` and ``Parent``"""
        return {name: list(values) for name, values in self.attributes.items()}

    @property
    def gtf_attributes(self) -> Dict[str, List[str]]:
        """Attributes for GTF output: the attributes without ``ID`` and ``Parent``. A line that was not read from GTF
        also gets a ``gene_id`` (its own ID for a gene, else that of the nearest gene it descends from) and a
        ``transcript_id`` (likewise, for transcripts and mRNAs) where it has none.
        """
        attributes = {name: list(values) for name, values in self._attributes.items()}
        if self._read_from_gtf:
            return attributes
        filled = dict()
        if "gene_id" not in attributes:
            gene_id = self.feature_id if self.interval_type == "gene" else self._nearest_ancestor_id(("gene",))
            if gene_id is not None:
                filled["gene_id"] = [gene_id]
        if "transcript_id" not in attributes and self.interval_type != "gene":
            if self.interval_type in GTF_TRANSCRIPT_TYPES:
                transcript_id = self.feature_id
            else:
                transcript_id = self._nearest_ancestor_id(GTF_TRANSCRIPT_TYPES)
            if transcript_id is not None:
                filled["transcript_id"] = [transcript_id]
        return {**filled, **attributes}

    def _set_gtf_id(self, name: str, value: Optional[str]) -> None:
        """Set the first value of a stored gene_id or transcript_id, or remove it. A new transcript_id goes after
        gene_id, a new gene_id first."""
        attributes = self._attributes
        if value is None:
            attributes.pop(name, None)
        elif name in attributes:
            if attributes[name][0] != value:
                attributes[name] = [value] + attributes[name][1:]
        else:
            items = list(attributes.items())
            position = (
                0
                if name == "gene_id"
                else next((index + 1 for index, (other, _) in enumerate(items) if other == "gene_id"), 0)
            )
            items.insert(position, (name, [value]))
            self._attributes = dict(items)

    def _nearest_ancestor_id(self, types: Tuple[str, ...]) -> Optional[str]:
        """feature_id of the nearest ancestor of one of the types, breadth first"""
        if self._container is None:
            return None
        elements = self._container._owner._elements
        queue, seen = list(self._parent_keys), set()
        while queue:
            key = queue.pop(0)
            if key in seen:
                continue
            seen.add(key)
            ancestor = elements[key]
            if ancestor.interval_type in types:
                return ancestor.feature_id
            queue.extend(ancestor._parent_keys)
        return None

    @classmethod
    def _implied_line(
        cls, line: "SequenceInterval", interval_type: str, feature_id: str, gene_id: Optional[str]
    ) -> "SequenceInterval":
        """An implied GTF gene or transcript, on the sequence and strand of ``line``, starting with its span"""
        attributes = dict(gene_id=[gene_id or feature_id])
        if interval_type != "gene":
            attributes = (
                dict(gene_id=[gene_id], transcript_id=[feature_id]) if gene_id else dict(transcript_id=[feature_id])
            )
        interval = cls(
            feature_id=feature_id,
            seqid=line.seqid,
            source=line.source,
            interval_type=interval_type,
            start=line.start,
            end=line.end,
            score=".",
            strand=line.strand,
            phase=".",
            parents=[gene_id] if interval_type != "gene" and gene_id else None,
            attributes=attributes,
        )
        if interval_type != "gene" and gene_id:
            interval._parent_types = {gene_id: ("gene",)}
        interval._implied = True
        interval._read_from_gtf = True
        return interval

    @classmethod
    def from_gtf_line(
        cls, gtf_line: Optional[str] = None, line_number: Optional[int] = None, problems: Optional[FileProblems] = None
    ) -> "SequenceInterval":
        """Create an interval from a single GTF line. Its :attr:`feature_id` is its ``gene_id`` on a gene line, its
        ``transcript_id`` on a transcript or mRNA line, else ``None``. It names its transcript as parent, or its gene
        if it is a transcript or has no ``transcript_id``.

        Args:
            gtf_line (Optional[str]): GTF formatted line
            line_number (Optional[int]): Line number (0-based), used to describe problems
            problems (Optional[FileProblems]): Collects problems. Problems are immediately warned about when not given.

        Returns:
            SequenceInterval: Interval

        Raises:
            ValueError: If the line does not have 9 columns, if the start, end or score column has an invalid value, or
                if column 9 can not be parsed
        """
        found = problems if problems is not None else FileProblems()
        columns, column9 = cls._parse_columns(gtf_line, line_number, found)
        attributes: Dict[str, List[str]] = dict()
        quoting: Dict[str, Set[bool]] = dict()
        for name, value, quoted in parse_gtf_attribute_items(column9):
            attributes.setdefault(name, []).append(value)
            quoting.setdefault(name, set()).add(quoted)
        reserved = [
            (index, name, attributes[name])
            for index, name in enumerate(attributes)
            if name in cls._read_only_attributes
        ]
        for _, name, _ in reserved:
            del attributes[name]
        if reserved:
            found.add(
                'GTF attributes named "ID" or "Parent" are kept for GTF output only: attributes does not show them, '
                "and they can not be written to GFF3 or json",
                line_number,
            )

        gene_id = attributes.get("gene_id", [None])[0]
        transcript_id = attributes.get("transcript_id", [None])[0]
        ids, parent, parent_types = [], None, None
        interval_type = columns["interval_type"]
        if interval_type == "gene":
            ids = [gene_id] if gene_id else []
        elif interval_type in GTF_TRANSCRIPT_TYPES:
            ids = [transcript_id] if transcript_id else []
            parent, parent_types = gene_id, ("gene",)
        elif transcript_id:
            parent, parent_types = transcript_id, GTF_TRANSCRIPT_TYPES
        else:
            parent, parent_types = gene_id, ("gene",)

        score_text = columns.pop("score_text")
        interval = cls(**columns, parents=[parent] if parent else None, attributes=attributes)
        interval._ids = ids
        if parent:
            interval._parent_types = {parent: parent_types}
        interval._score_text = score_text
        interval._read_from_gtf = True
        interval._gtf_unquoted = frozenset(name for name, quoted in quoting.items() if quoted == {False})
        interval._gtf_reserved = tuple(reserved)
        if interval._gtf_attribute_column() != column9:
            found.add(
                'GTF attributes not written as key "value"; separated by single spaces, the file will not round-trip '
                "exactly",
                line_number,
            )
        if problems is None:
            found.warn()
        return interval

    def _gtf_attribute_column(self) -> str:
        items = list(self.gtf_attributes.items())
        for index, name, values in self._gtf_reserved:
            items.insert(index, (name, values))
        return format_gtf_attribute_items(items, self._gtf_unquoted)

    def _column_values(self, interval_type: Optional[str] = None) -> List[str]:
        """The eight fixed columns, as written"""
        columns = [getattr(self, column) for column in self._fields]
        if interval_type is not None:
            columns[2] = interval_type
        columns[5] = self._score_column()
        return ["." if value is None else str(value) for value in columns]

    def _score_column(self) -> str:
        score = self.score
        if score is None:
            return "."
        if self._score_text is not None and isinstance(score, (int, float)) and not isinstance(score, bool):
            try:
                if float(self._score_text) == score:
                    return self._score_text
            except ValueError:
                pass
        return str(score)

    def _check_writable(self, file_format: str) -> None:
        if self._gtf_reserved:
            names = ", ".join(name for _, name, _ in self._gtf_reserved)
            raise ValueError(
                f"{self._describe()} has GTF attributes named {names}, which can not be written to {file_format}: they "
                "name graph state in picea"
            )

    def to_gtf_line(self) -> str:
        """GTF formatted line (without a trailing newline). The ``mRNA`` type is written as ``transcript``. See
        :attr:`gtf_attributes` for column 9.

        Returns:
            str: GTF formatted line
        """
        interval_type = self._gtf_interval_types.get(self.interval_type, self.interval_type)
        return "\t".join([*self._column_values(interval_type), self._gtf_attribute_column()])

    @classmethod
    def _parse_columns(cls, line: str, line_number: Optional[int], found: FileProblems) -> Tuple[Dict[str, Any], str]:
        """The eight fixed columns of a GFF3 or GTF line as constructor arguments (plus the score as written), and
        column 9"""
        where = f", line {line_number + 1}" if line_number is not None else ""
        parts = line.split("\t")
        if len(parts) != 9:
            raise ValueError(f"GFF and GTF lines must have 9 tab-separated columns, found {len(parts)}{where}")
        seqid, source, interval_type, start, end, score, strand, phase = parts[:8]
        try:
            start = int(start)
            end = int(end)
        except ValueError as err:
            raise ValueError(f"GFF start and end fields must be integer{where}") from err
        if start > end:
            found.add("Start after end", line_number)

        score_text = None
        if score != ".":
            score_text = score
            try:
                score = float(score)
            except ValueError as err:
                raise ValueError(f"GFF score field must be a float{where}") from err

        if strand not in ("+", "-", ".", "?"):
            found.add('Invalid strand (not "+", "-", "." or "?"), kept as it is', line_number)

        if phase in ("0", "1", "2"):
            phase = int(phase)
        elif phase != ".":
            found.add('Invalid phase (not "0", "1", "2" or "."), kept as it is', line_number)

        columns = dict(
            seqid=seqid,
            source=source,
            interval_type=interval_type,
            start=start,
            end=end,
            score=score,
            strand=strand,
            phase=phase,
            score_text=score_text,
        )
        return columns, parts[8]

    @classmethod
    def from_gff_line(
        cls,
        gff_line: Optional[str] = None,
        line_number: Optional[int] = None,
        attribute_parser: Callable = parse_gff_attribute_string,
        problems: Optional[FileProblems] = None,
    ) -> "SequenceInterval":
        """Create an interval from a single GFF3 line. Problems that don't prevent storing the line, such as an invalid
        strand, are warned about.

        Args:
            gff_line (Optional[str]): GFF3 formatted line
            line_number (Optional[int]): Line number (0-based), used to describe problems
            attribute_parser (Callable): Function that parses column 9 into a dictionary of lists
            problems (Optional[FileProblems]): Collects problems. Problems are immediately warned about when not given.

        Returns:
            SequenceInterval: Interval

        Raises:
            ValueError: If the line does not have 9 columns, or if the start, end or score column has an invalid value
        """
        found = problems if problems is not None else FileProblems()
        columns, column9 = cls._parse_columns(gff_line, line_number, found)
        attributes = attribute_parser(column9)
        ids = attributes.pop("ID", [])
        if len(ids) > 1:
            found.add("Several values of ID, the first is the feature_id", line_number)
        parents = attributes.pop("Parent", None)
        score_text = columns.pop("score_text")
        interval = cls(**columns, parents=parents, attributes=attributes)
        interval._ids = ids
        interval._score_text = score_text
        if problems is None:
            found.warn()
        return interval

    def to_gff_line(self, trailing_newline: bool = False) -> str:
        """GFF3 formatted line

        Args:
            trailing_newline (bool): End the line with a newline

        Returns:
            str: GFF3 formatted line

        Raises:
            ValueError: If the interval was read from GTF and has attributes named ``ID`` or ``Parent``
        """
        self._check_writable("GFF3")
        gff_line = "\t".join([*self._column_values(), format_gff_attribute_string(self.gff_attributes)])
        if trailing_newline:
            gff_line = f"{gff_line}\n"
        return gff_line

    @classmethod
    def from_dict(cls, interval_dict: Dict[str, Any]) -> "SequenceInterval":
        """Create an interval from a betula ``annotation`` node, as created by :meth:`to_dict`. Nested ``children``
        are ignored: :meth:`SequenceAnnotation.from_json` reads them.

        Args:
            interval_dict (Dict[str, Any]): The eight fixed GFF3 fields, ``ID``, ``attributes`` and ``implied``

        Returns:
            SequenceInterval: Interval, that belongs to no annotation
        """
        attributes = dict(interval_dict.get("attributes") or {})
        parents = attributes.pop("Parent", None)
        ids = attributes.pop("ID", None)
        feature_id = interval_dict.get("ID")
        if isinstance(ids, str):
            ids = [ids]
        if ids is None:
            ids = [] if feature_id is None else [feature_id]
        elif feature_id is not None and (not ids or ids[0] != feature_id):
            ids = [feature_id, *(value for value in ids if value != feature_id)]
        score, score_text = interval_dict.get("score", "."), None
        if isinstance(score, int) and not isinstance(score, bool):
            score, score_text = float(score), str(score)
        interval = cls(
            seqid=interval_dict.get("seqid"),
            source=interval_dict.get("source"),
            interval_type=interval_dict.get("interval_type"),
            start=interval_dict.get("start"),
            end=interval_dict.get("end"),
            score=score,
            strand=interval_dict.get("strand"),
            phase=interval_dict.get("phase"),
            parents=parents,
            attributes=attributes,
        )
        interval._ids = list(ids)
        interval._score_text = score_text
        if interval_dict.get("implied", False):
            interval._implied = True
        return interval

    def to_dict(self, include_children: bool = False) -> Dict[str, Any]:
        """A betula ``annotation`` node (https://github.com/holmrenser/betula): the eight fixed GFF3 fields, ``ID``
        (absent for an unnamed line), ``attributes`` (with ``Parent``, and with ``ID`` if there are several), and
        ``implied`` (if true).

        Args:
            include_children (bool): Nest all descendant intervals in ``children``, each once: a line with several
                parents is nested under the first one that is a descendant (or this interval)

        Returns:
            Dict[str, Any]: Interval dictionary

        Raises:
            ValueError: If the interval can not be written in the betula schema: a missing seqid, type, start or end,
                an invalid strand or phase, a start below 1 or after the end, or GTF attributes named ``ID`` or
                ``Parent``
        """
        node = self._node()
        if include_children and self._container is not None:
            owner = self._container._owner
            keys = owner._descendant_keys([self._key])
            nodes = {self._key: node}
            descendants = [interval for interval in owner if interval._key in keys and interval is not self]
            for interval in descendants:
                nodes[interval._key] = interval._node()
            for interval in descendants:
                nodes[interval._nesting_parent(keys)]["children"].append(nodes[interval._key])
        return node

    def _nesting_parent(self, present: Iterable[int]) -> Optional[int]:
        """Key of the line to nest this line under in json: the first linked parent that is present"""
        if self._container is None:
            return None
        elements = self._container._owner._elements
        for name in self._parents:
            for key in self._parent_keys:
                if key in present and elements[key]._name == name:
                    return key
        return None

    def _node(self, comments: Optional[List[str]] = None) -> Dict[str, Any]:
        problems = []
        for name in ("seqid", "interval_type"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value:
                problems.append(f"no {name}")
        for name in ("start", "end"):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                problems.append(f"{name} must be an integer of at least 1")
        if not problems and self.start > self.end:
            problems.append("start after end")
        strand = "." if self.strand is None else self.strand
        if strand not in ("+", "-", ".", "?"):
            problems.append(f"invalid strand {strand!r}")
        phase = "." if self.phase is None else self.phase
        if phase in ("0", "1", "2"):
            phase = int(phase)
        if phase not in (0, 1, 2, ".") or isinstance(phase, bool):
            problems.append(f"invalid phase {phase!r}")
        score = "." if self.score is None else self.score
        if score != "." and (not isinstance(score, (int, float)) or isinstance(score, bool)):
            problems.append(f"invalid score {score!r}")
        if self._gtf_reserved:
            problems.append(f"GTF attributes named {', '.join(name for _, name, _ in self._gtf_reserved)}")
        if problems:
            raise ValueError(
                f"{self._describe()} can not be written as json (betula annotation): {'; '.join(problems)}"
            )
        if score != "." and self._score_text is not None and re.fullmatch(r"-?\d+", self._score_text):
            if int(self._score_text) == score:
                score = int(self._score_text)
        attributes: Dict[str, List[str]] = dict()
        if len(self._ids) > 1:
            attributes["ID"] = list(self._ids)
        if self._parents:
            attributes["Parent"] = list(self._parents)
        attributes.update({name: [str(value) for value in values] for name, values in self._attributes.items()})
        node: Dict[str, Any] = dict()
        if self.feature_id is not None:
            node["ID"] = self.feature_id
        node.update(
            seqid=self.seqid,
            source="." if self.source is None else str(self.source),
            interval_type=self.interval_type,
            start=self.start,
            end=self.end,
            score=score,
            strand=strand,
            phase=phase,
            attributes=attributes,
        )
        if comments:
            node["comments"] = list(comments)
        if self._implied:
            node["implied"] = True
        node["children"] = []
        return node

    def to_json(self, include_children: bool = False, indent: Optional[int] = None) -> str:
        """json formatted string of :meth:`to_dict`

        Args:
            include_children (bool): Include all descendant intervals
            indent (Optional[int]): Indentation, passed to :func:`json.dumps`

        Returns:
            str: json formatted string
        """
        return json.dumps(self.to_dict(include_children=include_children), indent=indent)


def _check_bounds(interval: "SequenceInterval", length: int) -> None:
    start, end = interval.start, interval.end
    if (start is not None and start < 1) or (end is not None and end > length):
        raise ValueError(f"{interval._describe()} lies outside {interval.seqid} (length {length})")


class _Unavailable:
    """Annotation of a sequence that can not have one: reading it raises"""

    def __init__(self, error: type, message: str) -> None:
        self.error, self.message = error, message

    def __len__(self) -> int:
        return 0

    def raise_error(self) -> None:
        raise self.error(self.message)


class _Deferred:
    """Annotation of a sequence that is built when it is first read"""

    def __init__(self, build: Callable[[], SequenceAnnotation], origin: Any = None) -> None:
        self.build, self.origin = build, origin


@dataclass(frozen=True, init=False)
class Sequence:
    """Single biological sequence with a header. Sequences are immutable, use :meth:`replace` to get a changed copy.
    The annotation is ignored when comparing sequences.

    Examples:
        >>> dna = Sequence('test_dna', 'ACGATCGACTAGCA')
        >>> dna.alphabet.name
        'DNA'
        >>> protein = Sequence('test_aa', 'QAPISAIWPOIWQ*')
        >>> protein.alphabet.name
        'AminoAcid'
        >>> dna.reverse_complement.sequence
        'TGCTAGTCGATCGT'

    Sequences derived from an annotated sequence (slices, reverse complements, ...) get an independent copy of its
    annotation, with changed coordinates. Where that is not possible (a step other than 1, ``reverse`` or
    ``complement`` alone, :meth:`translate`), deriving warns and reading :attr:`annotation` raises.

    Args:
        header (str): Sequence name
        sequence (str): Sequence string
        alphabet (Alphabet): Sequence alphabet. Detected from the sequence when not given (see
            :func:`guess_alphabet`). Sequences derived from this one (slices, complements, etc.) keep the alphabet.
        annotation (Optional[SequenceAnnotation]): Annotation of the sequence, which then belongs to it. Defaults to
            an empty annotation.

    Raises:
        ValueError: If the annotation belongs to another collection or sequence, or has intervals on another sequence
            or outside this one
    """

    header: str = None
    sequence: str = field(repr=False, default=None)
    alphabet: Alphabet = None
    # a SequenceAnnotation, None for an empty one, or _Deferred or _Unavailable
    _annotation: Any = field(default=None, repr=False, compare=False)
    # Guessed alphabets can be overruled by the alphabet of a collection
    _guessed: bool = field(default=False, repr=False, compare=False)

    def __init__(
        self,
        header: str = None,
        sequence: str = None,
        alphabet: Alphabet = None,
        annotation: Optional[SequenceAnnotation] = None,
    ) -> None:
        object.__setattr__(self, "header", header)
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "alphabet", alphabet)
        object.__setattr__(self, "_guessed", False)
        object.__setattr__(self, "_annotation", None)
        if alphabet is None:
            self._set_guessed(guess_alphabet(sequence or ""))
        if annotation is not None:
            if not isinstance(annotation, SequenceAnnotation):
                raise TypeError(f"annotation must be a SequenceAnnotation, not {type(annotation).__name__}")
            annotation._attach(self)
            object.__setattr__(self, "_annotation", annotation)

    @property
    def annotation(self) -> SequenceAnnotation:
        """Annotation of the sequence. For a sequence from a collection, the selection of the intervals of the
        collection's annotation on this sequence.

        Raises:
            ValueError: If the sequence was derived in a way that can not keep its annotation
            TypeError: For a sequence from a multiple sequence alignment
        """
        annotation = self._annotation
        if annotation is None:
            annotation = SequenceAnnotation()
            annotation._attached = self
            object.__setattr__(self, "_annotation", annotation)
        elif isinstance(annotation, _Deferred):
            annotation = annotation.build()
            object.__setattr__(self, "_annotation", annotation)
        elif isinstance(annotation, _Unavailable):
            annotation.raise_error()
        return annotation

    def _check_intervals(self, intervals: Iterable["SequenceInterval"]) -> None:
        for interval in intervals:
            if interval.seqid != self.header:
                raise ValueError(f"{interval._describe()} is on {interval.seqid}, not on {self.header}")
            _check_bounds(interval, len(self.sequence or ""))

    def _bases_of(self, seqid: str) -> str:
        if seqid != self.header:
            raise KeyError(seqid)
        return self.sequence

    def _alphabet_of(self) -> Alphabet:
        return self.alphabet

    def _set_guessed(self, alphabet: Alphabet) -> None:
        object.__setattr__(self, "alphabet", alphabet)
        object.__setattr__(self, "_guessed", True)

    @classmethod
    def _from_guess(cls, header: str, sequence: str, alphabet: Alphabet) -> "Sequence":
        """Sequence with an alphabet that was guessed elsewhere"""
        new = cls(header, sequence, alphabet=alphabet)
        new._set_guessed(alphabet)
        return new

    def _source_annotation(self) -> Any:
        """The annotation if it has intervals, else ``None``. An unavailable annotation is returned as is."""
        annotation = self._annotation
        if annotation is None or isinstance(annotation, _Unavailable):
            return annotation
        annotation = self.annotation
        return annotation if len(annotation) else None

    def _derive(
        self,
        sequence: str,
        change: Union[None, str, Callable[["SequenceInterval"], bool]] = None,
        header: Optional[str] = None,
        alphabet: Optional[Alphabet] = None,
    ) -> "Sequence":
        """Sequence with the same header and alphabet (unless given), and a copy of the annotation changed by
        ``change``, or, if ``change`` is a string, an unavailable annotation (with a warning naming ``change``)"""
        new = Sequence(self.header if header is None else header, sequence, alphabet=alphabet or self.alphabet)
        if alphabet is None:
            object.__setattr__(new, "_guessed", self._guessed)
        source = self._source_annotation()
        if source is None:
            return new
        if isinstance(source, _Unavailable):
            object.__setattr__(new, "_annotation", source)
        elif isinstance(change, str):
            warn(f"The annotation of {self.header} is not kept by {change}", stacklevel=3)
            object.__setattr__(new, "_annotation", _Unavailable(ValueError, f"{change} does not keep the annotation"))
        else:
            annotation = source._derived(change)
            annotation._attached = new
            object.__setattr__(new, "_annotation", annotation)
        return new

    def replace(
        self,
        header: str = UNSET,
        sequence: str = UNSET,
        alphabet: Alphabet = UNSET,
        annotation: Optional[SequenceAnnotation] = UNSET,
    ) -> "Sequence":
        """Copy of the sequence with some values replaced. Without ``annotation``, the copy gets a copy of the
        annotation, on the new header.

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s.replace(sequence='GG').sequence
            'GG'

        Args:
            header (str): New header
            sequence (str): New sequence string. The alphabet is kept.
            alphabet (Alphabet): New alphabet
            annotation (Optional[SequenceAnnotation]): New annotation, ``None`` for an empty annotation

        Returns:
            Sequence: New sequence

        Raises:
            ValueError: If the length of an annotated sequence changes and no annotation is given
        """
        new_header = self.header if header is UNSET else header
        new_sequence = self.sequence if sequence is UNSET else sequence
        new_alphabet = self.alphabet if alphabet is UNSET else alphabet
        if annotation is UNSET:
            source = self._source_annotation()
            if source is not None and len(new_sequence or "") != len(self.sequence or ""):
                raise ValueError("Changing the length of an annotated sequence requires annotation= (None to drop it)")
            new = Sequence(new_header, new_sequence, alphabet=new_alphabet)
            if isinstance(source, _Unavailable):
                object.__setattr__(new, "_annotation", source)
            elif source is not None:

                def move(line: "SequenceInterval") -> bool:
                    line.seqid = new_header
                    return True

                copied = source._derived(move)
                copied._attach(new)
                object.__setattr__(new, "_annotation", copied)
        else:
            new = Sequence(new_header, new_sequence, alphabet=new_alphabet, annotation=annotation)
        if alphabet is UNSET:
            object.__setattr__(new, "_guessed", self._guessed)
        return new

    def __getitem__(self, key) -> "Sequence":
        """Subset a sequence based on a key (can be int or slice). Intervals are shifted, and clipped where they cross
        the ends (see :attr:`SequenceInterval.partial`).

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s[2:]
            Sequence(header='test_dna', \
alphabet=Alphabet(name='DNA', members='-?acgtnryswkmbdhvACGTNRYSWKMBDHV'))
            >>> len(s[2:])
            3
        """
        sequence = self.sequence[key]
        if isinstance(key, slice):
            start, stop, step = key.indices(len(self.sequence))
            if step != 1:
                return self._derive(sequence, "a step other than 1")
        else:
            start = key.__index__() % len(self.sequence)
            stop = start + 1
        return self._derive(sequence, lambda line: line._clip(start + 1, max(stop, start)))

    def __len__(self) -> int:
        """Length of the sequence

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> len(s)
            5
        """
        return len(self.sequence)

    @property
    def uppercase(self) -> "Sequence":
        """All sequence characters in uppercase

        Examples:
            >>> s = Sequence('test_dna', 'acgTA')
            >>> s.uppercase.sequence
            'ACGTA'
        """
        return self._derive(self.sequence.upper())

    @property
    def lowercase(self) -> "Sequence":
        """All sequence characters in lowercase

        Examples:
            >>> s = Sequence('test_dna', 'acgTA')
            >>> s.lowercase.sequence
            'acgta'
        """
        return self._derive(self.sequence.lower())

    @property
    def reverse(self) -> "Sequence":
        """Reverse sequence order. Does not keep the annotation.

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s.reverse.sequence
            'ATGCA'
        """
        return self._derive(self.sequence[::-1], "reverse")

    @property
    def complement(self) -> "Sequence":
        """Complement DNA sequences based on watson-crick pairing. Does not keep the annotation.

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s.complement.sequence
            'TGCAT'
        """
        return self._derive(self.alphabet.complement(self.sequence), "complement")

    @property
    def reverse_complement(self) -> "Sequence":
        """Reverse sequence order and complement nucleotides vased on watson-crick pairing.
        This is the same as accessing the reversed and then complemented sequence (in arbitrary order). Intervals move
        to the other strand.

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s.reverse_complement.sequence
            'TACGT'
            >>> s.reverse_complement.sequence == s.reverse.complement.sequence == s.complement.reverse.sequence
            True
        """
        length = len(self.sequence)

        def flip(line: "SequenceInterval") -> bool:
            line._reverse_complement(length)
            return True

        return self._derive(self.alphabet.complement(self.sequence[::-1]), flip)

    def translate(self) -> "Sequence":
        """Translate nucleotide codon triplets into amino acids. Does not keep the annotation.

        Examples:
            >>> s = Sequence('test_dna', 'ATGATGTAA')
            >>> s.translate().sequence
            'MM*'

        Returns:
            Sequence: Amino acid sequence

        Raises:
            TypeError: For an amino acid sequence
        """
        if self.alphabet.name not in ("DNA", "RNA"):
            raise TypeError(f"Can not translate a {self.alphabet.name} sequence")
        return self._derive(self.alphabet.translate(self.sequence), "translate", alphabet=alphabets.AminoAcid)

    def to_dict(self) -> Dict[str, str]:
        """Make dictionary with header and sequence elements

        Examples:
            >>> s = Sequence('test', 'ACGTA')
            >>> s.to_dict()
            {'header': 'test', 'sequence': 'ACGTA'}

        Returns:
            Dict[str, str]: sequence dictionary
        """
        return dict(header=self.header, sequence=self.sequence)

    @classmethod
    def from_fasta(cls, string: str) -> "Sequence":
        """Create a sequence from a fasta formatted string (single sequence only)

        Examples:
            >>> s = Sequence.from_fasta('>test\\nACGT')
            >>> s.header, s.sequence
            ('test', 'ACGT')

        Args:
            string (str): fasta formatted string

        Returns:
            Sequence: Sequence
        """
        lines = string.strip().split("\n")
        header = lines[0][1:]
        sequence = "".join(lines[1:])
        return cls._from_guess(header, sequence, _guess_alphabet([sequence], strict=False) or alphabets.DNA)

    def to_fasta(self, linewidth: int = 80) -> str:
        """fasta formatted string

        Examples:
            >>> s = Sequence('test_dna', 'ACGTA')
            >>> s.to_fasta()
            '>test_dna\\nACGTA'

        Args:
            linewidth (int): Maximum number of sequence characters per line

        Returns:
            str: fasta formatted string
        """
        sequence_lines = "\n".join(re.findall(f".{{1,{linewidth}}}", self.sequence))
        return f">{self.header}\n{sequence_lines}"


class FastaParseError(Exception):
    """Raised when a string can not be parsed as fasta"""

    pass


class SequenceReader:
    """Iterator over the sequences in a fasta or json formatted file or string. Exactly one of ``string`` or
    ``filename`` must be given. json input is a list of objects with ``header`` and ``sequence`` keys.

    Examples:
        >>> fasta_string = '>1\\nACGC\\n>2\\nTGTGTA\\n'
        >>> [seq.header for seq in SequenceReader(string=fasta_string, filetype='fasta')]
        ['1', '2']

    Args:
        string (str): fasta or json formatted string
        filename (str): fasta or json filename
        filetype (str): ``"fasta"`` or ``"json"``
        alphabet (Optional[Alphabet]): Alphabet of the sequences. Guessed from all sequences when not given.

    Raises:
        ValueError: If ``filetype`` is not supported
    """

    def __init__(
        self, string: str = None, filename: str = None, filetype: str = None, alphabet: Optional[Alphabet] = None
    ) -> None:
        assert bool(string) ^ bool(filename), "Must specify exactly one of string or filename"  # exclusive OR
        if filename:
            with open(filename, "r") as filehandle:
                string = filehandle.read().strip()

        self.string = string
        self.alphabet = alphabet
        self._iterator = None

        if filetype == "fasta":
            self._records = self._fasta_records
        elif filetype == "json":
            self._records = self._json_records
        else:
            raise ValueError(f'filetype "{filetype}" is not supported')

    def __iter__(self) -> Iterable[Sequence]:
        """Iterate over all sequences

        Yields:
            Sequence: Next sequence
        """
        records, alphabet, guessed = self._load()
        make_sequence = Sequence._from_guess if guessed else Sequence
        for header, sequence in records:
            yield make_sequence(header, sequence, alphabet)

    def __next__(self) -> Sequence:
        """Next sequence

        Returns:
            Sequence: Next sequence
        """
        if self._iterator is None:
            self._iterator = iter(self)
        return next(self._iterator)

    def _load(self) -> Tuple[List[Tuple[str, str]], Alphabet, bool]:
        """All records, their alphabet, and whether the alphabet was guessed"""
        records = list(self._records())
        if self.alphabet is not None:
            return records, self.alphabet, False
        guess = _guess_alphabet((sequence for _, sequence in records), strict=False)
        return records, guess or alphabets.DNA, True

    def _fasta_records(self) -> Iterable[Tuple[str, str]]:
        if self.string[0] != ">":
            raise FastaParseError(
                'First character in fasta format\
                 must be ">"'
            )
        records: List[Tuple[str, List[str]]] = []
        for line in self.string.strip().split("\n"):
            if line[:1] == ">":
                records.append((line[1:].strip(), []))
            else:
                records[-1][1].append(line.strip())
        empty = []
        for header, lines in records:
            sequence = "".join(lines)
            if not sequence:
                empty.append(header)
            yield header, sequence
        if empty:
            warn(f"{len(empty)} empty sequence(s): {_summarise(empty)}", stacklevel=2)

    def _json_records(self) -> Iterable[Tuple[str, str]]:
        for entry in json.loads(self.string):
            yield entry["header"], entry["sequence"]


class BatchSequenceReader(SequenceReader):
    """Iterator over batches of sequences in a fasta or json formatted file or string. Every batch is a
    :class:`SequenceCollection` of ``batchsize`` sequences, except for the last batch, which can be smaller.

    Examples:
        >>> fasta_string = '>1\\nACGC\\n>2\\nTGTGTA\\n>3\\nAAGT\\n>4\\nCCA\\n>5\\nGGA\\n'
        >>> reader = BatchSequenceReader(string=fasta_string, filetype='fasta', batchsize=2)
        >>> [batch.headers for batch in reader]
        [['1', '2'], ['3', '4'], ['5']]

    Args:
        string (str): fasta or json formatted string
        filename (str): fasta or json filename
        filetype (str): ``"fasta"`` or ``"json"``
        batchsize (int): Number of sequences per batch
        alphabet (Optional[Alphabet]): Alphabet of the sequences. Guessed from all sequences when not given.
    """

    def __init__(
        self,
        string: str = None,
        filename: str = None,
        filetype: str = None,
        batchsize: int = 10,
        alphabet: Optional[Alphabet] = None,
    ) -> None:
        super().__init__(string, filename, filetype, alphabet)
        self.batchsize = batchsize

    def __iter__(self) -> Iterable["SequenceCollection"]:
        """Iterate over all batches. The last batch can have fewer than ``batchsize`` sequences.

        Yields:
            SequenceCollection: Next batch
        """
        records, alphabet, _ = self._load()
        for start in range(0, len(records), self.batchsize):
            yield SequenceCollection._from_records(records[start : start + self.batchsize], alphabet)

    def __next__(self) -> "SequenceCollection":
        """Next batch

        Returns:
            SequenceCollection: Next batch
        """
        if self._iterator is None:
            self._iterator = iter(self)
        return next(self._iterator)


SequenceIndexKey = Union[int, List[int], slice]


class SequenceIndex:
    """Position based index of a sequence collection, see :attr:`AbstractSequenceCollection.iloc`"""

    def __init__(
        self,
        sequence_collection: Union["SequenceCollection", "MultipleSequenceAlignment"],
    ):
        self.sequence_collection = sequence_collection

    def __getitem__(self, key: SequenceIndexKey):
        if isinstance(key, int):
            key = [key]
        elif isinstance(key, slice):
            key = range(*key.indices(len(self.sequence_collection)))
        elif not isinstance(key, list):
            raise TypeError(f"SequenceIndex key must be of type f{SequenceIndexKey}")
        collection = self.sequence_collection
        headers = collection.headers
        selected = [headers[k] for k in key]
        return collection._copy_with(
            ((header, collection._get(header)) for header in selected), annotation=collection._annotation_of(selected)
        )


class AbstractSequenceCollection(metaclass=ABCMeta):
    """(Partially) abstract base class for sequence collections.

    Subclasses implement storage of sequence strings: ``_get``, ``_set``, ``_set_all``, ``__delitem__``,
    :attr:`headers` and :attr:`n_seqs`. All other methods (reading and writing fasta and json, iteration, indexing with
    :attr:`iloc`, renaming) build on these.

    Sequences are stored by header, and indexing with a header returns a :class:`Sequence`. Setting a header that
    already exists replaces the sequence. All sequences share one alphabet. Duplicate headers and characters outside
    the alphabet raise an error, but in files they are accepted with a warning: duplicates are renamed to unique
    headers (``header_1``, ``header_2``, ...).

    The collection has one :attr:`annotation`, for all its sequences: ``collection["a"].annotation`` is the selection
    of its intervals on ``a``. Renaming a header renames the ``seqid`` of its intervals.

    Args:
        sequences (Optional[Iterable[Union[Sequence, Tuple[str, str]]]]): Sequences, or (header, sequence) tuples.
            Copies of the intervals of annotated sequences are added to the annotation.
        annotation (Optional[SequenceAnnotation]): Annotation of the sequences, which then belongs to the collection
        alphabet (Optional[Alphabet]): Alphabet of all sequences. Guessed from the first sequences when not given.

    Raises:
        ValueError: If there are duplicate headers, conflicting alphabets, or characters outside the alphabet, or if the
            annotation belongs to another collection or sequence, or has intervals outside their sequence
    """

    # whether the collection has an annotation (alignments do not)
    _annotated = True

    def __init__(
        self,
        sequences: Optional[Iterable[Union[Sequence, Tuple[str, str]]]] = None,
        annotation: Optional["SequenceAnnotation"] = None,
        alphabet: Optional[Alphabet] = None,
    ) -> None:
        self._alphabet = alphabet
        self._annotation: Any = None
        if annotation is not None and not self._annotated:
            raise TypeError(f"A {type(self).__name__} has no annotation")
        records, explicit_alphabets, annotated = [], [], []
        for seq in sequences or ():
            if isinstance(seq, Sequence):
                records.append((seq.header, seq.sequence))
                if not seq._guessed:
                    explicit_alphabets.append(seq.alphabet)
                if self._annotated and isinstance(seq._source_annotation(), SequenceAnnotation):
                    annotated.append(seq._source_annotation())
            else:
                header, sequence = seq
                records.append((header, sequence))
        self._check_unique(header for header, _ in records)
        self._alphabet = self._check_alphabet(records, explicit_alphabets)
        self._set_all(records)
        if self._annotated:
            self.annotation = SequenceAnnotation() if annotation is None else annotation
            for source in annotated:
                self._annotation._merge(source)()

    @property
    def annotation(self) -> "SequenceAnnotation":
        """Annotation of all sequences. Assigning an annotation makes it belong to this collection.

        Raises:
            TypeError: For a multiple sequence alignment, which has no annotation
            ValueError: If the collection was derived in a way that can not keep the annotation; on assignment, if the
                annotation belongs to another collection or sequence, or has intervals outside their sequence
        """
        self._check_annotated()
        if isinstance(self._annotation, _Unavailable):
            self._annotation.raise_error()
        return self._annotation

    @annotation.setter
    def annotation(self, annotation: "SequenceAnnotation") -> None:
        self._check_annotated()
        if not isinstance(annotation, SequenceAnnotation):
            raise TypeError(f"annotation must be a SequenceAnnotation, not {type(annotation).__name__}")
        annotation._attach(self)
        old = self._annotation
        if isinstance(old, SequenceAnnotation) and old is not annotation:
            old._attached = None
        self._annotation = annotation

    def _check_annotated(self) -> None:
        if not self._annotated:
            raise TypeError(f"A {type(self).__name__} has no annotation")

    def _has(self, header: str) -> bool:
        try:
            self._get(header)
        except KeyError:
            return False
        return True

    def _check_intervals(self, intervals: Iterable["SequenceInterval"]) -> None:
        lengths: Dict[str, Optional[int]] = dict()
        for interval in intervals:
            seqid = interval.seqid
            if seqid not in lengths:
                lengths[seqid] = len(self._get(seqid)) if isinstance(seqid, str) and self._has(seqid) else None
            if lengths[seqid] is not None:
                _check_bounds(interval, lengths[seqid])

    def _bases_of(self, seqid: str) -> str:
        return self._get(seqid)

    def _alphabet_of(self) -> Optional[Alphabet]:
        return self.alphabet

    def _annotation_of(self, headers: Iterable[str]) -> Any:
        """Independent copy of the intervals on some sequences, for a new collection"""
        if not self._annotated:
            return None
        if isinstance(self._annotation, _Unavailable):
            return self._annotation
        headers = set(headers)
        return self._annotation.filter(lambda interval: interval.seqid in headers)._derived()

    @abstractmethod
    def _get(self, header: str) -> str:
        """Sequence string of a header"""
        raise NotImplementedError("Classes extending from AbstractSequenceCollection should implement _get method")

    @abstractmethod
    def _set(self, header: str, sequence: str) -> None:
        """Add a sequence string, or replace it without changing its position"""
        raise NotImplementedError("Classes extending from AbstractSequenceCollection should implement _set method")

    @abstractmethod
    def _set_all(self, records: List[Tuple[str, str]]) -> None:
        """Replace all contents by (header, sequence) tuples with unique headers"""
        raise NotImplementedError("Classes extending from AbstractSequenceCollection should implement _set_all method")

    @abstractmethod
    def __delitem__(self, header: str) -> None:
        raise NotImplementedError(
            ("Classes extending from AbstractSequenceCollection should " "implement __delitem__ method")
        )

    @staticmethod
    def _check_unique(headers: Iterable[str]) -> None:
        duplicates = [header for header, count in Counter(headers).items() if count > 1]
        if duplicates:
            raise ValueError(f"Duplicate headers: {_summarise(duplicates)}")

    def _check_alphabet(
        self, records: List[Tuple[str, str]], explicit_alphabets: Iterable[Alphabet] = ()
    ) -> Optional[Alphabet]:
        """Alphabet of the collection after adding records. Raises if they do not fit, does not change anything."""
        for header, sequence in records:
            if not isinstance(sequence, str):
                raise TypeError(f'Sequence "{header}" must be a str, not {type(sequence).__name__}')
        alphabet = self._alphabet
        for explicit_alphabet in explicit_alphabets:
            if alphabet is None:
                alphabet = explicit_alphabet
            if explicit_alphabet != alphabet:
                raise ValueError(
                    f"Cannot add {explicit_alphabet.name} sequences to {alphabet.name} sequences. "
                    "Use alphabet= to set the alphabet of a collection."
                )
        if alphabet is None:
            alphabet = _guess_alphabet((sequence for _, sequence in records), strict=True)
        if alphabet is not None:
            for header, sequence in records:
                unknown = alphabet._unknown_characters(sequence)
                if unknown:
                    raise ValueError(
                        f'Sequence "{header}" has characters that are not in the {alphabet.name} alphabet: {unknown}. '
                        "Use alphabet= to set the alphabet of a collection."
                    )
        return alphabet

    @classmethod
    def _from_records(
        cls: SequenceType, records: List[Tuple[str, str]], alphabet: Optional[Alphabet] = None
    ) -> SequenceType:
        """Collection of records from a file: problems are fixed with a warning"""
        taken = {header for header, _ in records}
        seen = set()
        modifiers = Counter()
        duplicates = []
        unique_records = []
        for header, sequence in records:
            unique_header = header
            if header in seen:
                duplicates.append(header)
                while unique_header in taken:
                    modifiers[header] += 1
                    unique_header = f"{header}_{modifiers[header]}"
                taken.add(unique_header)
            seen.add(header)
            unique_records.append((unique_header, sequence))
        if duplicates:
            warn(
                f"Renamed {len(duplicates)} duplicate header(s), the sequences will not be written with their original "
                f"header: {_summarise(dict.fromkeys(duplicates))}",
                stacklevel=3,
            )

        if alphabet is None:
            alphabet = _guess_alphabet((sequence for _, sequence in unique_records), strict=False)
        if alphabet is not None:
            outliers = [header for header, sequence in unique_records if not alphabet.validate(sequence)]
            if outliers:
                warn(
                    f"{len(outliers)} sequence(s) have characters that are not in the {alphabet.name} alphabet: "
                    f"{_summarise(outliers)}",
                    stacklevel=3,
                )
        collection = cls(alphabet=alphabet)
        collection._set_all(unique_records)
        return collection

    def _copy_with(
        self: SequenceType,
        records: Iterable[Tuple[str, str]],
        annotation: Any = None,
        alphabet: Optional[Alphabet] = None,
    ) -> SequenceType:
        """New collection with the same alphabet (unless given) and already validated sequences, and ``annotation``: a
        SequenceAnnotation that belongs to nothing, or an unavailable annotation"""
        records = list(records)
        self._check_unique(header for header, _ in records)
        new_collection = self.__class__(alphabet=alphabet or self.alphabet)
        new_collection._set_all(records)
        if isinstance(annotation, SequenceAnnotation):
            new_collection.annotation = annotation
        elif annotation is not None:
            new_collection._annotation = annotation
        return new_collection

    def _transformed(
        self: SequenceType,
        transform: Callable[[str], str],
        change: Union[None, str, Callable[["SequenceInterval"], bool]] = None,
        alphabet: Optional[Alphabet] = None,
    ) -> SequenceType:
        """New collection with every sequence transformed, and an annotation as :meth:`Sequence._derive`"""
        records = [(header, transform(self._get(header))) for header in self.headers]
        annotation = None
        if self._annotated:
            source = self._annotation
            if isinstance(source, _Unavailable) or not len(source):
                annotation = source if isinstance(source, _Unavailable) else None
            elif isinstance(change, str):
                warn(f"The annotation is not kept by {change}", stacklevel=3)
                annotation = _Unavailable(ValueError, f"{change} does not keep the annotation")
            else:
                annotation = source._derived(change)
        return self._copy_with(records, annotation=annotation, alphabet=alphabet)

    @property
    def alphabet(self) -> Optional[Alphabet]:
        """Alphabet of all sequences, ``None`` if there are no sequences to guess it from yet"""
        return self._alphabet

    def __getitem__(self, header: str) -> Sequence:
        seq = Sequence(header, self._get(header), alphabet=self.alphabet)
        if not self._annotated:
            annotation: Any = _Unavailable(TypeError, f"A sequence of a {type(self).__name__} has no annotation")
        elif isinstance(self._annotation, _Unavailable):
            annotation = self._annotation
        else:
            annotation = _Deferred(partial(self._annotation.select, seqid=header), origin=self)
        object.__setattr__(seq, "_annotation", annotation)
        return seq

    def _intervals_on(self, header: str) -> List["SequenceInterval"]:
        if not self._annotated or isinstance(self._annotation, _Unavailable):
            return []
        return [interval for interval in self._annotation if interval.seqid == header]

    def _is_own(self, seq: Sequence) -> bool:
        """Whether the annotation of a sequence is a selection of this collection's annotation"""
        annotation = seq._annotation
        if isinstance(annotation, _Deferred):
            return annotation.origin is self
        return isinstance(annotation, SequenceAnnotation) and annotation._owner._attached is self

    def __setitem__(self, header: str, seq: Union[str, Sequence]) -> None:
        explicit_alphabets = []
        carried = None
        if isinstance(seq, Sequence):
            if seq.header != header:
                raise ValueError(f'Cannot store a sequence with header "{seq.header}" as "{header}"')
            if not seq._guessed:
                explicit_alphabets.append(seq.alphabet)
            if self._annotated and not self._is_own(seq):
                source = seq._source_annotation()
                carried = source if isinstance(source, SequenceAnnotation) else None
            seq = seq.sequence
        alphabet = self._check_alphabet([(header, seq)], explicit_alphabets)
        merge = None
        if self._has(header):
            if len(seq) != len(self._get(header)) and self._intervals_on(header):
                raise ValueError(
                    f"{header} has intervals, so its length can not change: use replace(header, sequence, annotation=...)"
                )
            if carried is not None:
                own = [interval.to_gff_line() for interval in self._intervals_on(header)]
                if [interval.to_gff_line() for interval in carried] != own:
                    raise ValueError(
                        f"The intervals of the new {header} differ from those in the collection: use "
                        "replace(header, sequence, annotation=...) to replace them"
                    )
        elif carried is not None:
            merge = self._annotation._merge(carried)
        self._alphabet = alphabet
        self._set(header, seq)
        if merge is not None:
            merge()

    def replace(
        self, header: str, seq: Union[str, Sequence], annotation: Optional["SequenceAnnotation"] = UNSET
    ) -> None:
        """Replace a sequence and its intervals (in place)

        Args:
            header (str): Header of the sequence to replace
            seq (Union[str, Sequence]): New sequence, with the same header
            annotation (Optional[SequenceAnnotation]): Intervals on the new sequence, of which copies are added:
                ``None`` for none. Defaults to the annotation of ``seq``.

        Raises:
            KeyError: If there is no sequence with this header
            ValueError: If the header of ``seq`` differs, the sequence does not fit the alphabet, an interval is on
                another sequence or outside the new one, an interval that stays would lose its only parent, or a new
                interval conflicts with one that stays
        """
        self._get(header)
        if annotation is not UNSET and annotation is not None and not self._annotated:
            raise TypeError(f"A {type(self).__name__} has no annotation")
        if isinstance(seq, Sequence) and seq.header != header:
            raise ValueError(f'Cannot store a sequence with header "{seq.header}" as "{header}"')
        explicit_alphabets = [seq.alphabet] if isinstance(seq, Sequence) and not seq._guessed else []
        if annotation is UNSET:
            source = seq.annotation if isinstance(seq, Sequence) and self._annotated else None
        else:
            source = annotation
        string = seq.sequence if isinstance(seq, Sequence) else seq
        alphabet = self._check_alphabet([(header, string)], explicit_alphabets)
        if not self._annotated:
            self._alphabet = alphabet
            self._set(header, string)
            return
        if source is not None:
            if not isinstance(source, SequenceAnnotation):
                raise TypeError(f"annotation must be a SequenceAnnotation, not {type(source).__name__}")
            for interval in source:
                if interval.seqid != header:
                    raise ValueError(f"{interval._describe()} is on {interval.seqid}, not on {header}")
                _check_bounds(interval, len(string))
        removed = [interval._key for interval in self._intervals_on(header)]
        remove = self.annotation._remove_lines(removed)
        merge = self._annotation._merge(source, removed) if source is not None else None
        remove()
        self._alphabet = alphabet
        self._set(header, string)
        if merge is not None:
            merge()

    def __iter__(self) -> Iterable[Sequence]:
        for header in self.headers:
            yield self[header]

    def __len__(self) -> int:
        return len(self.headers)

    def __add__(self: SequenceType, other: SequenceType) -> SequenceType:
        if None not in (self.alphabet, other.alphabet) and self.alphabet != other.alphabet:
            raise ValueError(f"Cannot add {other.alphabet.name} sequences to {self.alphabet.name} sequences")
        records = [(header, seqs._get(header)) for seqs in (self, other) for header in seqs.headers]
        new_collection = self._copy_with(records)
        new_collection._alphabet = self.alphabet or other.alphabet
        if self._annotated:
            for seqs in (self, other):
                new_collection.annotation._merge(seqs.annotation)()
        return new_collection

    @property
    @abstractmethod
    def headers(self) -> List[str]:
        """Sequence headers, in insertion order

        Returns:
            List[str]: Sequence headers
        """
        raise NotImplementedError(
            ("Classes extending from AbstractSequenceCollection should " "implement headers property")
        )

    @property
    def iloc(self) -> SequenceIndex:
        """Position based indexing: index with an int, a list of ints, or a slice to get a new collection of the same
        type with the selected sequences

        Examples:
            >>> seqs = SequenceCollection.from_fasta(string='>a\\nACGT\\n>b\\nGGCC\\n>c\\nTTAA')
            >>> seqs.iloc[1:].headers
            ['b', 'c']
            >>> seqs.iloc[[0, 2]].headers
            ['a', 'c']
        """
        return SequenceIndex(self)

    @property
    def sequences(self) -> List[str]:
        """List of sequences without headers

        Returns:
            List[str]: list of sequences
        """
        return [self._get(header) for header in self.headers]

    @property
    @abstractmethod
    def n_seqs(self) -> int:
        """Number of sequences in the collection

        Returns:
            int: Number of sequences
        """
        raise NotImplementedError(
            ("Classes extending from AbstractSequenceCollection should " "implement n_seqs property")
        )

    @classmethod
    def from_sequence_iter(
        cls, sequence_iter: Iterable[Sequence], alphabet: Optional[Alphabet] = None
    ) -> "SequenceCollection":
        """Create a collection from :class:`Sequence` objects

        Args:
            sequence_iter (Iterable[Sequence]): Sequences
            alphabet (Optional[Alphabet]): Alphabet of all sequences

        Returns:
            New collection of the class this method is called on
        """
        return cls(sequence_iter, alphabet=alphabet)

    @classmethod
    def from_fasta(
        cls,
        filename: str = None,
        string: str = None,
        alphabet: Optional[Alphabet] = None,
    ) -> "SequenceCollection":
        """Read a fasta formatted file or string. Exactly one of ``filename`` or ``string`` must be given.

        Examples:
            >>> seqs = SequenceCollection.from_fasta(string='>a\\nACGT\\n>b\\nGGCC')
            >>> seqs.headers
            ['a', 'b']

        Args:
            filename (str): fasta filename
            string (str): fasta formatted string
            alphabet (Optional[Alphabet]): Alphabet of all sequences. Guessed from all sequences when not given.

        Returns:
            New collection of the class this method is called on
        """
        reader = SequenceReader(string=string, filename=filename, filetype="fasta")
        return cls._from_records(list(reader._records()), alphabet)

    def to_fasta(self, linewidth: int = 80) -> str:
        """fasta formatted string of all sequences

        Args:
            linewidth (int): Maximum number of sequence characters per line

        Returns:
            str: Multi-line fasta formatted string
        """
        return "\n".join([seq.to_fasta(linewidth=linewidth) for seq in self])

    @classmethod
    def from_json(
        cls, filename: Optional[str] = None, string: Optional[str] = None, alphabet: Optional[Alphabet] = None
    ) -> "SequenceCollection":
        """Read a json formatted file or string, as written by :meth:`to_json`. Exactly one of ``filename`` or
        ``string`` must be given.

        Args:
            filename (Optional[str]): json filename
            string (Optional[str]): json formatted string: a list of objects with ``header`` and ``sequence`` keys
            alphabet (Optional[Alphabet]): Alphabet of all sequences. Guessed from all sequences when not given.

        Returns:
            New collection of the class this method is called on
        """
        reader = SequenceReader(string=string, filename=filename, filetype="json")
        return cls._from_records(list(reader._records()), alphabet)

    def to_json(self, indent: Optional[int] = None) -> str:
        """json formatted string: a list of objects with ``header`` and ``sequence`` keys

        Args:
            indent (Optional[int]): Indentation, passed to :func:`json.dumps`

        Returns:
            str: json formatted string
        """
        gene_dicts = [seq.to_dict() for seq in self]
        return json.dumps(gene_dicts, indent=indent)

    def pop(self, header: str) -> Sequence:
        """Remove a sequence from the collection and return it

        Args:
            header (str): Header of the sequence to remove

        Returns:
            Sequence: The removed sequence

        Raises:
            KeyError: If there is no sequence with this header
        """
        sequence = self[header]
        if self._annotated and not isinstance(self._annotation, _Unavailable):
            on_header = self._annotation.select(seqid=header)
            copied = on_header._derived() if len(on_header) else None
            sequence = Sequence(header, sequence.sequence, alphabet=self.alphabet, annotation=copied)
        del self[header]
        return sequence

    def add(self, seq: Sequence) -> None:
        """Add a sequence to the collection (in place)

        Args:
            seq (Sequence): Sequence to add

        Raises:
            ValueError: If the header already exists, or the sequence does not fit the alphabet of the collection
        """
        try:
            self._get(seq.header)
        except KeyError:
            self[seq.header] = seq
        else:
            raise ValueError(f'Header "{seq.header}" already exists')

    def modify_inplace(self, mod_func: Callable[[str, str], tuple[str, str]]) -> None:
        """Change headers and/or sequences in place by calling ``mod_func`` on every sequence. Intervals follow
        renamed headers. Nothing is changed if there is an error.

        Examples:
            >>> seqs = SequenceCollection.from_fasta(string='>a\\nacgt\\n>b\\nggcc')
            >>> seqs.modify_inplace(lambda header, sequence: (header.upper(), sequence.upper()))
            >>> seqs.to_fasta()
            '>A\\nACGT\\n>B\\nGGCC'

        Args:
            mod_func (Callable[[str, str], tuple[str, str]]): Function that takes a header and a sequence string, and
                returns a new header and sequence string

        Raises:
            ValueError: If the new headers are not unique, a changed sequence does not fit the alphabet, or a sequence
                with intervals changes length
        """
        records, changed, renamed, resized = [], [], dict(), []
        for header in self.headers:
            sequence = self._get(header)
            new_header, new_sequence = mod_func(header, sequence)
            records.append((new_header, new_sequence))
            if new_sequence != sequence:
                changed.append((new_header, new_sequence))
            if new_header != header:
                renamed[header] = new_header
            if len(new_sequence) != len(sequence):
                resized.append(header)
        self._check_unique(header for header, _ in records)
        alphabet = self._check_alphabet(changed)
        intervals = [] if not self._annotated or isinstance(self._annotation, _Unavailable) else list(self._annotation)
        if resized:
            annotated = {interval.seqid for interval in intervals}
            fixed = [header for header in resized if header in annotated]
            if fixed:
                raise ValueError(f"Sequences with intervals can not change length: {_summarise(fixed)}")
        self._alphabet = alphabet
        self._set_all(records)
        for interval in intervals:
            if interval.seqid in renamed:
                interval.seqid = renamed[interval.seqid]

    def rename_inplace(self, rename_func: Callable[[str], str]) -> None:
        """Rename all headers in place by calling ``rename_func`` on every header

        Args:
            rename_func (Callable[[str], str]): Function that takes a header and returns a new header
        """
        self.modify_inplace(lambda header, sequence: (rename_func(header), sequence))

    @property
    def uppercase(self: SequenceType) -> SequenceType:
        """New collection with all sequences in uppercase, and a copy of the annotation"""
        return self._transformed(str.upper)

    @property
    def lowercase(self: SequenceType) -> SequenceType:
        """New collection with all sequences in lowercase, and a copy of the annotation"""
        return self._transformed(str.lower)

    @property
    def complement(self: SequenceType) -> SequenceType:
        """New collection with all sequences complemented (see :attr:`Sequence.complement`). Does not keep the
        annotation."""
        return self._transformed(lambda sequence: self.alphabet.complement(sequence), "complement")

    @property
    def reverse_complement(self: SequenceType) -> SequenceType:
        """New collection with all sequences reverse complemented, and a copy of the annotation with intervals on the
        other strand (see :attr:`Sequence.reverse_complement`)"""
        lengths = {header: len(self._get(header)) for header in self.headers}

        def flip(line: "SequenceInterval") -> bool:
            if line.seqid in lengths:
                line._reverse_complement(lengths[line.seqid])
            return True

        return self._transformed(lambda sequence: self.alphabet.complement(sequence[::-1]), flip)

    def translate(self) -> "SequenceCollection":
        """New collection with all sequences translated (see :meth:`Sequence.translate`). Does not keep the annotation.

        Raises:
            TypeError: For amino acid sequences
        """
        if self.alphabet is not None and self.alphabet.name not in ("DNA", "RNA"):
            raise TypeError(f"Can not translate {self.alphabet.name} sequences")
        return self._transformed(
            lambda sequence: self.alphabet.translate(sequence), "translate", alphabet=alphabets.AminoAcid
        )


def _summarise(headers: Iterable[str], n_headers: int = 5) -> str:
    """First headers, for use in messages"""
    headers = list(headers)
    return ", ".join(f'"{header}"' for header in headers[:n_headers]) + (", ..." if len(headers) > n_headers else "")


class SequenceCollection(AbstractSequenceCollection):
    """Collection of (unaligned) DNA, RNA or amino acid sequences

    Examples:
        >>> seqs = SequenceCollection([('a', 'ACGT'), ('b', 'GGCCAA')])
        >>> len(seqs)
        2
        >>> seqs['b'].sequence
        'GGCCAA'

    Args:
        sequences (Optional[Iterable[Union[Sequence, Tuple[str, str]]]]): Sequences, or (header, sequence) tuples
        annotation (Optional[SequenceAnnotation]): Annotation of the sequences, which then belongs to the collection
        alphabet (Optional[Alphabet]): Alphabet of all sequences. Guessed from the first sequences when not given.
    """

    def _get(self, header: str) -> str:
        return self._collection[header]

    def _set(self, header: str, sequence: str) -> None:
        self._collection[header] = sequence

    def _set_all(self, records: List[Tuple[str, str]]) -> None:
        self._collection = dict(records)

    def __delitem__(self, header: str) -> None:
        del self._collection[header]

    @property
    def headers(self) -> List[str]:
        return list(self._collection.keys())

    @property
    def n_seqs(self) -> int:
        return len(self._collection.keys())

    def align(
        self, method: Optional[str] = "mafft", method_kwargs: Optional[Mapping[str, str]] = None
    ) -> "MultipleSequenceAlignment":
        """Align the sequences with an external multiple sequence aligner. The aligner is called as
        ``<method> <method_kwargs> -``, and must read fasta from stdin and write aligned fasta to stdout (like
        `MAFFT <https://mafft.cbrc.jp/alignment/software/>`_).

        Args:
            method (Optional[str]): Name of the aligner executable
            method_kwargs (Optional[Mapping[str, str]]): Command line options for the aligner, e.g.
                ``{"--thread": "4"}``

        Returns:
            MultipleSequenceAlignment: Aligned sequences

        Raises:
            RuntimeError: If the aligner exits with an error
        """
        if not method_kwargs:
            method_kwargs = dict()
        fasta = self.to_fasta()
        command = [method, *chain(*method_kwargs.items()), "-"]
        process = Popen(command, stdin=PIPE, stdout=PIPE, stderr=PIPE)
        stdout, stderr = process.communicate(input=fasta.encode())
        if process.returncode != 0:
            raise RuntimeError(f"{method} exited with code {process.returncode}: {stderr.decode().strip()}")
        aligned_fasta = stdout.decode().strip()
        return MultipleSequenceAlignment.from_fasta(string=aligned_fasta, alphabet=self.alphabet)


class MultipleSequenceAlignment(SequenceCollection):
    """Collection of aligned DNA, RNA or amino acid sequences, stored as a numpy matrix with one row per sequence.
    Sequences shorter than the alignment are padded with gaps (``-``) at the end.

    Examples:
        >>> msa = MultipleSequenceAlignment.from_fasta(string='>a\\nAC-GT\\n>b\\nACCGT')
        >>> msa.shape
        (2, 5)

    Args:
        sequences (Optional[Iterable[Union[Sequence, Tuple[str, str]]]]): Sequences, or (header, sequence) tuples
        alphabet (Optional[Alphabet]): Alphabet of all sequences. Guessed from the first sequences when not given.

    Alignments have no annotation: :attr:`annotation` raises.
    """

    _annotated = False

    def _get(self, header: str) -> str:
        return self._collection[self._header_idx[header]].tobytes().decode()

    def _set(self, header: str, sequence: str) -> None:
        row = np.frombuffer(sequence.encode(), dtype="uint8")
        n_seq, n_char = self._collection.shape
        is_new = header not in self._header_idx
        n_seq += is_new
        idx = n_seq - 1 if is_new else self._header_idx[header]
        # an empty alignment has no columns to keep
        n_char = max(n_char, len(row)) if len(self._header_idx) else len(row)
        new_collection = np.full((n_seq, n_char), ord("-"), dtype="uint8")
        if self._header_idx:
            new_collection[: self.n_seqs, : self.n_chars] = self._collection
        new_collection[idx] = ord("-")
        new_collection[idx, : len(row)] = row
        self._collection = new_collection
        self._header_idx[header] = idx

    def _set_all(self, records: List[Tuple[str, str]]) -> None:
        rows = [np.frombuffer(sequence.encode(), dtype="uint8") for _, sequence in records]
        collection = np.full((len(rows), max(map(len, rows), default=0)), ord("-"), dtype="uint8")
        for idx, row in enumerate(rows):
            collection[idx, : len(row)] = row
        self._collection = collection
        self._header_idx = {header: idx for idx, (header, _) in enumerate(records)}

    def __delitem__(self, header: str) -> None:
        del_idx = self._header_idx.pop(header)
        self._header_idx = {h: (idx if idx < del_idx else idx - 1) for h, idx in self._header_idx.items()}
        self._collection = np.delete(self._collection, (del_idx,), axis=0)

    @property
    def headers(self) -> List[str]:
        return list(self._header_idx.keys())

    @property
    def n_seqs(self) -> int:
        return self._collection.shape[0]

    @property
    def n_chars(self) -> int:
        """Number of alignment columns"""
        return self._collection.shape[1]

    @property
    def shape(self) -> Tuple[int, int]:
        """Number of sequences and number of alignment columns"""
        return self._collection.shape

    def to_nexus(self) -> str:
        """Nexus ``data`` block with the alignment. The datatype (``protein``, ``rna`` or ``dna``) follows from the
        alphabet.

        Examples:
            >>> msa = MultipleSequenceAlignment.from_fasta(string='>a\\nAC-GT\\n>b\\nACCGT')
            >>> print(msa.to_nexus())
            begin data;
                dimensions ntax=2 nchar=5;
                format datatype=dna gap=-;
                matrix
                a AC-GT
                b ACCGT
                ;
            end;

        Returns:
            str: Nexus formatted string
        """
        datatype = dict(AminoAcid="protein", RNA="rna").get(self.alphabet.name if self.alphabet else None, "dna")
        lines = [
            "begin data;",
            f"    dimensions ntax={self.n_seqs} nchar={self.n_chars};",
            f"    format datatype={datatype} gap=-;",
            "    matrix",
            *(f"    {seq.header} {seq.sequence}" for seq in self),
            "    ;",
            "end;",
        ]
        return "\n".join(lines)

    def pairwise_distances(self, distance_measure: str = "identity") -> npt.NDArray[np.float64]:
        """Not implemented yet, returns ``None``"""
        pass
