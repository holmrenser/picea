import warnings
from collections import defaultdict
from itertools import groupby
from typing import Any, List, Mapping, Optional

from .dag import DAGElement, DirectedAcyclicGraph, attribute_shortcut
from .sequence import FileProblems


class OntologyTerm(DAGElement):
    """Single term in an :class:`Ontology`. OBO tags are attributes with list values, accessed by their exact name:
    ``term["def"]``, or ``term.attributes`` for all attributes. The ``id``, ``is_a`` and ``relationship`` attributes
    are read-only.

    Args:
        ID (str): Term ID, e.g. ``GO:0008150``
        parents (Optional[List[str]]): IDs of parent terms
        attributes (Optional[Mapping[str, Any]]): OBO tags
    """

    _read_only_attributes = ("id", "is_a", "relationship")

    name = attribute_shortcut("name")

    def __init__(
        self,
        ID: str,
        parents: Optional[List[str]] = None,
        attributes: Optional[Mapping[str, Any]] = None,
    ):
        if not isinstance(ID, str) or not ID:
            raise TypeError("Term IDs must be non-empty strings")
        self._ID = ID
        super().__init__(parents=parents, attributes=attributes)

    @property
    def ID(self) -> str:
        """Unique identifier of the term. Use :meth:`Ontology.rename` to change it."""
        return self._ID

    @property
    def _name(self) -> str:
        return self._ID

    def _set_name(self, name: str) -> None:
        self._ID = name

    def _parent_renamed(self, old: str, new: str) -> None:
        super()._parent_renamed(old, new)

        def renamed(value: str, position: int) -> str:
            reference, separator, comment = value.partition("!")
            words = reference.split()
            if len(words) > position and words[position] == old:
                words[position] = new
                return " ".join(words) + (f" {separator}{comment}" if separator else "")
            return value

        for name, position in (("is_a", 0), ("relationship", 1)):
            if name in self._attributes:
                self._attributes[name] = [renamed(value, position) for value in self._attributes[name]]

    def _graph_attributes(self):
        return dict(id=[self.ID])


class Ontology(DirectedAcyclicGraph):
    """Ontology such as the Gene Ontology or the Sequence Ontology: a directed acyclic graph of
    :class:`OntologyTerm` objects stored by ID, linked by ``is_a`` and ``part_of`` relationships.

    Examples:
        >>> obo = '''format-version: 1.2
        ...
        ... [Term]
        ... id: SO:0000001
        ... name: region
        ...
        ... [Term]
        ... id: SO:0000704
        ... name: gene
        ... is_a: SO:0000001 ! region
        ... '''
        >>> so = Ontology.from_obo(string=obo)
        >>> so['SO:0000704'].name
        ['gene']
        >>> [term.ID for term in so['SO:0000001'].children]
        ['SO:0000704']
    """

    _copied_state = ("_header",)
    _parent_label = "is_a or part_of parent"

    def __init__(self):
        super().__init__()
        self._header: List[str] = []

    def __getitem__(self, ID) -> OntologyTerm:
        term = super().__getitem__(ID)
        if not term._child_keys and not term._parent_keys and term._attributes.get("alt_id"):
            alt_id = term._attributes["alt_id"][0]
            term = super().__getitem__(alt_id)
            warnings.warn(f"Accessed GO term by alt ID {ID}, returning main GO term with ID {alt_id}")
        return term

    def __setitem__(self, ID: str, term: OntologyTerm) -> None:
        """Add a term with this ID. A taken ID is made unique (``ID_1``, ``ID_2``, ...) with a warning."""
        self._check_owner("add to")
        term._ID = self._unique_ID(ID)
        self.add(term)

    def _unique_ID(self, ID: str) -> str:
        if ID not in self._names:
            return ID
        warnings.warn(f"Turning duplicate ID {ID} into unique ID")
        modifier = 0
        new_ID = ID
        while new_ID in self._names:
            modifier += 1
            new_ID = f"{ID}_{modifier}"
        return new_ID

    def _check_element(self, element: Any) -> None:
        if not isinstance(element, OntologyTerm):
            raise TypeError(f"Can only add OntologyTerm objects, not {type(element).__name__}")

    @classmethod
    def from_obo(cls, filename: str = None, string: str = None, skip_obsolete=True) -> "Ontology":
        """Read an OBO formatted file or string. Exactly one of ``filename`` or ``string`` must be given.

        Only ``[Term]`` stanzas are read. Parents are taken from ``is_a`` and ``part_of`` relationships. Every
        alternative ID (``alt_id``) is stored as a separate term with the same parents.

        Args:
            filename (str): OBO filename
            string (str): OBO formatted string
            skip_obsolete (bool): Skip terms that are marked ``is_obsolete``

        Returns:
            Ontology: Ontology
        """
        assert filename or string
        assert not (filename and string)
        ontology = cls()
        if filename:
            with open(filename) as filehandle:
                string = filehandle.read()

        obo_iter = (el for _, el in groupby(string.strip().split("\n"), lambda line: line[:1] == "["))

        ontology._header = list(next(obo_iter))

        for element in obo_iter:
            element = next(element)
            if element != "[Term]":
                continue
            attributes = defaultdict(list)
            for attribute in next(obo_iter):
                if not attribute:
                    continue
                attr_key, attr_value = attribute.split(":", 1)
                attributes[attr_key].append(attr_value.strip())
            if skip_obsolete and attributes.get("is_obsolete"):
                continue

            ID = attributes.pop("id")[0].strip()
            parents = [p.split("!")[0].strip() for p in attributes.get("is_a", "")]

            for relationship in attributes.get("relationship", []):
                relation_type, go_id = relationship.split("!")[0].strip().split(" ")
                if relation_type == "part_of":
                    parents.append(go_id)

            alt_ids = {*attributes.pop("alt_id", []), ID}
            relations = {name: attributes.pop(name) for name in ("is_a", "relationship") if name in attributes}
            for alt_id in alt_ids:
                other_ids = [other_id for other_id in alt_ids if other_id != alt_id]
                term = OntologyTerm(
                    ID=ontology._unique_ID(alt_id),
                    parents=list(parents),
                    attributes={**attributes, **({"alt_id": other_ids} if other_ids else {})},
                )
                term._attributes.update({name: list(values) for name, values in relations.items()})
                ontology._insert(term)

        problems = FileProblems()
        ontology._link_all(problems)
        problems.warn()
        return ontology
