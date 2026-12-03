"""Direct Acyclic Graphs"""

from collections import defaultdict
from collections.abc import Mapping, MutableMapping
from copy import deepcopy
from typing import Any, Callable, DefaultDict, Dict, Hashable, Iterable, Iterator, List, Optional, Tuple, Union
from warnings import warn


class DAGElement:
    """Element in a :class:`DirectedAcyclicGraph`, intended to be used as base class. Elements refer to their
    parents and children by ID, and keep a reference to the graph (container) they belong to.

    Args:
        ID (str): Unique identifier
        container (DirectedAcyclicGraph): Graph the element belongs to
        children (List[str], optional): IDs of child elements
        parents (List[str], optional): IDs of parent elements
    """

    def __init__(
        self,
        ID: str,
        container: "DirectedAcyclicGraph",
        children: List[str] = None,
        parents: List[str] = None,
    ):
        self._ID = ID
        self._original_ID = ID
        self._container = container
        if children is None:
            children = []
        self._children = children
        if parents is None:
            parents = []
        self._parents = parents

    def __repr__(self):
        classname = type(self).__name__
        return f"<{classname} ID={self.ID} at {hex(id(self))}>"

    def __deepcopy__(self, memo):
        """
        Deep copy of a DAG element, container (DAG) is explicitly not copied
        User has to reassign copied DAG element to original DAG if desired
        """
        new_element = self.__class__(ID=self.ID, container=self._container.__class__())
        for key, value in vars(self).items():
            # _container is strictly a reference, do not deepcopy
            if key != "_container":
                new_element.__dict__[key] = deepcopy(value)
        return new_element

    @property
    def ID(self):
        """Unique identifier of the element. Setting a new ID also updates the references of parent and child
        elements, and the key of the element in its container.
        """
        return self._ID

    @ID.setter
    def ID(self, value):
        old_ID = self._ID
        if not self._original_ID:
            self._original_ID = old_ID
        self._ID = value
        if self._container is None:
            return
        for child_ID in self._children:
            child = self._container[child_ID]
            child._parents = [value if parent_ID == old_ID else parent_ID for parent_ID in child._parents]
        for parent_ID in self._parents:
            parent = self._container[parent_ID]
            parent._children = [value if child_ID == old_ID else child_ID for child_ID in parent._children]
        self._container[value] = self._container.pop(old_ID)

    @property
    def parents(self) -> "DirectedAcyclicGraph":
        """All ancestors of this element (parents, their parents, etc.), as a new graph of the same type as the
        container
        """
        graph = self._container.__class__()
        for element in self._traverse(direction="parents"):
            if element == self:
                continue
            graph[element.ID] = element
        return graph

    @property
    def children(self) -> "DirectedAcyclicGraph":
        """All descendants of this element (children, their children, etc.), as a new graph of the same type as the
        container
        """
        graph = self._container.__class__()
        for element in self._traverse(direction="children"):
            if element == self:
                continue
            graph[element.ID] = element
        return graph

    def _traverse(
        self,
        direction: str = "children",
        visited: Optional[set] = None,
    ) -> Iterable["DAGElement"]:
        if visited is None:
            visited = set()
        if self not in visited:
            yield self
            visited.add(self)
        if not getattr(self, f"_{direction}"):
            return
        for next_ID in getattr(self, f"_{direction}"):
            next_element = self._container[next_ID]
            yield from next_element._traverse(direction=direction, visited=visited)


class Attributes(MutableMapping):
    """Attributes of an :class:`AttributedElement` as they are written in a file: a mapping of exact (case-sensitive)
    names to lists of values. A single value is stored as a list with one value.

    Attributes that are part of the graph, such as the ID of the element, are read-only and have tuples as values.
    """

    def __init__(self, element: "AttributedElement") -> None:
        self._element = element

    def __getitem__(self, name: str) -> Union[List[Any], Tuple[Any, ...]]:
        if name in self._element._read_only_attributes:
            values = self._element._graph_attributes().get(name) or self._element._attributes.get(name)
            if not values:
                raise KeyError(name)
            return tuple(values)
        return self._element._attributes[name]

    def __setitem__(self, name: str, value: Any) -> None:
        self._check_writable(name)
        self._element._attributes[name] = as_attribute_values(name, value)

    def __delitem__(self, name: str) -> None:
        self._check_writable(name)
        del self._element._attributes[name]

    def __iter__(self) -> Iterator[str]:
        graph_attributes = [name for name, values in self._element._graph_attributes().items() if values]
        yield from graph_attributes
        yield from (name for name in self._element._attributes if name not in graph_attributes)

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def __repr__(self) -> str:
        return repr(dict(self))

    def _check_writable(self, name: str) -> None:
        if name in self._element._read_only_attributes:
            raise KeyError(f'Attribute "{name}" is read-only')


def as_attribute_values(name: str, value: Any) -> List[Any]:
    """Check an attribute, and convert its value to a list

    Args:
        name (str): Attribute name
        value (Any): Single value, or list/tuple of values

    Returns:
        List[Any]: New list of values
    """
    if not isinstance(name, str):
        raise TypeError(f"Attribute names must be str, not {type(name).__name__}")
    if not name:
        raise ValueError("Attribute names can not be empty")
    values = list(value) if isinstance(value, (list, tuple)) else [value]
    if not values:
        raise ValueError(f'Attribute "{name}" has no values, use del to remove it')
    if any(v is None for v in values):
        raise TypeError(f'Values of attribute "{name}" can not be None, use del to remove it')
    return values


def attribute_shortcut(name: str) -> property:
    """Property for a predefined attribute: ``None`` if the attribute is missing, setting ``None`` removes it

    Args:
        name (str): Attribute name

    Returns:
        property: Property
    """

    def getter(self) -> Optional[List[Any]]:
        return self._attributes.get(name)

    def setter(self, value: Any) -> None:
        if value is None:
            self._attributes.pop(name, None)
        else:
            self.attributes[name] = value

    return property(getter, setter, doc=f"Values of the ``{name}`` attribute, ``None`` if it is missing")


class AttributedElement(DAGElement):
    """:class:`DAGElement` with attributes from a file, see :class:`Attributes`. ``element[name]`` is shorthand for
    ``element.attributes[name]``.

    Args:
        ID (str): Unique identifier
        container (DirectedAcyclicGraph): Graph the element belongs to
        children (List[str], optional): IDs of child elements
        parents (List[str], optional): IDs of parent elements
        attributes (Mapping[str, Any], optional): Attribute names and values
    """

    # Python attributes that can be assigned, other than properties and names that start with an underscore
    _fields: Tuple[str, ...] = ()
    # File attributes that can not be assigned
    _read_only_attributes: Tuple[str, ...] = ()

    def __init__(
        self,
        ID: str,
        container: "DirectedAcyclicGraph",
        children: List[str] = None,
        parents: List[str] = None,
        attributes: Optional[Mapping[str, Any]] = None,
    ):
        super().__init__(ID=ID, container=container, children=children, parents=parents)
        self._attributes: Dict[str, List[Any]] = dict()
        self.attributes.update(attributes or {})

    def _graph_attributes(self) -> Dict[str, List[str]]:
        """Read-only attributes that follow from the graph"""
        return dict()

    @property
    def attributes(self) -> Attributes:
        """Attributes as they are written in a file, with exact names"""
        return Attributes(self)

    def _check_reserved(self, name: str) -> None:
        if name in self._fields:
            raise KeyError(
                f'Use element.{name} for the {name} column, and element.attributes["{name}"] for an attribute'
            )

    def __getitem__(self, name: str) -> Union[List[Any], Tuple[Any, ...]]:
        self._check_reserved(name)
        return self.attributes[name]

    def __setitem__(self, name: str, value: Any) -> None:
        self._check_reserved(name)
        self.attributes[name] = value

    def __delitem__(self, name: str) -> None:
        self._check_reserved(name)
        del self.attributes[name]

    def __getattr__(self, name: str) -> Any:
        # only called if there is no such Python attribute
        message = f"{type(self).__name__} has no attribute '{name}'"
        if not name.startswith("_") and name in self._attributes:
            message += f', use ["{name}"]'
        raise AttributeError(message)

    def __setattr__(self, name: str, value: Any) -> None:
        if not name.startswith("_") and name not in self._fields and not hasattr(type(self), name):
            raise AttributeError(
                f"{type(self).__name__} has no attribute '{name}', use [\"{name}\"] to set an attribute that is written "
                "to files"
            )
        super().__setattr__(name, value)


class DirectedAcyclicGraph:
    """Base class for directed acyclic graphs: a collection of :class:`DAGElement` objects stored by ID.

    Elements with duplicate IDs are renamed (``ID_1``, ``ID_2``, ...) with a warning.
    """

    def __init__(self) -> None:
        self._elements: Dict[Hashable, DAGElement] = dict()

    def __len__(self) -> int:
        return len(self._elements)

    def __getitem__(self, ID: Hashable) -> DAGElement:
        return self._elements[ID]

    def __setitem__(self, ID: Hashable, element: DAGElement) -> None:
        if ID in self._elements:
            warn(f"Turning duplicate ID {ID} into unique ID")
            element._original_ID = ID
            modifier = 0
            new_ID = ID
            while new_ID in self._elements:
                modifier += 1
                new_ID = f"{ID}_{modifier}"
            ID = new_ID
            element._ID = ID
        self._elements[ID] = element

    def __contains__(self, ID):
        return ID in self._elements

    def __iter__(self) -> Iterable[DAGElement]:
        try:
            yield from self._elements.values()
        except StopIteration:
            return

    @property
    def elements(self) -> List[DAGElement]:
        """List of all elements"""
        return list(self)

    def add(self, element: DAGElement) -> None:
        """Add an element, stored by its ID

        Args:
            element (DAGElement): Element to add
        """
        self[element.ID] = element

    def pop(self, ID: Hashable) -> DAGElement:
        """Remove an element and return it

        Args:
            ID (Hashable): ID of the element to remove

        Returns:
            DAGElement: The removed element

        Raises:
            KeyError: If there is no element with this ID
        """
        return self._elements.pop(ID)

    def groupby(self, group_func: Callable[[DAGElement], Hashable]) -> DefaultDict[Hashable, "DirectedAcyclicGraph"]:
        """
        Group elements in the current collection by calling 'group_func' and using \
        the results as a dictionary key

        Args:
            group_func: Callable[[DagElement], Hashable] receives as input an element \
                of the current collection and should return something that can be used \
                as a dictionary key (i.e. it should be hashable)

        Returns:
            Dictionary with keys for groups and values individual DirectedAcyclicGraph \
                subclasses
        """
        grouped = defaultdict(self.__class__)
        for element in self:
            grouped[group_func(element)][element.ID] = element
            # element._container = self
        return grouped

    def filter(self, filter_func: Callable[[DAGElement], bool]) -> "DirectedAcyclicGraph":
        """
        Filter elements in the current collection based on the output of filter_func

        Args:
            filter_func: Callable[[DagElement], bool] receives as input an element \
                of the current collection and returns a boolean indicating whether the \
                element should be kept (i.e. an element with a 'True' return value will\
                be kept)

        Returns:
            DirectedAcyclicGraph subclass with unwanted elements removed
        """
        result = self.__class__()
        for element in self:
            if filter_func(element):
                result[element.ID] = element
        return result
