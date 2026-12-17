"""Direct Acyclic Graphs"""

from collections.abc import Iterable as IterableABC
from collections.abc import Mapping, MutableMapping
from copy import copy, deepcopy
from typing import Any, Callable, Dict, Hashable, Iterable, Iterator, List, Optional, Tuple, Union


class Attributes(MutableMapping):
    """Attributes of a :class:`DAGElement`: a mapping of exact (case-sensitive) names to lists of values. A single value
    is stored as a list with one value.

    Attributes that are part of the graph, such as the ID of the element, are read-only and have tuples as values.
    """

    def __init__(self, element: "DAGElement") -> None:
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


class DAGElement:
    """Element in a :class:`DirectedAcyclicGraph`, intended to be used as base class.

    An element declares its parents by name. Once it is added to a graph, it is linked to every element with that
    name, and it belongs to that graph. Names and links are changed through the graph, not on the element.

    Elements have attributes, see :class:`Attributes`. ``element[name]`` is shorthand for ``element.attributes[name]``.

    Args:
        parents (Union[str, List[str]], optional): Names of parent elements
        attributes (Mapping[str, Any], optional): Attribute names and values
    """

    # Python attributes that can be assigned, other than properties and names that start with an underscore
    _fields: Tuple[str, ...] = ()
    # Names in attributes that can not be assigned
    _read_only_attributes: Tuple[str, ...] = ()

    def __init__(
        self,
        parents: Optional[Union[str, List[str]]] = None,
        attributes: Optional[Mapping[str, Any]] = None,
    ):
        if parents is None:
            parents = []
        elif isinstance(parents, str):
            parents = [parents]
        if not all(isinstance(parent, str) and parent for parent in parents):
            raise TypeError("Parents must be given by name, as non-empty strings")
        # names of the parents, as declared: the graph links them by name, and they are written to files
        self._parents: List[str] = list(parents)
        # line in the file the element was read from, to describe problems
        self._line_number: Optional[int] = None
        # graph state, set when the element is added to a graph. Keys are private, and never change.
        self._key: Optional[int] = None
        self._container: Optional["DirectedAcyclicGraph"] = None
        self._parent_keys: List[int] = []
        self._child_keys: List[int] = []
        self._attributes: Dict[str, List[Any]] = dict()
        self.attributes.update(attributes or {})

    @property
    def _name(self) -> Optional[str]:
        """Name of the element: what children use to refer to it, and what the graph looks it up by"""
        raise NotImplementedError

    def _set_name(self, name: Optional[str]) -> None:
        raise NotImplementedError

    def _parent_renamed(self, old: str, new: str) -> None:
        """Replace the name of a parent"""
        parents = [new if parent == old else parent for parent in self._parents]
        self._parents = list(dict.fromkeys(parents))

    def __repr__(self):
        classname = type(self).__name__
        return f"<{classname} {self._name} at {hex(id(self))}>"

    def _describe(self) -> str:
        """Short description, for error messages"""
        return str(self._name)

    def _graph_attributes(self) -> Dict[str, List[str]]:
        """Read-only attributes that follow from the graph"""
        return dict()

    @property
    def attributes(self) -> Attributes:
        """Attributes of the element, with exact names"""
        return Attributes(self)

    def _check_reserved(self, name: str) -> None:
        if name in self._fields:
            raise KeyError(
                f'Use element.{name} for the {name} field, and element.attributes["{name}"] for an attribute'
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
        if not name.startswith("_") and name in self.__dict__.get("_attributes", ()):
            message += f', use ["{name}"]'
        raise AttributeError(message)

    def __setattr__(self, name: str, value: Any) -> None:
        if not name.startswith("_") and name not in self._fields and not hasattr(type(self), name):
            raise AttributeError(
                f"{type(self).__name__} has no attribute '{name}', use [\"{name}\"] to set an attribute"
            )
        super().__setattr__(name, value)

    def __deepcopy__(self, memo):
        """Copy that belongs to no graph: it keeps its name, attributes, and the names of its parents"""
        new_element = self.__class__.__new__(self.__class__)
        for key, value in vars(self).items():
            if key not in ("_container", "_key", "_parent_keys", "_child_keys"):
                new_element.__dict__[key] = deepcopy(value, memo)
        new_element.__dict__.update(_container=None, _key=None, _parent_keys=[], _child_keys=[])
        return new_element

    def _graph(self) -> "DirectedAcyclicGraph":
        if self._container is None:
            raise ValueError(f"{self._describe()} does not belong to a graph")
        return self._container

    @property
    def parents(self) -> "DirectedAcyclicGraph":
        """Direct parents of this element, as a selection of the graph. See :attr:`ancestors` for all of them."""
        graph = self._graph()
        return graph._select(graph._owner._elements[key] for key in self._parent_keys)

    @property
    def children(self) -> "DirectedAcyclicGraph":
        """Direct children of this element, as a selection of the graph. See :attr:`descendants` for all of them."""
        graph = self._graph()
        return graph._select(graph._owner._elements[key] for key in self._child_keys)

    @property
    def ancestors(self) -> "DirectedAcyclicGraph":
        """All ancestors of this element (parents, their parents, etc.), depth first, as a selection of the graph"""
        graph = self._graph()
        return graph._select(graph._traverse(self._parent_keys, "_parent_keys"))

    @property
    def descendants(self) -> "DirectedAcyclicGraph":
        """All descendants of this element (children, their children, etc.), depth first, as a selection of the
        graph"""
        graph = self._graph()
        return graph._select(graph._traverse(self._child_keys, "_child_keys"))

    @property
    def parent_ids(self) -> List[str]:
        """Names of the direct parents, as declared: including names that no element in the graph has"""
        return list(self._parents)

    @property
    def child_ids(self) -> List[str]:
        """Names of the direct children, each once. Unnamed children are left out."""
        elements = self._graph()._owner._elements
        names = (elements[key]._name for key in self._child_keys)
        return list(dict.fromkeys(name for name in names if name is not None))


class DirectedAcyclicGraph:
    """Base class for directed acyclic graphs of :class:`DAGElement` objects.

    Elements are looked up by name: ``graph["x"]`` returns the one element named ``x``, and raises if there is none
    or several. Elements are kept in the order they were added.

    ``filter``, ``groupby`` and the ``children`` and ``parents`` of elements return *selections*: graphs of the same
    class that hold some of the elements of this graph. Their elements are the same objects. Edits of names and links
    through a selection change the graph that owns the elements; adding and removing elements is only possible on
    that graph. A selection keeps the elements it was created with: it does not gain elements added later, and
    looking up an element that has since been removed raises.
    """

    # state of subclasses that is copied by copy()
    _copied_state: Tuple[str, ...] = ()

    def __init__(self) -> None:
        self._owner = self
        # selections only: the selected elements by key
        self._members: Optional[Dict[int, DAGElement]] = None
        self._elements: Dict[int, DAGElement] = dict()
        # names to keys of the elements with that name
        self._names: Dict[str, List[int]] = dict()
        # names to keys of the elements that declare a parent with that name
        self._declared: Dict[str, List[int]] = dict()
        self._next_key = 0

    # Selections

    @property
    def _is_selection(self) -> bool:
        return self._owner is not self

    def _select(self, elements: Iterable[DAGElement]) -> "DirectedAcyclicGraph":
        """Selection of elements of the owning graph"""
        selection = copy(self._owner)
        selection._members = {element._key: element for element in elements}
        return selection

    def _check_owner(self, action: str) -> None:
        if self._is_selection:
            raise TypeError(f"Can not {action} a selection, use the graph it was selected from")

    # Lookup

    def __len__(self) -> int:
        if self._is_selection:
            return sum(1 for _ in self)
        return len(self._elements)

    def __iter__(self) -> Iterator[DAGElement]:
        if self._is_selection:
            elements = self._owner._elements
            return (elements[key] for key in self._members if key in elements)
        return iter(list(self._elements.values()))

    def _find(self, name: str) -> List[DAGElement]:
        """Elements with this name"""
        owner = self._owner
        elements = [owner._elements[key] for key in owner._names.get(name, ())]
        if self._is_selection:
            elements = [element for element in elements if element._key in self._members]
        return elements

    def __getitem__(self, name: str) -> DAGElement:
        elements = self._find(name)
        if not elements:
            if self._is_selection and any(
                key not in self._owner._elements and element._name == name for key, element in self._members.items()
            ):
                raise KeyError(f"{name} was removed from the graph this selection was made from")
            raise KeyError(name)
        if len(elements) > 1:
            raise ValueError(f'"{name}" names {len(elements)} elements, use select to get all of them')
        return elements[0]

    def __contains__(self, item: Any) -> bool:
        if isinstance(item, DAGElement):
            return self._contains_element(item)
        if isinstance(item, str):
            return bool(self._find(item))
        return False

    def _contains_element(self, element: DAGElement) -> bool:
        owner = self._owner
        if element._container is not owner or owner._elements.get(element._key) is not element:
            return False
        return not self._is_selection or element._key in self._members

    def _resolve(self, item: Union[str, DAGElement]) -> DAGElement:
        """The one element given by object or name, in the owning graph"""
        if isinstance(item, DAGElement):
            if not self._owner._contains_element(item):
                raise KeyError(f"{item._describe()} is not in this graph")
            return item
        if isinstance(item, str):
            return self._owner[item]
        raise TypeError(f"Elements are given by object or name, not {type(item).__name__}")

    @property
    def elements(self) -> List[DAGElement]:
        """List of all elements"""
        return list(self)

    def _traverse(self, keys: Iterable[int], direction: str) -> List[DAGElement]:
        """Elements reachable from keys, depth first, each once"""
        elements = self._owner._elements
        found: Dict[int, DAGElement] = dict()
        stack = list(reversed(list(keys)))
        while stack:
            key = stack.pop()
            if key in found:
                continue
            element = elements[key]
            found[key] = element
            stack.extend(reversed(getattr(element, direction)))
        return list(found.values())

    def _descendant_keys(self, keys: Iterable[int]) -> set:
        return {element._key for element in self._traverse(keys, "_child_keys")}

    def groupby(self, group_func: Callable[[DAGElement], Hashable]) -> Dict[Hashable, "DirectedAcyclicGraph"]:
        """Group elements by the result of ``group_func``

        Args:
            group_func (Callable[[DAGElement], Hashable]): Called with every element, returns its group

        Returns:
            Dict[Hashable, DirectedAcyclicGraph]: A selection for every group
        """
        grouped: Dict[Hashable, List[DAGElement]] = dict()
        for element in self:
            grouped.setdefault(group_func(element), []).append(element)
        return {group: self._select(elements) for group, elements in grouped.items()}

    def filter(self, filter_func: Callable[[DAGElement], bool]) -> "DirectedAcyclicGraph":
        """Select the elements for which ``filter_func`` returns ``True``

        Args:
            filter_func (Callable[[DAGElement], bool]): Called with every element

        Returns:
            DirectedAcyclicGraph: Selection
        """
        return self._select(element for element in self if filter_func(element))

    def copy(self) -> "DirectedAcyclicGraph":
        """Copy of the graph and all its elements. Selections can not be copied.

        Returns:
            DirectedAcyclicGraph: New graph
        """
        self._check_owner("copy")
        new = copy(self)
        new._owner = new
        for name in self._copied_state:
            setattr(new, name, deepcopy(getattr(self, name)))
        new._names = {name: list(keys) for name, keys in self._names.items()}
        new._declared = {name: list(keys) for name, keys in self._declared.items()}
        new._elements = dict()
        for key, element in self._elements.items():
            new_element = deepcopy(element)
            new_element.__dict__.update(
                _key=key,
                _container=new,
                _parent_keys=list(element._parent_keys),
                _child_keys=list(element._child_keys),
            )
            new._elements[key] = new_element
        return new

    # Building

    def _insert(self, element: DAGElement) -> None:
        """Store an element without linking it"""
        key = self._next_key
        self._next_key += 1
        element._key = key
        element._container = self
        self._elements[key] = element
        if element._name is not None:
            self._names.setdefault(element._name, []).append(key)
        for parent in dict.fromkeys(element._parents):
            self._declared.setdefault(parent, []).append(key)

    def _link_all(self, problems) -> None:
        """Link all elements to their parents, as read from a file. Unknown parents and links that would close a
        cycle are not linked."""
        for element in self._elements.values():
            for parent in element._parents:
                parent_keys = self._parent_keys_for(element, parent)
                if not parent_keys:
                    problems.add(f"Unknown {self._parent_label}, not linked", element._line_number)
                    continue
                descendants = self._descendant_keys([element._key])
                for parent_key in parent_keys:
                    if parent_key in descendants:
                        problems.add(f"{self._parent_label} closing a cycle, not linked", element._line_number)
                        continue
                    self._link(parent_key, element._key)

    _parent_label = "parent"

    def _may_link(self, parent: DAGElement, child: DAGElement, name: str) -> bool:
        """Whether ``child``, which names ``name`` as parent, can be linked to ``parent``, an element with that name"""
        return True

    def _parent_keys_for(self, element: DAGElement, name: str) -> List[int]:
        """Keys of the elements that ``element`` is linked to when it names ``name`` as parent"""
        return [key for key in self._names.get(name, ()) if self._may_link(self._elements[key], element, name)]

    def _link(self, parent_key: int, child_key: int) -> None:
        self._elements[child_key]._parent_keys.append(parent_key)
        self._elements[parent_key]._child_keys.append(child_key)

    def _check_cycle(self, parent_keys: Iterable[int], child_keys: Iterable[int]) -> None:
        """Raise if linking children to parents would close a cycle"""
        child_keys = list(child_keys)
        if child_keys and set(parent_keys) & self._descendant_keys(child_keys):
            raise ValueError("The links would create a cycle")

    # Edits

    def _check_element(self, element: Any) -> None:
        if not isinstance(element, DAGElement):
            raise TypeError(f"Can only add DAGElement objects, not {type(element).__name__}")

    def _check_new_line(self, element: DAGElement, same_name: List[DAGElement]) -> None:
        """Raise if an element can not be added next to elements with the same name"""
        if same_name:
            raise ValueError(f"{element._name} is taken")

    def add(self, element: DAGElement) -> None:
        """Add an element, and link it to the elements it names as parents, and to the elements that name it as their
        parent

        Args:
            element (DAGElement): New element, that does not belong to a graph

        Raises:
            TypeError: If the element is of the wrong type, or this is a selection
            ValueError: If the element belongs to a graph, if its name is taken, or if a link would close a cycle
            KeyError: If a parent does not exist
        """
        self._check_owner("add to")
        self._check_element(element)
        if element._container is not None:
            raise ValueError(f"{element._describe()} already belongs to a graph, add a copy (copy.deepcopy)")
        name = element._name
        same_name = self._find(name) if name is not None else []
        self._check_new_line(element, same_name)
        parent_keys = []
        for parent in element._parents:
            keys = self._parent_keys_for(element, parent)
            if not keys:
                raise KeyError(f"Parent {parent} does not exist")
            parent_keys.extend(keys)
        child_keys = (
            [key for key in self._declared.get(name, ()) if self._may_link(element, self._elements[key], name)]
            if name is not None
            else []
        )
        self._check_cycle(parent_keys, child_keys)
        self._insert(element)
        for parent_key in parent_keys:
            self._link(parent_key, element._key)
        for child_key in child_keys:
            self._link(element._key, child_key)

    def pop(self, item: Union[str, DAGElement]) -> DAGElement:
        """Remove an element and return it. Its children lose their link to it, and the name of the element from
        their parents, unless another element has that name.

        Args:
            item (Union[str, DAGElement]): Element, or its name

        Returns:
            DAGElement: The removed element, which keeps the names of its parents

        Raises:
            KeyError: If the element is not in the graph
            ValueError: If several elements have the name, or if a child would lose its only parent
            TypeError: If this is a selection
        """
        self._check_owner("remove from")
        element = self._resolve(item)
        key, name = element._key, element._name
        children = [self._elements[child_key] for child_key in element._child_keys]
        orphans = [child for child in children if set(child._parent_keys) == {key}]
        if orphans:
            raise ValueError(
                f"Would leave elements without parent: {', '.join(child._describe() for child in orphans)}"
            )
        other_keys = [other for other in self._names.get(name, ()) if other != key] if name is not None else []
        for child in children:
            child._parent_keys = [parent_key for parent_key in child._parent_keys if parent_key != key]
            if not set(other_keys) & set(child._parent_keys):
                child._parents = [parent for parent in child._parents if parent != name]
                self._remove_key(self._declared, name, child._key)
        for parent_key in set(element._parent_keys):
            parent = self._elements[parent_key]
            parent._child_keys = [child_key for child_key in parent._child_keys if child_key != key]
        if name is not None:
            self._remove_key(self._names, name, key)
        for parent in dict.fromkeys(element._parents):
            self._remove_key(self._declared, parent, key)
        del self._elements[key]
        element.__dict__.update(_container=None, _key=None, _parent_keys=[], _child_keys=[])
        return element

    @staticmethod
    def _remove_key(index: Dict[str, List[int]], name: str, key: int) -> None:
        keys = index[name]
        keys.remove(key)
        if not keys:
            del index[name]

    def _check_name(self, name: Any) -> None:
        if not isinstance(name, str):
            raise TypeError(f"Names must be str, not {type(name).__name__}")
        if not name:
            raise ValueError("Names can not be empty")
        if name in self._names:
            raise ValueError(f"{name} is taken")

    def _check_rename(self, name: str, elements: List[DAGElement]) -> None:
        pass

    def rename(self, old: str, new: str) -> None:
        """Rename an element, or all elements with a name, and update the elements that name it as parent

        Args:
            old (str): Current name
            new (str): New name, which must not be taken

        Raises:
            KeyError: If no element has the name ``old``
            ValueError: If ``new`` is taken or empty
            TypeError: If ``new`` is not a string
        """
        owner = self._owner
        owner._check_name(new)
        elements = owner._find(old)
        if not elements:
            raise KeyError(old)
        owner._check_rename(old, elements)
        owner._change_name(elements, new)

    def _change_name(self, elements: List[DAGElement], new: Optional[str]) -> None:
        """Rename elements that share a name, after validating the change. Elements that declare ``new`` as parent
        are linked to them."""
        old = elements[0]._name
        keys = {element._key for element in elements}
        children = list({key: self._elements[key] for element in elements for key in element._child_keys}.values())
        if new is None and children:
            raise ValueError(f"{elements[0]._describe()} has children, and a parent must have a name")
        linked = {child._key for child in children}
        # elements that name new as parent, and are now linked to the renamed elements
        waiting = {
            child_key: [element._key for element in elements if self._may_link(element, self._elements[child_key], new)]
            for child_key in (self._declared.get(new, ()) if new is not None else ())
            if child_key not in linked
        }
        waiting = {child_key: parent_keys for child_key, parent_keys in waiting.items() if parent_keys}
        self._check_cycle(keys, waiting)

        for element in elements:
            if old is not None:
                self._remove_key(self._names, old, element._key)
            element._set_name(new)
            if new is not None:
                self._names.setdefault(new, []).append(element._key)
        remaining = set(self._names.get(old, ())) if old is not None else set()
        for child in children:
            if remaining & set(child._parent_keys):
                # still linked to other elements with the old name
                position = child._parents.index(old) + 1
                if new not in child._parents:
                    child._parents.insert(position, new)
                    self._declared.setdefault(new, []).append(child._key)
            else:
                had_new = new in child._parents
                child._parent_renamed(old, new)
                self._remove_key(self._declared, old, child._key)
                if not had_new:
                    self._declared.setdefault(new, []).append(child._key)
        for child_key, parent_keys in waiting.items():
            for key in parent_keys:
                self._link(key, child_key)

    # Relinking

    def _feature_lines(self, item: Union[str, DAGElement]) -> List[DAGElement]:
        """The lines of the element given by name or object, as one unit for links: a name means every element
        with that name, an object must be the only element of its feature"""
        if isinstance(item, str):
            return self._lines_named(item)
        element = self._resolve(item)
        if len(self._same_feature(element)) > 1:
            raise ValueError(
                f"{element._describe()} is one line of a feature with several lines, use its name to act on all of them"
            )
        return [element]

    def _lines_named(self, name: str) -> List[DAGElement]:
        """Elements with this name, raising if there are none"""
        elements = self._find(name)
        if not elements:
            raise KeyError(name)
        return elements

    def _same_feature(self, element: DAGElement) -> List[DAGElement]:
        """Elements that are lines of the same feature as this element, itself included"""
        return [element]

    @staticmethod
    def _check_list(items: Any, what: str) -> List[Any]:
        if isinstance(items, (str, DAGElement)) or not isinstance(items, IterableABC):
            raise TypeError(f"Give {what} as a list")
        items = list(items)
        for item in items:
            if not isinstance(item, (str, DAGElement)):
                raise TypeError(f"Elements are given by object or name, not {type(item).__name__}")
        return items

    def _parent_plan(self, parents: Iterable[Union[str, DAGElement]]) -> Dict[str, List[int]]:
        """Parent names to the keys of the elements to link to"""
        plan: Dict[str, List[int]] = dict()
        for item in self._check_list(parents, "parents"):
            lines = self._lines_named(item) if isinstance(item, str) else self._same_feature(self._resolve(item))
            name = lines[0]._name
            if name is None:
                raise ValueError(f"{lines[0]._describe()} has no name, and a parent must have a name")
            keys = plan.setdefault(name, [])
            keys.extend(line._key for line in lines if line._key not in keys)
        return plan

    def _current_plan(self, element: DAGElement) -> Dict[str, List[int]]:
        """Declared parent names of an element to the keys it is linked to"""
        plan: Dict[str, List[int]] = {name: [] for name in element._parents}
        for key in element._parent_keys:
            plan[self._elements[key]._name].append(key)
        return plan

    def set_parents(self, item: Union[str, DAGElement], parents: Iterable[Union[str, DAGElement]]) -> None:
        """Replace the direct parents of an element. Other elements are not changed.

        Args:
            item (Union[str, DAGElement]): Element, or a name, which acts on every element with that name
            parents (Iterable[Union[str, DAGElement]]): New parents, by name or object. A name means every element
                with that name. An empty list detaches the element.

        Raises:
            KeyError: If an element is not in the graph
            ValueError: If a parent has no name, if a link would close a cycle, or if the element is one line of a
                feature with several lines
            TypeError: If parents is not a list of names and elements
        """
        owner = self._owner
        lines = owner._feature_lines(item)
        plan = owner._parent_plan(parents)
        owner._relink({line._key: dict(plan) for line in lines})

    def set_children(self, item: Union[str, DAGElement], children: Iterable[Union[str, DAGElement]]) -> None:
        """Replace the direct children of an element. New children keep their other parents, and children that are
        not listed lose their link to the element.

        Args:
            item (Union[str, DAGElement]): Element, or a name, which acts on every element with that name
            children (Iterable[Union[str, DAGElement]]): New children, by name or object. A name means every element
                with that name.

        Raises:
            KeyError: If an element is not in the graph
            ValueError: If the element has no name, if a child would lose its only parent, if a link would close a
                cycle, or if an element is one line of a feature with several lines
            TypeError: If children is not a list of names and elements
        """
        owner = self._owner
        parents = owner._feature_lines(item)
        name = parents[0]._name
        if name is None:
            raise ValueError(f"{parents[0]._describe()} has no name, and a parent must have a name")
        parent_keys = [parent._key for parent in parents]
        children_by_key: Dict[int, DAGElement] = dict()
        for child in owner._check_list(children, "children"):
            for line in owner._feature_lines(child):
                children_by_key[line._key] = line
        old_keys = {key for parent in parents for key in parent._child_keys}
        orphans = [
            owner._elements[key]
            for key in old_keys
            if key not in children_by_key and set(owner._elements[key]._parent_keys) <= set(parent_keys)
        ]
        if orphans:
            raise ValueError(
                f"Would leave elements without parent: {', '.join(child._describe() for child in orphans)}"
            )
        changes: Dict[int, Dict[str, List[int]]] = dict()
        for key in old_keys - set(children_by_key):
            plan = owner._current_plan(owner._elements[key])
            del plan[name]
            changes[key] = plan
        for key, child in children_by_key.items():
            plan = owner._current_plan(child)
            plan[name] = list(dict.fromkeys(plan.get(name, []) + parent_keys))
            changes[key] = plan
        owner._relink(changes)

    def _relink(self, changes: Dict[int, Dict[str, List[int]]]) -> None:
        """Give elements new declared parents and links, after validating all changes"""
        for key, plan in changes.items():
            self._check_cycle({parent_key for keys in plan.values() for parent_key in keys}, [key])
            self._check_relink(self._elements[key], plan)
        for key, plan in changes.items():
            element = self._elements[key]
            new_keys = list(dict.fromkeys(parent_key for keys in plan.values() for parent_key in keys))
            old_keys = set(element._parent_keys)
            for parent_key in old_keys - set(new_keys):
                parent = self._elements[parent_key]
                parent._child_keys = [child_key for child_key in parent._child_keys if child_key != key]
            for parent_key in new_keys:
                if parent_key not in old_keys:
                    self._elements[parent_key]._child_keys.append(key)
            element._parent_keys = new_keys
            for name in set(element._parents) - set(plan):
                self._remove_key(self._declared, name, key)
            for name in plan:
                if name not in element._parents:
                    self._declared.setdefault(name, []).append(key)
            element._parents = list(plan)
        self._relinked({key: self._elements[key] for key in changes}, changes)

    def _check_relink(self, element: DAGElement, plan: Dict[str, List[int]]) -> None:
        """Raise if the element can not have these parents"""

    def _relinked(self, elements: Dict[int, DAGElement], plans: Dict[int, Dict[str, List[int]]]) -> None:
        """Called after elements got new parents"""

    # Replacing

    def _check_replace(self, old: DAGElement, new: DAGElement) -> None:
        """Raise if ``new`` can not take the place of ``old``"""

    def replace(self, item: Union[str, DAGElement], element: DAGElement) -> DAGElement:
        """Put a new element in the place of an element, with its links, and return the old element. Selections that
        hold the old element hold the new one.

        Args:
            item (Union[str, DAGElement]): Element, or its name
            element (DAGElement): New element, that does not belong to a graph. It declares no parents (it gets those
                of the old element) or the same parents.

        Returns:
            DAGElement: The old element, which keeps the names of its parents

        Raises:
            KeyError: If the element is not in the graph
            ValueError: If several elements have the name, if the new element declares other parents, already
                belongs to a graph, or has a name that can not be given to the old element
            TypeError: If the new element is of the wrong type
        """
        owner = self._owner
        old = owner._resolve(item)
        owner._check_element(element)
        if element._container is not None:
            raise ValueError(f"{element._describe()} already belongs to a graph, add a copy (copy.deepcopy)")
        if element._parents and set(element._parents) != set(old._parents):
            raise ValueError(
                f"{element._describe()} declares other parents than {old._describe()}: replace keeps the links, use "
                "set_parents to change them"
            )
        owner._check_replace(old, element)
        new_name = element._name
        key = old._key
        saved = dict(element.__dict__)
        element._set_name(old._name)
        element.__dict__.update(
            _parents=list(old._parents),
            _key=key,
            _container=owner,
            _parent_keys=old._parent_keys,
            _child_keys=old._child_keys,
        )
        owner._take_over(old, element)
        owner._elements[key] = element
        old.__dict__.update(_container=None, _key=None, _parent_keys=[], _child_keys=[])
        if new_name != old._name:
            try:
                owner._change_name([element], new_name)
            except Exception:
                old.__dict__.update(
                    _key=key, _container=owner, _parent_keys=element._parent_keys, _child_keys=element._child_keys
                )
                owner._elements[key] = old
                element.__dict__.clear()
                element.__dict__.update(saved)
                raise
        return old

    def _take_over(self, old: DAGElement, new: DAGElement) -> None:
        """Give ``new`` the graph state of ``old`` that is not shared by all elements"""
