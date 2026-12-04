# Changelog

## Unreleased

Breaking changes to sequences and collections:

- `collection[header] = sequence` replaces an existing sequence. It used to add a renamed sequence.
- `add`, constructors, `+` and `iloc` raise on duplicate headers. Reading files still renames duplicates with a warning.
- `modify_inplace` and `rename_inplace` raise if headers collide, and change nothing if there is an error.
- Collections have one alphabet: use `alphabet=`, or it is guessed from all sequences. Characters outside the alphabet
  raise in API calls, and warn when reading files.
- `guess_alphabet` has no `n_chars` argument, uses all characters, and detects RNA.
- `complement` raises `ValueError` on characters without a complement (was `KeyError`).
- `Sequence` is immutable, use `Sequence.replace`. Equality ignores the annotation.
- `SequenceAnnotation(sequence=...)` no longer sets `sequence.annotation`, use `Sequence(..., annotation=...)`.
- Subclasses of `AbstractSequenceCollection` implement `_get`, `_set`, `_set_all` and `__delitem__`.

Breaking changes to annotations and ontologies:

- GFF column 9 attributes and OBO tags are in `element.attributes`, with exact names: `iv["geneID"]` and `term["namespace"]`
  instead of `iv.geneid` and `term.namespace`. Shortcuts such as `iv.name` (for `Name`) remain.
- `iv["start"]` etc. raise, use `iv.start`. `iv["ID"]` and `iv["Parent"]` are read-only, with tuples as values.
- Assigning an undeclared Python attribute (`iv.geneID = "x"`) raises, use `iv["geneID"] = "x"`.
- `SequenceInterval` and `OntologyTerm` take `attributes=` instead of keyword arguments.
- GFF `parent=` is no longer read as `Parent=`, and warns. json files written by older versions have lowercase names.
- GTF written from GFF3 has exact attribute names (`Name`, not `name`).
- `parse_gff_attribute_string` has no `case_sensitive_attribute_keys` argument. Item access on `DAGElement` is for attributes only.
- One interval per GFF line, named by `iv.feature_id` (the first `ID`, or `None`). `iv.ID` is gone. Lines sharing an
  `ID` are no longer renamed (`c`, `c_1`), unnamed lines no longer get a UUID, and `ann["c"]` raises if several lines are
  named `c`: use `ann.select(feature_id="c")`.
- Names and links are edited through the graph: `ann.rename`, `ann.set_feature_id`, `ont.rename`. `iv.ID = ...`,
  `term.ID = ...` and `iv.parent = ...` raise. `ann[k] = iv` is removed, use `ann.add(iv)`.
- `add` links the new element to its parents and to the elements that name it as parent, and raises on unknown parents,
  cycles and taken names. `pop` takes an element or a name, and raises if a child would lose its only parent.
- `filter`, `groupby`, `children` and `parents` return selections of the same graph; `groupby` returns a `dict`.
- `SequenceInterval` takes `feature_id=` and `parents=` (was `ID=`, `parent=`, `children=`, `container=`).
  `OntologyTerm` has no `container=`.
- `from_gff` and `from_gtf` have no `link_parents` argument. Unknown parents warn instead of raising, in all formats.
- `to_gff` writes the comments and directives that were read, in place.

Added: RNA, IUPAC nucleotide codes, amino acids `BZJUO`, `alphabet=` arguments, `Sequence.replace`,
`SequenceAnnotation.select`, `rename`, `set_feature_id` and `copy`, `Ontology.rename` and `copy`.

Fixed: fasta records without sequence are kept with a warning. They used to take the sequence of the next record, or
raise an error at the end of a file.

Fixed: GFF attribute names keep their case, names such as `start`, `children` and `container` round-trip, and malformed
column 9 attributes warn instead of raising.

Fixed: GFF3 round-trips: lines sharing an `ID` (such as the CDS lines of the GFF3 specification), `ID=a,b`, unknown
parents, parents closing a cycle, invalid strands and phases, a start after the end, and comments are kept, with a
warning where the file is malformed.
