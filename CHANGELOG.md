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

Added: RNA, IUPAC nucleotide codes, amino acids `BZJUO`, `alphabet=` arguments, `Sequence.replace`.

Fixed: fasta records without sequence are kept with a warning. They used to take the sequence of the next record, or
raise an error at the end of a file.

Fixed: GFF attribute names keep their case, names such as `start`, `children` and `container` round-trip, and malformed
column 9 attributes warn instead of raising.
