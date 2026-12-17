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
- `SequenceAnnotation`, `from_gff`, `from_gtf` and `from_json` have no `sequence=` argument. Collections take
  `annotation=` (was `sequence_annotation=`), and `collection.annotation` replaces `collection.sequence_annotation`.
- An annotation belongs to one collection or `Sequence`: attaching it to a second one raises, as do intervals outside
  their sequence. `collection["a"].annotation` is the selection of the collection's intervals on `a`.
- `Sequence.amino_acids` is now `Sequence.translate()`, which raises for amino acid sequences.
- Sequences derived from an annotated sequence (slices, `reverse_complement`, `uppercase`, `replace`) get an
  independent copy of its annotation with new coordinates (they had an empty annotation). `reverse`, `complement`,
  `translate()` and steps other than 1 warn, and their `annotation` raises.
- Renaming headers renames the `seqid` of their intervals. A sequence with intervals can't change length through
  `collection[header] = ...` or `modify_inplace`: use `collection.replace(header, sequence, annotation=...)`.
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
- `children` and `parents` are direct (were all descendants and ancestors): use `descendants` and `ancestors`.
  `iv.parent` is removed, use `iv.parent_ids` (or `iv["Parent"]`).
- `ont[ID] = term` is removed, use `ont.add(term)`, which raises on a taken ID. Reading OBO still renames duplicate IDs
  with a warning.
- `SequenceInterval` takes `feature_id=` and `parents=` (was `ID=`, `parent=`, `children=`, `container=`).
  `OntologyTerm` has no `container=`.
- `from_gff` and `from_gtf` have no `link_parents` argument. Unknown parents warn instead of raising, in all formats.
- `to_gff` writes the comments and directives that were read, in place.
- GTF: genes are named by `gene_id`, transcripts and mRNAs by `transcript_id`, and other lines are unnamed (no more
  `t1.exon_0` or `repeat_region_0`). `transcript` lines stay `transcript` (were `mRNA`). Genes and transcripts that
  have no line are marked `iv.implied`, and `to_gtf` leaves them out. A gene and a transcript may share an ID.
- `to_gtf` writes lines read from GTF as they were read (comments, quoting such as `level 2;`, attributes named `ID` or
  `Parent`), and ends with a newline. Other lines get only `gene_id` and `transcript_id` from their links, no
  `<type>_id` for other types. `to_gff` raises where `Parent=` would be ambiguous.
- `rename` and `set_feature_id` update stored `gene_id` and `transcript_id` values equal to the old name.
- json follows the betula `annotation-collection` schema: `to_json` writes an object with `headers`, nested `features`
  and `trailing_comments`. Unnamed lines have no `ID` (was `null`). `iv.to_dict(include_children=True)` nests each
  descendant once under its parent (was a flat list of all descendants). `to_json` raises for lines betula can't hold,
  such as an invalid strand. json keeps lines in nesting order: GFF3 → json → GFF3 moves a line that sits between the
  lines of another tree (such as a repeat in a gene) to after that tree. Sorting by position restores a sorted file.

Added: RNA, IUPAC nucleotide codes, amino acids `BZJUO`, `alphabet=` arguments, `Sequence.replace`,
`SequenceAnnotation.select`, `rename`, `set_feature_id` and `copy`, `Ontology.rename` and `copy`, `SequenceInterval.implied`,
`parse_gtf_attribute_items` and `format_gtf_attribute_items`. For annotations and ontologies: `ancestors`,
`descendants`, `parent_ids` and `child_ids`; `set_parents` and `set_children`, which replace direct links (rewriting
the `gene_id` and `transcript_id` of lines read from GTF, and the `is_a` and `relationship` tags of terms); `replace`,
which puts a new element in the place of one, keeping its position, comments and links. For annotations on
sequences: `iv.sequence` and `selection.sequence` (the bases, joined by position and reverse complemented on `-`),
`selection.sequences(*parts)` (a collection with one sequence per feature), `select("CDS", "exon")` by type,
`iv.partial` (ends clipped by a slice), `collection.replace`, and `uppercase`, `lowercase`, `complement`,
`reverse_complement` and `translate()` on collections.

Fixed: GFF3 and GTF scores are written as read (`1` was written as `1.0`).

Fixed: fasta records without sequence are kept with a warning. They used to take the sequence of the next record, or
raise an error at the end of a file.

Fixed: GFF attribute names keep their case, names such as `start`, `children` and `container` round-trip, and malformed
column 9 attributes warn instead of raising.

Fixed: GFF3 round-trips: lines sharing an `ID` (such as the CDS lines of the GFF3 specification), `ID=a,b`, unknown
parents, parents closing a cycle, invalid strands and phases, a start after the end, and comments are kept, with a
warning where the file is malformed.
