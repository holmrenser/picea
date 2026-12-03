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

Added: RNA, IUPAC nucleotide codes, amino acids `BZJUO`, `alphabet=` arguments, `Sequence.replace`.

Fixed: fasta records without sequence are kept with a warning. They used to take the sequence of the next record, or
raise an error at the end of a file.
