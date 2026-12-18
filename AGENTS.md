# AGENTS.md

picea: small pure-Python library of bioinformatics data structures: sequences, annotations (GFF3/GTF), trees (Newick), ontologies (OBO). Runtime deps are only numpy and matplotlib.

## Layout
- `picea/sequence.py`: `Alphabet`, `Sequence`, readers, sequence collections, `SequenceAnnotation`/`SequenceInterval`
- `picea/dag.py`: `DirectedAcyclicGraph`/`DAGElement`, the base for annotations and ontologies
- `picea/ontology.py`: `Ontology`/`OntologyTerm`
- `picea/tree.py`: `Tree`, layout, matplotlib `treeplot`
- Public API = whatever `picea/__init__.py` re-exports.

## Design fundamentals
- **Symmetric I/O.** Each format is `Cls.from_<fmt>(filename=None, string=None)` (pass exactly one) plus `obj.to_<fmt>() -> str`. Whole files are read into memory; there is no streaming.
- **Storage-agnostic collections.** `AbstractSequenceCollection` subclasses implement only storage of strings (`_get`, `_set`, `_set_all`, `__delitem__`, `headers`, `n_seqs`) and inherit I/O, iteration, `iloc`, renaming. `SequenceCollection` stores `{header: str}`; `MultipleSequenceAlignment` stores a gap-padded `uint8` numpy matrix plus `{header: row}`.
- **`Sequence` is a throwaway view.** Collections store raw strings and build a new `Sequence` on every access. Transforms return new objects. Sequences are frozen (use `Sequence.replace`). A collection has one alphabet (DNA/RNA/AminoAcid), guessed from all its sequences by `guess_alphabet` unless given. The alphabet guessed for a single `Sequence` (`_guessed`) gives way to that of a collection; an explicit one raises on conflict.
- **Files warn, the API raises.** Reading renames duplicate headers to `X_1`, `X_2`, … and keeps characters outside the alphabet, with a warning. API calls raise, and failed edits change nothing. `collection[k] = v` replaces. GFF lines are kept as they are where possible (unknown parents, invalid strands), with a warning; the OBO parser renames duplicate IDs (`X_1`) with a warning.
- **DAG by name, stored by private key.** A DAG stores `{key: element}` with private integer keys in insertion order; keys are never returned or accepted. Elements declare parents by *name* (`_parents`, what files write) and the graph links them by key (`_parent_keys`/`_child_keys`), to every element with that name. Indexes `_names` (name → keys) and `_declared` (parent name → keys of declaring elements) must stay in sync: build with `_insert` + `_link_all`, edit only through `add`/`pop`/`rename`/`_change_name`/`_relink` (`set_parents`, `set_children`)/`replace`, which validate before changing anything. Format rules hook in: `_check_relink`/`_relinked` (GTF IDs, OBO `is_a`), `_check_replace`/`_take_over`. Annotation names are `feature_id` (first GFF `ID`, may be shared by the lines of one feature, or `None`); ontology names are unique `ID`s. A parent must have a name.
- **GTF and json.** GTF lines name a parent of a given type (`_parent_types`, private): a transcript's `gene_id` links
  only to genes, so a gene and a transcript can share an ID. The DAG asks `_may_link` / `_parent_keys_for` before every
  link. `set_parents`/`set_children` rewrite the stored `gene_id`/`transcript_id` of lines read from GTF, and raise
  for links GTF can't hold. Lines read from GTF keep their quoting and any `ID`/`Parent` attributes (`_gtf_unquoted`, `_gtf_reserved`) so
  `to_gtf` is exact; rarely used per-line state lives in class defaults, replaced (never mutated) per instance, to keep
  reading and copying fast. json is the betula `annotation-collection` schema (https://github.com/holmrenser/betula):
  nested nodes, each line once under its first linked parent; nesting gives the link when reading.
- **Selections.** `select`/`filter`/`groupby`/`.children`/`.parents` return a shallow copy of the owning graph with `_owner` set and `_members` (key → element). They hold the same element objects (looked up by key, so `replace` shows through); name/link edits forward to the owner, `add`/`pop`/`copy` raise. `.children`/`.parents` are direct, `.ancestors`/`.descendants` transitive.
- **Attributes have their own namespace.** GFF column 9 attributes and OBO tags live in `element.attributes` (`DAGElement`): exact names, list values, `element["x"]` as shorthand. Graph state (`ID`, `Parent`, `id`, `is_a`, `relationship`) is read-only there, and column names are reserved in `[]`. Predefined attributes have shortcuts (`iv.name`). Assigning undeclared Python attributes raises.
- **Annotations on sequences.** An annotation has one owner (`_attached`): a collection or a `Sequence`, which
  answers `_check_intervals`, `_bases_of` and `_alphabet_of`. `coll["a"].annotation` is a selection on `seqid`, built
  when read (`_Deferred`). Derived sequences and collections get copies made by `SequenceAnnotation._derived(change)`
  (per-line `_clip` / `_reverse_complement`, dropping links to left-out lines with a warning); derivations that can't
  keep it store `_Unavailable`, which raises on read. Collection edits that touch intervals validate with
  `_remove_lines` / `_merge` before applying. Alignments have no annotation (`_annotated = False`).
- **Tree = recursive dataclass node** (`name`, `length`, `children`). The parser sets `parent`, `depth`, `ID` and `cumulative_length`, which are not dataclass fields. `ID` is the parse-order index used by `iloc` and as the layout key. Equality is structural, so nodes are unhashable.

## Working here
- uv (`uv_build` backend, flat layout), Python ≥3.11, numpy 1.26 and 2.x: `uv sync`, `uv run pytest`, `uv run ruff check`. Black/ruff line length is 120.
- Tests are `tests/*_tests.py` (unittest, classes `*Tests`) **plus doctests** in `picea/` (`--doctest-modules`). Docstring examples are tests.
- Docs: Sphinx + MyST-NB + Furo in `docs/`. Build with `uv sync --group docs`, then `uv run sphinx-build -W --keep-going docs docs/_build/html`.
  - API pages (`docs/api/*.rst`) are autodoc of the public API. Docstrings are Google style and rendered as reStructuredText, so use `*emphasis*`, not `_emphasis_`.
  - Examples (`docs/examples/*.py`) are jupytext percent notebooks, executed on every build. A failing cell fails the build. Paths are relative to `docs/examples/`.
- `__version__` comes from installed metadata. A stale `picea.egg-info/` in the repo root shadows it, so delete that directory if you see one.
- Release: `uv version --bump <part>`, then a `vX.Y.Z` commit (see CONTRIBUTING.md).
