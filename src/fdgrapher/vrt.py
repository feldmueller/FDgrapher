"""Streaming helpers for CWB .vrt files as exported with ``cwb-decode -Cx``.

All functions read and write line by line, so even large corpora never have to
fit into memory. Structural attributes are expected as ``<name value>`` /
``</name>`` lines, token lines as tab-separated positional attributes.
Tokens are read with XML entities decoded (``-x`` escapes e.g. ``'`` as
``&apos;``); cluster annotations are written XML-escaped, as ``cwb-encode -x``
decodes them again.
"""

import re
from collections import Counter, defaultdict
from pathlib import Path
from xml.sax.saxutils import escape, unescape

XML_ENCODING = re.compile(r'encoding="[^"]*"')
XML_ENTITIES = {"&apos;": "'", "&quot;": '"'}


def parse_tag(line):
    """Return ``("open", name, value)``, ``("close", name, None)`` or ``None`` for token lines."""
    if not line.startswith("<"):
        return None
    content = line.strip().strip("<>")
    if content.startswith("/"):
        return "close", content[1:], None
    name, _, value = content.partition(" ")
    return "open", name, value


def get_raw_token(line, column):
    """Return the positional attribute in ``column`` (1-based) of a token line as written."""
    return line.rstrip("\n").split("\t")[column - 1]


def get_token(line, column):
    """Like ``get_raw_token``, with XML entities (``&amp;``, ``&apos;``, ...) decoded."""
    return unescape(get_raw_token(line, column), XML_ENTITIES)


def add_decades(
    in_path,
    out_path,
    year_attribute="year",
    decade_attribute="decade",
    in_encoding="utf-8",
    out_encoding="utf-8",
):
    """Wrap every ``year`` region in a ``decade`` region (e.g. 1996 -> 1990).

    The encoding stated in an XML declaration is updated to ``out_encoding``.
    """
    with open(in_path, encoding=in_encoding) as f_in, open(
        out_path, "w", encoding=out_encoding
    ) as f_out:
        for line in f_in:
            if line.startswith("<?xml"):
                f_out.write(XML_ENCODING.sub(f'encoding="{out_encoding.upper()}"', line))
                continue
            tag = parse_tag(line)
            if tag and tag[0] == "open" and tag[1] == year_attribute:
                decade = int(tag[2]) // 10 * 10
                f_out.write(f"<{decade_attribute} {decade}>\n")
            f_out.write(line)
            if tag and tag[0] == "close" and tag[1] == year_attribute:
                f_out.write(f"</{decade_attribute}>\n")


def iter_units(
    path,
    s_attributes,
    column,
    start_attribute="party",
    end_attribute="year",
    replace_meta=None,
    min_length=4,
    skip_parenthesized=True,
    encoding="utf-8",
):
    """Yield ``(metadata, tokens)`` for every text unit of a .vrt file.

    A unit starts with an opening ``start_attribute`` tag and ends with a
    closing ``end_attribute`` tag (in GermaParl, both delimit a speech).
    ``metadata`` maps each of ``s_attributes`` to its current value (after
    applying ``replace_meta``). Units shorter than ``min_length`` tokens and,
    if ``skip_parenthesized``, interjections such as "( Beifall )" are skipped.
    """
    replace_meta = replace_meta or {}
    current = {}
    tokens = []
    with open(path, encoding=encoding) as f:
        for line in f:
            tag = parse_tag(line)
            if tag is None:
                if line.strip():
                    tokens.append(get_token(line, column))
                continue
            kind, name, value = tag
            if kind == "open":
                current[name] = replace_meta.get(value, value)
                if name == start_attribute:
                    tokens = []
            elif name == end_attribute:
                if len(tokens) >= min_length and not (
                    skip_parenthesized and (tokens[0] == "(" or tokens[-1] == ")")
                ):
                    yield {a: current.get(a, "") for a in s_attributes}, tokens
                tokens = []


def _subcorpora(metadata, subcorpora):
    """Names of the subcorpora (from ``subcorpora``) a unit belongs to."""
    return [
        metadata[attr]
        for attr, values in subcorpora.items()
        if metadata.get(attr) in values
    ]


def count_frequencies(path, subcorpora, column, **unit_kwargs):
    """Count token frequencies per subcorpus and for the whole corpus (key ``"all"``).

    ``subcorpora`` maps s-attributes to the values that get their own model,
    e.g. ``{"party": ["CDU", "SPD"], "decade": ["1990", "2000"]}``.
    """
    freqs = defaultdict(Counter)
    for metadata, tokens in iter_units(path, list(subcorpora), column, **unit_kwargs):
        freqs["all"].update(tokens)
        for meta in _subcorpora(metadata, subcorpora):
            freqs[meta].update(tokens)
    return dict(freqs)


def write_training_texts(path, out_dir, subcorpora, column, min_count=15, **unit_kwargs):
    """Write one training text per subcorpus plus ``compass.txt`` for TWEC.

    Every unit becomes one line. Tokens rarer than ``min_count`` in the
    respective (sub)corpus are removed. Returns ``{meta: path}`` including
    ``"compass"``.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    freqs = count_frequencies(path, subcorpora, column, **unit_kwargs)

    metas = [meta for values in subcorpora.values() for meta in values]
    paths = {meta: out_dir / f"{meta}.txt" for meta in metas}
    paths["compass"] = out_dir / "compass.txt"
    files = {meta: open(p, "w", encoding="utf-8") for meta, p in paths.items()}

    def write(meta, freq_key, tokens):
        kept = [t for t in tokens if freqs[freq_key][t] >= min_count]
        files[meta].write(" ".join(kept) + "\n")

    try:
        for metadata, tokens in iter_units(path, list(subcorpora), column, **unit_kwargs):
            write("compass", "all", tokens)
            for meta in _subcorpora(metadata, subcorpora):
                write(meta, meta, tokens)
    finally:
        for f in files.values():
            f.close()
    return paths


def annotate_vrt(
    in_path,
    out_path,
    word_labels,
    subcorpora,
    column,
    keep_layers=False,
    ignore_meta=(),
    replace_meta=None,
    encoding="utf-8",
):
    """Add one cluster column per s-attribute in ``subcorpora`` to every token.

    ``word_labels`` maps each subcorpus to ``{word: cluster label}``. Every
    token gets exactly one column per s-attribute (in the order of
    ``subcorpora``), filled with ``"-"`` if the token's value is not a
    modelled subcorpus, is in ``ignore_meta`` or the word has no cluster.
    Without ``keep_layers``, only the token column and the cluster columns
    are written. Returns the number of labelled tokens per s-attribute.
    """
    replace_meta = replace_meta or {}
    current = {}
    labelled = Counter()
    with open(in_path, encoding=encoding) as f_in, open(
        out_path, "w", encoding="utf-8"
    ) as f_out:
        for line in f_in:
            tag = parse_tag(line)
            if tag is not None:
                kind, name, value = tag
                if kind == "open":
                    current[name] = replace_meta.get(value, value)
                else:
                    current.pop(name, None)
                f_out.write(line)
                continue
            if not line.strip():
                f_out.write(line)
                continue

            raw = get_raw_token(line, column)
            word = unescape(raw, XML_ENTITIES)
            annotations = []
            for attr, values in subcorpora.items():
                meta = current.get(attr, "")
                label = "-"
                if meta in values and meta not in ignore_meta and meta in word_labels:
                    label = word_labels[meta].get(word, "-")
                if label != "-":
                    labelled[attr] += 1
                annotations.append(escape(label))

            base = line.rstrip("\n") if keep_layers else raw
            f_out.write("\t".join([base] + annotations) + "\n")
    return dict(labelled)
