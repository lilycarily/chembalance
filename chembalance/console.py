"""Make CLI output safe on consoles whose encoding is not UTF-8.

On a UTF-8 stream nothing changes.  On any other stream (for example a
Traditional-Chinese Windows console using cp950, or a plain ASCII stream)
every write is transliterated to characters that the stream can encode, so
printing never raises UnicodeEncodeError:

* chemical symbols get readable ASCII forms: H2O for H₂O, "->" for →,
  "." for ·, "-" for ⁻;
* a superscript charge is written in the caret form the parser accepts, so
  Cr2O7²⁻ becomes Cr2O7^2- (not Cr2O72-, which would be ambiguous) and the
  output can be pasted back as input;
* any other character the encoding cannot represent is replaced by its ASCII
  compatibility decomposition, or by "?".

On a non-UTF-8 stream the mapped symbols are always written in their ASCII
form, even if the encoding could represent them, so redirected output stays
plain ASCII.  When the written text contains a caret line (a lone ^ under an
echoed input), the caret is moved to follow its character if a replacement
such as "->" for → is wider, so the caret
still points at the same character.
"""

from __future__ import annotations

import sys
import unicodedata
from typing import Any, TextIO

from .width import display_width, index_at_column

_READABLE: dict[str, str] = {
    "→": ">",
    "⟶": ">",
    "⇒": ">",
    "⇌": "=",
    "⇔": "=",
    "·": ".",
    "•": ".",
    "⋅": ".",
    "∙": ".",
    "−": "-",
    "–": "-",
    "⁺": "+",
    "⁻": "-",
}
for _i, _c in enumerate("₀₁₂₃₄₅₆₇₈₉"):
    _READABLE[_c] = str(_i)
for _i, _c in enumerate("⁰¹²³⁴⁵⁶⁷⁸⁹"):
    _READABLE[_c] = str(_i)

#: Unicode superscript characters (charge digits and signs).
_SUPERSCRIPT = frozenset("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")

_READABLE.update({"→": "->", "⟶": "-->", "⇒": "=>", "⇌": "<=>", "⇔": "<=>"})


def is_utf8(encoding: str | None) -> bool:
    """True if *encoding* is a UTF-8 encoding (including Windows code page 65001)."""
    if not encoding:
        return False
    name = encoding.lower().replace("_", "-")
    return name in {"utf-8", "utf8", "utf-8-sig", "cp65001", "65001"}


def _encodable(text: str, encoding: str) -> bool:
    try:
        text.encode(encoding)
    except UnicodeEncodeError:
        return False
    except LookupError:
        return all(ord(c) < 128 for c in text)
    return True


def _replace(ch: str, encoding: str) -> str:
    rep = _READABLE.get(ch)
    if rep is not None:
        return rep
    if _encodable(ch, encoding):
        return ch
    decomposed = unicodedata.normalize("NFKD", ch)
    kept = "".join(c for c in decomposed if c != ch and _encodable(c, encoding))
    return kept or "?"


def _caret_index(src: str, col: int) -> int:
    """Character index the caret refers to, given its padding *col*.

    The padding is a display column count (errors.py).  Every echoed line is
    indented by two spaces, so a padding below 2 cannot occur for real carets.
    """
    return index_at_column(src, col)


def transliterate(text: str, encoding: str) -> str:
    """Return *text* rewritten so that it can be encoded with *encoding*."""
    # On a non-UTF-8 stream the arrow becomes '->', which would otherwise
    # repeat the '->' already listed: say "use '->' or '='" instead.
    text = text.replace("use '->', '=' or '\u2192'", "use '->' or '='")
    if all(ord(c) < 128 for c in text):
        return text
    lines = text.split("\n")
    new_lines: list[str] = []
    maps: list[list[int]] = []
    for line in lines:
        pieces: list[str] = []
        index_map = [0]
        i = 0
        while i < len(line):
            ch = line[i]
            if ch in _SUPERSCRIPT:
                # A superscript charge run becomes the caret form the parser
                # accepts (Cr2O7²⁻ -> Cr2O7^2-), so the ASCII output can be
                # pasted back as input.  Subscripts stay plain digits.
                j = i
                run = ""
                while j < len(line) and line[j] in _SUPERSCRIPT:
                    run += _READABLE[line[j]]
                    j += 1
                pieces.append("^" + run)
                pos = index_map[-1]
                index_map.append(pos + 1)  # first superscript char -> after the '^'
                for k in range(1, len(run)):
                    index_map.append(pos + 1 + k)
                index_map.append(pos + 1 + len(run))
                i = j
                continue
            if ord(ch) < 128:
                rep = ch
            else:
                rep = _replace(ch, encoding)
            pieces.append(rep)
            index_map.append(index_map[-1] + len(rep))
            i += 1
        new_lines.append("".join(pieces))
        maps.append(index_map)
    for i in range(1, len(lines)):
        line = lines[i]
        if line.strip() == "^":
            col = line.index("^")
            src = lines[i - 1]
            # Before this pass the caret padding counts character positions;
            # after errors.py switched to display columns it may already be a
            # display column.  Recover the character index in the original line.
            idx = _caret_index(src, col)
            prev = maps[i - 1]
            if idx < len(prev):
                cut = prev[idx]
            else:
                cut = prev[-1] + (idx - len(prev) + 1)
            new_col = display_width(new_lines[i - 1][:cut])
            new_lines[i] = " " * new_col + "^" + line[col + 1:]
    return "\n".join(new_lines)


class SafeStream:
    """Wrap a text stream and transliterate writes the stream cannot encode."""

    def __init__(self, stream: TextIO) -> None:
        self._stream = stream
        self.encoding: str = getattr(stream, "encoding", None) or "ascii"

    def write(self, text: str) -> int:
        safe = transliterate(text, self.encoding)
        try:
            self._stream.write(safe)
        except UnicodeEncodeError:  # last-resort guard: never crash on encoding
            self._stream.write(safe.encode("ascii", "replace").decode("ascii"))
        return len(text)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._stream, name)


def install() -> None:
    """Wrap sys.stdout and sys.stderr when their encoding is not UTF-8."""
    for name in ("stdout", "stderr"):
        stream = getattr(sys, name, None)
        if stream is None or isinstance(stream, SafeStream):
            continue
        if not is_utf8(getattr(stream, "encoding", None)):
            setattr(sys, name, SafeStream(stream))


def json_ensure_ascii() -> bool:
    """True when JSON written to stdout should escape non-ASCII characters.

    Escaping keeps JSON valid ASCII (decodable as UTF-8, as the JSON standard
    requires) and json.loads restores the original characters.
    """
    stream = sys.stdout
    if isinstance(stream, SafeStream):
        return True
    return not is_utf8(getattr(stream, "encoding", None))
