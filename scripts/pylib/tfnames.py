"""Canonical transcription-factor symbols for motif libraries.

The FIMO library mixes naming conventions. HOCOMOCO writes ``DUX4_HUMAN``,
JASPAR writes ``DUX4`` or ``Foxq1``, and HOCOMOCO abbreviates zinc-finger genes
to six characters (``Z354A_HUMAN`` for ZNF354A). Collapsing a motif to a TF
with a plain string operation therefore splits the same factor across two or
three columns, which halves its presence set and reports the same factor twice
in any ranked list.

canonical_tf() maps those spellings onto one symbol. It only strips a species
suffix and uppercases, plus the two documented zinc-finger abbreviations, so
heterodimer motifs (``POU2F1::SOX2``) and fusion motifs (``EWSR1-FLI1``) are
left untouched.
"""
import re

_SPECIES = re.compile(r"_(?:HUMAN|MOUSE)$", re.I)
_ZN = re.compile(r"^ZN(\d+)$")
_Z_TRUNC = re.compile(r"^Z(\d{3})([A-Z])$")


def canonical_tf(name):
    """Return the canonical symbol for a motif alt-id or motif-id prefix."""
    s = _SPECIES.sub("", str(name).strip())
    s = s.upper()
    m = _ZN.match(s)
    if m:
        return "ZNF" + m.group(1)
    m = _Z_TRUNC.match(s)
    if m:
        return "ZNF" + m.group(1) + m.group(2)
    return s


def norm_tf_symbol(motif_id, alt):
    """Extract the TF symbol from a FIMO hit's motif id and alt id.

    The alt id is preferred when present, because the raw motif id carries the
    library's own suffix. Both branches pass through canonical_tf().
    """
    s = "" if alt is None else str(alt).strip()
    if s in ("nan", "None"):
        s = ""
    if s and s.upper() not in ("NA", "NAN", "NONE"):
        if s.upper().endswith("_HUMAN"):
            s = s[: -len("_HUMAN")]
        return canonical_tf(s)
    return canonical_tf(str(motif_id).split(".")[0])
