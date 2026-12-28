"""Convert HGVS fragments to the strings used in AAVC's ClinVar lookups."""

import re

_SUBSTITUTION = re.compile(r"(\d+)([ACGTacgt])>([ACGTacgt])")
_AMINO_ACIDS = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "X",
}
_AMINO_CODE = re.compile("|".join(_AMINO_ACIDS))


class Query:
    """Keep the two conversion entry points used in the annotation pipeline."""

    @staticmethod
    def convert_nt_notation(notation: str) -> str:
        if "+" in notation or "-" in notation or "_" in notation:
            return notation
        return _SUBSTITUTION.sub(r"\2\1\3", notation)

    @staticmethod
    def convert_aa_notation(notation: str) -> str:
        return _AMINO_CODE.sub(lambda m: _AMINO_ACIDS[m.group()], notation)
