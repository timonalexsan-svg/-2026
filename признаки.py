import json
import math
from collections import Counter
from functools import lru_cache
from importlib.resources import files
from itertools import combinations, product

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
DIPEPTIDES = tuple(a + b for a, b in product(AMINO_ACIDS, repeat=2))

CTD_GROUPS = {
    "hydrophobicity": ("DEKNQR", "AGHPSTY", "CFILMVW"),
    "vdw_volume": ("ACDGPST", "EILNQV", "FHKMRWY"),
    "polarity": ("CFILMVWY", "AGPST", "DEHKNQR"),
    "polarizability": ("ADGST", "CEILNPQV", "FHKMRWY"),
    "charge": ("KR", "ACFGHILMNPQSTVWY", "DE"),
    "secondary_structure": ("AEHKLMQR", "CFITVWY", "DGNPS"),
    "solvent_accessibility": ("ACFGILVW", "DEKNQR", "HMPSTY"),
}
_GROUP_CODES = {
    prop: str.maketrans({aa: str(i) for i, group in enumerate(groups, 1)
                        for aa in group})
    for prop, groups in CTD_GROUPS.items()
}
_GROUP_PAIRS = tuple(combinations("123", 2))
_MATRIX_NAMES = {
    "SW": "schneider-wrede-physicochemical-distance-matrix.json",
    "Grantham": "grantham-chemical-distance-matrix.json",
}


def _clean(sequence: str) -> str:
    compact = "".join(sequence.split())
    if not compact or not compact.isascii():
        raise ValueError("Ожидается непустая последовательность стандартных аминокислот")
    compact = compact.upper()
    invalid = sorted(set(compact).difference(AMINO_ACIDS))
    if invalid:
        raise ValueError(f"Недопустимые коды аминокислот: {' '.join(invalid)}")
    return compact


def aac(sequence: str) -> dict[str, float]:
    sequence = _clean(sequence)
    counts = Counter(sequence)
    return {f"AAC_{aa}": counts[aa] / len(sequence) for aa in AMINO_ACIDS}


def dpc(sequence: str) -> dict[str, float]:
    sequence = _clean(sequence)
    counts = Counter(a + b for a, b in zip(sequence, sequence[1:]))
    denominator = max(1, len(sequence) - 1)
    return {f"DPC_{pair}": counts[pair] / denominator for pair in DIPEPTIDES}


@lru_cache(maxsize=2)
def _squared_distances(matrix: str) -> dict[str, float]:
    resource = files("propy").joinpath("data").joinpath(_MATRIX_NAMES[matrix])
    distances = json.loads(resource.read_text(encoding="utf-8"))
    return {pair: float(distances[pair]) ** 2 for pair in DIPEPTIDES}


def qso(sequence: str, *, maxlag: int = 30, weight: float = 0.1) -> dict[str, float]:
    sequence = _clean(sequence)
    if type(maxlag) is not int or maxlag < 1:
        raise ValueError("maxlag должен быть положительным целым числом")
    if not math.isfinite(weight) or weight < 0:
        raise ValueError("weight должен быть конечным неотрицательным числом")
    composition = aac(sequence)
    result = {}

    for matrix in _MATRIX_NAMES:
        distances = _squared_distances(matrix)
        couplings = [
            math.fsum(distances[a + b] for a, b in zip(sequence[:-lag], sequence[lag:]))
            for lag in range(1, maxlag + 1)
        ]
        total = math.fsum(couplings)
        if weight <= 1:
            weighted_total = weight * total
            composition_mass = 1 / (1 + weighted_total)
            order_mass = weighted_total / (1 + weighted_total)
        else:
            inverse_weight = 1 / weight
            composition_mass = inverse_weight / (inverse_weight + total)
            order_mass = total / (inverse_weight + total)
        prefix = f"QSO_{matrix}"
        result.update(
            (f"{prefix}_{aa}", composition[f"AAC_{aa}"] * composition_mass)
            for aa in AMINO_ACIDS
        )
        result.update(
            (f"{prefix}_lag{lag:02d}", order_mass * coupling / total if total else 0.0)
            for lag, coupling in enumerate(couplings, 1)
        )
    return result


def ctdc(sequence: str) -> dict[str, float]:
    sequence = _clean(sequence)
    result = {}
    for prop, group_codes in _GROUP_CODES.items():
        counts = Counter(sequence.translate(group_codes))
        for group in "123":
            result[f"CTDC_{prop}_{group}"] = counts[group] / len(sequence)
    return result


def ctdt(sequence: str) -> dict[str, float]:
    sequence = _clean(sequence)
    denominator = max(1, len(sequence) - 1)
    result = {}
    for prop, group_codes in _GROUP_CODES.items():
        encoded = sequence.translate(group_codes)
        counts = Counter(zip(encoded, encoded[1:]))
        for a, b in _GROUP_PAIRS:
            result[f"CTDT_{prop}_{a}{b}"] = (counts[a, b] + counts[b, a]) / denominator
    return result


def describe(sequence: str, *, maxlag: int = 30, weight: float = 0.1) -> dict[str, float]:
    return (
        aac(sequence)
        | dpc(sequence)
        | qso(sequence, maxlag=maxlag, weight=weight)
        | ctdc(sequence)
        | ctdt(sequence)
    )
