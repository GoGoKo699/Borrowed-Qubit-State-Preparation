"""Fixed one-qubit words for the controlled rotations of Section 3.4."""

# Chronological rotations of pi/4 around the indicated Pauli axes,
# with lowercase denoting the inverse. The first twelve candidates came
# from a numerical meet-in-the-middle search. The proof uses only these
# strings and the independent integer certificate in tests/test_axes.py.
_AXES = (
    "YZYZYXZYXYZYZXZXYZYyzxyzyzyxyxzxzxzyxyx",
    "ZXYZYZYXYXYZXZXYZXZyzxzxzyxzyzxzxyxyzy",
    "YXYZYZYZYXZXYXZYXZXzyzxyzxzxyxzxzxzxyx",
    "ZXZYZYZXYZXZYXZXZXZyzxzyzxzyzxzyzxyxyzy",
    "YZYXYXYXZXYXYZXYZYXxzxyxyzyzxzxyzxzyxy",
    "YXYXYZXYXYZXYXZYZXZxzxyxzyxyzxzxzyzxzx",
    "YZYZYXZYZYZXZXYZYZXyxyzyzxyxzyzyzxzyzx",
    "ZYZXYZXZYZXYZYXYZXZxyzxyxzyxyxyzxyzyxy",
    "YZXZXYXYZXZYXZYZYXZxzxyxzxyzxyxzyzxzyzx",
    "ZXYZYZYZXZXYXZYXZYXzxyxyzyxyxzxzxyxyxyx",
    "YXZXZXZXZXYZYZXZYXYzyzxzxzxyxzyxyzyxyxy",
    "ZXZYXZYXYXYXZXYZXZXxyxyxyxzxyxyxzxyzyzy",
    "Z",
    "ZZ",
    "ZZZZ",
)
_NATIVE = {"X": "HTH", "Y": "SSSHTHS", "Z": "T"}
_INVERSE = {"H": "H", "S": "SSS", "T": "t", "t": "T"}


def axis_word(axis: str, bit: int) -> str:
    """Chronological U for U X U† X approximating R_axis(4*pi*2^bit/32768)."""
    if axis not in ("Y", "Z") or not 0 <= bit < len(_AXES):
        raise ValueError("expected Y or Z and a bit index from 0 through 14")
    gates = []
    for letter in _AXES[bit]:
        word = _NATIVE[letter.upper()]
        gates.append(word if letter.isupper() else word.replace("T", "t"))
    if axis == "Y":
        gates.append("HSSSH")  # Rx(-pi/2) up to phase, fixes X.
    return "".join(gates)


def adjoint(word: str) -> str:
    """Return the literal adjoint of a chronological one-qubit word."""
    return "".join(_INVERSE[gate] for gate in reversed(word))
