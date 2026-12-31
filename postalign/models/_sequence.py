from typing import TypeAlias

from .aa_position import AAPosition
from .na_position import NAPosition, NAPositionList

Position: TypeAlias = NAPosition | AAPosition


class _SkipValidationSentinel:
    """Sentinel type used to bypass sequence validation."""


SKIP_VALIDATION = _SkipValidationSentinel()

VALID_NOTATIONS: dict[type[NAPosition] | type[AAPosition], bytes] = {NAPosition: b'ACGTUWSMKRYBDHVN.-'}


def sanitize_sequence(
    seqtext: list[NAPosition] | list[AAPosition] | NAPositionList,
    seqtype: type[NAPosition] | type[AAPosition],
    header: str,
    skip_invalid: bool | _SkipValidationSentinel,
) -> NAPositionList:
    """Check the nucleotides of a new sequence, and remove those that are not valid.

    :param seqtext: the nucleotides
    :param seqtype: type of the positions
    :param header: name of the sequence, for the error message
    :param skip_invalid: remove invalid notations instead of raising an error
    :returns: the valid nucleotides
    :raises NotImplementedError: for amino acids
    :raises ValueError: if there are invalid notations and *skip_invalid* is false
    """
    if seqtype == AAPosition:
        raise NotImplementedError('Amino acid is not yet supported')

    if isinstance(seqtext, list):
        if not all(isinstance(one, NAPosition) for one in seqtext):
            raise ValueError("seqtext must be a list of NAPosition instances when seqtype is 'NAPosition'")
        seqtext = NAPositionList.from_list(seqtext)  # type: ignore[arg-type]

    invalids: bytes = seqtext.invalid_notations(VALID_NOTATIONS[seqtype])
    if invalids and not skip_invalid:
        raise ValueError(
            f'sequence {header} contains invalid notation(s) ({invalids.decode("latin-1")})while skip_invalid=False'
        )
    return seqtext.without(invalids) if invalids else seqtext
