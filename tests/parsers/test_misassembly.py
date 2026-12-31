import json
import lzma
from collections import defaultdict
from pathlib import Path

import pytest

from postalign.models import MessageLevel
from postalign.parsers import minimap2, misassembly
from postalign.parsers.errors import InputError
from postalign.parsers.misassembly import Hit, Part

from ..regression import common, misassembled


def hit(seq: tuple[int, int], ref: tuple[int, int], reverse: bool = False) -> Hit:
    return Hit(*seq, *ref, reverse, seq[1] - seq[0])


def test_examples(monkeypatch: pytest.MonkeyPatch) -> None:
    """The report of a repaired sequence is that of the original one"""
    stored = iter(json.loads(lzma.decompress(misassembled.STORED.read_bytes())))

    def run(command: list[str], refpath: Path, seqpath: Path) -> str:
        return next(stored)

    monkeypatch.setattr(minimap2, 'run', run)
    examples = misassembled.make_examples()
    repaired, originals = (
        common.run_misassembled(misassembled.make_fasta(texts), misassembled.REFERENCE, misassembled.OPTIONS)
        for texts in ([example for _, _, example, _ in examples], [original for _, original, _, _ in examples])
    )
    extra: dict[str, int] = defaultdict(int)
    for (kind, _, _, expected), result, original in zip(examples, repaired, originals, strict=True):
        messages = [message for message in result['Messages'] if 'parts' in message]
        assert not any('parts' in message for message in original['Messages'])
        if kind == 'intact':
            assert result == original
            continue
        (message,) = messages
        assert message['level'] == ('INFO' if kind == 'whole reversed' else 'WARNING')
        assert len(message['parts']) == len(expected), kind
        for part, (start, end, reverse) in zip(message['parts'], expected, strict=True):
            # a few bases at a border can fit on both sides
            assert part['reverse'] is reverse
            assert abs(part['start'] - start) <= 12
            assert abs(part['end'] - end) <= 12
        for gene, original_gene in zip(result['GeneReports'], original['GeneReports'], strict=True):
            assert gene['Error'] == original_gene['Error']
            if not gene['Error']:
                report, original_report = gene['Report'], original_gene['Report']
                assert abs(report['FirstAA'] - original_report['FirstAA']) <= 4
                assert abs(report['LastAA'] - original_report['LastAA']) <= 4
                known = {(mut['Position'], mut['CodonText']) for mut in original_report['Mutations']}
                extra[kind] += sum((mut['Position'], mut['CodonText']) not in known for mut in report['Mutations'])
    assert extra['whole reversed'] == 0
    assert max(extra.values()) <= 5 * 4


def test_complement() -> None:
    text = 'ACGTURYMKBDHVWSN'
    assert misassembly.join_parts(text, [Part(0, 16, 0, 16, True)]) == 'NSWBDHVMKRYAACGT'


@pytest.mark.parametrize(
    ('hits', 'parts'),
    [
        ([], []),
        ([hit((0, 500), (0, 500))], []),
        # a deletion, and a region that is there twice
        ([hit((0, 200), (0, 200)), hit((200, 500), (400, 700))], []),
        ([hit((0, 250), (100, 350)), hit((250, 500), (90, 340))], []),
        # too short, or the same bases as a better one
        ([hit((0, 400), (0, 400)), hit((420, 470), (420, 470), True)], []),
        ([hit((0, 500), (0, 500)), hit((100, 300), (800, 1000), True)], []),
        ([hit((0, 200), (300, 500), True), hit((200, 500), (0, 300), True)], [Part(0, 500, 0, 500, True)]),
        (
            [hit((10, 200), (0, 190)), hit((210, 480), (200, 470), True)],
            [Part(0, 205, 0, 190, False), Part(205, 500, 200, 470, True)],
        ),
        (
            [hit((0, 200), (300, 500)), hit((200, 500), (0, 300))],
            [Part(200, 500, 0, 300, False), Part(0, 200, 300, 500, False)],
        ),
    ],
)
def test_find_parts(hits: list[Hit], parts: list[Part]) -> None:
    assert misassembly.find_parts(hits, 'A' * 500) == parts


def test_n_stays_between_the_parts() -> None:
    text = 'A' * 200 + 'N' * 100 + 'C' * 200
    end_reversed = [hit((0, 200), (0, 200)), hit((300, 500), (200, 400), True)]
    begin_reversed = [hit((0, 200), (0, 200), True), hit((300, 500), (200, 400))]
    parts = misassembly.find_parts(end_reversed, text)
    assert misassembly.join_parts(text, parts) == 'A' * 200 + 'N' * 100 + 'G' * 200
    parts = misassembly.find_parts(begin_reversed, text)
    assert misassembly.join_parts(text, parts) == 'T' * 200 + 'N' * 100 + 'C' * 200


def test_repeats() -> None:
    """Both ends of the reference are the same: the order of an alignment to them means nothing"""
    unique = 'ACGTTGCAACCGGATTCAGT' * 1 + 'TTGACCGATACGGATCCATA'
    ends = 'GATTACAGGCATCCGTTAACCGTAGG'
    repeats = misassembly.find_repeats(ends + unique + ends)
    assert repeats[-1] == 2 * len(ends)
    at_end, middle = hit((0, 26), (66, 92)), hit((26, 66), (26, 66))
    assert misassembly.remove_repeats([at_end, middle], repeats) == [middle]
    assert misassembly.remove_repeats([at_end], repeats) == [at_end]
    assert misassembly.find_repeats('ACG') == [0, 0, 0, 0]


def test_messages() -> None:
    whole = misassembly.create_message(3, [Part(0, 500, 0, 500, True)])
    assert (whole.seqid, whole.level) == (3, MessageLevel.INFO)
    order = misassembly.create_message(1, [Part(200, 500, 0, 300, True), Part(0, 200, 300, 500, False)])
    assert order.level == MessageLevel.WARNING
    assert 'bases 201-500 are reverse complements, and the order must be 201-500, 1-200.' in order.message
    assert order.to_dict()['parts'] == [
        {'start': 201, 'end': 500, 'reverse': True},
        {'start': 1, 'end': 200, 'reverse': False},
    ]


def test_not_paf() -> None:
    with pytest.raises(InputError, match='Line 1'):
        misassembly.load_hits(['no paf'])


def test_unmapped_is_ignored() -> None:
    assert misassembly.load_hits(['1\t10\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0']) == {}
