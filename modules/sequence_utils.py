"""Input parsing and validation for BioSeq Analyzer."""
from io import StringIO
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

DNA = frozenset('ACGTRYSWKMBDHVN')
RNA = frozenset('ACGURYSWKMBDHVN')
PROTEIN = frozenset('ACDEFGHIKLMNPQRSTVWYBXZJUO*')
ALPHABETS = {'DNA': DNA, 'RNA': RNA, 'Protein': PROTEIN}


def clean_sequence(sequence: str) -> str:
    """Remove whitespace and normalize letter case."""
    return ''.join(sequence.split()).upper()


def detect_sequence_type(sequence: str) -> str:
    """Infer type; ambiguous nucleotide-like sequences default to DNA."""
    sequence = clean_sequence(sequence)
    if not sequence:
        raise ValueError('Sequence is empty.')
    symbols = set(sequence)
    if symbols <= DNA:
        return 'DNA'
    if symbols <= RNA:
        return 'RNA'
    if symbols <= PROTEIN:
        return 'Protein'
    raise ValueError('Sequence contains unsupported characters: ' + ', '.join(sorted(symbols - (DNA | RNA | PROTEIN))))


def validate_sequence(sequence: str, sequence_type: str = 'Auto') -> tuple[str, str]:
    """Return cleaned sequence and resolved type, or raise ValueError."""
    sequence = clean_sequence(sequence)
    if not sequence:
        raise ValueError('Sequence is empty.')
    if sequence_type.lower() == 'auto':
        sequence_type = detect_sequence_type(sequence)
    else:
        sequence_type = {'dna': 'DNA', 'rna': 'RNA', 'protein': 'Protein'}.get(sequence_type.lower(), sequence_type)
    if sequence_type not in ALPHABETS:
        raise ValueError('Choose Auto, DNA, RNA or Protein.')
    invalid = set(sequence) - ALPHABETS[sequence_type]
    if invalid:
        raise ValueError(f'Invalid {sequence_type} characters: ' + ', '.join(sorted(invalid)))
    return sequence, sequence_type


def parse_fasta(content: str | bytes) -> list[SeqRecord]:
    """Parse FASTA text or uploaded bytes, preserving record identifiers."""
    if isinstance(content, bytes):
        content = content.decode('utf-8-sig')
    content = content.lstrip('\ufeff').strip()
    if not content.startswith('>'):
        raise ValueError('FASTA input must begin with a > header.')
    records = list(SeqIO.parse(StringIO(content), 'fasta'))
    if not records:
        raise ValueError('No FASTA records found.')
    for record in records:
        if not record.id or not clean_sequence(str(record.seq)):
            raise ValueError(f'Empty FASTA identifier or sequence: {record.id}')
        record.seq = Seq(clean_sequence(str(record.seq)))
    return records


def parse_input(content: str | bytes) -> list[SeqRecord]:
    """Accept either raw sequence text or FASTA records."""
    if isinstance(content, bytes):
        content = content.decode('utf-8-sig')
    content = content.lstrip('\ufeff').strip()
    if content.startswith('>'):
        return parse_fasta(content)
    sequence = clean_sequence(content)
    if not sequence:
        raise ValueError('Sequence is empty.')
    return [SeqRecord(Seq(sequence), id='sequence_1', description='Manual input')]
