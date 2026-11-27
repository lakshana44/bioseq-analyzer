"""Nucleotide analysis, translation, motif search and complete ORF detection."""
from collections import Counter
import re
from Bio.Seq import Seq
from Bio.Data import CodonTable
from .sequence_utils import validate_sequence


def _dna(sequence):
    return validate_sequence(sequence.replace('u', 't').replace('U', 'T'), 'DNA')[0]


def nucleotide_statistics(sequence, sequence_type='Auto'):
    seq, kind = validate_sequence(sequence, sequence_type)
    if kind not in ('DNA', 'RNA'):
        raise ValueError('A nucleotide sequence is required.')
    counts = Counter(seq)
    bases = 'ACGU' if kind == 'RNA' else 'ACGT'
    n = len(seq)
    return {'length': n, 'counts': {b: counts[b] for b in bases},
            'ambiguous_count': n - sum(counts[b] for b in bases),
            'gc_percent': 100 * (counts['G'] + counts['C']) / n,
            'at_percent': 100 * (counts['A'] + counts[bases[-1]]) / n}


def reverse_complement(sequence, sequence_type='Auto'):
    seq, kind = validate_sequence(sequence, sequence_type)
    if kind == 'RNA':
        return str(Seq(seq).reverse_complement_rna())
    if kind == 'DNA':
        return str(Seq(seq).reverse_complement())
    raise ValueError('A nucleotide sequence is required.')


def transcribe(sequence):
    return str(Seq(validate_sequence(sequence, 'DNA')[0]).transcribe())


def translate(sequence, frame=0, table=1):
    """Translate frame offset 0, 1 or 2; omit incomplete terminal codons."""
    if frame not in (0, 1, 2):
        raise ValueError('Frame must be 0, 1 or 2.')
    seq = _dna(sequence)[frame:]
    return str(Seq(seq[:len(seq)//3*3]).translate(table=table))


def six_frame_translation(sequence, table=1):
    seq = _dna(sequence)
    reverse = str(Seq(seq).reverse_complement())
    return {f'{sign}{offset+1}': translate(s, offset, table)
            for sign, s in [('+', seq), ('-', reverse)] for offset in range(3)}


def sliding_gc(sequence, window=50, step=1):
    """Return complete windows with 1-based inclusive coordinates."""
    seq = _dna(sequence)
    if window < 1 or step < 1:
        raise ValueError('Window and step must be positive.')
    prefix = [0]
    for base in seq:
        prefix.append(prefix[-1] + (base in 'GC'))
    return [{'start': i+1, 'end': i+window,
             'gc_percent': 100*(prefix[i+window]-prefix[i])/window}
            for i in range(0, len(seq)-window+1, step)]


def motif_search(sequence, motif):
    """Exact literal nucleotide motif search, including overlapping hits."""
    seq, motif = _dna(sequence), _dna(motif)
    return [{'start': m.start()+1, 'end': m.start()+len(motif)}
            for m in re.finditer(f'(?={re.escape(motif)})', seq)]


def find_orfs(sequence, min_aa=10, table=1):
    """Complete start-to-stop ORFs on both strands; coordinates include stop.

    Report all in-frame start codons before each stop. Ambiguous codons do
    not count as starts or stops. Coordinates refer to the original sequence.
    """
    seq = _dna(sequence)
    if min_aa < 1:
        raise ValueError('Minimum amino acid length must be positive.')
    code = CodonTable.unambiguous_dna_by_id[table]
    n = len(seq)
    results = []
    for strand, oriented in [('+', seq), ('-', str(Seq(seq).reverse_complement()))]:
        for offset in range(3):
            starts = []
            for i in range(offset, n-2, 3):
                codon = oriented[i:i+3]
                if codon in code.start_codons:
                    starts.append(i)
                if codon in code.stop_codons:
                    for start in starts:
                        if (i-start)//3 < min_aa:
                            continue
                        end = i+3
                        fragment = oriented[start:end]
                        protein = str(Seq(fragment[:-3]).translate(table=table))
                        protein = 'M' + protein[1:]
                        lo, hi = (start+1, end) if strand == '+' else (n-end+1, n-start)
                        results.append({'strand': strand, 'frame': f'{strand}{offset+1}',
                                        'start': lo, 'end': hi, 'length_nt': len(fragment),
                                        'length_aa': len(protein), 'sequence': fragment, 'protein': protein})
                    starts = []
    return sorted(results, key=lambda r: (-r['length_aa'], r['start'], r['strand']))
