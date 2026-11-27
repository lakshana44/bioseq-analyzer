"""Protein composition and physicochemical analysis for BioSeq Analyzer."""
from collections import Counter
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from .sequence_utils import validate_sequence

STANDARD_AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def analyze_protein(sequence: str) -> dict:
    """Calculate composition and properties for a standard protein sequence.

    A single terminal stop marker is removed. Ambiguous or nonstandard residues
    are rejected because their physicochemical properties are not defined here.
    Secondary structure fractions are composition-based estimates, not predictions.
    """
    sequence, _ = validate_sequence(sequence, 'Protein')
    sequence = sequence.removesuffix('*')
    if not sequence:
        raise ValueError('Protein must contain at least one amino acid.')
    invalid = set(sequence) - set(STANDARD_AMINO_ACIDS)
    if invalid:
        raise ValueError('Protein properties require standard amino acids; unsupported residues: ' + ', '.join(sorted(invalid)))
    analysis = ProteinAnalysis(sequence)
    counts = Counter(sequence)
    helix, turn, sheet = analysis.secondary_structure_fraction()
    instability = analysis.instability_index()
    return {
        'length': len(sequence),
        'amino_acid_counts': {aa: counts[aa] for aa in STANDARD_AMINO_ACIDS},
        'amino_acid_percentages': {aa: 100 * counts[aa] / len(sequence) for aa in STANDARD_AMINO_ACIDS},
        'molecular_weight': analysis.molecular_weight(),
        'isoelectric_point': analysis.isoelectric_point(),
        'gravy': analysis.gravy(),
        'instability_index': instability,
        'stability': 'Stable' if instability < 40 else 'Unstable',
        'aromaticity': analysis.aromaticity(),
        'secondary_structure_fractions': {'helix': helix, 'turn': turn, 'sheet': sheet},
    }
