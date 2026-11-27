"""Regression tests. Run from project root: python -m unittest discover -s tests -v"""
import unittest
from pathlib import Path
from modules.sequence_utils import clean_sequence, validate_sequence, parse_fasta, parse_input
from modules.dna_rna_analysis import (nucleotide_statistics, reverse_complement, transcribe,
    translate, six_frame_translation, sliding_gc, motif_search, find_orfs)
from modules.protein_analysis import analyze_protein


class SequenceTests(unittest.TestCase):
    def test_clean(self):
        self.assertEqual(clean_sequence(' ac\n gt '), 'ACGT')

    def test_detection(self):
        for seq, kind in [('ACGT', 'DNA'), ('ACGU', 'RNA'), ('MELK', 'Protein')]:
            with self.subTest(kind=kind):
                self.assertEqual(validate_sequence(seq), (seq, kind))

    def test_invalid(self):
        for seq in ('', 'ACGT1', 'ACGU'):
            with self.assertRaises(ValueError):
                validate_sequence(seq, 'DNA')

    def test_fasta(self):
        records = parse_fasta(b'>a\nACGT\n>b\nACGU\n')
        self.assertEqual([r.id for r in records], ['a', 'b'])
        self.assertEqual(str(records[1].seq), 'ACGU')

    def test_sample_file(self):
        path = Path(__file__).resolve().parents[1] / 'data' / 'sample.fasta'
        records = parse_fasta(path.read_bytes())
        self.assertEqual(len(records), 4)
        for record in records:
            validate_sequence(str(record.seq))

    def test_manual(self):
        self.assertEqual(str(parse_input('ac gt')[0].seq), 'ACGT')


class NucleotideTests(unittest.TestCase):
    def test_statistics(self):
        stats = nucleotide_statistics('ACGTN')
        self.assertEqual(stats['length'], 5)
        self.assertEqual(stats['ambiguous_count'], 1)
        self.assertAlmostEqual(stats['gc_percent'], 40)

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement('ATGC'), 'GCAT')
        self.assertEqual(reverse_complement('AUGC'), 'GCAU')

    def test_transcription(self):
        self.assertEqual(transcribe('ATGC'), 'AUGC')

    def test_translation(self):
        self.assertEqual(translate('ATGAAATAAC'), 'MK*')
        self.assertEqual(translate('AUGAAA'), 'MK')

    def test_six_frames(self):
        frames = six_frame_translation('ATGAAATAA')
        self.assertEqual(set(frames), {'+1', '+2', '+3', '-1', '-2', '-3'})
        self.assertEqual(frames['+1'], 'MK*')

    def test_sliding_gc(self):
        self.assertEqual(sliding_gc('GGAA', 2, 2), [
            {'start': 1, 'end': 2, 'gc_percent': 100},
            {'start': 3, 'end': 4, 'gc_percent': 0}])

    def test_overlapping_motifs(self):
        self.assertEqual(motif_search('AAAA', 'AA'), [
            {'start': 1, 'end': 2}, {'start': 2, 'end': 3}, {'start': 3, 'end': 4}])

    def test_orfs_both_strands(self):
        for seq, strand in [('ATGAAATAA', '+'), ('TTATTTCAT', '-')]:
            self.assertTrue(any(r['strand'] == strand and r['protein'] == 'MK'
                and r['start'] == 1 and r['end'] == 9 for r in find_orfs(seq, min_aa=2)))

    def test_incomplete_orf(self):
        self.assertEqual(find_orfs('ATGAAA', min_aa=1), [])


class ProteinTests(unittest.TestCase):
    def test_properties(self):
        result = analyze_protein('ACDEFGHIKLMNPQRSTVWY*')
        self.assertEqual(result['length'], 20)
        self.assertAlmostEqual(sum(result['amino_acid_percentages'].values()), 100)
        self.assertGreater(result['molecular_weight'], 0)
        self.assertAlmostEqual(result['aromaticity'], 0.15)

    def test_invalid_residue(self):
        with self.assertRaises(ValueError):
            analyze_protein('MAX')


if __name__ == '__main__':
    unittest.main()
