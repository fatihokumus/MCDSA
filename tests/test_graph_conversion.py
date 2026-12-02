import io
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from normalize_classical import normalize


class ConversionTests(unittest.TestCase):
    def convert(self, data, n=3, m=3, binary=False):
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / 'graph.txt'
            result = normalize(io.BytesIO(data), binary, n, m, output)
            return result, output.read_text()

    def test_symmetric_duplicates_and_self_loops(self):
        data = b'%%MatrixMarket matrix coordinate pattern symmetric\n3 3 7\n1 2\n2 1\n1 3\n3 1\n2 3\n3 2\n1 1\n'
        result, text = self.convert(data)
        self.assertEqual(text, '1,2\n1,3\n2,3\n')
        self.assertEqual(result['duplicates_removed'], 3)
        self.assertEqual(result['self_loops_removed'], 1)

    def test_ascii_dimacs_preserves_identifiers(self):
        result, text = self.convert(b'c example\np edge 3 3\ne 3 1\ne 2 3\ne 1 2\n')
        self.assertEqual(text, '1,2\n1,3\n2,3\n')
        self.assertEqual(result['maximum_degree'], 2)

    def test_binary_lower_triangle(self):
        preamble = b'p edge 3 3\n'
        # DIMACS row i contains ceil((i+1)/8) bytes, MSB first.
        data = str(len(preamble)).encode() + b'\n' + preamble + bytes([0, 128, 192])
        self.assertEqual(self.convert(data, binary=True)[1], '1,2\n1,3\n2,3\n')

    def test_wrong_graph_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'wrong unique edge count'):
            self.convert(b'p edge 3 2\ne 1 2\ne 2 3\n')

    def test_bad_matrix_header_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'coordinate count'):
            self.convert(b'%%MatrixMarket matrix coordinate pattern symmetric\n3 3 4\n1 2\n1 3\n2 3\n')

    def test_out_of_range_id_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'out of range'):
            self.convert(b'p edge 3 3\ne 1 2\ne 1 4\ne 2 3\n')

    def test_disconnected_graph_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'disconnected'):
            self.convert(b'p edge 6 6\ne 1 2\ne 1 3\ne 2 3\ne 4 5\ne 4 6\ne 5 6\n', n=6, m=6)


if __name__ == '__main__':
    unittest.main()
