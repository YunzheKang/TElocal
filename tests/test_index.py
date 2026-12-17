"""Run from a TElocal checkout: python -m unittest discover -s tests -p test_index.py"""
import pickle
import tempfile
import unittest
from pathlib import Path

from TElocal_Toolkit.TEindex import TEfeatures


def exon(name, start, end, strand="+", chrom="chr1", family="L1HS"):
    return (f'{chrom}\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\t'
            f'gene_id "{family}"; transcript_id "{name}"; family_id "L1"; class_id "LINE";\n')


class MembershipContract(unittest.TestCase):
    def build(self, rows):
        with tempfile.TemporaryDirectory() as d:
            gtf = Path(d) / "sample.gtf"
            gtf.write_text("# fixture\n" + "".join(rows))
            t = TEfeatures()
            t.build(str(gtf))
            return t

    def test_nonconsecutive_repeats_and_new_instances(self):
        t = self.build([exon("B", 5, 50), exon("A", 101, 111), exon("B", 500, 510, "-"),
                        exon("B", 701, 702, family="L1PA2"), exon("B", 10, 29, chrom="chr2")])
        self.assertIs(type(t.getElements()), list)
        self.assertEqual(t.getElements(), ["B:L1HS:L1:LINE", "A:L1HS:L1:LINE", "B:L1PA2:L1:LINE"])
        self.assertEqual(t.numInstances(), 5)
        self.assertEqual([t.getLength(i) for i in range(5)], [46, 11, 11, 2, 20])
        self.assertEqual([t.getStrand(i) for i in range(5)], list("++-++"))
        self.assertEqual(t.TE_annotation([("chr1", 504, 509, "-")]), [2])
        self.assertEqual(t.TE_annotation([("chr1", 504, 509, "+")]), [])
        self.assertEqual(t.TE_annotation([("chr2", 10, 20, ".")]), [4])
        self.assertEqual(t.TE_annotation([("absent", 1, 10, ".")]), [])
        self.assertEqual(t.groupByEle([0.5, 2, 3, 4, 1.5]),
                         {"B:L1HS:L1:LINE": 5.0, "A:L1HS:L1:LINE": 2, "B:L1PA2:L1:LINE": 4})

    def test_repeated_row_and_pickle_contract(self):
        rows = [exon("D", 20, 36)] * 4
        t = self.build(rows)
        self.assertEqual(t.numInstances(), 4)
        self.assertEqual(t.getElements(), ["D:L1HS:L1:LINE"])
        self.assertEqual(t.getNames(), ["D:L1HS:L1:LINE:+"] * 4)
        self.assertEqual(t.TE_annotation([("chr1", 26, 27, ".")]), [0, 1, 2, 3])
        self.assertEqual(set(vars(t)), set(vars(TEfeatures())) | {"_TEfeatures__srcfile"})
        restored = pickle.loads(pickle.dumps(t, protocol=2))
        self.assertEqual(restored.getNames(), t.getNames())
        self.assertEqual(restored.getElements(), t.getElements())
        self.assertEqual(restored.groupByEle([1, 2, 3, 4]), {"D:L1HS:L1:LINE": 10})

    def test_preexisting_element(self):
        t = TEfeatures()
        t._elements.append("B:L1HS:L1:LINE")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "new.gtf"
            path.write_text(exon("A", 1, 2) + exon("B", 3, 4))
            t.build(str(path))
        self.assertEqual(t.getElements(), ["B:L1HS:L1:LINE", "A:L1HS:L1:LINE"])
        self.assertEqual(t.numInstances(), 2)

    def test_composite_identity(self):
        first = exon("X", 17, 17)
        t = self.build([first, first.replace('"L1"', '"other"'),
                        first.replace('"LINE"', '"other"'), exon("X", 17, 17, "-")])
        self.assertEqual(t.getElements(), ["X:L1HS:L1:LINE", "X:L1HS:other:LINE",
                                           "X:L1HS:L1:other"])
        self.assertEqual(t.groupByEle([1, 2, 3, 4]),
                         {"X:L1HS:L1:LINE": 5, "X:L1HS:other:LINE": 2,
                          "X:L1HS:L1:other": 3})

    def test_empty(self):
        t = self.build([])
        self.assertEqual(t.getElements(), [])
        self.assertEqual(t.numInstances(), 0)

    def test_distinct_identity_order(self):
        t = self.build([exon(str(i), 130*i+1, 130*i+60) for i in range(1000)] + [exon("0", 1, 60)])
        self.assertEqual(t.numInstances(), 1001)
        self.assertEqual(t.getElements(), [str(i)+":L1HS:L1:LINE" for i in range(1000)])


if __name__ == "__main__":
    unittest.main()
