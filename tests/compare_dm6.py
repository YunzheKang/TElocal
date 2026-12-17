"""Pass UCSC dm6/database/rmsk.txt.gz and an original checkout as arguments.

Source https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/rmsk.txt.gz
Retain DNA, LINE, LTR and rolling-circle rows. Each fragment gets one ID.
This fixture tests indexing and is not a curated insertion annotation.
"""
import gzip
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile


def main(source, original):
    script = Path(__file__).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        n = 0
        with gzip.open(source, 'rt') as rows, open(Path(tmp, 'input.gtf'), 'w') as out:
            for line in rows:
                chrom, start, end, _, strand, name, kind, family = line.split('\t')[5:13]
                if kind in ('DNA', 'LINE', 'LTR', 'RC'):
                    n += 1
                    out.write(f'{chrom}\trmsk\texon\t{int(start)+1}\t{end}\t.\t{strand}\t.\t'
                              f'gene_id "{name}"; transcript_id "row{n}"; '
                              f'family_id "{family}"; class_id "{kind}";\n')
        print('source_sha256', hashlib.sha256(source.read_bytes()).hexdigest(), flush=True)
        baseline = None
        for label, root in [('upstream', original.resolve()), ('candidate', script.parents[1])]:
            result = subprocess.check_output([sys.executable, '-B', str(script.with_name('benchmark_index.py')),
                                              '--child', str(root)], cwd=tmp, text=True).strip()
            print(label, result, sep='\t', flush=True)
            fields = result.split('\t')
            if not n or list(map(int, fields[:2])) != [n, n] or (baseline and fields[-1] != baseline):
                raise RuntimeError('Index comparison failed')
            baseline = fields[-1]


if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
