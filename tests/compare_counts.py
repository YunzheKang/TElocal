"""Compare the two CLI count tables using query-grouped single-end reads."""
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam


def compare(original):
    candidate = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d/'genes.gtf').write_text('chr1\tfixture\texon\t3001\t3400\t.\t+\t.\tgene_id "G"; transcript_id "g";\n')
        (d/'input.gtf').write_text(''.join(
            f'chr1\tfixture\texon\t{pos}\t{pos+399}\t.\t+\t.\tgene_id "L1HS"; '
            f'transcript_id "{name}"; family_id "L1"; class_id "LINE";\n'
            for name, pos in [('A', 101), ('B', 1101), ('A', 2101)]))
        header = {'HD': {'VN': '1.6', 'SO': 'queryname'}, 'SQ': [{'SN': 'chr1', 'LN': 5000}]}
        reads = [[130]]*6 + [[1130]]*3 + [[2130]]*2 + [[3130]]*4 + [[130, 1130]]*10 + [[4130]]
        with pysam.AlignmentFile(str(d/'reads.bam'), 'wb', header=header) as bam:
            for i, positions in enumerate(reads):
                for j, pos in enumerate(positions):
                    r = pysam.AlignedSegment()
                    r.query_name = f'q{i:04}'
                    r.query_sequence = 'A'*50
                    r.reference_id = 0
                    r.reference_start = pos
                    r.cigarstring = '50M'
                    r.flag = 256 if j else 0
                    r.mapping_quality = 60 if len(positions) == 1 else 0
                    r.set_tag('NH', len(positions))
                    bam.write(r)
        tables = {}
        for version, root in [('upstream', original.resolve()), ('candidate', candidate)]:
            subprocess.run([sys.executable, '-B', str(candidate/'tests/benchmark_index.py'),
                            '--child', str(root)], cwd=d, check=True)
            for mode in ['uniq', 'multi']:
                cmd = [sys.executable, '-B', str(root/'TElocal'), '--TE', 'out.locInd',
                       '--GTF', 'genes.gtf', '-b', 'reads.bam', '--project', version,
                       '--mode', mode, '-L', '50']
                subprocess.run(cmd, cwd=d, check=True)
                data = (d/(version+'.cntTable')).read_bytes()
                print(version, mode, data.decode(), flush=True)
                if data != tables.setdefault(mode, data):
                    raise RuntimeError('Count tables differ')
        if tables['uniq'] == tables['multi']:
            raise RuntimeError('Fixture failed to exercise multi-read counting')


if __name__ == '__main__':
    compare(Path(sys.argv[1]))
