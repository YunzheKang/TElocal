"""Run from the candidate checkout with the original checkout as argument.

Use fresh processes and the same relative GTF path to compare protocol 2
pickles. On macOS and Linux, ru_maxrss includes interpreter startup.
"""
import argparse
import hashlib
import pickle
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        1024**2 if sys.platform == 'darwin' else 1024)


def measure(root):
    sys.path.insert(0, root)
    from TElocal_Toolkit import TEindex
    if Path(TEindex.__file__).resolve() != Path(root, 'TElocal_Toolkit/TEindex.py'):
        raise RuntimeError('Unexpected module location')
    obj = TEindex.TEfeatures()
    start = time.perf_counter()
    obj.build('input.gtf')
    built, build_peak = time.perf_counter(), rss()
    with open('out.locInd', 'wb') as f:
        pickle.dump(obj, f, protocol=2)
    saved, save_peak = time.perf_counter(), rss()
    digest = hashlib.sha256()
    with open('out.locInd', 'rb') as f:
        for chunk in iter(lambda: f.read(1024**2), b''):
            digest.update(chunk)
    print(obj.numInstances(), len(obj.getElements()), round(built-start, 4),
          round(saved-built, 4), round(build_peak, 2), round(save_peak, 2),
          Path('out.locInd').stat().st_size,
          digest.hexdigest(), sep='\t')


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('original', type=Path)
    parser.add_argument('--rows', type=int, nargs='+', default=[10000, 50000])
    parser.add_argument('--keys', type=int, help='Repeat names after this many distinct IDs')
    parser.add_argument('--candidate-only', action='store_true')
    parser.add_argument('--repeats', type=int, default=1)
    args = parser.parse_args()
    script = Path(__file__).resolve()
    versions = [('candidate', script.parents[1])]
    if not args.candidate_only:
        versions.insert(0, ('upstream', args.original.resolve()))
    print('version\trun\trows\tkeys\tbuild_s\tsave_s\tbuild_peak_MiB\ttotal_peak_MiB\tbytes\tsha256', flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        for n in args.rows:
            keys = args.keys or n
            with open(Path(tmp, 'input.gtf'), 'w') as f:
                for i in range(n):
                    pos = (i % 200000)*600+1
                    f.write(f'chr{i//200000+1}\tsim\texon\t{pos}\t{pos+299}\t.\t+\t.\t'
                            f'gene_id "L1HS"; transcript_id "id{i%keys}"; family_id "L1"; class_id "LINE";\n')
            baseline = None
            for trial in range(args.repeats):
                for version, root in versions[::(-1 if trial % 2 else 1)]:
                    result = subprocess.check_output(
                        [sys.executable, '-B', str(script), '--child', str(root)],
                        cwd=tmp, text=True).strip()
                    print(version, trial+1, result, sep='\t', flush=True)
                    fields = result.split('\t')
                    if list(map(int, fields[:2])) != [n, min(n, keys)]:
                        raise RuntimeError('Unexpected instance or identity count')
                    if baseline and baseline != fields[-1]:
                        raise RuntimeError('Different index bytes')
                    baseline = fields[-1]


if __name__ == '__main__':
    if sys.argv[1:2] == ['--child']:
        measure(sys.argv[2])
    else:
        run()
