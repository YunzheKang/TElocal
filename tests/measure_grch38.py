"""Measure a single build from sorted-from-attempt.gtf on Linux."""
import hashlib
import json
import pickle
import resource
import sys
import time
from pathlib import Path
from TElocal_Toolkit import TEindex


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def stats(obj):
    return dict(loci=len(obj._nameIDmap), lengths=len(obj._length),
                unique_identities=len(obj._elements), references=len(obj.indexlist),
                plain_list=type(obj._elements) is list)


def main():
    out = Path("candidate.locInd")
    module = Path(TEindex.__file__).resolve()
    print(module, sys.version, flush=True)
    if sys.argv[1] == 'build':
        assert module == Path("TElocal_Toolkit/TEindex.py").resolve()
        code = hashlib.sha256(module.read_bytes()).hexdigest()
        assert code == 'eedcf621fa3819326b698fd67386ed6399b8fc3203f45ff834704832c44bd62a'
        obj = TEindex.TEfeatures()
        start = time.perf_counter()
        obj.build("sorted-from-attempt.gtf")
        built = time.perf_counter()
        rss = peak()
        print('build', built-start, rss, flush=True)
        saving = time.perf_counter()
        with out.open('xb') as f:
            pickle.dump(obj, f, protocol=2)
        saved = time.perf_counter()
        result = dict(build_s=built-start, save_s=saved-saving,
                      build_peak_KiB=rss, through_save_peak_KiB=peak(), module_sha256=code)
    else:
        assert module != Path("TElocal_Toolkit/TEindex.py").resolve()
        start = time.perf_counter()
        with out.open('rb') as f:
            obj = pickle.load(f)
        result = dict(load_s=time.perf_counter()-start, load_peak_KiB=peak())
        for name in ('L1HS', 'L1PA2', 'L1PA3'):
            assert any(row.split(':')[1] == name for row in obj._nameIDmap)
    result.update(stats(obj), python=sys.version.split()[0], size=out.stat().st_size)
    print(json.dumps(result), flush=True)
    assert stats(obj) == dict(loci=4832405, lengths=4832405, unique_identities=4832405,
                              references=708, plain_list=True)
    Path(sys.argv[1]+'.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    assert __debug__
    main()
