"""Compare two TEfeatures builders in separate processes, using a generated GTF."""
import hashlib
import json
import os
import pickle
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def row(i, pos, gene="L1HS", strand="+", chrom="chr1", length=65):
    return (f'{chrom}\tfixture\texon\t{pos}\t{pos+length-1}\t.\t{strand}\t.\t'
            f'gene_id "{gene}"; transcript_id "ID{i}"; family_id "L1"; class_id "LINE";\n')


def child(root, dest):
    sys.path.insert(0, root)
    from TElocal_Toolkit import TEindex
    assert Path(TEindex.__file__).resolve() == Path(root, "TElocal_Toolkit/TEindex.py").resolve()
    start = time.perf_counter()
    t = TEindex.TEfeatures()
    t.build("case.gtf")
    elapsed = time.perf_counter() - start
    assert type(t.getElements()) is list
    assert t.getElements() == list(dict.fromkeys(n.rsplit(":", 1)[0] for n in t.getNames()))
    raw = pickle.dumps(t, protocol=2)
    r = pickle.loads(raw)
    queries = [("chr1", x, x+30, st) for x in [1, 480, 500, 501, 1000, 3000, 6000]
               for st in ["+", "-", "."]] + [("chr2", 10, 1000, "."), ("missing", 1, 10, "+")]
    hits = [r.TE_annotation([q]) for q in queries]
    totals = r.groupByEle([i/3 for i in range(r.numInstances())])
    Path(dest+".pkl").write_bytes(raw)
    Path(dest+".json").write_text(json.dumps([hits, totals]))
    Path(dest+".sec").write_text(str(elapsed))


def run(root_a, root_b, repeats=3):
    rng = random.Random(17)
    cases = {
        "empty": [],
        "unique": [row(i, i*101+1) for i in range(800)],
        "repeated": [row(3, 100)]*100,
        "order": [row(i, k*67+1) for k, i in enumerate([4, 2, 4, 6, 1, 2])],
        "boundary": [row(1, 500, length=1001), row(1, 501, strand="-"), row(1, 510, "L1PA2"),
                     row(1, 20, chrom="chr2")],
        "mixed": [row(rng.randrange(100), i*11+1, rng.choice(["L1HS", "L1PA2", "L1PA3"]),
                      rng.choice(["+", "-"]), length=rng.randrange(10, 1500)) for i in range(2100)],
    }
    for n in (5000, 10000, 20000):
        cases["scale"+str(n)] = [row(i, i*101+1) for i in range(n)]
    print("case", "rows", "source_s", "candidate_s", "protocol2_sha256", "equivalence", sep="\t")
    with tempfile.TemporaryDirectory() as temp:
        d = Path(temp)
        for case, rows in cases.items():
            (d/"case.gtf").write_text("# fixture\n" + "".join(rows))
            times = {"a": [], "b": []}
            baseline = None
            for i in range(repeats):
                jobs = [("a", root_a, "7"), ("b", root_b, "31")]
                if i % 2:
                    jobs.reverse()
                for key, root, seed in jobs:
                    env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONDONTWRITEBYTECODE="1")
                    subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--child",
                                    str(Path(root).resolve()), key], cwd=d, env=env, check=True)
                    times[key].append(float((d/(key+".sec")).read_text()))
                    data = ((d/(key+".pkl")).read_bytes(), (d/(key+".json")).read_bytes())
                    if baseline is None:
                        baseline = data
                    assert data == baseline, (case, i, key)
            print(case, len(rows), *(round(statistics.median(times[k]), 6) for k in ("a", "b")),
                  hashlib.sha256(baseline[0]).hexdigest(), "PASS", sep="\t", flush=True)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O to enable checks")
    if len(sys.argv) == 4 and sys.argv[1] == "--child":
        child(*sys.argv[2:])
    elif len(sys.argv) == 3:
        run(*sys.argv[1:])
    else:
        sys.exit("Usage: python3 compare_builds.py ORIGINAL_ROOT PATCHED_ROOT")
