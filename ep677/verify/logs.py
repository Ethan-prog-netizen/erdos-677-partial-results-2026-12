"""Check the recorded runs against the mathematical parameter sets.

This audits transcripts and the included small witnesses, not the omitted
multi-gigabyte matrices. To regenerate those use run_audit.sh --forms.
"""
import argparse
import gzip
import hashlib
import math
import re
from collections import Counter
from decimal import Decimal
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required")

ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "logs"
GRID = ROOT / "lean" / "Grid.lean"


def entries(*names):
    for name in names:
        for line in (LOG / (name + ".log")).read_text().splitlines():
            if line.strip() and not line.startswith(("wall ", "runtime=")):
                yield line.split()


def ratios(k):
    d = math.lcm(*range(1, k + 1)) // k
    return {(a, b) for b in range(2, d + 1) if d % b == 0
            for a in range(1, b) if d % a == 0 and math.gcd(a, b) == 1}


def strips():
    results = []
    for name in ["strip", "rows"]:
        rows = {}
        for r in entries(name):
            if r[0] == "k":
                continue
            k, *v = map(int, r)
            assert k not in rows and v[-1] == 0
            rows[k] = v
        assert set(rows) == set(range(5, 47))
        results.append(rows)
    a, b = results
    assert all([v[0], v[3], v[4]] == b[k][:3] for k, v in a.items())
    assert list(map(sum, zip(*a.values()))) == [
        48957666, 257460, 39245451291, 1566094946, 170957462, 2708, 0]
    assert list(map(sum, zip(*b.values()))) == [
        48957666, 1566094946, 170957462, 192, 0, 0]
    print("42 lengths; strip and determinant-row totals PASS")


def windows():
    expected = {
        5: (7, 649685536, 145, 1933429569, 669),
        6: (4, 379563456, 108, 1125073752, 451),
        7: (22, 340872831, 168, 1284574564, 1807),
        8: (13, 1215879040, 341, 3621607404, 1445),
        9: (31, 3096615200, 884, 9111305163, 4164),
        10: (37, 4176361280, 1472, 11880532401, 6608),
    }
    for alt, suffix in enumerate(["", "_alt"]):
        obs = {k: {} for k in expected}
        for name in ["medium", "outer"]:
            for row in entries(name + suffix):
                assert row.pop() == "PASS"
                k = 7 if name == "medium" else int(row.pop(0))
                a, b, *values = map(int, row)
                assert len(values) == 4 - alt and (a, b) not in obs[k]
                trials, hits, peak = values[-3:]
                assert 0 <= hits < trials and 0 < peak < 2**(35 if alt else 40)
                obs[k][a, b] = (trials, hits)
        for k, s in obs.items():
            assert s.keys() == ratios(k)
            assert len(s) == expected[k][0]
            assert tuple(map(sum, zip(*s.values()))) == expected[k][1+2*alt:3+2*alt]
    print("All 114 ratios, both window searches and exact-test totals PASS")


def gaps():
    for c, top, a, b, target, digest in [
        (1, 463, "gapcover", "gapanchors",
         [45954068161, 1955147420, 45954068197, 464, 50647, 697015],
         "873c7d75a2db3d49253c0fa4633a62dead62dbc1ecd79643747dac55cfe7fb34"),
        (5, 513, "cover-large", "anchors-large",
         [346289612805, 13565187457, 346289612827, 514, 412839, 6471538],
         "4afcce117e30d2ee2de20d3fce2c8f1675f674e89bcad4f4ed35b4bfb77937c0"),
    ]:
        for name, count in [(a, 3), (b, 2)]:
            header, values = list(entries(name))
            assert len(header) == len(values) == 7 + count
            assert list(map(int, values[:6])) == target
            assert int(values[6]) > 0 and values[-count:] == ["0"] * count
        assert target[0] == c * top**4
        m = hashlib.sha256()
        previous = count = starts = 0
        with gzip.open(LOG / f"gaps-{c}-{top}.txt.gz") as f:
            for line in f:
                m.update(line)
                p, q, k = map(int, line.split())
                assert previous <= p <= target[0] and q <= target[2]
                assert 47 <= k <= top and k < q - p <= target[3]
                assert p <= c * k**4 and (k == 47 or p > c * (k-1)**4)
                previous = q
                count += 1
                starts += q - p - k
        assert [count, starts] == target[-2:] and m.hexdigest() == digest
        print(f"gap lists c={c}, top={top}: {count} gaps, {starts} starts PASS")


def chains():
    hashes = {}
    for line in (LOG / "large-matrices.sha256").read_text().splitlines():
        digest, name = line.split()
        assert re.fullmatch("[a-f0-9]{64}", digest) and name not in hashes
        hashes[name] = digest
    assert len(hashes) == 58
    for k, E, length, names in [
        (5, 16800000, 81, ["five"]),
        (7, 151000000, 109, ["run-1", "run-2", "check1", "check2",
                            "check3", "check4", "chain1", "path1", "dual-0", "dual-1"]),
    ]:
        gen, verified, block, paths = {}, {}, {}, {}
        for row in entries(*names):
            assert row.pop() == "PASS"
            if row[0].startswith("newton:"):
                assert row[1].startswith("hgcd:") and row[2].startswith("integercheck:")
                a, b, e, *sizes = map(int, row[3:])
                assert e == E and len(sizes) == 4 and (a, b) not in gen
                gen[a, b] = sizes
                continue
            a, b = map(int, row[:2])
            if row[2] == "blocks":
                assert (a, b) not in block and int(row[3]) == length
                block[a, b] = length
            elif int(row[2]) == E:
                sizes = list(map(int, row[3:7]))
                assert len(row) == 9 and 0 <= int(row[7]) < 65536
                assert all(0 <= n <= E+256 for n in sizes) and sizes[0] > E-256
                assert (a, b) not in verified
                verified[a, b] = sizes
                assert hashes.pop(f"{k}/pair-{a}-{b}.bin") == row[8]
            else:
                assert len(row) == 6 and int(row[2]) == length
                assert int(row[3]) <= int(row[4]) and (a, b) not in paths
                paths[a, b] = row
                assert hashes.pop(f"{k}/path-{a}-{b}.bin") == row[5]
        assert gen == verified
        assert gen.keys() == block.keys() == paths.keys() == ratios(k)
        if k == 7:
            replay = list(entries("path-replay"))
            assert len(replay) == 22 and all(x[-1] == "PASS" for x in replay)
            assert sorted(x[:-1] for x in replay) == sorted(paths.values())
        print(f"k={k}: {len(gen)} pairs and chains, generator/checker logs and hashes PASS")
    assert not hashes


def lean(transcript, replay=None):
    src = GRID.read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms EP677\.(\w+)$", src, re.M)
    assert len(set(names)) == len(names) == 28 and names[-1] == "necessary"
    assert not re.search(r"\b(sorry|admit|axiom|unsafe)\b", re.sub(r"--.*", "", src))
    permitted = {"propext", "Classical.choice", "Quot.sound"}
    checked = set()
    proof = transcript.read_text()
    assert "sorryAx" not in proof and "error:" not in proof
    for name, ls in re.findall(r"'EP677\.(\w+)' depends on axioms: \[([^\]]*)\]", proof):
        assert set(ls.split(", ")) <= permitted and name in names
        checked.add(name)
    assert checked == set(names)
    if replay is not None:
        s = replay.read_text()
        assert "replaying Grid" in s
        assert set(names) <= set(re.findall(r"adding thmDecl EP677\.(\w+)$", s, re.M))
    print("Lean: all 28 axiom lists within permitted set" +
          ("; Lean4Lean replay names" if replay else "") + " PASS")


def genus():
    specs = {"two": (5, 10000, 2856), "three_halves": (6, 15424, 3855),
             "four": (6, 15104, 3775), "six": (7, 21664, 4814),
             "twelve": (7, 22464, 4991)}
    folder = LOG / "j5"
    for name, (n, bits, exponent) in specs.items():
        s = (folder / f"{name}-ind.log").read_text()
        assert f"independent lattice {n+2} minimum GS exponent {exponent}\n" in s
        assert f"{name} precision {bits} PASS\n" in s
        assert (folder / f"{name}.gp").read_bytes() == (folder / f"{name}-real.gp").read_bytes()
        for postfix in ("-lll.log", "-alt-gp.log"):
            assert f"Certified lattice length at least 2^{exponent} and" in (
                folder / (name + postfix)).read_text()
        for log, b in [("full", bits), ("prefix", 256)]:
            record = (folder / (log + ".log")).read_text().splitlines()
            for j in range(2):
                line = f"{name} column {j} orientation 1 checked {n} entries at {b} bits PASS"
                assert record.count(line) == 1
    assert sum(2*v[0] for v in specs.values()) == 62
    print("Five lattice pairs identical, 62 entries and both sets of GP outputs PASS")
    deg = Counter()
    with (LOG / "nonic.witness").open() as f:
        for line in f:
            p, e, _ = line.split(" ", 2)
            if p == "PASS":
                assert int(e) == sum(deg.values()) == 15425 and f.read() == ""
                break
            deg[int(e)] += 1
        else:
            raise AssertionError("missing nonic terminator")
    assert deg == {1: 15349, 2: 64, 3: 8, 4: 4}
    print("Witness degree counts PASS (run nonic.py for the mathematical checks)")


def timing():
    totals = Counter()
    for f in sorted(LOG.rglob("*.log")):
        text = f.read_text()
        assert "Traceback " not in text and "AssertionError" not in text
        assert not re.search(r"^\s*\*\*\* (?!\s*Warning: new stack size)", text, re.M)
        stage = ""
        for line in text.splitlines():
            if line.startswith("newton:"):
                stage = "generator"
            elif line.endswith(" PASS") and line[0].isdigit():
                stage = "chain" if "blocks" in line else ("forms" if len(line.split()) == 10 else "path")
            elif line.startswith("wall "):
                if f.stem == "five" or f.stem.startswith(("check", "run-", "dual-", "chain1", "path")):
                    if f.stem == "checkbuild":
                        continue
                    assert stage
                    group = "k=5" if f.stem == "five" else "k=7"
                    if f.stem == "path-replay":
                        stage = "replay"
                    totals[group, stage] += Decimal(line.split()[1])
                    stage = ""
    for (k, stage), seconds in sorted(totals.items()):
        print(k, stage, "wall-seconds summed across processes", seconds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean-only", type=Path)
    parser.add_argument("--replay", type=Path)
    opts = parser.parse_args()
    if opts.lean_only:
        lean(opts.lean_only, opts.replay)
    else:
        strips()
        gaps()
        windows()
        chains()
        lean(LOG / "lean.log", LOG / "lean4lean.log")
        genus()
        timing()
        print("Recorded-run consistency PASS; no claim of full regeneration")
