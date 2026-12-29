"""Make data/idle-run-1.txt and data/idle-run-2.txt from the same archive as get_hardware_data.py.

They come from the two gate-set-tomography runs of Proctor and others (2020). I keep only the circuits
"quarter turn, n idle steps, quarter turn" whose average is a plus or minus sine of the phase picked up
while idle. There are eight for each n. Which of them carry a minus sign follows from the ideal rotations,
not from the data. The eight are sorted by time and their signs removed, which gives eight outcomes per
round for each n. Run: python scripts/get_idle_data.py path/to/archive.zip
"""
import hashlib
import re
import sys
import zipfile

import numpy as np
from common import ROOT
from get_hardware_data import MD5

INSIDE = "detecting-and-tracking-drift-in-quantum-information-processors/gst/experiment/data/{}/data/dataset.txt"
TURN = {"Gx": np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]), "Gy": np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])}
HEAD = """# Idle circuits of gate-set-tomography run {} on a trapped-ion qubit, {} rounds of about {:.0f} s over {:.1f} hours.
# One line per number of idle steps: steps, then eight outcomes per round in time order, 1 or 0, with known signs removed.
# Source: T. Proctor and others, "Detecting and tracking drift in quantum information processors", data set, 2020,
# https://doi.org/10.5281/zenodo.4033077, licence CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).
# Changed by Aditya Raj: circuits selected, signs removed and sorted by time as described in scripts/get_idle_data.py.
"""


def average(before, after, phase):
    """Average outcome for ideal gates and a given idle phase."""
    v = np.array([0.0, 0.0, 1.0])
    for g in re.findall("G[xy]", before):
        v = TURN[g] @ v
    v = np.array([[np.cos(phase), -np.sin(phase), 0], [np.sin(phase), np.cos(phase), 0], [0, 0, 1]]) @ v
    for g in re.findall("G[xy]", after):
        v = TURN[g] @ v
    return v[2]


def main(path):
    with open(path, "rb") as f:
        assert hashlib.file_digest(f, "md5").hexdigest() == MD5, "not the expected archive"
    archive = zipfile.ZipFile(path)
    ends = ["Gx", "Gy", "GxGxGx", "GyGyGy"]
    sign = {(p, q): int(np.round((average(p, q, 1e-3) - average(p, q, 0)) / 1e-3)) for p in ends for q in ends}
    sign = {k: s for k, s in sign.items() if s}
    assert len(sign) == 8 and sum(sign.values()) == 0
    for run in (1, 2):
        text = archive.read(INSIDE.format(run)).decode()
        assert "Outcomes = 0, 1" in text
        circuits = {}
        for block in text.split("\n\n"):
            rows = [r for r in block.strip().splitlines() if r and not r.startswith("#")]
            if rows:
                circuits[rows[0].strip()] = {r.split(":")[0]: r.split(":")[1].split() for r in rows[1:]}
        powers = sorted({int(m.group(1)) for n in circuits if (m := re.fullmatch(r"Gx\(Gi\)\^(\d+)Gy", n))})
        lines, sizes = [], set()
        for n in [1, *powers]:
            times, values = [], []
            for (p, q), s in sign.items():
                got = circuits[f"{p}(Gi){f'^{n}' if n > 1 else ''}{q}"]
                assert set(got["repetitions"]) == {"1"} and set(got["outcomes"]) <= {"0", "1"}
                times.append(np.array(got["times"], float))
                values.append(s * (2 * np.array(got["outcomes"], int) - 1))
            times, values = np.concatenate(times), np.concatenate(values)
            order = np.argsort(times, kind="stable")
            lines.append(f"{n} {''.join('1' if v > 0 else '0' for v in values[order])}\n")
            sizes.add(len(values))
        assert len(sizes) == 1
        rounds = sizes.pop() // 8
        one = np.array(circuits["Gx"]["times"], float)
        gaps = np.diff(one)
        print(f"run {run}: {len(lines)} lengths up to {powers[-1]}, {rounds} rounds, median {np.median(gaps):.1f} s, longest pause {gaps.max():.0f} s, "
              f"{np.sum(gaps > 3 * np.median(gaps))} pauses over three rounds")
        (ROOT / f"data/idle-run-{run}.txt").write_text(HEAD.format(run, rounds, np.median(gaps), np.ptp(one) / 3600) + "".join(lines))


if __name__ == "__main__":
    main(sys.argv[1])
