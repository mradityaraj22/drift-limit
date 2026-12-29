"""Make data/ramsey-outcomes.txt from the public archive of Proctor and others (2020).

Not needed to rebuild the paper: the small file is in the repository. To make it again, download the
archive (331 MB) from https://zenodo.org/records/4033077 and run
    python scripts/get_hardware_data.py path/to/archive.zip
Only the plain-text data file is read. The pickle files in the archive are never opened.
"""
import hashlib
import re
import sys
import zipfile

import numpy as np
from common import ROOT

MD5 = "ee8d28b70563f008abada3397717f75c"
INSIDE = "detecting-and-tracking-drift-in-quantum-information-processors/ramsey/experiment/results/data/dataset.txt"
HEAD = """# Outcomes of 14 Ramsey circuits on a trapped-ion qubit, 6,000 rounds, in time order. One line per circuit: length, outcomes.
# Source: T. Proctor and others, "Detecting and tracking drift in quantum information processors", data set, 2020,
# https://doi.org/10.5281/zenodo.4033077, licence CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).
# Changed by Aditya Raj: only the outcomes of the Ramsey experiment were kept, written as one string per circuit.
"""


def main(path):
    with open(path, "rb") as f:
        assert hashlib.file_digest(f, "md5").hexdigest() == MD5, "not the expected archive"
    text = zipfile.ZipFile(path).read(INSIDE).decode()
    assert "Outcomes = 1, 0" in text                        # swapping the two labels would change no test
    lines, starts = [], []
    for block in text.split("\n\n"):
        rows = [r for r in block.strip().splitlines() if r and not r.startswith("#")]
        if not rows:
            continue
        name = rows[0].strip()
        got = {r.split(":")[0]: r.split(":")[1].split() for r in rows[1:]}
        length = int(m.group(1)) if (m := re.search(r"\^(\d+)", name)) else 1
        times = np.array(got["times"], float)
        assert set(got["repetitions"]) == {"1"} and set(got["outcomes"]) <= {"0", "1"}
        assert len(times) == len(got["outcomes"]) == 6000 and (np.diff(times) > 0).all()
        lines.append((length, "".join(got["outcomes"])))
        starts.append(times)
    assert len(lines) == 14
    gaps = np.diff(np.array(starts), axis=1)
    print(f"seconds per round: median {np.median(gaps):.3f}, largest {gaps.max():.3f}; whole run {np.ptp(starts) / 3600:.2f} hours")
    print("circuits start within a round over", round(float(np.ptp(np.array(starts), axis=0).max()), 3), "seconds")
    (ROOT / "data").mkdir(exist_ok=True)
    (ROOT / "data/ramsey-outcomes.txt").write_text(HEAD + "".join(f"{n} {o}\n" for n, o in sorted(lines)))


if __name__ == "__main__":
    main(sys.argv[1])
