# SPDX-License-Identifier: GPL-3.0-or-later
"""Wytham development selection from Calders et al., Zenodo 7307956 (CC BY 4.0)."""

import csv
import io
import zipfile
import struct
import zlib
import hashlib
import subprocess
import concurrent.futures
import re
import json
from pathlib import Path
import numpy as np

SEED = 20261220
URL = "https://zenodo.org/api/records/7307956/files/DATA_QSM_opt.zip/content"


def select():
    data = Path("analysis_and_figures.zip").read_bytes()
    if hashlib.md5(data).hexdigest() != "74ea459ec8588c3aa361cebb02517047":
        raise ValueError("analysis archive checksum mismatch")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        rows = list(csv.DictReader(io.TextIOWrapper(z.open("analysis_and_figures/trees_summary.csv"))))
    if not len(rows) == len({r["TLS_ID"] for r in rows}) == 835:
        raise ValueError("unexpected or duplicate inventory rows")
    eligible = [r for r in rows if r["Dead"] == "N" and not r["code"] and float(r["DBH_TLS_[m]"]) >= 0.1]
    eligible.sort(key=lambda r: (float(r["Hgt_pts_[m]"]), r["TLS_ID"]))
    rng = np.random.default_rng(SEED)
    pool = []
    for third, group, count in zip(("high", "mid", "low"), np.array_split(eligible, 3)[::-1], (67, 67, 66)):
        for i, r in enumerate(rng.permutation(group)[: 10 + count]):
            pool.append(
                dict(
                    id=r["TLS_ID"],
                    third=third,
                    rank=i + 1,
                    group="development" if i < 10 else "confirmatory",
                    height=float(r["Hgt_pts_[m]"]),
                    projection=float(r["VerticalCrownProjectedArea_pts_[m2]"]),
                )
            )
    pilot = sorted((r.copy() for r in pool if r["group"] == "development"), key=lambda r: r["rank"])[:5]
    for row, lai in zip(pilot, np.random.default_rng(SEED).uniform(2.8, 5.9, len(pilot))):
        row.update(lai=lai, area=lai * row["projection"])
    return len(eligible), pool, pilot


class Directory(io.BytesIO):
    offset = 39472397759

    def seek(self, offset, whence=0):
        return super().seek(offset - self.offset if whence == 0 else offset, whence) + self.offset

    def tell(self):
        return super().tell() + self.offset


def ranges(pilot):
    archive = Directory(Path("central.zipdir").read_bytes())
    items = sorted(zipfile.ZipFile(archive).infolist(), key=lambda x: x.header_offset)
    for row in pilot:
        matches = [
            (a, b.header_offset - 1)
            for a, b in zip(items, items[1:])
            if re.fullmatch(r"DATA_QSM_opt/wytham_winter_" + row["id"] + r"-.*-1\.mat", a.filename)
        ]
        if len(matches) != 1:
            raise ValueError("expected a single model for " + row["id"])
        yield row, *matches[0]


def fetch(item):
    row, entry, end = item
    ident = row["id"]
    start = entry.header_offset
    part = Path(ident + ".part")
    if not part.exists():
        subprocess.run(
            [
                "curl",
                "-fsSL",
                "--retry",
                "3",
                "-r",
                f"{start}-{end}",
                "--max-filesize",
                str(end - start + 1),
                "-D",
                ident + ".headers",
                "-o",
                ident + ".tmp",
                URL,
            ],
            check=True,
        )
        Path(ident + ".tmp").rename(part)
    buf = part.read_bytes()
    if not (len(buf) == end - start + 1 and buf[:4] == b"PK\x03\x04" and entry.compress_type == 8):
        raise ValueError("unexpected ZIP header or length")
    n, m = struct.unpack_from("<HH", buf, 26)
    if buf[30 : 30 + n].decode() != entry.filename:
        raise ValueError("wrong ZIP member")
    data = zlib.decompress(buf[30 + n + m : 30 + n + m + entry.compress_size], -15)
    if len(data) != entry.file_size or zlib.crc32(data) != entry.CRC:
        raise ValueError("member checksum mismatch")
    Path(ident + ".mat").write_bytes(data)
    print("verified", ident, flush=True)
    return dict(
        **row,
        member=entry.filename,
        start=start,
        end=end,
        crc32=entry.CRC,
        sha256=hashlib.sha256(data).hexdigest(),
        range_sha256=hashlib.sha256(buf).hexdigest(),
    )


if __name__ == "__main__":
    n, pool, pilot = select()
    Path("roster.json").write_text(json.dumps(dict(seed=SEED, eligible=n, roster=pool), indent=2))
    with concurrent.futures.ThreadPoolExecutor(3) as worker:
        rows = list(worker.map(fetch, ranges(pilot)))
    Path("pilot.json").write_text(json.dumps(rows, indent=2))
