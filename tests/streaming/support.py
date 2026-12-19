"""Helpers for streaming TransientX tests."""

from __future__ import annotations

import hashlib
import json
import os
import struct
import subprocess
from pathlib import Path

SIGPROC_STRING_KEYS = {"rawdatafile", "source_name"}
SIGPROC_INT_KEYS = {
    "machine_id", "barycentric", "pulsarcentric", "telescope_id",
    "data_type", "nchans", "nbeams", "ibeam", "nbits", "nifs",
}
SIGPROC_DOUBLE_KEYS = {
    "src_raj", "src_dej", "az_start", "za_start", "fch1", "foff",
    "tstart", "tsamp",
}


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_string(data, offset):
    length = struct.unpack_from("<i", data, offset)[0]
    offset += 4
    if length < 1 or offset + length > len(data):
        raise ValueError(f"invalid SIGPROC string length {length} at {offset - 4}")
    return data[offset:offset + length], offset + length


def parse_sigproc_header(path):
    with Path(path).open("rb") as stream:
        data = stream.read(65536)
    offset = 0
    token, offset = _read_string(data, offset)
    if token != b"HEADER_START":
        raise ValueError(f"{path} does not start with HEADER_START")
    header = {}
    while offset < len(data):
        token, offset = _read_string(data, offset)
        if token == b"HEADER_END":
            header["header_bytes"] = offset
            return header
        key = token.decode("ascii")
        if key in SIGPROC_STRING_KEYS:
            value, offset = _read_string(data, offset)
            header[key] = value.decode("ascii")
        elif key in SIGPROC_INT_KEYS:
            header[key] = struct.unpack_from("<i", data, offset)[0]
            offset += 4
        elif key in SIGPROC_DOUBLE_KEYS:
            header[key] = struct.unpack_from("<d", data, offset)[0]
            offset += 8
        else:
            raise ValueError(f"unknown SIGPROC header key {key!r} in {path}")
    raise ValueError(f"{path} header has no HEADER_END")


def filterbank_metadata(path):
    header = parse_sigproc_header(path)
    bytes_per_sample = header["nchans"] * header["nifs"] * header["nbits"] // 8
    payload_bytes = Path(path).stat().st_size - header["header_bytes"]
    if payload_bytes < 0 or payload_bytes % bytes_per_sample:
        raise ValueError(f"{path} payload is not a whole number of spectra")
    header["nspectra"] = payload_bytes // bytes_per_sample
    return header


def write_sigproc_header(stream, header):
    write_sigproc_string(stream, "HEADER_START")
    for name, value in header.items():
        if name == "header_bytes":
            continue
        write_sigproc_string(stream, name)
        if name in SIGPROC_STRING_KEYS:
            write_sigproc_string(stream, str(value))
        elif name in SIGPROC_INT_KEYS:
            stream.write(struct.pack("<i", int(value)))
        elif name in SIGPROC_DOUBLE_KEYS:
            stream.write(struct.pack("<d", float(value)))
        else:
            raise ValueError(f"unknown SIGPROC header key {name!r}")
    write_sigproc_string(stream, "HEADER_END")


def write_sigproc_string(stream, value):
    encoded = str(value).encode("ascii")
    stream.write(struct.pack("<i", len(encoded)))
    stream.write(encoded)


def write_8bit_filterbank(source, destination, *, scale=10.0):
    """Rewrite a 32-bit SIGPROC fixture with an 8-bit payload.

    Adapted from generate_simulated_filterbank.py in the TransientX-FETCH
    pipeline. The deterministic scale preserves the injected signal while
    leaving about one unit of quantization noise per channel.
    """
    header = parse_sigproc_header(source)
    import numpy as np

    data = np.fromfile(
        source, dtype=np.float32, offset=header["header_bytes"]
    ).reshape(-1, header["nchans"])
    quantized = np.clip(np.rint(data * scale) + 128.0, 0, 255).astype(np.uint8)
    updated = dict(header)
    updated["nbits"] = 8
    updated["rawdatafile"] = Path(destination).name
    with Path(destination).open("wb") as stream:
        write_sigproc_header(stream, updated)
        quantized.tofile(stream)


def write_multi_plan_config(path):
    """Write a minimal valid two-plan TransientX JSON configuration."""
    def make_plan(plan_id, rootname, ddm, ndm):
        return {
            "downsample": {"td": 1, "fd": 1},
            "baseline": {"width": 0.0},
            "rfi": {
                "filltype": "mean",
                "threMask": 10.0,
                "threKadaneF": 10.0,
                "threKadaneT": 7.0,
                "widthlimit": 0.05,
                "bandlimitKT": 10.0,
                "bandlimit": 10.0,
                "zaplist": [],
                "zaplist_channel": [],
                "rfilist": [["kadaneF", "8", "4"], ["zdot"]],
            },
            "subdedispersion": {
                "rootname": "fake",
                "dms": 0.0,
                "ddm": ddm,
                "ndm": ndm,
                "overlap": 0.1,
            },
            "boxcar": {"minw": 1e-4, "maxw": 0.1, "snrloss": 0.1, "iqr": False},
            "clustering": {
                "thre": 6.0,
                "radius": 1.0,
                "neighbors": 2,
                "maxncand": 100,
                "minpts": 5,
                "drop": False,
            },
            "candplot": {
                "plan_id": plan_id,
                "rootname": rootname,
                "saveimage": True,
            },
        }

    payload = {
        "patch": {"filltype": "none", "width": 0.4, "threshold": 10.0},
        "preprocesslite": {
            "td": 1, "fd": 1, "zapthre": 3.0, "filltype": "mean",
        },
        "ddplan": [
            make_plan(1, "candidate_a", 0.5, 121),
            make_plan(2, "candidate_b", 1.0, 61),
        ],
    }
    Path(path).write_text(json.dumps(payload, indent=2), encoding="utf-8")


def parse_candidates(path):
    candidates = []
    for line_number, line in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 11:
            raise ValueError(f"{path}:{line_number} has {len(fields)} fields")
        candidates.append({
            "beam": fields[0],
            "sequence": int(fields[1]),
            "mjd": float(fields[2]),
            "dm": float(fields[3]),
            "width": float(fields[4]),
            "snr": float(fields[5]),
            "fmin": float(fields[6]),
            "fmax": float(fields[7]),
            "image": fields[8],
            "search_id": fields[9],
            "filterbank": fields[10],
        })
    return candidates


def candidates_match(actual, expected, *, time_tolerance_s=0.001, dm_tolerance=0.5,
                     width_tolerance_ms=0.1, snr_tolerance=0.1):
    if len(actual) != len(expected):
        return False
    if not actual:
        return True

    def matches(candidate, reference):
        return (
            abs(candidate["mjd"] - reference["mjd"]) * 86400.0 <= time_tolerance_s
            and abs(candidate["dm"] - reference["dm"]) <= dm_tolerance
            and abs(candidate["width"] - reference["width"]) <= width_tolerance_ms
            and abs(candidate["snr"] - reference["snr"]) <= snr_tolerance
        )

    def assign(index, used):
        if index == len(actual):
            return True
        for expected_index, reference in enumerate(expected):
            if expected_index in used or not matches(actual[index], reference):
                continue
            used.add(expected_index)
            if assign(index + 1, used):
                return True
            used.remove(expected_index)
        return False

    return assign(0, set())


def find_candidate_files(output_directory):
    return sorted(Path(output_directory).glob("*.cands"))


def batch_environment():
    environment = os.environ.copy()
    if not environment.get("YMW16_DIR"):
        raise RuntimeError("YMW16_DIR is required to run TransientX")
    return environment


def run_batch_search(binary, fixture, output_directory, *, source_name, seglen,
                     overlap=0.0, ddplan_text="1 1 0.0 0.5 121 0.1 0.05\n"):
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    ddplan_path = output_directory / "ddplan.txt"
    ddplan_path.write_text(ddplan_text, encoding="ascii")
    command = [
        str(binary),
        "-f", str(fixture),
        "-s", source_name,
        "-o", "candidate",
        "--ddplan", str(ddplan_path),
        "-l", str(seglen),
        "--overlap", str(overlap),
        "-t", "1",
        "--saveimage",
    ]
    completed = subprocess.run(
        command,
        cwd=output_directory,
        env=batch_environment(),
        capture_output=True,
        text=True,
        check=False,
    )
    if completed.returncode:
        raise AssertionError(
            f"TransientX failed with {completed.returncode}:\n"
            f"{completed.stdout}\n{completed.stderr}"
        )
    return find_candidate_files(output_directory)
