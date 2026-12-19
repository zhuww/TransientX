"""Growing-input, stop, padding, and ownership checks for streaming mode."""

from __future__ import annotations

import subprocess
import time
from pathlib import Path

import pytest
from support import (
    batch_environment,
    find_candidate_files,
    parse_candidates,
    parse_sigproc_header,
    write_8bit_filterbank,
    write_multi_plan_config,
)

DDPLAN = "1 1 0.0 0.5 121 0.1 0.05\n"


def _write_ddplan(output_directory):
    path = output_directory / "ddplan.txt"
    path.write_text(DDPLAN, encoding="ascii")
    return path


def _binary_metadata(fixture):
    header = parse_sigproc_header(fixture)
    bytes_per_row = header["nchans"] * header["nifs"] * header["nbits"] // 8
    return header, bytes_per_row


def _truncate_filterbank(fixture, destination, rows):
    header, bytes_per_row = _binary_metadata(fixture)
    with fixture.open("rb") as source, destination.open("wb") as output:
        output.write(source.read(header["header_bytes"]))
        remaining = rows * bytes_per_row
        while remaining:
            chunk = source.read(min(remaining, 1 << 20))
            if not chunk:
                raise AssertionError(f"{fixture} has fewer than {rows} rows")
            output.write(chunk)
            remaining -= len(chunk)


def _append_rows(fixture, destination, start_row, row_count):
    header, bytes_per_row = _binary_metadata(fixture)
    with fixture.open("rb") as source, destination.open("ab") as output:
        source.seek(header["header_bytes"] + start_row * bytes_per_row)
        remaining = row_count * bytes_per_row
        while remaining:
            chunk = source.read(min(remaining, 1 << 20))
            if not chunk:
                raise AssertionError(f"{fixture} has fewer than {start_row + row_count} rows")
            output.write(chunk)
            remaining -= len(chunk)


def _stream_command(binary, input_path, output_directory, ddplan, *, seglen, overlap, extra):
    return [
        str(binary),
        "-f", str(input_path),
        "-s", "J0000-00",
        "-o", "candidate",
        "--ddplan", str(ddplan),
        "-l", str(seglen),
        "--overlap", str(overlap),
        "-t", "1",
        "--saveimage",
        *extra,
    ]


def _run_stream_raw(binary, input_path, output_directory, *, seglen, overlap, extra,
                    timeout=120):
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    ddplan = _write_ddplan(output_directory)
    command = _stream_command(binary, input_path, output_directory, ddplan,
                              seglen=seglen, overlap=overlap, extra=extra)
    return subprocess.run(
        command,
        cwd=output_directory,
        env=batch_environment(),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def _run_stream(binary, input_path, output_directory, *, seglen, overlap, extra,
                timeout=120):
    completed = _run_stream_raw(
        binary, input_path, output_directory, seglen=seglen, overlap=overlap,
        extra=extra, timeout=timeout,
    )
    if completed.returncode:
        raise AssertionError(
            f"TransientX failed with {completed.returncode}:\n"
            f"{completed.stdout}\n{completed.stderr}"
        )
    return Path(output_directory)


def _all_candidates(output_directory):
    candidates = []
    for candidate_file in find_candidate_files(output_directory):
        candidates.extend(parse_candidates(candidate_file))
    return candidates


def _assert_injections(candidates, metadata):
    for injection in metadata["injections"]:
        time_tolerance = 2.0 * metadata["tsamp_s"]
        matches = [
            candidate for candidate in candidates
            if abs(candidate["mjd"] - injection["injection_mjd"]) * 86400.0 <= time_tolerance
            and abs(candidate["dm"] - injection["dm"]) <= 0.5
        ]
        assert matches, f"missing injection at {injection['injection_time_s']} s DM {injection['dm']}"


def _candidate_tuples(candidates):
    return [
        (candidate["beam"], candidate["mjd"], candidate["dm"], candidate["width"],
         candidate["snr"], candidate["fmin"], candidate["fmax"],
         candidate["sequence"], Path(candidate["image"]).name)
        for candidate in candidates
    ]


def _single_metadata(fixture_dir):
    import json
    return json.loads((fixture_dir / "simulated_pulse.fil.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def single_metadata(fixture_dir):
    return _single_metadata(fixture_dir)


def test_finite_reference_route_matches_streaming_engine(
        fixture_dir, transientx_fil, tmp_path):
    """Check the finite-reference option route; both paths share the engine."""
    stream_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "stream",
        seglen=5.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    reference_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "reference",
        seglen=5.0, overlap=0.2, extra=["--finite-reference"],
    )
    stream_candidates = _all_candidates(stream_output)
    reference_candidates = _all_candidates(reference_output)
    assert stream_candidates
    assert _candidate_tuples(stream_candidates) == _candidate_tuples(reference_candidates)


def test_streaming_single_block_matches_legacy_batch(fixture_dir, transientx_fil, tmp_path):
    stream_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "stream",
        seglen=20.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    legacy_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "legacy",
        seglen=20.0, overlap=0.2, extra=[],
    )
    stream_candidates = _all_candidates(stream_output)
    legacy_candidates = _all_candidates(legacy_output)
    assert stream_candidates
    assert _candidate_tuples(stream_candidates) == _candidate_tuples(legacy_candidates)


def test_streaming_td_scaling_matches_legacy_batch(fixture_dir, transientx_fil, tmp_path):
    stream_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "stream",
        seglen=20.0, overlap=0.2,
        extra=["--td", "2", "--stream", "--stream-eof-stop"],
    )
    legacy_output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / "legacy",
        seglen=20.0, overlap=0.2, extra=["--td", "2"],
    )
    stream_candidates = _all_candidates(stream_output)
    legacy_candidates = _all_candidates(legacy_output)
    assert stream_candidates
    assert _candidate_tuples(stream_candidates) == _candidate_tuples(legacy_candidates)


def test_streaming_chunk_size_invariance(fixture_dir, transientx_fil, tmp_path):
    baselines = []
    for chunk_rows in (1, 7, 111, 20000):
        output = _run_stream(
            transientx_fil, fixture_dir / "simulated_pulse.fil", tmp_path / f"chunk-{chunk_rows}",
            seglen=2.0, overlap=0.2,
            extra=["--stream", "--stream-eof-stop", "--stream-max-rows", str(chunk_rows)],
        )
        baselines.append(_candidate_tuples(_all_candidates(output)))
    assert baselines[0]
    assert baselines[0] == baselines[1] == baselines[2] == baselines[3]


def test_streaming_partial_final_block_without_complete_block(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "input.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 10050)
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=20.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    candidates = _all_candidates(output)
    _assert_injections(candidates, single_metadata)


def test_streaming_partial_block_after_complete_blocks(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "input.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 10050)
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=5.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    candidates = _all_candidates(output)
    _assert_injections(candidates, single_metadata)


def test_streaming_partial_block_deterministic_padding_repeatable(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "input.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 10050)
    runs = []
    for index in range(2):
        output = _run_stream(
            transientx_fil, input_path, tmp_path / f"output-{index}",
            seglen=20.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
        )
        candidates = _all_candidates(output)
        _assert_injections(candidates, single_metadata)
        runs.append(_candidate_tuples(candidates))
    assert runs[0]
    assert runs[0] == runs[1]


def test_streaming_boundary_stop_with_td2_suppresses_candidate_at_stop(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "input.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 10000)
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=1.0, overlap=0.2,
        extra=["--td", "2", "--stream", "--stream-eof-stop"],
    )
    stop_mjd = single_metadata["tstart_mjd"] + 10.0 / 86400.0
    for candidate in _all_candidates(output):
        assert candidate["mjd"] < stop_mjd - 0.5 * single_metadata["tsamp_s"]


def test_streaming_missing_or_incomplete_header_fails(
        fixture_dir, transientx_fil, tmp_path):
    input_path = tmp_path / "incomplete.fil"
    fixture = fixture_dir / "simulated_pulse.fil"
    with fixture.open("rb") as source:
        input_path.write_bytes(source.read(100))
    missing = tmp_path / "missing.fil"
    for candidate_input in (input_path, missing, tmp_path / "empty.fil"):
        if candidate_input.name == "empty.fil":
            candidate_input.write_bytes(b"")
        completed = _run_stream_raw(
            transientx_fil, candidate_input, tmp_path / candidate_input.stem,
            seglen=1.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
        )
        assert completed.returncode != 0


def test_streaming_boundary_stop_suppresses_candidate_at_stop(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "input.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 10000)
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=1.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    stop_mjd = single_metadata["tstart_mjd"] + 10.0 / 86400.0
    for candidate in _all_candidates(output):
        assert candidate["mjd"] < stop_mjd - 0.5 * single_metadata["tsamp_s"]


def test_streaming_empty_stop_publishes_nothing(fixture_dir, transientx_fil, tmp_path):
    input_path = tmp_path / "empty.fil"
    _truncate_filterbank(fixture_dir / "simulated_pulse.fil", input_path, 0)
    marker = tmp_path / "STOP"
    marker.write_text("stop\n", encoding="ascii")
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=1.0, overlap=0.2,
        extra=["--stream", "--stream-stop-file", str(marker)],
    )
    assert not find_candidate_files(output)
    assert not list(output.glob("*.png"))


def test_streaming_growing_file_waits_for_stop(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    fixture = fixture_dir / "simulated_pulse.fil"
    first_rows = 5000
    stop_rows = 10050
    input_path = tmp_path / "growing.fil"
    _truncate_filterbank(fixture, input_path, first_rows)
    marker = tmp_path / "STOP"
    output = tmp_path / "output"
    output.mkdir()
    ddplan = _write_ddplan(output)
    command = _stream_command(
        transientx_fil, input_path, output, ddplan, seglen=2.0, overlap=0.2,
        extra=["--stream", "--stream-stop-file", str(marker),
               "--stream-poll-ms", "5", "--stream-max-rows", "1000"],
    )
    process = subprocess.Popen(
        command,
        cwd=output,
        env=batch_environment(),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        time.sleep(0.5)
        assert process.poll() is None, "stream exited before stop"
        _append_rows(fixture, input_path, first_rows, stop_rows - first_rows)
        time.sleep(0.5)
        assert process.poll() is None, "stream exited before stop"
        assert not find_candidate_files(output)
        marker.write_text("stop\n", encoding="ascii")
        stdout, stderr = process.communicate(timeout=120)
        assert process.returncode == 0, f"{stdout}\n{stderr}"
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()
    candidates = _all_candidates(output)
    _assert_injections(candidates, single_metadata)


@pytest.mark.xfail(
    reason="DBSCAN still runs per block and can split a cluster at a block boundary",
    strict=True,
)
def test_streaming_three_pulses_without_cross_block_split(
        fixture_dir, transientx_fil, tmp_path):
    output = _run_stream(
        transientx_fil, fixture_dir / "simulated_pulses.fil", tmp_path / "output",
        seglen=5.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    candidates = _all_candidates(output)
    assert len(candidates) == 3


def test_streaming_waits_for_complete_header_then_detects(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    fixture = fixture_dir / "simulated_pulse.fil"
    input_path = tmp_path / "growing.fil"
    header, bytes_per_row = _binary_metadata(fixture)
    with fixture.open("rb") as source, input_path.open("wb") as output:
        output.write(source.read(100))

    marker = tmp_path / "STOP"
    output = tmp_path / "output"
    output.mkdir()
    ddplan = _write_ddplan(output)
    command = _stream_command(
        transientx_fil, input_path, output, ddplan, seglen=2.0, overlap=0.2,
        extra=["--stream", "--stream-stop-file", str(marker),
               "--stream-poll-ms", "5", "--stream-max-rows", "1000"],
    )
    process = subprocess.Popen(
        command,
        cwd=output,
        env=batch_environment(),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        time.sleep(0.5)
        assert process.poll() is None, "stream exited before the header was complete"
        with fixture.open("rb") as source, input_path.open("ab") as opened:
            source.seek(100)
            opened.write(source.read(header["header_bytes"] - 100))
            remaining = 10050 * bytes_per_row
            while remaining:
                block = source.read(min(remaining, 1 << 20))
                assert block
                opened.write(block)
                remaining -= len(block)
        time.sleep(0.5)
        assert process.poll() is None, "stream exited before the stop marker"
        marker.write_text("stop\n", encoding="ascii")
        stdout, stderr = process.communicate(timeout=120)
        assert process.returncode == 0, f"{stdout}\n{stderr}"
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()

    candidates = _all_candidates(output)
    _assert_injections(candidates, single_metadata)


def test_streaming_publication_without_px_when_saveimage_absent(
        fixture_dir, transientx_fil, tmp_path):
    output = tmp_path / "output"
    output.mkdir()
    ddplan = _write_ddplan(output)
    command = _stream_command(
        transientx_fil, fixture_dir / "simulated_pulse.fil", output, ddplan,
        seglen=20.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    command.remove("--saveimage")
    completed = subprocess.run(
        command,
        cwd=output,
        env=batch_environment(),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, f"{completed.stdout}\n{completed.stderr}"
    candidates = _all_candidates(output)
    assert candidates
    for candidate in candidates:
        assert (output / Path(candidate["image"]).name).is_file()
    assert not list(output.glob("*.px"))
    assert not list(output.glob("*streamtmp*"))


def test_streaming_reads_eight_bit_filterbank(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    input_path = tmp_path / "eight_bit.fil"
    write_8bit_filterbank(fixture_dir / "simulated_pulse.fil", input_path)
    output = _run_stream(
        transientx_fil, input_path, tmp_path / "output",
        seglen=20.0, overlap=0.2, extra=["--stream", "--stream-eof-stop"],
    )
    candidates = _all_candidates(output)
    _assert_injections(candidates, single_metadata)


def test_streaming_multi_plan_config(
        fixture_dir, transientx_fil, tmp_path, single_metadata):
    config = tmp_path / "two_plans.json"
    write_multi_plan_config(config)
    output = tmp_path / "output"
    output.mkdir()
    command = [
        str(transientx_fil),
        "-f", str(fixture_dir / "simulated_pulse.fil"),
        "--config", str(config),
        "-l", "20",
        "--stream", "--stream-eof-stop",
        "-t", "1",
    ]
    completed = subprocess.run(
        command,
        cwd=output,
        env=batch_environment(),
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    assert completed.returncode == 0, f"{completed.stdout}\n{completed.stderr}"
    candidate_files = find_candidate_files(output)
    assert len(candidate_files) >= 2
    names = {path.name for path in candidate_files}
    assert any("candidate_a" in name for name in names)
    assert any("candidate_b" in name for name in names)
    for path in candidate_files:
        assert parse_candidates(path)
    _assert_injections(_all_candidates(output), single_metadata)
