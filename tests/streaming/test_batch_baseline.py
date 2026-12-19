import json

from support import candidates_match, parse_candidates, run_batch_search


def _expected_from_metadata(fixture_dir, name):
    metadata = json.loads((fixture_dir / f"{name}.json").read_text(encoding="utf-8"))
    known = {
        "simulated_pulse.fil": {30.0: 37.3},
        "simulated_pulses.fil": {20.0: 36.0, 35.0: 36.6, 50.0: 36.7},
    }[name]
    expected = []
    for injection in metadata["injections"]:
        expected.append({
            "mjd": injection["injection_mjd"],
            "dm": injection["dm"],
            "width": 3.0,
            "snr": known[injection["dm"]],
        })
    return metadata, expected


def _run_fixture(fixture_dir, transientx_fil, tmp_path, name, expected):
    metadata = json.loads((fixture_dir / f"{name}.json").read_text(encoding="utf-8"))
    candidate_files = run_batch_search(
        transientx_fil,
        fixture_dir / name,
        tmp_path / name,
        source_name=metadata["source_name"],
        seglen=20.0,
        overlap=0.0,
    )
    assert len(candidate_files) == 1
    candidates = parse_candidates(candidate_files[0])
    assert candidates_match(
        candidates,
        expected,
        time_tolerance_s=metadata["tsamp_s"],
        dm_tolerance=0.5,
        width_tolerance_ms=0.1,
        snr_tolerance=0.5,
    )
    assert [candidate["sequence"] for candidate in candidates] == list(
        range(1, len(candidates) + 1)
    )


def test_simulated_single_pulse_batch(fixture_dir, transientx_fil, tmp_path):
    _, expected = _expected_from_metadata(fixture_dir, "simulated_pulse.fil")
    _run_fixture(fixture_dir, transientx_fil, tmp_path, "simulated_pulse.fil", expected)


def test_simulated_three_pulse_batch(fixture_dir, transientx_fil, tmp_path):
    _, expected = _expected_from_metadata(fixture_dir, "simulated_pulses.fil")
    _run_fixture(fixture_dir, transientx_fil, tmp_path, "simulated_pulses.fil", expected)
