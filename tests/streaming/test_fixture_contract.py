import json

import pytest
from support import filterbank_metadata, sha256_file

K_DM = 4148.808
EXPECTED_SHA256 = {
    "simulated_pulse.fil": "773c73fc1935826c3dbdc861716d041336c65c815697bc509c33194afbb7a383",
    "simulated_pulses.fil": "ff588678d657cf18a8d7d0281cb0e1a9e007b046eefec955e32fedf009062e37",
}


@pytest.mark.parametrize("name", sorted(EXPECTED_SHA256))
def test_fixture_matches_metadata(fixture_dir, name):
    fixture = fixture_dir / name
    assert fixture.is_file(), f"missing fixture {fixture}"
    metadata = json.loads((fixture_dir / f"{name}.json").read_text(encoding="utf-8"))
    header = filterbank_metadata(fixture)

    assert sha256_file(fixture) == EXPECTED_SHA256[name]
    assert header["source_name"] == metadata["source_name"]
    assert header["nchans"] == metadata["nchans"]
    assert header["nifs"] == 1
    assert header["nbits"] == 32
    assert header["tstart"] == pytest.approx(metadata["tstart_mjd"], abs=1e-9)
    assert header["tsamp"] == pytest.approx(metadata["tsamp_s"], rel=1e-9)
    assert header["fch1"] == pytest.approx(metadata["fch1_mhz"], rel=1e-9)
    assert header["foff"] == pytest.approx(metadata["foff_mhz"], rel=1e-9)
    assert header["fch1"] + (header["nchans"] - 1) * header["foff"] == pytest.approx(
        metadata["fch_last_mhz"], rel=1e-9
    )
    assert header["nspectra"] == metadata["nspectra"]
    assert header["nspectra"] * header["tsamp"] == pytest.approx(metadata["duration_s"], rel=1e-9)

    payload_bytes = fixture.stat().st_size - header["header_bytes"]
    assert payload_bytes == metadata["nspectra"] * metadata["nchans"] * 4

    for injection in metadata["injections"]:
        assert 0.0 <= injection["injection_time_s"] < metadata["duration_s"]
        delay = K_DM * injection["dm"] * (
            1.0 / metadata["fch_last_mhz"] ** 2 - 1.0 / metadata["fch1_mhz"] ** 2
        )
        assert delay == pytest.approx(injection["dispersion_delay_s"], rel=1e-6)
        assert injection["injection_mjd"] == pytest.approx(
            metadata["tstart_mjd"] + injection["injection_time_s"] / 86400.0,
            abs=1e-10,
        )
