from support import candidates_match


def _candidate(mjd=60000.0, dm=30.0, width=3.0, snr=30.0):
    return {"mjd": mjd, "dm": dm, "width": width, "snr": snr}


def test_candidate_match_uses_tolerances():
    time_step = 0.0005 / 86400.0
    expected = [_candidate(), _candidate(mjd=60000.0 + time_step, dm=35.0, snr=35.0)]
    actual = [
        _candidate(mjd=60000.0, dm=35.5, snr=35.05),
        _candidate(mjd=60000.0 + time_step, dm=30.0, snr=30.05),
    ]
    assert candidates_match(actual, expected)


def test_candidate_match_rejects_time_mismatch():
    expected = [_candidate()]
    actual = [_candidate(mjd=60000.0001)]
    assert not candidates_match(actual, expected, time_tolerance_s=0.001)


def test_candidate_match_rejects_count_mismatch():
    assert not candidates_match([_candidate()], [_candidate(), _candidate(mjd=60000.1)])
