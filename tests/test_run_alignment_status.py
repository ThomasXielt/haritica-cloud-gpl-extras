# SPDX-License-Identifier: GPL-3.0-or-later
"""run_alignment writes its progress beside its outputs: _progress.json with the samples aligned
and a heartbeat, at the start and then every STATUS_INTERVAL_S, and never after it is stopped
(the _COMPLETE marker stays the last write). No AWS: boto3 is a stub."""

import json
import sys
import time
import types
from pathlib import Path

sys.modules.setdefault("boto3", types.ModuleType("boto3"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import run_alignment as ra  # noqa: E402


class _S3:
    def __init__(self):
        self.puts = []

    def put_object(self, Bucket, Key, Body):  # noqa: N803 - boto3's names
        self.puts.append((Bucket, Key, json.loads(Body)))


def test_status_counts_samples_beats_and_stops(monkeypatch=None):
    ra.STATUS_INTERVAL_S = 0.05
    s3 = _S3()
    st = ra._Status(s3, "res", "u1/j1/gpl-stage/", 4)
    st.start()
    first = s3.puts[0]
    assert first[0] == "res" and first[1] == "u1/j1/gpl-stage/_progress.json"
    assert first[2]["units"] == {"done": 0, "total": 4, "noun": "samples"}
    assert first[2]["phase"] == "running" and first[2]["heartbeat_at"] > 0
    st.sample_done()
    st.sample_done()
    time.sleep(0.2)
    st.stop()
    n = len(s3.puts)
    assert s3.puts[-1][2]["units"]["done"] == 2
    beats = [p[2]["heartbeat_at"] for p in s3.puts]
    assert beats == sorted(beats) and n >= 3
    time.sleep(0.15)
    assert len(s3.puts) == n  # nothing after stop: the marker stays the last write


def test_a_failed_write_never_stops_the_run():
    class _Down:
        calls = 0

        def put_object(self, **k):
            _Down.calls += 1
            raise OSError("throttled")

    st = ra._Status(_Down(), "res", "p/", 1)
    st.start()  # no raise
    st.sample_done()
    st.stop()
    assert _Down.calls >= 1


def test_stop_returns_only_after_a_write_in_flight():
    """A status write under way when the stage stops ends before stop() returns, so the
    _COMPLETE marker written after stop() stays the last write."""

    class _Slow:
        def __init__(self):
            self.in_flight = False
            self.puts = 0

        def put_object(self, **k):
            self.in_flight = True
            time.sleep(0.3)
            self.puts += 1
            self.in_flight = False

    ra.STATUS_INTERVAL_S = 0.01
    s3 = _Slow()
    st = ra._Status(s3, "res", "p/", 2)
    st.start()
    time.sleep(0.05)  # the thread is now mid-write (each write takes 0.3 s)
    st.stop()
    assert not s3.in_flight
    n = s3.puts
    time.sleep(0.4)
    assert s3.puts == n


def test_the_status_client_gives_up_fast_and_never_retries():
    seen = {}

    class Config:
        def __init__(self, **kw):
            seen["config"] = kw

    botocore = types.ModuleType("botocore")
    config_mod = types.ModuleType("botocore.config")
    config_mod.Config = Config
    saved = {k: sys.modules.get(k) for k in ("botocore", "botocore.config")}
    sys.modules["botocore"], sys.modules["botocore.config"] = botocore, config_mod
    saved_client = getattr(ra.boto3, "client", None)
    ra.boto3.client = lambda service, **kw: seen.setdefault("client", (service, kw))
    try:
        ra._status_client()
    finally:
        for k, v in saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
        if saved_client is None:
            del ra.boto3.client
        else:
            ra.boto3.client = saved_client
    service, kw = seen["client"]
    cfg = seen["config"]
    assert service == "s3" and isinstance(kw["config"], Config)
    assert cfg["retries"]["max_attempts"] == 1
    worst = cfg["connect_timeout"] + cfg["read_timeout"]
    assert worst <= 5 and ra.STATUS_STOP_WAIT_S >= 2 * worst


def test_a_status_client_that_cannot_be_made_never_stops_the_alignment(capsys=None):
    """Making the status file's S3 client fails: logged once, a no-op writer, no exception."""
    saved = ra._status_client

    def broken():
        raise RuntimeError("no credentials")

    ra._status_client = broken
    try:
        st = ra._start_status("res", "p/", 3)  # no raise
        st.sample_done()
        st.stop()
    finally:
        ra._status_client = saved
    assert st._s3 is None and not st._thread.is_alive()


if __name__ == "__main__":
    test_status_counts_samples_beats_and_stops()
    test_a_failed_write_never_stops_the_run()
    test_stop_returns_only_after_a_write_in_flight()
    test_the_status_client_gives_up_fast_and_never_retries()
    test_a_status_client_that_cannot_be_made_never_stops_the_alignment()
    print("ok")
