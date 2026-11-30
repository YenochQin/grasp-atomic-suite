"""Replay bounded MPI snapshots, including missing data and mismatched evidence."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from correlate_rmcdhf_io import correlate


class CorrelationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.trial = Path(tmp.name)
        self.raw = self.trial / "samples/samples.jsonl"
        self.raw.parent.mkdir()
        (self.raw.parent / "metadata.json").write_text('{"root_identities":{"12":30,"13":31}}')
        self.events = self.trial / "D-events.jsonl"
        with self.raw.open("wb") as f:
            for i in range(4):
                procs = []
                for rank in (0, 1):
                    pid = 12 + rank
                    procs.append({"pid": pid, "starttime_ticks": 30+rank, "environment": {"rank": str(rank)},
                                  "io": {"text": f"read_bytes: {i*1024}\n"} if i < 3 else {"errno": 13},
                                  "tasks": [{"pid": pid, "state": "D" if i == 1 and rank == 0 else "S"}]})
                if i == 1:
                    self.event = {"raw_offset": f.tell(), "utc": str(i), "rank": 0, "pid": 12, "tid": 12,
                                  "phase": "matrix_assembly", "wchan": "folio_wait_bit_common"}
                    self.events.write_text(json.dumps(self.event)+"\n")
                disk = f"8 1 sda1 1 0 {i*2} 1 3 0 {i*4} 1 4 20 {i*3000}\n"
                psi = f"some avg10=0.0 total={i*50000}\nfull avg10=0.0 total={i*10000}\n"
                sample = {"utc": str(i), "start_ns": i*2_000_000_000, "processes": procs,
                          "system": {"diskstats": {"text": disk}, "pressure/io": {"text": psi}}}
                f.write((json.dumps(sample)+"\n").encode())
        self.obs = {"D_thread_observations": 1, "samples_with_solver_D": 1, "samples": 4,
                    "bytes": self.raw.stat().st_size, "rank_evidence": {"0": {"states": {"D": 1}}, "1": {"states": {}}}}

    def test_d_and_control_windows(self):
        data = correlate(self.trial, self.obs, 2, "8:1")
        w, = data["D_windows"]
        self.assertEqual((w["D_rank_read_bytes"], w["all_ranks_mapped"], w["device_read_bytes"]), (1024, True, 1024))
        m = data["groups"]["with_D"]["metrics"]
        self.assertEqual(m["queued_ms"]["mean_queue_depth"], 1.5)
        self.assertEqual(m["host_io_some_us"]["stall_percent"], 2.5)
        self.assertEqual(data["groups"]["without_observed_D"]["metrics"]["rank_read_bytes"]["intervals"], 1)

    def test_wrong_device_and_missing_stream(self):
        self.assertIsNone(correlate(self.trial, self.obs, 2, "9:9")["D_windows"][0]["device_read_bytes"])
        self.raw.unlink()
        self.assertEqual(correlate(self.trial, self.obs, 2, None)["status"], "events_only")

    def test_rejects_mismatched_event(self):
        for key in ("raw_offset", "tid", "utc"):
            self.events.write_text(json.dumps(self.event | {key: 999})+"\n")
            with self.assertRaises(ValueError):
                correlate(self.trial, self.obs, 2, "8:1")

    def test_pid_reuse(self):
        (self.raw.parent / "metadata.json").write_text('{"root_identities":{"12":55,"13":31}}')
        with self.assertRaises(ValueError):
            correlate(self.trial, self.obs, 2, "8:1")


if __name__ == "__main__":
    unittest.main()
