"""End-to-end integration of CLI, JSON/CSV and SigMF Python adapter."""
import csv
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import iqclassify

EXECUTABLE = str(Path(sys.argv.pop(1)).resolve())


class AdapterTests(unittest.TestCase):
    def setUp(self):
        self.samples = [complex(.01, 0)] * 8192
        for i in range(2048, 4096):
            phase = 2 * math.pi * -.12 * i
            self.samples[i] = complex(math.cos(phase), math.sin(phase))

    def test_formats_and_sigmf(self):
        with tempfile.TemporaryDirectory() as folder:
            meta = Path(folder) / "recording.sigmf-meta"
            data = meta.with_suffix(".sigmf-data")
            for datatype, pack in {
                    "cf64_le": lambda z: struct.pack("<dd", z.real, z.imag),
                    "cf32_le": lambda z: struct.pack("<ff", z.real, z.imag),
                    "ci16_le": lambda z: struct.pack("<hh", int(30000*z.real),
                                                    int(30000*z.imag))}.items():
                data.write_bytes(b"".join(pack(z) for z in self.samples))
                meta.write_text(json.dumps({
                    "global": {"core:datatype": datatype,
                               "core:sample_rate": 1e6},
                    "captures": [{"core:sample_start": 0, "core:frequency": 100e6}]
                }), encoding="utf-8")
                result = iqclassify.classify_sigmf(meta, executable=EXECUTABLE,
                                                    standard=True)
                self.assertEqual(len(result), 1)
                pulse = result[0]
                self.assertEqual(pulse["modulation"], "Unmodulated")
                self.assertAlmostEqual(pulse["relativeFrequencyHz"], -120000, delta=1000)
                self.assertAlmostEqual(pulse["centerFrequencyHz"], 99880000, delta=1000)
                self.assertAlmostEqual(pulse["startSeconds"], .002048, delta=.0001)
                csv_result = subprocess.run([EXECUTABLE, "--format", datatype, "--csv",
                                             "--standard", str(data)],
                                            check=True, capture_output=True, text=True)
                self.assertEqual(len(list(csv.DictReader(csv_result.stdout.splitlines()))), 1)
            meta.write_text(json.dumps({
                "global": {"core:datatype": "cf32_le", "core:sample_rate": 1e6},
                "captures": [{"core:sample_start": 0}, {"core:sample_start": 512}]
            }))
            with self.assertRaises(ValueError):
                iqclassify.classify_sigmf(meta, executable=EXECUTABLE)

    def test_stdin(self):
        pulses = iqclassify.classify_samples(self.samples, executable=EXECUTABLE,
                                              standard=True)
        self.assertEqual(len(pulses), 1)
        self.assertEqual(pulses[0]["modulation"], "Unmodulated")
        self.assertEqual(iqclassify.classify_samples([], executable=EXECUTABLE), [])

    def test_invalid_input(self):
        result = subprocess.run([EXECUTABLE, "--format", "cf64_le", "-"],
                                input=b"\x00", capture_output=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    unittest.main()
