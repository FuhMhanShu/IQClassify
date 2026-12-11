"""Standard-library Python adapter for the IQClassify streaming executable.

No NumPy, pybind11 or native extension is required. The executable must be
built with IQCLASSIFY_BUILD_TOOLS=ON and available on PATH or supplied by path.
For large captures prefer classify_file/classify_sigmf to avoid copying IQ.
"""
import json
import math
from pathlib import Path
import struct
import subprocess


def _command(executable, datatype, window, overlap, standard):
    if datatype not in {"cf32_le", "cf64_le", "ci16_le"}:
        raise ValueError(f"Unsupported IQ datatype: {datatype}")
    args = [str(executable), "--format", datatype, "--window", str(window),
            "--overlap", str(overlap)]
    if standard:
        args.append("--standard")
    return args


def classify_file(path, datatype, *, executable="iqclassify_iq",
                  window=65536, overlap=32768, standard=False):
    """Classify a raw interleaved complex file; return pulse dictionaries."""
    args = _command(executable, datatype, window, overlap, standard)
    result = subprocess.run(args + [str(Path(path).resolve())],
                            capture_output=True, check=True)
    return json.loads(result.stdout)


def classify_samples(samples, *, executable="iqclassify_iq", window=65536,
                     overlap=32768, standard=False):
    """Classify an iterable of complex samples. Data is packed as cf64_le."""
    data = bytearray()
    for sample in samples:
        value = complex(sample)
        data.extend(struct.pack("<dd", value.real, value.imag))
    args = _command(executable, "cf64_le", window, overlap, standard)
    result = subprocess.run(args + ["-"], input=data, capture_output=True, check=True)
    return json.loads(result.stdout)


def classify_sigmf(meta_path, **options):
    """Read a single-capture SigMF recording and add seconds/absolute Hz.

    Supported datatypes: cf32_le, cf64_le, ci16_le. Multiple captures,
    nonzero sample starts, and nonzero offsets are rejected rather than
    silently producing incorrect frequency/time coordinates.
    """
    meta_path = Path(meta_path)
    if meta_path.suffix != ".sigmf-meta":
        raise ValueError("Expected .sigmf-meta")
    with meta_path.open(encoding="utf-8") as source:
        metadata = json.load(source)
    global_meta = metadata["global"]
    captures = metadata.get("captures", [])
    if len(captures) > 1:
        raise ValueError("Multiple SigMF captures are not yet supported")
    capture = captures[0] if captures else {}
    if (capture.get("core:sample_start", 0) != 0 or
            capture.get("core:header_bytes", 0) != 0 or
            global_meta.get("core:offset", 0) != 0 or
            global_meta.get("core:trailing_bytes", 0) != 0 or
            global_meta.get("core:num_channels", 1) != 1):
        raise ValueError("Unsupported SigMF layout")
    rate = float(global_meta["core:sample_rate"])
    if not math.isfinite(rate) or rate <= 0:
        raise ValueError("Invalid sample rate")
    center = capture.get("core:frequency")
    if center is not None:
        center = float(center)
        if not math.isfinite(center):
            raise ValueError("Invalid capture frequency")
    if global_meta.get("core:dataset") not in (None, meta_path.with_suffix(".sigmf-data").name):
        raise ValueError("Nonstandard SigMF dataset path is not supported")
    pulses = classify_file(meta_path.with_suffix(".sigmf-data"),
                           global_meta["core:datatype"], **options)
    for pulse in pulses:
        pulse["startSeconds"] = pulse["startSample"] / rate
        pulse["durationSeconds"] = pulse["numSamples"] / rate
        relative = (pulse["centerFreqNorm"] + 0.5) % 1.0 - 0.5
        pulse["relativeFrequencyHz"] = relative * rate
        pulse["bandwidthHz"] = pulse["bandwidthNorm"] * rate
        if center is not None:
            pulse["centerFrequencyHz"] = center + relative * rate
    return pulses
