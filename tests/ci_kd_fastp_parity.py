#!/usr/bin/env python3
"""Differential parity and edge-case test suite: stock fastp v1.4.0 vs kd-fastp 0.1.0rc1."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import struct
import subprocess
import sys
import tempfile
import zlib
from pathlib import Path


def make_bgzf_bytes(raw: bytes, block_size: int = 16384, add_embedded_eof: bool = False) -> bytes:
    """Encode raw bytes into valid multi-block BGZF stream."""
    out = bytearray()
    eof_block = (
        b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00"
        b"\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
    )
    chunks = [raw[i : i + block_size] for i in range(0, len(raw), block_size)] or [b""]
    for idx, chunk in enumerate(chunks):
        comp = zlib.compressobj(6, zlib.DEFLATED, -zlib.MAX_WBITS)
        cdata = comp.compress(chunk) + comp.flush()
        crc = zlib.crc32(chunk) & 0xFFFFFFFF
        isize = len(chunk) & 0xFFFFFFFF
        bsize = 18 + len(cdata) + 8 - 1
        header = struct.pack(
            "<BBBBIBBBBHH2sHH",
            0x1F, 0x8B, 0x08, 0x04,
            0, 0, 255, 6,
            0, 0, 0, b"", 0, 0,
        )
        # Construct exact 18-byte BGZF header cleanly
        header = (
            b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
            + struct.pack("<H", bsize)
        )
        trailer = struct.pack("<II", crc, isize)
        out.extend(header)
        out.extend(cdata)
        out.extend(trailer)
        if add_embedded_eof and idx == len(chunks) // 2:
            out.extend(eof_block)
    out.extend(eof_block)
    return bytes(out)


def revcomp(seq: str) -> str:
    trans = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(trans)[::-1]


def generate_synthetic_pe(n_pairs: int = 2500, seed: int = 42) -> tuple[bytes, bytes]:
    """Generate realistic synthetic PE FASTQ with adapters, polyG, low-Q, N, overlaps, and dups."""
    rng = random.Random(seed)
    bases = "ACGT"
    adapter_r1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    adapter_r2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

    r1_lines: list[str] = []
    r2_lines: list[str] = []

    saved_pairs: list[tuple[str, str, str, str]] = []

    for i in range(n_pairs):
        if i % 17 == 0 and saved_pairs:
            # Exact duplicate pair
            s1, q1, s2, q2 = saved_pairs[i % len(saved_pairs)]
        else:
            mode = i % 10
            if mode in (0, 1, 2):
                # Short insert with overlap + read-through adapter
                frag_len = rng.randint(75, 115)
                frag = "".join(rng.choice(bases) for _ in range(frag_len))
                s1 = (frag + adapter_r1)[:150]
                s2 = (revcomp(frag) + adapter_r2)[:150]
                if len(s1) < 150:
                    s1 += "".join(rng.choice(bases) for _ in range(150 - len(s1)))
                if len(s2) < 150:
                    s2 += "".join(rng.choice(bases) for _ in range(150 - len(s2)))
                q1 = "".join(chr(33 + rng.randint(25, 40)) for _ in range(150))
                q2 = "".join(chr(33 + rng.randint(25, 40)) for _ in range(150))
                # Inject a single low-Q mismatch in overlap to test base correction
                if mode == 1:
                    pos = 40
                    q1 = q1[:pos] + "#" + q1[pos + 1 :]
                    wrong = "A" if s1[pos] != "A" else "C"
                    s1 = s1[:pos] + wrong + s1[pos + 1 :]
            elif mode == 3:
                # PolyG tail
                core1 = "".join(rng.choice(bases) for _ in range(125))
                core2 = "".join(rng.choice(bases) for _ in range(125))
                s1 = core1 + "G" * 25
                s2 = core2 + "G" * 25
                q1 = "I" * 150
                q2 = "I" * 150
            elif mode == 4:
                # Low-quality tail + low overall quality
                s1 = "".join(rng.choice(bases) for _ in range(150))
                s2 = "".join(rng.choice(bases) for _ in range(150))
                q1 = "I" * 80 + "!" * 70
                q2 = "!" * 150
            elif mode == 5:
                # Too many N bases
                s1 = "N" * 12 + "".join(rng.choice(bases) for _ in range(138))
                s2 = "".join(rng.choice(bases) for _ in range(150))
                q1 = "I" * 150
                q2 = "I" * 150
            elif mode == 6:
                # Low complexity
                s1 = "A" * 140 + "CGTACGTACG"
                s2 = "T" * 140 + "GCTAGCTAGC"
                q1 = "I" * 150
                q2 = "I" * 150
            else:
                # Normal non-overlapping pair
                s1 = "".join(rng.choice(bases) for _ in range(150))
                s2 = "".join(rng.choice(bases) for _ in range(150))
                q1 = "".join(chr(33 + rng.randint(28, 40)) for _ in range(150))
                q2 = "".join(chr(33 + rng.randint(28, 40)) for _ in range(150))
            if len(saved_pairs) < 50:
                saved_pairs.append((s1, q1, s2, q2))

        name = f"@SIM:1:1101:{1000 + i}:{2000 + i}"
        r1_lines.append(f"{name}/1\n{s1}\n+\n{q1}\n")
        r2_lines.append(f"{name}/2\n{s2}\n+\n{q2}\n")

    return "".join(r1_lines).encode("ascii"), "".join(r2_lines).encode("ascii")


def read_maybe_gz(path: Path) -> bytes:
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as fh:
            return fh.read()
    return path.read_bytes()


def normalize_json(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    data.pop("command", None)
    return data


def run_cmd(cmd: list[str], env: dict[str, str] | None = None, check: bool = True) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    if check and proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def compare_case(
    name: str,
    stock_bin: Path,
    kd_bin: Path,
    tmp: Path,
    base_args: list[str],
    out_specs: list[tuple[str, str]],
    stock_extra_args: list[str] | None = None,
    kd_extra_args: list[str] | None = None,
    kd_env_extra: dict[str, str] | None = None,
    expect_stderr_sub: str | None = None,
    multithreaded_dup_tol: float = 0.0,
) -> None:
    case_dir = tmp / name
    s_dir = case_dir / "stock"
    k_dir = case_dir / "kd"
    s_dir.mkdir(parents=True, exist_ok=True)
    k_dir.mkdir(parents=True, exist_ok=True)

    s_cmd = [str(stock_bin), *base_args, *(stock_extra_args or []), "-j", str(s_dir / "report.json"), "-h", str(s_dir / "report.html")]
    k_cmd = [str(kd_bin), *base_args, *(kd_extra_args or []), "-j", str(k_dir / "report.json"), "-h", str(k_dir / "report.html")]
    for flag, fname in out_specs:
        s_cmd.extend([flag, str(s_dir / fname)])
        k_cmd.extend([flag, str(k_dir / fname)])

    run_cmd(s_cmd)
    env = os.environ.copy()
    if kd_env_extra:
        env.update(kd_env_extra)
    k_proc = run_cmd(k_cmd, env=env)
    if expect_stderr_sub and expect_stderr_sub not in k_proc.stderr:
        raise AssertionError(f"[{name}] Missing expected stderr substring {expect_stderr_sub!r}:\n{k_proc.stderr}")

    s_json = normalize_json(s_dir / "report.json")
    k_json = normalize_json(k_dir / "report.json")
    if multithreaded_dup_tol > 0.0 and "duplication" in s_json and "duplication" in k_json:
        s_dup = float(s_json["duplication"]["rate"])
        k_dup = float(k_json["duplication"]["rate"])
        if abs(s_dup - k_dup) > multithreaded_dup_tol:
            raise AssertionError(
                f"[{name}] duplication.rate delta {abs(s_dup - k_dup):.6f} exceeds tol {multithreaded_dup_tol}: "
                f"stock={s_dup} kd={k_dup}"
            )
        s_json = dict(s_json)
        k_json = dict(k_json)
        s_json.pop("duplication", None)
        k_json.pop("duplication", None)

    if s_json != k_json:
        for key in sorted(set(s_json) | set(k_json)):
            if s_json.get(key) != k_json.get(key):
                raise AssertionError(
                    f"[{name}] JSON mismatch at key {key!r}:\n"
                    f"  stock: {str(s_json.get(key))[:400]}\n"
                    f"  kd:    {str(k_json.get(key))[:400]}"
                )
        raise AssertionError(f"[{name}] JSON mismatch")

    for _, fname in out_specs:
        s_bytes = read_maybe_gz(s_dir / fname)
        k_bytes = read_maybe_gz(k_dir / fname)
        if s_bytes != k_bytes:
            raise AssertionError(
                f"[{name}] FASTQ mismatch in {fname}: stock={len(s_bytes)} bytes vs kd={len(k_bytes)} bytes"
            )
    print(f"PASS [{name}]: 0 FASTQ diffs across {len(out_specs)} output(s), 0 JSON diffs")


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity suite for kd-fastp vs stock fastp v1.4.0")
    parser.add_argument("--stock", type=Path, required=True, help="Path to stock fastp v1.4.0 binary")
    parser.add_argument("--kd-fastp", type=Path, required=True, help="Path to kd-fastp binary")
    parser.add_argument("--fixture-dir", type=Path, default=None, help="Optional Canidae fixture dir")
    args = parser.parse_args()
    args.stock = args.stock.resolve()
    args.kd_fastp = args.kd_fastp.resolve()

    passed = 0

    # 1. Identity, doctor, and built-in C++ unit tests (including SIMD tests)
    ver = run_cmd([str(args.kd_fastp), "--version"]).stdout.strip()
    assert ver.startswith("kd-fastp 0.1.0rc1 (fastp 1.4.0)"), f"Unexpected version: {ver!r}"
    print(f"PASS [version]: {ver}")
    passed += 1

    doc = run_cmd([str(args.kd_fastp), "--doctor"]).stdout
    assert "simd_backend:" in doc and "isal_required: false" in doc, f"Unexpected doctor output:\n{doc}"
    print(f"PASS [doctor]: {' | '.join(doc.strip().splitlines())}")
    passed += 1

    ut = run_cmd([str(args.kd_fastp), "test"])
    assert "ALL PASSED" in ut.stdout, f"Unit tests failed:\n{ut.stdout}"
    print("PASS [unit_tests]: ALL PASSED")
    passed += 1

    # 2. Invalid --memory-budget rejection
    for bad in ["0", "-256M", "abc", "16M", "100ZB"]:
        proc = run_cmd([str(args.kd_fastp), "--memory-budget", bad, "-i", "missing.fq"], check=False)
        assert proc.returncode != 0, f"Invalid budget {bad!r} unexpectedly succeeded"
    print("PASS [invalid_memory_budget]: all 5 rejected with non-zero exit")
    passed += 1

    with tempfile.TemporaryDirectory(prefix="kd_fastp_parity_") as td:
        tmp = Path(td)
        r1_raw, r2_raw = generate_synthetic_pe(n_pairs=2500, seed=42)

        r1_fq = tmp / "r1.fastq"
        r2_fq = tmp / "r2.fastq"
        r1_fq.write_bytes(r1_raw)
        r2_fq.write_bytes(r2_raw)

        r1_gz = tmp / "r1.fastq.gz"
        r2_gz = tmp / "r2.fastq.gz"
        with gzip.open(r1_gz, "wb", compresslevel=4) as fh:
            fh.write(r1_raw)
        with gzip.open(r2_gz, "wb", compresslevel=4) as fh:
            fh.write(r2_raw)

        # Multi-member concatenated gzip
        half = len(r1_raw) // 2
        nl_pos = r1_raw.find(b"\n", half) + 1
        r1_multi_gz = tmp / "r1_multi.fastq.gz"
        r1_multi_gz.write_bytes(gzip.compress(r1_raw[:nl_pos]) + gzip.compress(r1_raw[nl_pos:]))

        # Multi-block BGZF with embedded EOF marker
        r1_bgzf = tmp / "r1_bgzf.fastq.gz"
        r2_bgzf = tmp / "r2_bgzf.fastq.gz"
        r1_bgzf.write_bytes(make_bgzf_bytes(r1_raw, block_size=16384, add_embedded_eof=True))
        r2_bgzf.write_bytes(make_bgzf_bytes(r2_raw, block_size=16384, add_embedded_eof=True))

        # Case 5: Single-end plain FASTQ (-w 1 exact including Bloom dup rate)
        compare_case(
            "se_plain_w1_exact", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_fq), "-w", "1"],
            [("-o", "out1.fastq")],
        )
        passed += 1

        # Case 6: Single-end gzip -> gzip (-w 4)
        compare_case(
            "se_gzip", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-w", "4"],
            [("-o", "out1.fastq.gz")],
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 7: Single-end multi-member concatenated gzip (-w 4)
        compare_case(
            "se_multimember_gzip", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_multi_gz), "-w", "4"],
            [("-o", "out1.fastq.gz")],
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 8: Paired-end gzip default (-w 1 exact including Bloom dup rate)
        compare_case(
            "pe_gzip_w1_exact", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-I", str(r2_gz), "-w", "1"],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
        )
        passed += 1

        # Case 9: Paired-end full feature suite (-w 4)
        compare_case(
            "pe_gzip_full_features", args.stock, args.kd_fastp, tmp,
            [
                "-i", str(r1_gz), "-I", str(r2_gz), "-w", "4",
                "--detect_adapter_for_pe", "--correction", "--cut_tail",
                "--trim_poly_g", "--low_complexity_filter", "--overrepresentation_analysis",
            ],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz"), ("--failed_out", "failed.fastq.gz")],
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 10: Paired-end merge mode (-w 4)
        compare_case(
            "pe_gzip_merge", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-I", str(r2_gz), "-w", "4", "--merge", "--include_unmerged"],
            [("--merged_out", "merged.fastq.gz")],
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 11: Paired-end BGZF with embedded EOF markers (-w 4)
        compare_case(
            "pe_bgzf_embedded_eof", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_bgzf), "-I", str(r2_bgzf), "-w", "4"],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 12: --memory-budget 128M (tight budget auto-caps threads to 1) vs stock -w 1 (exact!)
        compare_case(
            "pe_memory_budget_128M", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-I", str(r2_gz)],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
            stock_extra_args=["-w", "1"],
            kd_extra_args=["--memory-budget", "128M"],
            expect_stderr_sub="threads=1 (auto)",
        )
        passed += 1

        # Case 13: --memory-budget 256M with explicit -w 4 override preserved
        compare_case(
            "pe_memory_budget_256M_user_threads", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-I", str(r2_gz), "-w", "4"],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
            kd_extra_args=["--memory-budget", "256M"],
            expect_stderr_sub="threads=4 (user)",
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 14: KD_FASTP_FORCE_ZLIB=1 on gzip PE
        compare_case(
            "pe_force_zlib", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_gz), "-I", str(r2_gz), "-w", "4"],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
            kd_env_extra={"KD_FASTP_FORCE_ZLIB": "1"},
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Case 15: KD_FASTP_FORCE_ZLIB=1 on BGZF PE
        compare_case(
            "pe_bgzf_force_zlib", args.stock, args.kd_fastp, tmp,
            ["-i", str(r1_bgzf), "-I", str(r2_bgzf), "-w", "4"],
            [("-o", "out1.fastq.gz"), ("-O", "out2.fastq.gz")],
            kd_env_extra={"KD_FASTP_FORCE_ZLIB": "1"},
            multithreaded_dup_tol=0.005,
        )
        passed += 1

        # Optional local Canidae fixture suite (250k real-scale short reads)
        if args.fixture_dir is not None:
            reads_short = args.fixture_dir / "reads_short.fastq.gz"
            if reads_short.exists():
                compare_case(
                    "fixture_reads_short_se", args.stock, args.kd_fastp, tmp,
                    ["-i", str(reads_short), "-w", "4"],
                    [("-o", "out1.fastq.gz")],
                    multithreaded_dup_tol=0.001,
                )
                passed += 1
                compare_case(
                    "fixture_reads_short_budget_256M", args.stock, args.kd_fastp, tmp,
                    ["-i", str(reads_short), "-w", "4"],
                    [("-o", "out1.fastq.gz")],
                    kd_extra_args=["--memory-budget", "256M"],
                    expect_stderr_sub="[M::kd_fastp_budget]",
                    multithreaded_dup_tol=0.001,
                )
                passed += 1
                compare_case(
                    "fixture_reads_short_force_zlib", args.stock, args.kd_fastp, tmp,
                    ["-i", str(reads_short), "-w", "4"],
                    [("-o", "out1.fastq.gz")],
                    kd_env_extra={"KD_FASTP_FORCE_ZLIB": "1"},
                    multithreaded_dup_tol=0.001,
                )
                passed += 1

    print(f"\nALL {passed} kd-fastp differential parity checks PASSED with 0 diffs.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
