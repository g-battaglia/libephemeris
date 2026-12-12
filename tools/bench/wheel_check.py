"""Provision isolated wheel environments and run the CI comparison."""

import argparse
import http.client
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import venv

from bitdiff import PROFILES
from common import (
    ASSIST_PINS, KERNEL_PINS, KERNELS, LEB_TIERS, MANIFEST, MODES, ROOT, SATELLITE_KERNEL, SCHEMA, TIERS,
    PrerequisiteError, command, digest, dump,
)


MEMORY_CASES = tuple(f"{mode}/{tier}" for mode in MODES for tier in TIERS)


def executables(path):
    windows = os.name == "nt"
    binaries = path / ("Scripts" if windows else "bin")
    suffix = ".exe" if windows else ""
    return binaries / f"python{suffix}", binaries / f"libephemeris{suffix}"


def download_pinned(path, url, expected, *, attempts=3):
    """Retry interrupted transfers; never admit incomplete or unpinned bytes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + '.partial')
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(url, timeout=120) as src, partial.open('wb') as dest:
                shutil.copyfileobj(src, dest, length=1024 * 1024)
            if digest(partial) != expected:
                raise PrerequisiteError(f'downloaded {path.name} does not match its pin')
            partial.replace(path)
            return
        except (OSError, http.client.HTTPException, PrerequisiteError):
            partial.unlink(missing_ok=True)
            if attempt + 1 == attempts:
                raise
            print(f'Retrying {path.name} ({attempt + 2}/{attempts})', flush=True)


def provision_data(options, root, data, cli, memory_mode, memory_tier):
    shutil.copyfile(ROOT / "core/data/leb2/base_core.leb2", data / "leb/base_core.leb2")
    leb_tiers = set()
    spk_tiers = set()
    if options.profile == "satellites":
        spk_tiers.add("medium")
    elif options.profile == "leb-medium":
        leb_tiers.add("medium")
    elif options.profile not in ("smoke", "leb-extended-indexed"):
        leb_tiers.update(TIERS)
        spk_tiers.update(TIERS)
    if options.linux_memory or options.linux_startup:
        if memory_mode != "skyfield":
            leb_tiers.add(memory_tier)
        if memory_mode != "leb":
            spk_tiers.add(memory_tier)
    if options.indexed_memory:
        leb_tiers.update(TIERS)
    for tier in sorted(leb_tiers):
        print(f"Provisioning the pinned LEB {tier} group", flush=True)
        subprocess.run([str(cli), "download", f"leb2-{tier}", "--data-dir", str(data),
                        "--no-progress"], cwd=root, check=True)
    downloads = []
    if options.profile == "leb-extended-indexed":
        # The release CLI's transfer deadline is too short for a 1.5 GB asset
        # on some hosted runners. Use the same release bytes with a socket
        # timeout and verify them before the offline comparison.
        manifest = json.loads(MANIFEST.read_text())["files"]
        for tier in LEB_TIERS:
            for group in ("core", "apogee", "asteroids", "exotics"):
                name = f"{tier}_{group}.leb2"
                if name != "base_core.leb2":  # staged from the checkout above
                    downloads.append((f"leb/{name}",
                                      f"https://github.com/g-battaglia/libephemeris/releases/download/data-v4/{name}",
                                      manifest[name]["sha256"]))
    for tier in sorted(spk_tiers):
        name = KERNELS[tier]
        centers = f"planet_centers_{tier}.bsp"
        downloads.extend((
            (name, f"https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/{name}", KERNEL_PINS[name]),
            (centers,
             f"https://github.com/g-battaglia/libephemeris/releases/download/data-v2rc1/{centers}",
             KERNEL_PINS[centers]),
        ))
    if options.profile == "satellites":
        downloads.append((
            SATELLITE_KERNEL,
            "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/satellites/a_old_versions/"
            f"{SATELLITE_KERNEL}",
            KERNEL_PINS[SATELLITE_KERNEL],
        ))
    if options.profile in ("full", "auto-edge"):
        downloads.extend((
            ("assist/linux_p1550p2650.440", "https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/de440/linux_p1550p2650.440", ASSIST_PINS["linux_p1550p2650.440"]),
            ("assist/sb441-n16.bsp", "https://ssd.jpl.nasa.gov/ftp/eph/small_bodies/asteroids_de441/sb441-n16.bsp", ASSIST_PINS["sb441-n16.bsp"]),
        ))
    for file_name, url, expected in downloads:
        print(f"Downloading and verifying {file_name}", flush=True)
        download_pinned(data / file_name, url, expected)


def qualifies_rotation_replay(options, comparison):
    """The pinned published baseline and stored smoke profile define the scope.

    A later candidate version must pass the same independent field-specific
    oracle; its version number is not evidence of numerical equivalence.
    """
    return (comparison in (0, 1) and options.profile == 'smoke'
            and options.reference_wheel is None and not options.candidate_shared_leb)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=PROFILES, default="smoke")
    parser.add_argument("--reference-wheel", type=lambda p: Path(p).resolve())
    parser.add_argument("--reference-commit")
    parser.add_argument("--candidate-shared-leb", action="store_true")
    parser.add_argument("--leb-reader", choices=("owned", "indexed"))
    parser.add_argument("--indexed-memory", action="store_true")
    parser.add_argument("--linux-memory", action="store_true")
    parser.add_argument("--linux-startup", action="store_true")
    parser.add_argument("--linux-memory-case", choices=MEMORY_CASES, default="leb/base")
    parser.add_argument("--output", type=Path, default=ROOT / "target/bench/wheel-check")
    options = parser.parse_args()
    if bool(options.reference_wheel) != bool(options.reference_commit):
        parser.error("--reference-wheel and --reference-commit must be supplied together")
    if (options.linux_memory or options.linux_startup or options.indexed_memory) and sys.platform != "linux":
        parser.error("memory and startup qualification need Linux")
    memory_mode, memory_tier = options.linux_memory_case.split("/")
    candidate_wheel, = (ROOT / "dist").glob("*.whl")
    with tempfile.TemporaryDirectory(prefix="ephemeris-wheel-check-") as tmp:
        root = Path(tmp)
        data = root / "data"
        (data / "leb").mkdir(parents=True)
        baseline_path = root / "baseline"
        candidate_path = root / "candidate"
        for path in (baseline_path, candidate_path):
            venv.create(path, with_pip=True)
        baseline, cli = executables(baseline_path)
        candidate, _ = executables(candidate_path)
        try:
            baseline_wheel = options.reference_wheel
            baseline_commit = options.reference_commit or "python-v4.0.0"
            if baseline_wheel is None:
                subprocess.run([str(baseline), "-m", "pip", "download", "--only-binary=:all:", "--no-deps",
                                "--dest", str(root), "libephemeris==4.0.0"], cwd=root, check=True)
                baseline_wheel, = root.glob("*.whl")
            elif not baseline_wheel.is_file():
                raise PrerequisiteError(f"reference wheel does not exist: {baseline_wheel}")
            for interpreter, wheel in ((baseline, baseline_wheel), (candidate, candidate_wheel)):
                subprocess.run([str(interpreter), "-m", "pip", "install", str(wheel), "numpy==2.4.6"],
                               cwd=root, check=True)
            # The rotation oracle is a prerequisite, not a fallback
            # installed only after strict comparison. Report unavailable ERFA
            # with the same fail-closed prerequisite receipt as other inputs.
            if qualifies_rotation_replay(options, 0):
                subprocess.run([str(baseline), '-m', 'pip', 'install', 'pyerfa==2.0.1.5'], cwd=root, check=True)
            provision_data(options, root, data, cli, memory_mode, memory_tier)
        except (PrerequisiteError, OSError, subprocess.CalledProcessError) as exc:
            options.output.mkdir(parents=True, exist_ok=True)
            report = dump({"schema": SCHEMA, "status": "missing_prerequisite", "error": str(exc)})
            (options.output / "comparison.json").write_text(report + "\n", encoding="utf-8")
            print(report, file=sys.stderr)
            return 2
        candidate_commit = command("git", "rev-parse", "HEAD")
        comparison_command = [
            sys.executable, str(ROOT / "tools/bench/bitdiff.py"), "run", "--profile", options.profile,
            "--data", str(data),
            "--baseline", str(baseline), "--baseline-wheel", str(baseline_wheel),
            "--baseline-commit", baseline_commit,
        ]
        if options.reference_wheel is not None:
            comparison_command.extend(("--baseline-build-options",
                                       "maturin build --release --locked (corrected reference)"))
        if options.leb_reader:
            comparison_command.extend(("--leb-reader", options.leb_reader))
        candidate_args = [
            *comparison_command, "--output", str(options.output.resolve()), "--candidate", str(candidate),
            "--candidate-wheel", str(candidate_wheel), "--candidate-commit", candidate_commit,
            "--candidate-build-options", "maturin build --release --locked (wheel matrix)",
        ]
        if options.candidate_shared_leb:
            candidate_args.append("--candidate-shared-leb")
        comparison = subprocess.run(candidate_args, cwd=root).returncode
        if qualifies_rotation_replay(options, comparison):
            report_path = options.output.resolve() / 'comparison.json'
            if not report_path.is_file():
                return 2
            strict_report = json.loads(report_path.read_text(encoding='utf-8'))
            if strict_report.get('status') not in ('identical', 'different'):
                return 2
            print(f"Strict bitwise result: {strict_report['status']}; "
                  f"changed requests={strict_report['differences']}", flush=True)
            # Only a completed canonical capture can pass the independent
            # field-specific oracle. Never overwrite the strict comparison.
            replay = [
                str(baseline), str(ROOT / 'tools/bench/check_rotation_capture.py'),
                '--data', str(data), '--wheel', str(baseline_wheel),
                '--candidate-wheel', str(candidate_wheel), '--baseline', str(options.output.resolve() / 'baseline.jsonl.gz'),
                '--candidate', str(options.output.resolve() / 'candidate.jsonl.gz'),
            ]
            # Keep the narrower result even when the independently qualified
            # stored-node tangent introduces additional angular-rate changes.
            for name, extra in [('rotation-qualification.json', []),
                                ('stored-frame-qualification.json', ['--stored-node-frames'])]:
                receipt = options.output.resolve() / name
                with receipt.open('w', encoding='utf-8') as stream:
                    comparison = subprocess.run([*replay, *extra], cwd=root, stdout=stream).returncode
                if comparison not in (0, 1) or not receipt.stat().st_size:
                    return 2
                if extra:
                    print(f'Required rotation and stored-node replay exit {comparison}', flush=True)
                else:
                    print(f'Rotation diagnostic left {len(json.loads(receipt.read_text())["failures"])} rows for the combined check', flush=True)
        if options.profile == "auto-edge":
            control_dir = "reference-control" if options.reference_wheel else "published-control"
            control = subprocess.run([
                *comparison_command, "--output", str(options.output.resolve() / control_dir),
                "--candidate", str(baseline), "--candidate-wheel", str(baseline_wheel),
                "--candidate-commit", baseline_commit,
            ], cwd=root).returncode
            comparison = max(comparison, control)
        if comparison:
            return comparison
        if options.candidate_shared_leb:
            lifecycle = subprocess.run([
                str(candidate), str(ROOT / "tools/bench/shared_leb_check.py"), "--data", str(data),
                "--output", str(options.output.resolve() / "shared-leb-lifecycle.json"),
            ], cwd=root)
            if lifecycle.returncode:
                return lifecycle.returncode
        if not (options.linux_memory or options.linux_startup or options.indexed_memory):
            return 0
        diagnostics = 0
        for role, interpreter, wheel, commit in (
            ("baseline", baseline, baseline_wheel, baseline_commit),
            ("candidate", candidate, candidate_wheel, candidate_commit),
        ):
            benchmark = [
                str(interpreter), str(ROOT / "tools/bench/benchmark.py"),
                "--data", str(data), "--wheel", str(wheel), "--commit", commit,
                "--mode", memory_mode, "--tier", memory_tier, "--companions",
            ]
            if options.leb_reader:
                benchmark.extend(("--leb-reader", options.leb_reader))
            if role == "candidate" and options.candidate_shared_leb and options.linux_memory_case == "leb/medium":
                benchmark.append("--shared-leb-medium")
            if options.linux_memory:
                subprocess.run([*benchmark, "--workload", "memory",
                                "--output", str(options.output.resolve() / f"{role}-memory.json")],
                               cwd=root, check=True)
            if options.linux_startup:
                for condition in ("first_use", "page_cache_warm", "page_cache_cold"):
                    startup = subprocess.run([
                        *benchmark, "--workload", "cold_start", "--cold-condition", condition,
                        "--output", str(options.output.resolve() / f"{role}-{condition}.json"),
                    ], cwd=root)
                    diagnostics = max(diagnostics, abs(startup.returncode))
        if options.indexed_memory:
            for reader in ("owned", "indexed"):
                benchmark = [
                    str(candidate), str(ROOT / "tools/bench/benchmark.py"),
                    "--data", str(data), "--wheel", str(candidate_wheel), "--commit", candidate_commit,
                    "--mode", "leb", "--workload", "memory", "--window", "1550-2650",
                    "--companions", "--leb-reader", reader,
                    "--output", str(options.output.resolve() / f"{reader}-memory.json"),
                ]
                if reader == "indexed":
                    benchmark.extend(("--indexed-cache-mib", "6"))
                subprocess.run(benchmark, cwd=root, check=True)
        return diagnostics


if __name__ == "__main__":
    raise SystemExit(main())
