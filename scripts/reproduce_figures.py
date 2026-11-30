"""Rebuild the saved IBM result figures offline, preserving the bundled material."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from verify_results import BUNDLE, PROJECTS, ROOT, source_hashes


def validate_output(path: Path) -> Path:
    path = path.resolve()
    if path == BUNDLE or BUNDLE in path.parents:
        raise ValueError("Choose an output directory outside ibm-qsp-project to preserve source records.")
    return path


def run(script: Path, *args: str, cwd: Path) -> None:
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8",
           "PYTHONDONTWRITEBYTECODE": "1"}
    subprocess.run([sys.executable, "-B", str(script), *map(str, args)],
                   cwd=cwd, env=env, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/reproduction")
    args = parser.parse_args()
    output = validate_output(args.output)
    run(ROOT / "scripts/verify_results.py", cwd=ROOT)
    before = source_hashes()
    output.mkdir(parents=True, exist_ok=True)
    exported = []
    with tempfile.TemporaryDirectory(prefix="apc_qsp_") as temporary:
        project = Path(temporary) / "ibm-qsp-project"
        shutil.copytree(BUNDLE, project, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        analysis = project / "ibm_na_odmd_redecode_qubit_jmld"
        for fmt, name in PROJECTS.items():
            source = project / name
            run(analysis / "redecode.py", "--source", source,
                "--run-dir", source / "runs/ibm_32", "--output-dir", analysis / f"results_{fmt}",
                cwd=project)
        run(analysis / "plot_three_receivers.py", cwd=project)
        run(project / "plot_hardware_figures.py", cwd=project)
        run(project / "match_timing_1x8_to_1x4.py", cwd=project)
        destinations = [(project / "rebuilt_figures", output / "figures"),
                        (analysis / "results_three_receivers_subfloats", output / "three_receivers")]
        destinations.extend((analysis / f"results_{fmt}", output / f"results_{fmt}") for fmt in PROJECTS)
        for source, destination in destinations:
            destination.mkdir(parents=True, exist_ok=True)
            for path in sorted(source.iterdir()):
                if path.is_file():
                    target = destination / path.name
                    shutil.copy2(path, target)
                    exported.append(target)
        # Original provenance records absolute paths inside the temporary copy.
        # Preserve the values and express paths relative to the recorded bundle.
        provenance_path = output / "three_receivers/provenance.json"
        provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
        provenance["source_sha256"] = {
            "ibm-qsp-project/" + Path(path).relative_to(project).as_posix(): digest
            for path, digest in provenance["source_sha256"].items()}
        provenance["path_note"] = "Paths refer to the isolated execution copy; regenerated CSVs are also exported."
        provenance_path.write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    after = source_hashes()
    if after != before:
        raise RuntimeError("Bundled material changed during reproduction")
    (output / "provenance.json").write_text(json.dumps({
        "scope": "Offline reconstruction from saved ibm_fez circuit outcomes",
        "sources_unchanged": True, "new_ibm_jobs": False, "new_simulation": False,
        "execution": "Bundled scripts ran in an isolated temporary copy using this Python interpreter.",
        "python_version": sys.version.split()[0],
        "source_sha256": before,
        "output_sha256": {p.relative_to(output).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in exported},
        "figure_note": "Reconstructed labels and values; historical timing exports may differ in pixels.",
    }, indent=2) + "\n", encoding="utf-8")
    run(ROOT / "scripts/verify_results.py", "--results", output, cwd=ROOT)
    print(f"Saved seven figure pairs, decoded tables, and provenance in {output}")


if __name__ == "__main__":
    main()
