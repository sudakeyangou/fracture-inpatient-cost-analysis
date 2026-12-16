"""Run the study analysis locally or verify the code with synthetic examples."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from scripts.paths import SOURCE_FILES


REPOSITORY = Path(__file__).resolve().parent
SCRIPTS = REPOSITORY / "scripts"
CHECKS = ("check_screening", "check_models")
ANALYSIS = (
    "profile_inputs",
    "screen_two_scopes",
    "verify_two_scopes",
    "profile_baseline",
    "verify_baseline",
    "fit_adjusted_costs",
    "verify_adjusted_costs",
    "revision_checks",
)


def run(stages, env):
    for stage in stages:
        print(f"\nRunning {stage}", flush=True)
        subprocess.run(
            [sys.executable, "-X", "utf8", str(SCRIPTS / f"{stage}.py")],
            cwd=REPOSITORY,
            env=env,
            check=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Run with synthetic data only.")
    parser.add_argument("--data-dir", type=Path, help="Directory with the three study XLS files.")
    parser.add_argument(
        "--run-dir", type=Path, help="Empty directory for local intermediate files and results."
    )
    parser.add_argument(
        "--figures", action="store_true", help="Also generate the two cost figures."
    )
    args = parser.parse_args()
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    env["PYTHONUTF8"] = "1"
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("OMP_NUM_THREADS", "2")

    if args.check:
        if args.data_dir or args.run_dir or args.figures:
            parser.error("Use --check by itself for the synthetic checks.")
        run(CHECKS, env)
        return

    if args.data_dir is None or args.run_dir is None:
        parser.error("Provide both --data-dir and --run-dir, or use --check.")
    data = args.data_dir.resolve()
    output = args.run_dir.resolve()
    if data.is_relative_to(REPOSITORY) or output.is_relative_to(REPOSITORY):
        parser.error("Keep the hospital input and output directories outside the code checkout.")
    missing = [name for name in SOURCE_FILES if not (data / name).is_file()]
    if missing:
        parser.error("Missing XLS files: " + ", ".join(missing))
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        parser.error("Choose a new or empty --run-dir to keep prior results intact.")
    output.mkdir(parents=True, exist_ok=True)
    env.update(FRACTURE_DATA_DIR=str(data), FRACTURE_RUN_DIR=str(output))
    stages = (*CHECKS, *ANALYSIS, "plot_costs") if args.figures else (*CHECKS, *ANALYSIS)
    run(stages, env)
    print(f"\nComplete. Results are in {output / 'results'}.")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        raise SystemExit(exc.returncode) from None
