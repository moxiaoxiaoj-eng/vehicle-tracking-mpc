"""Build mpc_rollout.mexw64 with MinGW-w64."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent


def build(case_dir: Path, matlab_root: Path, compiler: str):
    case_dir = case_dir.resolve(strict=True)
    if case_dir.is_relative_to(ROOT):
        raise ValueError("Case directory must be outside the source tree.")
    source = case_dir / "src/mpc_rollout.cpp"
    target = source.with_suffix(".mexw64")
    if target.exists():
        raise FileExistsError(f"MEX file already exists: {target}")

    cxx = shutil.which(compiler)
    if not cxx:
        raise FileNotFoundError(compiler)
    cxx = Path(cxx).resolve()
    ext = matlab_root.resolve() / "extern"
    libs = ext / "lib/win64/mingw64"
    version = ext / "version/c_mexapi_version.c"
    env = os.environ.copy()
    env["PATH"] = str(cxx.parent) + os.pathsep + env.get("PATH", "")
    command = [
        cxx, "-O3", "-std=c++17", "-ffp-contract=off", "-fno-math-errno",
        "-DMATLAB_MEX_FILE", "-DMX_COMPAT_64", "-I", ext / "include",
        "-static", "-shared", "-Wl,--export-all-symbols", "-o", target,
        source, version, libs / "libmex.lib", libs / "libmx.lib",
    ]
    subprocess.run(command, check=True, cwd=case_dir, env=env)
    print(f"Built {target}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path, help="Folder from make_case.py")
    parser.add_argument("--matlab-root", type=Path, required=True, help="MATLAB installation folder")
    parser.add_argument("--cxx", default="g++", help="MinGW-w64 g++ executable")
    args = parser.parse_args()
    build(args.case_dir, args.matlab_root, args.cxx)
