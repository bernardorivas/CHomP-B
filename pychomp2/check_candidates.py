"""Build independent pychomp2 candidates and compare their graded results."""

import os
from importlib.metadata import distribution
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory

import pybind11


HERE = Path(__file__).resolve().parent


def build(source, directory, candidate):
    directory.mkdir()
    code = directory / "_chomp"
    shutil.copytree(source, code)
    if candidate != "clean":
        subprocess.run(
            ["patch", "--batch", "--fuzz=0", "-p1", "-i", str(HERE / f"{candidate}.patch")],
            cwd=directory, check=True,
        )
    extension = directory / ("_chomp" + sysconfig.get_config_var("EXT_SUFFIX"))
    subprocess.run([
        os.environ.get("CXX", "c++"), "-std=c++17", "-O1", "-fPIC", "-shared",
        "-I", str(code / "include"), "-I", pybind11.get_include(),
        "-I", sysconfig.get_path("include"), "-I", sysconfig.get_path("platinclude"),
        str(code / "chomp.cpp"), "-o", str(extension),
    ], cwd=directory, check=True)


def run_test(directory, script, *args):
    # Each process loads exactly one extension. Keep assertions enabled.
    test = shutil.copy2(HERE / script, directory)
    env = dict(os.environ, PYTHONPATH=str(directory))
    env.pop("PYTHONOPTIMIZE", None)
    return subprocess.check_output(
        [sys.executable, "-B", test, *args], cwd=directory, env=env,
    )


def main():
    package = distribution("pychomp2")
    if package.version != "1.1.2":
        raise SystemExit(f"Expected pychomp2 1.1.2, found {package.version}")
    source = package.locate_file("pychomp/_chomp")
    if not (source / "chomp.cpp").is_file():
        raise SystemExit(f"Missing bundled sources in {source}")

    with TemporaryDirectory(prefix="pychomp2-check-") as temp:
        root = Path(temp)
        for candidate in ("clean", "generic", "direct"):
            print(f"Building {candidate}", flush=True)
            directory = root / candidate
            build(source, directory, candidate)
            graded = run_test(directory, "graded_reference.py")
            if candidate == "clean":
                # The unpatched ungraded constructor can crash.
                reference = graded
                continue

            options = ["--direct"] if candidate == "direct" else []
            output = run_test(directory, "test_ungraded_cubical.py", *options)
            print(f"{candidate} {output.decode().strip()}", flush=True)
            if graded != reference:
                raise SystemExit(f"{candidate} graded results differ from the clean build")
            print(f"{candidate} matched all {len(graded.splitlines())} graded cases", flush=True)


if __name__ == "__main__":
    main()
