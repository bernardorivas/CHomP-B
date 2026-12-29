"""Run both package probes without writing intermediate files."""

from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    # Require both consumers here. When run alone, pytest also supports a
    # development environment with just the standalone CHomP-B package.
    import CMGDB
    import DSGRN
    import chomp_b
    import pychomp

    for package in (CMGDB, DSGRN, chomp_b, pychomp):
        print(package.__name__, package.__file__, flush=True)
    data = subprocess.check_output([sys.argv[1]])
    subprocess.run([sys.executable, "-B", HERE / "probe.py"], input=data, check=True)
    subprocess.run([sys.executable, "-B", HERE / "field_check.py"], check=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This check requires Python assertions.")
    main()
