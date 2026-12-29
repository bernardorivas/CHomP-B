"""Verify the standalone source distributions against the shared C++ headers."""

import argparse
from pathlib import Path
import shutil


root = Path(__file__).resolve().parents[1]
source = root / "include/chomp_b"


def copies(dsgrn, cmgdb):
    for name in ("Components.h", "Grading.h", "Order.h", "Homology.h",
                 "Connection.h", "Matching.h", "RookGrid.h", "RookMatching.h"):
        yield source / name, dsgrn / "src/DSGRN/_dsgrn/include/chomp_b" / name
    yield source / "Components.h", cmgdb / "src/CMGDB/_cmgdb/include/chomp_b/Components.h"
    yield root / "LICENSE", cmgdb / "licenses/chomp-b-LICENSE"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dsgrn", type=Path, default=root.parent / "DSGRN")
    parser.add_argument("--cmgdb", type=Path, default=root.parent / "CMGDB")
    parser.add_argument("--update", action="store_true", help="Replace only the listed vendored copies.")
    args = parser.parse_args()
    for path in (args.dsgrn, args.cmgdb):
        if not (path / "CMakeLists.txt").is_file():
            parser.error(f"Missing source checkout at {path}")
    failures = 0
    for src, dst in copies(args.dsgrn, args.cmgdb):
        if dst.is_file() and src.read_bytes() == dst.read_bytes():
            continue
        if args.update:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
            print("Updated", dst)
        else:
            print("Missing or different", dst)
            failures += 1
    if failures:
        raise SystemExit(1)
    print("All vendored files match.")


if __name__ == "__main__":
    main()
