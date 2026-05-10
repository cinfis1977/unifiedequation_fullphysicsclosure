#!/usr/bin/env python3
import argparse
import json
from pathlib import Path

def main():
    ap = argparse.ArgumentParser(description="Inspect HDF5 tree and compound dataset fields.")
    ap.add_argument("--h5", required=True, help="Path to HDF5 file")
    ap.add_argument("--out_json", default=None, help="Optional path to write JSON report")
    args = ap.parse_args()

    import h5py
    import numpy as np

    report = {"file": str(Path(args.h5).resolve()), "groups": [], "datasets": []}

    with h5py.File(args.h5, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Group):
                report["groups"].append(name)
            elif isinstance(obj, h5py.Dataset):
                item = {
                    "path": name,
                    "shape": list(obj.shape),
                    "dtype": str(obj.dtype),
                    "ndim": obj.ndim,
                }
                if obj.dtype.names:
                    item["fields"] = list(obj.dtype.names)
                report["datasets"].append(item)
        f.visititems(visit)

    print("=== GROUPS ===")
    for g in report["groups"]:
        print(g)

    print("\n=== DATASETS ===")
    for ds in report["datasets"]:
        print(f"- {ds['path']}  shape={ds['shape']}  dtype={ds['dtype']}")
        if "fields" in ds:
            print("  fields:", ", ".join(ds["fields"]))

    if args.out_json:
        Path(args.out_json).write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"\n[OK] wrote: {args.out_json}")

if __name__ == "__main__":
    main()
