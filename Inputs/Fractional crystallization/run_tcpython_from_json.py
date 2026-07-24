#!/usr/bin/env python3
"""Run a TC-Python Scheil calculation from a JSON payload.

Usage: run_tcpython_from_json.py <input.json>

Reads JSON with keys:
  - unique_base: filename base to use for output (no extension)
  - composition: dict of element -> fraction
  - out_dir: output directory (optional)

Writes an Excel file `TCPython_<unique_base>.xlsx` into out_dir and prints
a JSON object to stdout with keys `out_path` and `out_filename` on success.
"""
import json
import os
import sys
from pathlib import Path


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def main():
    if len(sys.argv) < 2:
        eprint("Usage: run_tcpython_from_json.py <input.json>")
        return 2

    inpath = sys.argv[1]
    try:
        with open(inpath, 'r') as f:
            payload = json.load(f)
    except Exception as e:
        eprint(f"Failed to read input JSON {inpath}: {e}")
        return 3

    unique_base = payload.get('unique_base') or payload.get('label') or 'TCPython_AUTO'
    composition = payload.get('composition')
    out_dir = payload.get('out_dir', os.path.join(os.path.dirname(__file__), 'TCPython Outputs'))

    if composition is None:
        eprint('Missing "composition" in payload')
        return 4

    os.makedirs(out_dir, exist_ok=True)

    # Import the TCPython runner available in this interpreter
    try:
        from TCPython_Al import run_scheil_calculation_from_composition
    except Exception as e:
        eprint(f"Unable to import TCPython_Al: {e}")
        return 5

    try:
        df = run_scheil_calculation_from_composition(unique_base, composition)
    except Exception as e:
        eprint(f"Error running Scheil calculation: {e}")
        return 6

    out_filename = f"TCPython_{unique_base}.xlsx"
    out_path = os.path.join(out_dir, out_filename)
    try:
        df.to_excel(out_path, index=False)
    except Exception as e:
        eprint(f"Failed to save output Excel {out_path}: {e}")
        return 7

    # Emit result JSON to stdout
    result = {"out_path": out_path, "out_filename": out_filename, "unique_base": unique_base}
    sys.stdout.write(json.dumps(result))
    return 0


if __name__ == '__main__':
    rc = main()
    sys.exit(rc)
