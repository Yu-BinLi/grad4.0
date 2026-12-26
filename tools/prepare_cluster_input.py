#!/usr/bin/env python3
"""Tile a named CU J2/J1=0.5 converted 2x2 cell without changing tensor data."""
import argparse
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re
import sys

NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?"
SOURCE_NAME = re.compile(r"2x2J2=(" + NUMBER + r")D=([1-9]\d*)conv\.dat")
AXIS_NAME = re.compile(r"T([1-9]\d*)_([1-9]\d*)\.(phy|l|r|u|d)")
END_RECORD = re.compile(r"(?m)^[ \t]*\*\*\*END\*\*\*[ \t]*(?:\r?\n|$)")
EXPECTED_AXES = {"phy", "l", "r", "u", "d"}


def metadata_path(output):
    return Path(str(output) + ".metadata.json")


def one_match(pattern, text, description, flags=0):
    matches = list(re.finditer(pattern, text, flags))
    if len(matches) != 1:
        raise ValueError("Expected one {0}, found {1}".format(description, len(matches)))
    return matches[0]


def parse_tensor_records(text, D):
    """Read the existing readable real8 Tensor format; retain each original record."""
    records, start = [], 0
    for end in END_RECORD.finditer(text):
        record = text[start:end.end()]
        start = end.end()
        dtype = one_match(r"(?m)^[ \t]*Dynamic class Tensor,data type is:[ \t]*\r?\n([^\r\n]+)",
                          record, "Tensor data type").group(1)
        if re.sub(r"\s+", "", dtype).lower() != "real(kind=8)":
            raise ValueError("Only real(kind=8) Tensor records are supported")
        rank = int(one_match(r"(?m)^[ \t]*The rank of the Tensor is[ \t]*\r?\n[ \t]*(\d+)[ \t]*\r?$",
                             record, "Tensor rank").group(1))
        if rank != 5:
            raise ValueError("Expected rank 5, found {0}".format(rank))
        count = int(one_match(r"(?m)^[ \t]*The number of[ \t]+data of the Tensor is[ \t]*\r?\n"
                              r"[ \t]*(\d+)[ \t]*\r?$", record, "Tensor data count").group(1))
        data_text = one_match(r"(?ms)^[ \t]*The data of the Tensor is[ \t]*\r?\n(.*?)"
                              r"^[ \t]*\*\*\*[ \t]+Dimension Data[ \t]+\*\*\*[ \t]*\r?$",
                              record, "Tensor numeric data").group(1)
        dimension = one_match(r"(?ms)^[ \t]*\*\*\*[ \t]+Dimension Data[ \t]+\*\*\*[ \t]*\r?\n"
                              r"(.*?)^[ \t]*\*\*\*[ \t]+END[ \t]+\*\*\*[ \t]*\r?$",
                              record, "dimension section").group(1)
        one_match(r"(?m)^[ \t]*sample_flag[ \t]+T[ \t]*\r?$", dimension, "sample dimension flag")
        one_match(r"(?m)^[ \t]*nameflag[ \t]+1[ \t]*\r?$", dimension, "named dimension flag")
        shape = one_match(r"(?m)^[ \t]*leng[ \t]+(\d+)[ \t]*\r?\n([^\r\n]+)",
                          dimension, "dimension lengths")
        if int(shape.group(1)) != 5:
            raise ValueError("Dimension rank must be 5")
        dimensions = [int(token) for token in shape.group(2).split()]
        names = one_match(r"(?ms)^[ \t]*index Name are[ \t]*\r?\n(.*)\Z",
                          dimension, "axis names").group(1).split()
        if len(names) != 5 or len(dimensions) != 5:
            raise ValueError("Expected five axis names and dimensions")
        axes, sites = [], set()
        for name in names:
            parsed = AXIS_NAME.fullmatch(name)
            if not parsed:
                raise ValueError("Invalid coordinate axis label: {0}".format(name))
            sites.add((int(parsed.group(1)), int(parsed.group(2))))
            axes.append(parsed.group(3))
        if len(sites) != 1 or set(axes) != EXPECTED_AXES:
            raise ValueError("Each Tensor must have one cell name and phy/l/r/u/d exactly once")
        for axis, length in zip(axes, dimensions):
            expected = 2 if axis == "phy" else D
            if length != expected:
                raise ValueError("Axis {0} has dimension {1}; expected {2}".format(axis, length, expected))
        tokens = data_text.split()
        if count != 2 * D**4 or len(tokens) != count:
            raise ValueError("Tensor data count/dimensions disagree: declared {0}, found {1}".format(count, len(tokens)))
        for token in tokens:
            if not re.fullmatch(NUMBER, token) or not math.isfinite(float(token.replace("D", "e").replace("d", "e"))):
                raise ValueError("Nonfinite or invalid Tensor value: {0}".format(token))
        records.append({"site": next(iter(sites)), "axes": axes, "dimensions": dimensions,
                        "count": count, "text": record, "numeric_text": data_text})
    if text[start:].strip():
        raise ValueError("Truncated or trailing Tensor record")
    if not records:
        raise ValueError("No complete Tensor records found")
    return records


def prepare_input(source, D, size, output, expected_sha256=None):
    source = Path(source).expanduser().resolve()
    requested_output = Path(output).expanduser().absolute()
    if any(path.exists() or path.is_symlink() for path in (requested_output, metadata_path(requested_output))):
        raise FileExistsError("Refusing to overwrite output or metadata: {0}".format(requested_output))
    output = requested_output.resolve()
    if D < 2 or size < 4 or size % 2:
        raise ValueError("Use D>=2 and an even lattice size >=4 for the periodic 2x2 cell")
    declared = SOURCE_NAME.fullmatch(source.name)
    if not declared or Decimal(declared.group(1).replace("D", "E").replace("d", "E")) != Decimal("0.5"):
        raise ValueError("Source must explicitly identify 2x2J2=0.5D=<D>conv.dat; raw tensor/weight files are not inputs")
    source_D = int(declared.group(2))
    if source_D != D:
        raise ValueError("Source D={0} does not match requested D={1}; resizing is not supported".format(source_D, D))
    sidecar = metadata_path(output)
    if any(path.exists() or path.is_symlink() for path in (output, sidecar)):
        raise FileExistsError("Refusing to overwrite output or metadata: {0}".format(output))
    original = source.read_bytes()
    source_hash = hashlib.sha256(original).hexdigest()
    if expected_sha256 is not None:
        if not re.fullmatch(r"[0-9a-fA-F]{64}", expected_sha256) or source_hash != expected_sha256.lower():
            raise ValueError("Source SHA256 does not match the explicit catalog hash")
    records = parse_tensor_records(original.decode("ascii"), D)
    cells = {}
    for record in records:
        if record["site"] in cells:
            raise ValueError("Duplicate source cell: {0}".format(record["site"]))
        cells[record["site"]] = record
    if len(records) != 4 or set(cells) != {(1, 1), (2, 1), (1, 2), (2, 2)}:
        raise ValueError("Expected exactly cells T1_1,T2_1,T1_2,T2_2")
    tiled, mapping = [], []
    for j in range(1, size + 1):
        for i in range(1, size + 1):
            cell = ((i - 1) % 2 + 1, (j - 1) % 2 + 1)
            record = cells[cell]
            source_label = "T{0}_{1}".format(*cell)
            target_label = "T{0}_{1}".format(i, j)
            tiled.append(record["text"].replace(source_label + ".", target_label + "."))
            mapping.append({"target": [i, j], "source": list(cell), "source_label": source_label,
                            "target_label": target_label, "axis_order": record["axes"],
                            "dimensions": record["dimensions"]})
    prepared = "".join(tiled).encode("ascii")
    metadata = {
        "schema_version": 1, "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_path": str(source), "source_sha256": source_hash, "source_size": len(original),
        "source_D": source_D, "target_D": D, "source_cell_shape": [2, 2], "J2_over_J1": 0.5,
        "lattice_size": size, "output_path": str(output), "output_size": len(prepared),
        "output_sha256": hashlib.sha256(prepared).hexdigest(), "record_count": size * size,
        "source_axis_order": {"T{0}_{1}".format(*site): cells[site]["axes"] for site in sorted(cells)},
        "source_dimensions": {"T{0}_{1}".format(*site): cells[site]["dimensions"] for site in sorted(cells)},
        "write_order": "j_outer_i_inner", "native_loader_axis_order": ["phy", "l", "r", "u", "d"],
        "coordinate_convention": {"right": "j+1", "down": "i+1"},
        "numeric_transform": "none", "axis_transform": "none", "target_to_source": mapping,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    made_output, made_metadata = False, False
    try:
        with output.open("xb") as stream:
            made_output = True
            stream.write(prepared)
        with sidecar.open("x", encoding="utf-8") as stream:
            made_metadata = True
            json.dump(metadata, stream, indent=2, sort_keys=True)
            stream.write("\n")
    except Exception:
        if made_metadata:
            sidecar.unlink()
        if made_output:
            output.unlink()
        raise
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--D", type=int, required=True)
    parser.add_argument("--size", type=int, required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--source-sha256", help="optional explicit catalog SHA256")
    args = parser.parse_args()
    print(json.dumps(prepare_input(args.source, args.D, args.size, args.output, args.source_sha256),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, UnicodeError) as error:
        print("Input preparation refused: {0}".format(error), file=sys.stderr)
        sys.exit(2)
