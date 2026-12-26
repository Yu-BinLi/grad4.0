#!/usr/bin/env python3
"""Bind the linked executable to its compiler flags without executing it."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile


def file_sha256(path):
    checksum = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def parse_flags(flags):
    text = Path(flags).read_text(encoding='utf-8')
    config = {}
    for name in ('D', 'L', 'BASE', 'DC'):
        pattern = r'(?:^|\s)-D\s*PBC_' + name + r'\s*=\s*([0-9]+)(?=\s|$)'
        values = {int(value) for value in re.findall(pattern, text)}
        if name == 'DC' and not values:
            continue
        if len(values) != 1:
            raise ValueError('Missing or conflicting compiled PBC_' + name + ' in ' + str(flags))
        config[name] = values.pop()
        if config[name] < 1:
            raise ValueError('Compiled PBC_' + name + ' must be positive')
    config['lattice_size'] = (2 ** (config['L'] - 1)) * config['BASE']
    return config


def write_metadata(exe, flags):
    exe, flags = Path(exe).resolve(strict=True), Path(flags).resolve(strict=True)
    if not exe.is_file() or not flags.is_file():
        raise ValueError('The executable and flags must be regular files')
    if flags.stat().st_mtime_ns > exe.stat().st_mtime_ns:
        raise ValueError('Compiler flags are newer than the executable; complete the rebuild before recording metadata')
    record = parse_flags(flags)
    record.update(schema_version=1, executable_path=str(exe), executable_sha256=file_sha256(exe),
                  flags_path=str(flags), flags_sha256=file_sha256(flags))
    output = Path(str(exe) + '.build.json')
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=str(output.parent),
                                         prefix=output.name + '.', suffix='.tmp', delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(json.dumps(record, indent=2) + '\n')
        os.replace(str(temporary), str(output))
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', required=True, type=Path)
    parser.add_argument('--flags', required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        output = write_metadata(args.exe, args.flags)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(output)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
