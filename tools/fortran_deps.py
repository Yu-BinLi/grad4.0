#!/usr/bin/env python3
"""Generate local Fortran USE dependencies; ignore external modules."""
import argparse
import pathlib
import re
parser = argparse.ArgumentParser()
parser.add_argument('--objdir', required=True)
parser.add_argument('sources', nargs='+')
args = parser.parse_args()
modules, uses = {}, {}
for filename in args.sources:
    source = pathlib.Path(filename)
    text = source.read_text(encoding='utf-8')
    obj = f'{args.objdir}/{source.with_suffix(".o").as_posix()}'
    for name in re.findall(r'^\s*module\s+(?!procedure\b|function\b|subroutine\b)(\w+)', text, re.I|re.M):
        modules[name.lower()] = obj
    uses[obj] = re.findall(r'^\s*use\s+(?:,\s*(?:non_)?intrinsic\s*::\s*)?(\w+)', text, re.I|re.M)
for obj, dependencies in uses.items():
    local = sorted({modules[name.lower()] for name in dependencies if name.lower() in modules} - {obj})
    if local:
        print(f'{obj}: {" ".join(local)}')
