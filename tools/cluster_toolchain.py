#!/usr/bin/env python3
"""Create isolated links for cluster3's missing compiler link names."""
import argparse
from pathlib import Path
parser = argparse.ArgumentParser()
parser.add_argument('--directory', default='build/toolchain')
args = parser.parse_args()
target = Path(args.directory).resolve()
target.mkdir(parents=True, exist_ok=True)
libraries = {
    'libgfortran.so': Path('/home/apps/anaconda3/lib/libgfortran.so.5'),
    # The installed conda C++ library is present, but its linker/SONAME links are missing.
    'libstdc++.so': Path('/home/apps/anaconda3/lib/libstdc++.so.6.0.32'),
    'libstdc++.so.6': Path('/home/apps/anaconda3/lib/libstdc++.so.6.0.32'),
    'libquadmath.so': Path.home()/'installGNU/GNUinstallPATH/lib64/libquadmath.so.0.0.0',
    'libquadmath.so.0': Path.home()/'installGNU/GNUinstallPATH/lib64/libquadmath.so.0.0.0',
}
for name, source in libraries.items():
    if not source.is_file():
        raise SystemExit(f'Missing toolchain library: {source}')
    link = target/name
    if link.is_symlink() and link.resolve() == source.resolve():
        continue
    if link.exists() or link.is_symlink():
        raise SystemExit(f'Refusing to replace existing path: {link}')
    link.symlink_to(source)
print(target)
