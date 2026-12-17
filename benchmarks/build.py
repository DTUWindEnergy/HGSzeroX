# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Build an importable hgszerox package to benchmark (see benchmarks/README.md)."""

import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

from .suite import REPO


def git(*args: str) -> str:
    return subprocess.run(
        ['git', '-C', str(REPO), *args], check=True, capture_output=True, text=True
    ).stdout.strip()


def build(args) -> None:
    out = Path(args.out).resolve()
    if (out / 'hgszerox').exists():
        sys.exit(f'{out} already holds a build')
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        if args.worktree:
            src = REPO
            version = f'{git("describe", "--tags", "--always", "--dirty")}+worktree'
        else:
            src = tmp_path / 'src'
            src.mkdir()
            archive = tmp_path / 'src.tar'
            git('archive', '--format=tar', f'--output={archive}', args.ref)
            with tarfile.open(archive) as tar:
                tar.extractall(src, filter='data')
            version = git('describe', '--tags', '--always', args.ref)
        cmake = [
            'cmake',
            '-S',
            str(src),
            '-B',
            str(tmp_path / 'build'),
            '-DCMAKE_BUILD_TYPE=Release',
            '-DSKBUILD_PROJECT_NAME=hgszerox',
            '-DSKBUILD_PROJECT_VERSION=0.0.0',
            f'-DPython_EXECUTABLE={sys.executable}',
        ]
        subprocess.run(cmake, check=True, stdout=subprocess.DEVNULL)
        subprocess.run(
            [
                'cmake',
                '--build',
                str(tmp_path / 'build'),
                '--target',
                '_core',
                '-j',
                str(args.jobs),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        package = out / 'hgszerox'
        package.mkdir(parents=True)
        for f in (src / 'src' / 'hgszerox').iterdir():
            if f.suffix in ('.py', '.typed') and f.name != '_version.py':
                shutil.copy2(f, package)
        for f in (tmp_path / 'build').glob('_core*'):
            if f.is_file():
                shutil.copy2(f, package)
        (package / '_version.py').write_text(f'__version__ = {version!r}\n')
    print(f'Built hgszerox {version} in {out}', file=sys.stderr)
