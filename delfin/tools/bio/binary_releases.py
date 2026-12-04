"""Pinned executable releases: isolated, checked before execution, atomically placed."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile


_DOWNLOAD = '''import sys,urllib.request
url,destination,limit=sys.argv[1:]; limit=int(limit)
with urllib.request.urlopen(url,timeout=30) as response, open(destination,'xb') as output:
    if not response.geturl().startswith('https://'):
        raise ValueError('release download must remain HTTPS')
    total=0
    while True:
        block=response.read(1024*1024)
        if not block: break
        total+=len(block)
        if total>limit: raise ValueError('release exceeds pinned size')
        output.write(block)
    if total!=limit: raise ValueError('incomplete release download')
'''


def validate_platform(item):
    release = item.release
    if (platform.system(), platform.machine()) != (release.system, release.machine):
        raise ValueError(f'{item.name}: pinned release requires {release.system}/{release.machine}')


def validate_binary(item, path: Path):
    """Never execute bytes that do not match the recorded upstream asset."""
    validate_platform(item)
    if path.is_symlink() or not path.is_file() or path.stat().st_size != item.release.size:
        raise ValueError('release binary is missing, redirected or has the wrong size')
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        header = stream.read(20)
        # ELF64 little-endian x86_64; reject another architecture before launch.
        if header[:6] != b'\x7fELF\x02\x01' or header[18:20] != b'\x3e\x00':
            raise ValueError('release is not an ELF64 x86_64 executable')
        digest.update(header)
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    if digest.hexdigest() != item.release.sha256:
        raise ValueError('release SHA-256 mismatch')


def install_release(item, *, on_line=None, timeout=1800, repair=False):
    from delfin import installer, qm_runtime
    from delfin.tools.bio.environments import root, prefix, specification, check_binary
    import fcntl
    result = {'name': item.name, 'ok': False, 'lines': []}
    ownership = None
    manifest = None
    try:
        validate_platform(item)
        directory, target = root(), prefix(item)
        directory.mkdir(parents=True, exist_ok=True)
        manifest = directory / (target.name + '.json')
        result['manifest'] = str(manifest)
        with (directory / (target.name + '.lock')).open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if target.is_symlink() or manifest.is_symlink():
                raise ValueError('redirected release prefix or ownership manifest')
            if target.parent.is_symlink():
                raise ValueError('redirected release environments directory')
            target.parent.mkdir(parents=True, exist_ok=True)
            binary = target / 'bin' / item.commands[0]
            if target.exists():
                try:
                    check_binary(item, str(binary))
                    return {**result, 'ok': True, 'lines': ['Existing checked release retained.']}
                except (ValueError, OSError, subprocess.TimeoutExpired):
                    pass
                try:
                    owned = json.loads(manifest.read_text())
                except (ValueError, OSError):
                    owned = {}
                if (not repair or not isinstance(owned, dict) or owned.get('prefix') != str(target)
                        or owned.get('specification') != specification(item)):
                    raise ValueError('explicit repair requires the matching ownership manifest')
                if not (target / 'bin').is_dir() or (target / 'bin').is_symlink():
                    raise ValueError('release bin directory is missing or redirected')
            ownership = dict(name=item.name, prefix=str(target), specification=specification(item), ok=False)
            manifest.write_text(json.dumps(ownership, indent=2))
            if on_line:
                on_line(f'{item.name} {item.version}: fetching {item.release.size} bytes into isolated prefix {target}')
            with tempfile.TemporaryDirectory(prefix=item.name + '-download-', dir=directory) as scratch:
                staged = Path(scratch) / 'release'
                (staged / 'bin').mkdir(parents=True)
                download = staged / 'bin' / item.commands[0]
                command = [sys.executable, '-I', '-c', _DOWNLOAD, item.release.url, str(download), str(item.release.size)]
                ok, lines = installer._run(command, cwd=directory, env=os.environ.copy(), on_line=on_line, timeout=timeout)
                result['lines'] = lines
                if not ok:
                    manifest.write_text(json.dumps({**ownership, 'lines': lines}, indent=2))
                    return result
                validate_binary(item, download)
                download.chmod(0o755)
                health = check_binary(item, str(download))
                if target.exists():
                    os.replace(download, binary)
                else:
                    os.replace(staged, target)
                health['binary'] = str(binary)
                manifest.write_text(json.dumps({**ownership, 'ok': True, 'health': health,
                                                'source_url': item.release.url, 'sha256': item.release.sha256,
                                                'size': item.release.size}, indent=2))
                qm_runtime.clear_resolver_cache()
                return {**result, 'ok': True, 'lines': lines + ['Pinned release verified and installed.']}
    except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
        result['lines'].append(str(exc))
        if ownership is not None and manifest is not None:
            try:
                manifest.write_text(json.dumps({**ownership, 'lines': result['lines']}, indent=2))
            except OSError as report_error:
                result['lines'].append('Cannot record installation failure: ' + str(report_error))
    return result
