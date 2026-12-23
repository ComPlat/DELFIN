import pytest

@pytest.mark.parametrize('name', ['gnina', 'smina'])
def test_docking_is_available_through_the_central_installer(name):
    from delfin import installer
    tool = installer.find(name)
    assert tool is not None, f'{name} has no central installer entry'
    assert tool.group == 'bio'
    assert installer.plan([name])['bio'] == [tool]


@pytest.fixture(params=['gnina', 'smina'])
def runtime(tmp_path, monkeypatch, request):
    import hashlib
    import subprocess
    from dataclasses import replace
    from pathlib import Path
    from types import SimpleNamespace
    from delfin import installer, qm_runtime
    from delfin.tools import list_steps
    from delfin.tools.bio import environments as envs, binary_releases as releases
    list_steps()
    monkeypatch.setenv('DELFIN_BIO_TOOLS_ROOT', str(tmp_path / 'bio'))
    monkeypatch.setenv('DELFIN_AUTO_INSTALL_QM_TOOLS', '1')
    envs._TRIED.clear()
    monkeypatch.setattr(releases.platform, 'system', lambda: 'Linux')
    monkeypatch.setattr(releases.platform, 'machine', lambda: 'x86_64')
    payload = b'\x7fELF\x02\x01' + b'\0' * 12 + b'\x3e\x00' + b'synthetic fixture; never executable'
    original = envs.recipe(request.param)
    item = replace(original, release=replace(original.release, size=len(payload), sha256=hashlib.sha256(payload).hexdigest()))
    monkeypatch.setitem(envs.RECIPES, item.name, item)
    state = SimpleNamespace(payload=payload, downloads=[], probes=[], mode='success', item=item,
                            binary=envs.prefix(item) / 'bin' / item.name, engine=item.name,
                            banner=item.version_banner or 'gnina v1.3.3 fixture:abc Built fixture.')
    def download(command, **kwargs):
        state.downloads.append(command)
        assert command[1:3] == ['-I', '-c']
        assert command[-3] == original.release.url
        if state.mode == 'timeout':
            raise subprocess.TimeoutExpired(command, .1)
        if state.mode == 'failed':
            return False, ['download failed']
        Path(command[-2]).write_bytes(state.payload)
        return True, []
    def probe(command, args, **kwargs):
        state.probes.append(command)
        assert args == ['--version']
        assert kwargs['allow_install'] is False
        assert Path(command).read_bytes() == payload, 'unchecked bytes reached execution'
        return subprocess.CompletedProcess(args, 0, getattr(state, 'reported_banner', state.banner), '')
    def resolve(name, *args, **kwargs):
        if name == item.name and state.binary.is_file():
            return qm_runtime.ResolvedTool(item.name, item.name, str(state.binary), 'bio_tools')
        return None
    monkeypatch.setattr(installer, '_run', download)
    monkeypatch.setattr(qm_runtime, 'run_tool', probe)
    monkeypatch.setattr(qm_runtime, 'resolve_tool', resolve)
    return state


@pytest.mark.parametrize('mode', ['success', 'hash', 'size', 'elf', 'failed', 'timeout', 'platform'])
def test_central_installer_never_executes_unverified_downloads(runtime, monkeypatch, mode):
    from delfin import installer
    from delfin.tools.bio import binary_releases as releases
    runtime.mode = mode
    if mode == 'hash': runtime.payload = runtime.payload[:-1] + b'!'
    if mode == 'size': runtime.payload = runtime.payload[:-1]
    if mode == 'elf': runtime.payload = b'bad!' + runtime.payload[4:]
    if mode == 'platform': monkeypatch.setattr(releases.platform, 'machine', lambda: 'aarch64')
    result = installer.install([runtime.engine])
    assert result['ok'] == (mode == 'success'), result
    assert bool(runtime.probes) == (mode == 'success')
    assert runtime.binary.exists() == (mode == 'success')
    assert not list(runtime.binary.parents[2].glob(runtime.engine + '-download-*'))
    if mode == 'platform': assert not runtime.downloads


def test_managed_install_reuses_and_repair_requires_ownership(runtime):
    import json
    from delfin import installer
    from delfin.tools.bio import environments as envs
    assert installer.install([runtime.engine])['ok']
    assert installer.install([runtime.engine])['ok']
    assert len(runtime.downloads) == 1
    manifest = envs.root() / (envs.prefix(runtime.item).name + '.json')
    provenance = json.loads(manifest.read_text())
    assert provenance['sha256'] == runtime.item.release.sha256
    runtime.binary.write_bytes(b'changed')
    assert not installer.install([runtime.engine])['ok']
    assert len(runtime.downloads) == 1
    assert installer.install([runtime.engine], force=True)['ok']
    assert len(runtime.downloads) == 2
    runtime.binary.write_bytes(b'changed again')
    manifest.write_text('{}')
    assert not installer.install([runtime.engine], force=True)['ok']
    assert len(runtime.downloads) == 2
    assert manifest.read_text() == '{}'


def test_failed_repair_preserves_existing_bytes(runtime):
    from delfin import installer
    assert installer.install([runtime.engine])['ok']
    runtime.binary.write_bytes(b'broken old binary')
    runtime.payload = b'bad replacement'
    assert not installer.install([runtime.engine], force=True)['ok']
    assert runtime.binary.read_bytes() == b'broken old binary'


def test_docking_preflight_provisions_then_checks_managed_bytes(runtime):
    from delfin.tools import list_steps
    step = list_steps()[runtime.engine + '_dock']
    banner = runtime.banner
    with pytest.raises(ImportError):
        step.runtime_preflight(expected_version=banner)
    assert not runtime.downloads and not runtime.probes
    assert step.runtime_preflight(expected_version=banner, _allow_install=True)['engine_version'] == banner
    assert len(runtime.downloads) == 1
    runtime.binary.write_bytes(b'corrupted after install')
    probes = len(runtime.probes)
    with pytest.raises(ValueError):
        step.runtime_preflight(expected_version=banner, _allow_install=True)
    assert len(runtime.probes) == probes
    assert len(runtime.downloads) == 1


@pytest.mark.parametrize('banner', ['gnina v9.9.9 fixture', 'unidentified build', 'gnina v1.3.3.9 fixture'])
def test_docking_cannot_download_unpinned_versions(runtime, banner):
    from delfin.tools import list_steps
    with pytest.raises(ValueError):
        list_steps()[runtime.engine + '_dock'].runtime_preflight(expected_version=banner, _allow_install=True)
    assert not runtime.downloads and not runtime.probes


def test_global_optout_blocks_docking_install(runtime, monkeypatch):
    from delfin.tools import list_steps
    monkeypatch.setenv('DELFIN_AUTO_INSTALL_QM_TOOLS', '0')
    with pytest.raises(ImportError):
        list_steps()[runtime.engine + '_dock'].runtime_preflight(expected_version=runtime.banner, _allow_install=True)
    assert not runtime.downloads


def test_existing_cluster_module_wins_over_download(runtime, monkeypatch, tmp_path):
    from delfin import qm_runtime
    from delfin.tools import list_steps
    import subprocess
    existing = tmp_path / ('cluster-' + runtime.engine)
    existing.write_text('existing cluster binary; not a managed download')
    monkeypatch.setattr(qm_runtime, 'resolve_tool', lambda name: qm_runtime.ResolvedTool(runtime.engine, runtime.engine, str(existing), 'module:chem/' + runtime.engine))
    def run(name, args, **kwargs):
        assert name == runtime.engine and args == ['--version']
        return subprocess.CompletedProcess(args, 0, runtime.banner, '')
    monkeypatch.setattr(qm_runtime, 'run_tool', run)
    result = list_steps()[runtime.engine + '_dock'].runtime_preflight(expected_version=runtime.banner, _allow_install=True)
    assert result['command'] == runtime.engine
    from delfin import installer
    repaired = installer.repair([runtime.engine])
    assert repaired['ok'] and repaired['results'][0]['action'] == 'checked'
    assert not runtime.downloads


def test_real_docking_entry_installs_once_and_records_checked_runtime(runtime, monkeypatch, tmp_path):
    import json
    import shutil
    import subprocess
    from pathlib import Path
    from delfin import qm_runtime
    from delfin.tools import run_step
    fixture = Path(__file__).resolve().parents[1] / 'examples/biomolecular_foundation'
    box = tmp_path / 'box.json'
    box.write_text(json.dumps({'center': [0, 0, 0], 'size': [10, 10, 10]}))
    probe = qm_runtime.run_tool
    commands = []
    def run(name, args, **kwargs):
        if args == ['--version']:
            return probe(name, args, **kwargs)
        commands.append(args)
        assert name == str(runtime.binary)
        root = Path(kwargs['cwd'])
        shutil.copyfile(root / args[args.index('--ligand') + 1], root / args[args.index('--out') + 1])
        return subprocess.CompletedProcess(args, 0)
    monkeypatch.setattr(qm_runtime, 'run_tool', run)
    result = run_step(runtime.engine + '_dock', receptor_file=fixture / 'receptor.pdb', ligand_file=fixture / 'reference.sdf',
                      site_file=box, expected_version=runtime.banner, seed=7,
                      work_dir=tmp_path / 'dock')
    assert result.ok, result.error
    assert len(runtime.downloads) == 1 and len(commands) == 1
    assert result.data['executable_sha256'] == runtime.item.release.sha256
    assert result.data['scientific_validation'] == 'not_performed'


def test_redirected_prefix_cannot_be_repaired(runtime, tmp_path):
    from delfin import installer
    target = tmp_path / 'foreign'
    target.mkdir()
    runtime.binary.parent.parent.parent.mkdir(parents=True)
    runtime.binary.parent.parent.symlink_to(target, target_is_directory=True)
    assert not installer.install([runtime.engine], force=True)['ok']
    assert not runtime.downloads
    assert not list(target.iterdir())


def test_public_repair_checks_the_existing_install_without_reinstalling(runtime):
    from delfin import installer
    assert installer.install([runtime.engine])['ok']
    result = installer.repair([runtime.engine])
    assert result['ok'], result
    assert result['results'][0]['action'] == 'checked'
    assert len(runtime.downloads) == 1


def test_path_discovery_cannot_bypass_managed_hash_check(runtime, monkeypatch):
    from delfin import installer, qm_runtime
    from delfin.tools import list_steps
    assert installer.install([runtime.engine])['ok']
    runtime.binary.write_bytes(b'changed managed executable on PATH')
    monkeypatch.setattr(qm_runtime, 'resolve_tool', lambda name: qm_runtime.ResolvedTool(runtime.engine, runtime.engine, str(runtime.binary), 'path'))
    probes = len(runtime.probes)
    with pytest.raises(ValueError):
        list_steps()[runtime.engine + '_dock'].runtime_preflight(expected_version=runtime.banner, _allow_install=True)
    assert len(runtime.probes) == probes


def test_manifest_write_failure_stops_before_download(runtime, monkeypatch):
    from pathlib import Path
    from delfin import installer
    from delfin.tools.bio import environments as envs
    manifest = envs.root() / (envs.prefix(runtime.item).name + '.json')
    original = Path.write_text
    def write(path, *args, **kwargs):
        if path == manifest:
            raise PermissionError('manifest is not writable')
        return original(path, *args, **kwargs)
    monkeypatch.setattr(Path, 'write_text', write)
    result = installer.install([runtime.engine])
    assert not result['ok']
    assert not runtime.downloads and not runtime.probes
    assert any('manifest is not writable' in line for row in result['results'] for line in row['lines'])


def test_a_checked_download_with_the_wrong_banner_is_not_installed(runtime):
    from delfin import installer
    runtime.reported_banner = 'Smina Oct 15 2020. Based on AutoDock Vina 1.1.2.' if runtime.engine == 'smina' else 'gnina v9.9.9'
    result = installer.install([runtime.engine])
    assert not result['ok']
    assert not runtime.binary.exists()
    assert len(runtime.downloads) == 1 and len(runtime.probes) == 1


def test_the_installer_describes_the_requested_release():
    from delfin import installer
    smina, gnina = installer.find('smina'), installer.find('gnina')
    assert '9,853,920' in smina.size
    assert 'NVIDIA' not in smina.notice
    assert '2,056,131,000' in gnina.size
    assert 'NVIDIA' in gnina.notice
