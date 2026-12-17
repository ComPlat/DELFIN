#!/usr/bin/env bash

set -euo pipefail

# ---------------------------------------------------------------------------
# AI/ML tools installer for DELFIN.
#
# Each tool is optional — set INSTALL_<TOOL>=1 to install.
# All default to 0 (not installed) to keep the environment lean.
#
# Environment variables:
#   INSTALL_MOLFORMER            (default: 0)  MoLFormer (HuggingFace transformers)
#   INSTALL_CHEMBERTA            (default: 0)  ChemBERTa (HuggingFace transformers)
#   INSTALL_UNIMOL               (default: 0)  Uni-Mol
#   INSTALL_REINVENT             (default: 0)  REINVENT4, own environment (Python 3.12)
#   INSTALL_SYNTHEMOL            (default: 0)  SyntheMol
#   INSTALL_GEOMOL               (default: 0)  GeoMol: no package exists, only says so
#   INSTALL_TORSIONAL_DIFFUSION  (default: 0)  torsional-diffusion: no package exists, only says so
#   INSTALL_MATTERGEN            (default: 0)  MatterGen, own environment (Python 3.10)
#   INSTALL_CDVAE                (default: 0)  CDVAE, own environment (Python 3.8)
#   INSTALL_AIZYNTHFINDER        (default: 0)  AiZynthFinder, own environment (Python 3.12)
#   INSTALL_LOCALRETRO           (default: 0)  LocalRetro: no package exists, only says so
#   INSTALL_RXNMAPPER            (default: 0)  RXNMapper
#   INSTALL_DEEPCHEM             (default: 0)  DeepChem
#   INSTALL_ADMETLAB             (default: 0)  ADMETlab: a web service, only says so
#   INSTALL_MOLSIMPLIFY          (default: 0)  molSimplify
#   INSTALL_ARCHITECTOR          (default: 0)  architector
#   INSTALL_EPIC_MACE            (default: 0)  epic-MACE, in an environment of its own
#                                              (Python 3.7 + RDKit 2020.09, micromamba)
#   INSTALL_RXEMBED              (default: 0)  rxembed, own environment (Python 3.12, RDKit 2026.9)
#   INSTALL_MOLASSEMBLER         (default: 0)  Molassembler, own environment (Python 3.11)
#   INSTALL_METALLOGEN           (default: 0)  MetalloGen, own environment (Python 3.11; needs ORCA)
#   INSTALL_ORCA_MLIPS           (default: 0)  orca-mlips (ORCA ExtOpt MLIPs: AIMNet2, ORB), own
#                                              environment (Python 3.12, CUDA PyTorch)
#   INSTALL_ORCA_MLIPS_MACE      (default: 0)  orca-mlips MACE plugin (mace-torch) into that
#                                              environment; licensed, never part of INSTALL_ALL:
#                                              MACE weights are non-commercial (ASL)
#   INSTALL_ORCA_MLIPS_UMA       (default: 0)  orca-mlips UMA plugin (fairchem-core), own
#                                              environment; licensed, never part of INSTALL_ALL:
#                                              gated weights, needs your own HuggingFace login
#   INSTALL_ORCA_EXTERNAL_TOOLS  (default: 0)  orca-external-tools (ORCA ExtOpt server, AIMNet2),
#                                              own environment (Python 3.12, CUDA PyTorch)
#   INSTALL_PLOTLY               (default: 0)  plotly
#   INSTALL_ALL                  (default: 0)  Install everything
#   FORCE_REINSTALL              (default: 0)  Force reinstall
# ---------------------------------------------------------------------------

ROOT="${DELFIN_AI_TOOLS_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
LOG_DIR="${ROOT}/logs"

INSTALL_ALL="${INSTALL_ALL:-0}"
INSTALL_MOLFORMER="${INSTALL_MOLFORMER:-${INSTALL_ALL}}"
INSTALL_CHEMBERTA="${INSTALL_CHEMBERTA:-${INSTALL_ALL}}"
INSTALL_UNIMOL="${INSTALL_UNIMOL:-${INSTALL_ALL}}"
INSTALL_REINVENT="${INSTALL_REINVENT:-${INSTALL_ALL}}"
INSTALL_SYNTHEMOL="${INSTALL_SYNTHEMOL:-${INSTALL_ALL}}"
INSTALL_GEOMOL="${INSTALL_GEOMOL:-${INSTALL_ALL}}"
INSTALL_TORSIONAL_DIFFUSION="${INSTALL_TORSIONAL_DIFFUSION:-${INSTALL_ALL}}"
INSTALL_MATTERGEN="${INSTALL_MATTERGEN:-${INSTALL_ALL}}"
INSTALL_CDVAE="${INSTALL_CDVAE:-${INSTALL_ALL}}"
INSTALL_AIZYNTHFINDER="${INSTALL_AIZYNTHFINDER:-${INSTALL_ALL}}"
INSTALL_LOCALRETRO="${INSTALL_LOCALRETRO:-${INSTALL_ALL}}"
INSTALL_RXNMAPPER="${INSTALL_RXNMAPPER:-${INSTALL_ALL}}"
INSTALL_DEEPCHEM="${INSTALL_DEEPCHEM:-${INSTALL_ALL}}"
INSTALL_ADMETLAB="${INSTALL_ADMETLAB:-${INSTALL_ALL}}"
INSTALL_MOLSIMPLIFY="${INSTALL_MOLSIMPLIFY:-${INSTALL_ALL}}"
INSTALL_ARCHITECTOR="${INSTALL_ARCHITECTOR:-${INSTALL_ALL}}"
INSTALL_EPIC_MACE="${INSTALL_EPIC_MACE:-${INSTALL_ALL}}"
INSTALL_RXEMBED="${INSTALL_RXEMBED:-${INSTALL_ALL}}"
INSTALL_MOLASSEMBLER="${INSTALL_MOLASSEMBLER:-${INSTALL_ALL}}"
INSTALL_METALLOGEN="${INSTALL_METALLOGEN:-${INSTALL_ALL}}"
INSTALL_MECOBI="${INSTALL_MECOBI:-${INSTALL_ALL}}"
INSTALL_ORCA_MLIPS="${INSTALL_ORCA_MLIPS:-${INSTALL_ALL}}"
# Licensed: installed only when named, never by INSTALL_ALL.
INSTALL_ORCA_MLIPS_MACE="${INSTALL_ORCA_MLIPS_MACE:-0}"
INSTALL_ORCA_MLIPS_UMA="${INSTALL_ORCA_MLIPS_UMA:-0}"
INSTALL_ORCA_EXTERNAL_TOOLS="${INSTALL_ORCA_EXTERNAL_TOOLS:-${INSTALL_ALL}}"
INSTALL_PLOTLY="${INSTALL_PLOTLY:-${INSTALL_ALL}}"
FORCE_REINSTALL="${FORCE_REINSTALL:-0}"

log()  { printf "[ai_tools] %s\n" "$*"; }
warn() { printf "[ai_tools] WARNING: %s\n" "$*" >&2; }
die()  { printf "[ai_tools] ERROR: %s\n" "$*" >&2; exit 1; }
have() { command -v "$1" >/dev/null 2>&1; }

detect_python() {
  # The interpreter DELFIN is actually running in, when the caller says so.
  #
  # Taking the first `python` on the PATH was the default, and on a machine
  # where that is a different environment from the dashboard's -- which it
  # usually is -- every package installed here landed somewhere the dashboard
  # cannot import from. Measured: the installer chose Python 3.13 while the
  # dashboard ran 3.11, so cclib, nglview, censo, morfeus and torch were all
  # installed and all missing at the same time.
  if [[ -n "${DELFIN_PYTHON:-}" && -x "${DELFIN_PYTHON}" ]]; then
    printf "%s\n" "${DELFIN_PYTHON}"
    return 0
  fi
  if have python; then command -v python; return 0; fi
  if have python3; then command -v python3; return 0; fi
  return 1
}

python_has_module() {
  local python_bin="$1" module="$2"
  "${python_bin}" -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('${module}') else 1)" >/dev/null 2>&1
}

pip_install() {
  local python_bin="$1" label="$2" module="$3"
  shift 3
  local packages=("$@")

  if [ "${!label:-0}" != "1" ]; then
    log "${label}: skipped (${label}=0)"
    return 0
  fi

  if python_has_module "${python_bin}" "${module}" && [ "${FORCE_REINSTALL}" != "1" ]; then
    log "${label}: already installed"
    return 0
  fi

  local log_name
  log_name="$(echo "${label}" | tr '[:upper:]' '[:lower:]')_install.log"
  log "installing ${label}..."
  # One tool that pip cannot install is that tool's failure, not the run's.
  # Under pipefail it ended the whole script: REINVENT is not on PyPI, and
  # every tool after it was never tried.
  "${python_bin}" -m pip install "${packages[@]}" 2>&1 | tee -a "${LOG_DIR}/${log_name}" || true

  if python_has_module "${python_bin}" "${module}"; then
    log "${label} installed successfully"
  else
    warn "${label} installation failed — check ${LOG_DIR}/${log_name}"
  fi
}

# ---------------------------------------------------------------------------
# micromamba wherever DELFIN or the user put it; fetched when there is none.
# The shared micromamba fetcher (delfin/installers/fetch_micromamba.sh): one
# pinned release per platform, held to its SHA-256. Beside this script when
# the installer was staged into a tool directory, one level up in a checkout
# or an installed package.
micromamba_fetcher() {
  local here candidate
  here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  for candidate in "${here}/fetch_micromamba.sh" "${here}/../installers/fetch_micromamba.sh"; do
    if [ -f "${candidate}" ]; then
      printf "%s\n" "${candidate}"
      return 0
    fi
  done
  return 1
}

find_micromamba() {
  local candidate
  for candidate in "${MAMBA_EXE:-}" "$(command -v micromamba 2>/dev/null || true)" \
      "${DELFIN_QM_TOOLS_ROOT:-${HOME}/.delfin/qm_tools}/bin/micromamba" \
      "${ROOT}/bin/micromamba" "${HOME}/micromamba/bin/micromamba" "${HOME}/.local/bin/micromamba"; do
    if [ -n "${candidate}" ] && [ -x "${candidate}" ]; then
      printf "%s\n" "${candidate}"
      return 0
    fi
  done
  local fetcher
  fetcher="$(micromamba_fetcher)" || return 1
  bash "${fetcher}" "${ROOT}/bin/micromamba" >&2 || return 1
  printf "%s\n" "${ROOT}/bin/micromamba"
}

# epic-MACE (Chernyshov & Pidko, JCTC 2024; GPL-3.0) in an environment of its own.
#
# It needs Python 3.7 and RDKit 2020.09, which DELFIN cannot run in, so it is
# never installed beside DELFIN: DELFIN starts it as an external program
# (delfin/common/external_builders.py) with the interpreter of this
# environment, which it finds at ${ROOT}/.mamba_env/epic_mace/bin/python;
# DELFIN_MACE_PYTHON overrides that. The package comes from a pinned GitHub
# commit: the PyPI release 0.5.0 has only the octahedron and the square, the
# commit adds the hapto ligands and TET/SPY/TBP/SAN.
EPIC_MACE_REF="${EPIC_MACE_REF:-efb5778e715ea461f80cf3bbc752929101bd0bb3}"
EPIC_MACE_URL="${EPIC_MACE_URL:-https://github.com/EPiCs-group/epic-mace/archive/${EPIC_MACE_REF}.tar.gz}"
EPIC_MACE_CONDA_SPECS="${EPIC_MACE_CONDA_SPECS:-python=3.7 rdkit=2020.09.5 numpy pyyaml pip}"

epic_mace_python() {
  # The environment's own interpreter, untouched by DELFIN's PYTHONPATH or a
  # user site of another Python version. Nor is its pip held to DELFIN's own
  # pins (PIP_CONSTRAINT, set for DELFIN's environment by delfin.installer):
  # an environment of its own exists because those pins cannot hold the tool.
  env -u PYTHONPATH -u PIP_CONSTRAINT PYTHONNOUSERSITE=1 "$@"
}

install_epic_mace() {
  if [ "${INSTALL_EPIC_MACE}" != "1" ]; then
    log "INSTALL_EPIC_MACE: skipped (INSTALL_EPIC_MACE=0)"
    return 0
  fi
  local env_dir="${ROOT}/.mamba_env/epic_mace"
  local log_file="${LOG_DIR}/epic_mace_install.log"
  if ! env_lock_held epic_mace; then
    with_env_lock epic_mace epic-MACE install_epic_mace
    return 0
  fi
  env_recover "${env_dir}"

  if [ -x "${env_dir}/bin/python" ] \
      && epic_mace_python "${env_dir}/bin/python" -c "import mace" >/dev/null 2>&1 \
      && [ "${FORCE_REINSTALL}" != "1" ]; then
    log "epic-MACE: already installed (${env_dir}/bin/python)"
    return 0
  fi
  if env_link_refused epic-MACE "${env_dir}"; then
    return 0
  fi

  local mamba
  if ! mamba="$(find_micromamba)"; then
    ENV_FAILURES="${ENV_FAILURES} epic-MACE"
    warn "epic-MACE needs micromamba (or conda) for its Python 3.7 environment, and none was found or could be fetched."
    return 0
  fi
  # An environment that is there is replaced only by one built completely
  # beside it that imports, as in install_own_env.
  local build
  build="$(env_build_dir "${env_dir}")"
  local py="${build}/bin/python"
  if [ ! -x "${py}" ]; then
    log "creating the epic-MACE environment at ${build} with ${mamba} (${EPIC_MACE_CONDA_SPECS})..."
    if ! mamba_create "${mamba}" "${build}" "${EPIC_MACE_CONDA_SPECS}" "${log_file}"; then
      env_failed epic-MACE "${env_dir}" "${build}" \
        "its environment could not be created (micromamba did not make it with every package asked for); see ${log_file}"
      return 0
    fi
  fi
  log "installing epic-MACE ${EPIC_MACE_REF:0:8} into ${build}..."
  # Its dependencies (numpy, pyyaml, rdkit) come from conda-forge above.
  epic_mace_python "${py}" -m pip install --no-deps --no-cache-dir --force-reinstall "${EPIC_MACE_URL}" \
    2>&1 | tee -a "${log_file}" || true
  if epic_mace_python "${py}" -c "import mace" >/dev/null 2>&1; then
    env_done epic-MACE "${env_dir}" "${build}" .delfin-pins "${EPIC_MACE_CONDA_SPECS}" "" || return 0
    log "epic-MACE installed: ${env_dir}/bin/python"
    log "  DELFIN finds it there; DELFIN_MACE_PYTHON=<python> points it elsewhere."
  else
    env_failed epic-MACE "${env_dir}" "${build}" "mace does not import; see ${log_file}"
  fi
}

# rxembed, Molassembler and MetalloGen, each in an environment of its own.
#
# DELFIN starts them as external programs (delfin/common/external_builders.py,
# builds in delfin/cluster_bench/tool_workers/smiles_tools.py) with the
# interpreter of ${ROOT}/.mamba_env/<name>/bin/python; DELFIN_RXEMBED_PYTHON,
# DELFIN_MOLASSEMBLER_PYTHON and DELFIN_METALLOGEN_PYTHON override that.
# rxembed (MIT) needs Python >= 3.12 and RDKit >= 2026.9.1, newer than DELFIN's;
# it comes from a pinned GitHub commit (no PyPI release). Molassembler
# (scine-molassembler, BSD-3) is the PyPI wheel for CPython 3.11 on x86_64 Linux, held to its
# SHA-256 like the archives (no wheel for other platforms). MetalloGen (BSD-3) comes
# from a pinned GitHub commit; DELFIN runs it only with its ORCA calculator
# (GFN2-xTB through ORCA), so it needs ORCA, never Gaussian.
#
# Every version is exact: the tool itself is installed with --no-deps, its
# dependencies are named with == (rxembed: the paper benchmark's environment,
# KONKURRENZ_RXEMBED env_freeze; Molassembler: its benchmark environment), and
# every downloaded archive or wheel is held to its SHA-256 before pip sees it.
RXEMBED_REF="${RXEMBED_REF:-9c0ba5a6048bdbcba94450df5d6a68067bd250c8}"
RXEMBED_URL="${RXEMBED_URL:-https://github.com/aligfellow/rxembed/archive/${RXEMBED_REF}.tar.gz}"
RXEMBED_SHA256="${RXEMBED_SHA256:-58ad75e9f2fc652843f185540306560eba4258809ac991de10a34b297e2dfea5}"
RXEMBED_CONDA_SPECS="${RXEMBED_CONDA_SPECS:-python=3.12.16 pip}"
RXEMBED_PIP_DEPS="${RXEMBED_PIP_DEPS:-numpy==2.2.2 pillow==11.1.0 rdkit==2026.9.1 networkx==3.7 xyzgraph==1.7.0}"
MOLASSEMBLER_URL="${MOLASSEMBLER_URL:-https://files.pythonhosted.org/packages/f6/82/9c297a7368b0010dbde0a5b5e0dd5f4186cc59a7664f967b5d8e7580be3e/scine_molassembler-3.0.1-cp311-cp311-manylinux_2_28_x86_64.whl}"
MOLASSEMBLER_SHA256="${MOLASSEMBLER_SHA256:-b1035ce455ed2418d9b493fb19ebf9411eb7ac0d783ec5ed9081e838d54fec2b}"
MOLASSEMBLER_CONDA_SPECS="${MOLASSEMBLER_CONDA_SPECS:-python=3.11.18 pip}"
MOLASSEMBLER_PIP_DEPS="${MOLASSEMBLER_PIP_DEPS:-scine-utilities==10.1.0 numpy==2.4.6 scipy==1.17.1}"
METALLOGEN_REF="${METALLOGEN_REF:-fa26e2adb996ed2256e528e1c97fbc1c363c0808}"
METALLOGEN_URL="${METALLOGEN_URL:-https://github.com/kyunghoonlee777/MetalloGen/archive/${METALLOGEN_REF}.tar.gz}"
METALLOGEN_SHA256="${METALLOGEN_SHA256:-1a8a4f6a0223b7aa138b2eb0f57af4be6a84e056ed5c972bcbac2d6fdf3ab250}"
METALLOGEN_CONDA_SPECS="${METALLOGEN_CONDA_SPECS:-python=3.11.18 rdkit=2026.09.2 numpy=2.4.6 scipy=1.17.1 cclib=1.8.1 pulp=3.3.2 pip}"
METALLOGEN_PIP_DEPS="${METALLOGEN_PIP_DEPS:-}"

# MeCoBi (TheFreiLab, MIT), v0.1.1, pinned GitHub commit; its GFN2-xTB
# relaxation needs xtb inside the environment (conda-forge), beside the
# interpreter (build_complex's xtb_bin = <env>/bin/xtb). Its dependencies are
# the exact versions of MeCoBi's own lock (constraints.txt of that commit, the
# set its CI and its Docker image install): stk, stko and MCHammer (MIT), a CPU
# build of PyTorch (BSD-3) from the PyTorch index as its CI takes it, and polars
# held at 1.34 as the lock holds it (stk -> atomlite -> polars). xtb 6.7.1 is
# the version of its Docker image. Without them, MeCoBi imported and every
# build failed with "No module named 'stk'".
MECOBI_REF="${MECOBI_REF:-1e6b047ec3db}"
MECOBI_URL="${MECOBI_URL:-https://github.com/TheFreiLab/MeCoBi/archive/${MECOBI_REF}.tar.gz}"
MECOBI_SHA256="${MECOBI_SHA256:-d145868258bcabdf440e91dca435189b7f586bd3d0f55ca41fe50cccfbe28a75}"
MECOBI_CONDA_SPECS="${MECOBI_CONDA_SPECS:-python=3.12.16 xtb=6.7.1 pip}"
MECOBI_PIP_DEPS="${MECOBI_PIP_DEPS:---extra-index-url https://download.pytorch.org/whl/cpu torch==2.12.1+cpu numpy==2.4.6 pandas==3.0.3 rdkit==2026.3.3 stk==2026.1.4.0 stko==2025.12.7.1 MCHammer==2024.2.29.0 tqdm==4.68.3 polars==1.34.0 polars-runtime-32==1.34.0}"
# What a build imports (smiles_tools.run_mecobi: mecobi.pipeline, and through it
# stk, MCHammer and polars) is the check that MeCoBi is there, not "import
# mecobi", which succeeded without any of them.
MECOBI_MODULE="${MECOBI_MODULE:-mecobi.pipeline}"

sha256_of() {
  if have sha256sum; then sha256sum "$1" | awk '{print $1}'
  elif have shasum; then shasum -a 256 "$1" | awk '{print $1}'
  elif have openssl; then openssl dgst -sha256 -r "$1" | awk '{print $1}'
  else return 1
  fi
}

fetch_checked() {
  # fetch_checked URL SHA256 DEST: download, and keep DEST only when its SHA-256 is SHA256.
  local url="$1" want="$2" dest="$3" got
  rm -f "${dest}"
  if have curl; then curl -fsSL -o "${dest}" "${url}" || return 1
  elif have wget; then wget -q -O "${dest}" "${url}" || return 1
  else warn "neither curl nor wget to fetch ${url}"; return 1
  fi
  if ! got="$(sha256_of "${dest}")" || [ "${got}" != "${want}" ]; then
    warn "${url}: SHA-256 ${got:-unknown} is not the pinned ${want}; not installed"
    rm -f "${dest}"
    return 1
  fi
}

# ---------------------------------------------------------------------------
# Replacing an environment that works. An update (FORCE_REINSTALL=1 over an
# environment that is there) builds the new one beside it, at
# .mamba_env/.<name>.env-<stamp>, and swaps it in with one rename only when it
# is complete and imports; until then, and whenever it fails, the old one is
# left as it is. "micromamba create -y -p <the old prefix>" removed the old
# environment first, and offline it printed "Could not connect", exited 0 and
# created nothing: one update without a network deleted a working tool.
# After the first swap .mamba_env/<name> is a link to the directory it was
# built in (a conda environment cannot be moved: its scripts name their prefix).

#: Labels of the environments that could not be installed or updated. The run
#: exits non-zero when there are any, so an update that kept the old
#: environment is not reported as done.
ENV_FAILURES=""

env_recover() {
  # env_recover ENV_DIR: a swap interrupted between its two renames left the old
  # environment at .<name>.old-*; put it back.
  local env_dir="$1" parent name old
  if [ -e "${env_dir}" ] || [ -L "${env_dir}" ]; then
    return 0
  fi
  parent="$(dirname "${env_dir}")"; name="$(basename "${env_dir}")"
  for old in "${parent}/.${name}.old-"*; do
    if [ -d "${old}" ] && mv "${old}" "${env_dir}"; then
      warn "${name}: an interrupted update was undone; the environment it was replacing is back"
      return 0
    fi
  done
}

env_link_target() {
  # env_link_target ENV_DIR: when ENV_DIR is a link, the directory an earlier update
  # built beside it. Accepted only as a plain name in the same directory, named as
  # env_build_dir names it (.<name>.env-<YYYYmmddHHMMSS>-<pid>): no '/', not '.' or
  # '..'. Non-zero for a link to anything else -- a path, a directory of the
  # person's own --, which nothing here replaces, sweeps beside or removes.
  # Prints nothing and succeeds when ENV_DIR is not a link.
  local env_dir="$1" name target stamp
  [ -L "${env_dir}" ] || return 0
  name="$(basename "${env_dir}")"
  target="$(readlink "${env_dir}")" || return 1
  case "${target}" in
    ".${name}.env-"*) stamp="${target#".${name}.env-"}" ;;
    *) return 1 ;;
  esac
  [[ "${stamp}" =~ ^[0-9]{14}-[0-9]+$ ]] || return 1
  printf "%s\n" "${target}"
}

env_link_refused() {
  # env_link_refused LABEL ENV_DIR: true -- said and recorded -- when ENV_DIR is a
  # link env_link_target does not accept; the environment is then left as it is.
  local label="$1" env_dir="$2"
  if env_link_target "${env_dir}" >/dev/null; then
    return 1
  fi
  ENV_FAILURES="${ENV_FAILURES} ${label}"
  warn "${label}: ${env_dir} is a link to '$(readlink "${env_dir}")', not to an environment an earlier update built beside it; it is left as it is (not installed or updated). Remove the link to let DELFIN build the environment there."
  return 0
}

env_sweep() {
  # env_sweep ENV_DIR: what interrupted updates left beside ENV_DIR, except what it
  # links to. Nothing when it is a link env_link_target does not accept.
  local env_dir="$1" parent name live="" left
  parent="$(dirname "${env_dir}")"; name="$(basename "${env_dir}")"
  if [ -L "${env_dir}" ]; then
    live="$(env_link_target "${env_dir}")" || return 0
  fi
  for left in "${parent}/.${name}.env-"* "${parent}/.${name}.old-"* "${parent}/.${name}.link-"*; do
    if [ -e "${left}" ] || [ -L "${left}" ]; then
      if [ "$(basename "${left}")" != "${live}" ]; then
        rm -rf "${left}"
      fi
    fi
  done
}

env_build_dir() {
  # env_build_dir ENV_DIR: where to build. ENV_DIR itself when there is no
  # environment there; a new directory beside it when one is to be replaced.
  local env_dir="$1"
  if [ -x "${env_dir}/bin/python" ] && [ "${FORCE_REINSTALL}" = "1" ]; then
    env_sweep "${env_dir}"
    printf "%s/.%s.env-%s-%s\n" "$(dirname "${env_dir}")" "$(basename "${env_dir}")" \
      "$(date +%Y%m%d%H%M%S)" "$$"
  else
    printf "%s\n" "${env_dir}"
  fi
}

replace_path() {
  # replace_path SRC DEST: rename(2) SRC onto DEST, a link at DEST not followed
  # (GNU mv -T, BSD mv -h).
  mv -T "$1" "$2" 2>/dev/null || mv -h "$1" "$2" 2>/dev/null
}

env_swap() {
  # env_swap ENV_DIR NEW_DIR: NEW_DIR becomes ENV_DIR; the environment it replaces is removed after.
  local env_dir="$1" new="$2" parent name link old="" target
  parent="$(dirname "${env_dir}")"; name="$(basename "${env_dir}")"
  # Only a directory an earlier update built here (a plain name beside it) is
  # replaced and removed; a link to anything else is refused and left as it is.
  target="$(env_link_target "${env_dir}")" || return 1
  link="${parent}/.${name}.link-$$"
  rm -f "${link}"
  ln -s "$(basename "${new}")" "${link}" || return 1
  if [ -L "${env_dir}" ]; then
    old="${parent}/${target}"
    if ! replace_path "${link}" "${env_dir}"; then
      rm -f "${link}"
      return 1
    fi
  else
    old="${parent}/.${name}.old-$$"
    if ! mv "${env_dir}" "${old}"; then
      rm -f "${link}"
      return 1
    fi
    if ! replace_path "${link}" "${env_dir}"; then
      mv "${old}" "${env_dir}"
      rm -f "${link}"
      return 1
    fi
  fi
  if [ -n "${old}" ]; then
    rm -rf "${old}"
  fi
  return 0
}

env_failed() {
  # env_failed LABEL ENV_DIR BUILD_DIR WHY: say so, record it, and drop a half-built replacement.
  local label="$1" env_dir="$2" build="$3" why="$4"
  ENV_FAILURES="${ENV_FAILURES} ${label}"
  if [ "${build}" != "${env_dir}" ]; then
    rm -rf "${build}"
    warn "${label} update failed: ${why}; the installed environment ${env_dir} is kept as it was"
  else
    warn "${label} installation failed: ${why}"
  fi
}

env_done() {
  # env_done LABEL ENV_DIR BUILD_DIR STAMP "CONDA_SPECS" "PIP_DEPS": record the pins
  # the environment was built with in BUILD_DIR/STAMP (delfin.dashboard.tool_updates
  # compares them with the pins here) and swap a replacement in. Non-zero when
  # the swap failed; that is reported, and the old environment is kept.
  local label="$1" env_dir="$2" build="$3" stamp="$4" specs="$5" deps="$6"
  printf 'conda=%s\npip=%s\n' "${specs}" "${deps}" > "${build}/${stamp}" || true
  if [ "${build}" != "${env_dir}" ] && ! env_swap "${env_dir}" "${build}"; then
    env_failed "${label}" "${env_dir}" "${build}" "the new environment could not be put in place of the old one"
    return 1
  fi
  return 0
}

mamba_create() {
  # mamba_create MAMBA PREFIX "SPECS" LOG: create PREFIX, and say whether it is there --
  # by what is there, not by the exit code alone: offline, micromamba printed
  # "Could not connect" and exited 0. Every package asked for must be recorded
  # in PREFIX/conda-meta, and PREFIX must have its python.
  local mamba="$1" prefix="$2" specs="$3" log_file="$4" status=0 spec pkg
  # shellcheck disable=SC2086
  "${mamba}" create -y -p "${prefix}" -c conda-forge --override-channels ${specs} \
    2>&1 | tee -a "${log_file}" || status=$?
  [ "${status}" = "0" ] || return 1
  [ -x "${prefix}/bin/python" ] || return 1
  for spec in ${specs}; do
    pkg="${spec##*::}"
    pkg="${pkg%%[=<>!~]*}"
    [ -n "${pkg}" ] || continue
    compgen -G "${prefix}/conda-meta/${pkg}-[0-9]*.json" >/dev/null || return 1
  done
  return 0
}

# ---------------------------------------------------------------------------
# One lock per environment: .mamba_env/.<name>.lock, the file DELFIN's installer
# (delfin.installer.install) holds exclusively while it installs or updates an
# environment and a build holds shared (delfin.common.external_builders.env_lock).
# This script, run by hand, takes it too; run by DELFIN's installer it is told
# which locks its caller holds already (DELFIN_HELD_ENV_LOCKS) and does not wait
# on its own caller. Without flock(1) nothing is held, as before.

#: The environments whose lock this run holds, besides DELFIN_HELD_ENV_LOCKS.
ENV_LOCKS_TAKEN=""

env_lock_held() {
  # env_lock_held NAME: this run, or the process that started it, holds NAME's lock.
  case " ${DELFIN_HELD_ENV_LOCKS:-} ${ENV_LOCKS_TAKEN} " in
    *" $1 "*) return 0 ;;
  esac
  return 1
}

with_env_lock() {
  # with_env_lock NAME LABEL COMMAND...: COMMAND holding the lock of .mamba_env/NAME
  # exclusively. Taken at once or not at all: an environment in use (a build from
  # it, an install or update elsewhere), or a lock file that is a link or cannot be
  # opened, is left as it is, said and recorded.
  local name="$1" label="$2" lock taken
  shift 2
  taken="${ENV_LOCKS_TAKEN}"
  if ! have flock; then
    ENV_LOCKS_TAKEN="${ENV_LOCKS_TAKEN} ${name}"
    "$@"
    ENV_LOCKS_TAKEN="${taken}"
    return 0
  fi
  lock="${ROOT}/.mamba_env/.${name}.lock"
  mkdir -p "${ROOT}/.mamba_env" 2>/dev/null || true
  if [ -L "${lock}" ]; then
    ENV_FAILURES="${ENV_FAILURES} ${label}"
    warn "${label}: its lock file ${lock} is a symbolic link, not the lock DELFIN made; not installed or updated"
    return 0
  fi
  if [ ! -e "${lock}" ]; then
    (umask 077 && : >> "${lock}") 2>/dev/null || true
  fi
  # For reading: flock works on it, and a shared root's lock file may not be writable.
  if ! { exec 9<"${lock}"; } 2>/dev/null; then
    ENV_FAILURES="${ENV_FAILURES} ${label}"
    warn "${label}: its lock file ${lock} cannot be opened; not installed or updated"
    return 0
  fi
  if ! flock -n 9; then
    exec 9<&-
    ENV_FAILURES="${ENV_FAILURES} ${label}"
    warn "${label}: its environment is in use (a build from it, or another install or update, is running); not installed or updated -- try again when that has finished"
    return 0
  fi
  ENV_LOCKS_TAKEN="${ENV_LOCKS_TAKEN} ${name}"
  "$@"
  ENV_LOCKS_TAKEN="${taken}"
  exec 9<&-
  return 0
}

install_own_env() {
  # install_own_env SWITCH LABEL ENV_NAME MODULE "CONDA_SPECS" "PIP_DEPS" SPEC_OR_URL SHA256 [project]
  # The tool goes in with --no-deps after its exactly pinned dependencies; with a SHA256 the
  # SPEC_OR_URL is an archive that is downloaded and checked first. "project" keeps that
  # archive unpacked at ENV/project and installs the tool editable from there, for a tool
  # that reads its configs from its repository (CDVAE's conf/, MatterGen's sampling_conf/).
  # An environment that is there is replaced only by one built completely beside it
  # that imports (env_build_dir, env_done); a failure leaves it as it was.
  local switch="$1" label="$2" name="$3" module="$4" specs="$5" deps="$6" pip_spec="$7" sha="$8"
  local layout="${9:-}"
  if [ "${!switch:-0}" != "1" ]; then
    log "${switch}: skipped (${switch}=0)"
    return 0
  fi
  local env_dir="${ROOT}/.mamba_env/${name}"
  local log_file="${LOG_DIR}/${name}_install.log"
  if ! env_lock_held "${name}"; then
    with_env_lock "${name}" "${label}" install_own_env "$@"
    return 0
  fi
  env_recover "${env_dir}"

  if [ -x "${env_dir}/bin/python" ] \
      && epic_mace_python "${env_dir}/bin/python" -c "import ${module}" >/dev/null 2>&1 \
      && [ "${FORCE_REINSTALL}" != "1" ]; then
    log "${label}: already installed (${env_dir}/bin/python)"
    return 0
  fi
  if env_link_refused "${label}" "${env_dir}"; then
    return 0
  fi
  local mamba
  if ! mamba="$(find_micromamba)"; then
    ENV_FAILURES="${ENV_FAILURES} ${label}"
    warn "${label} needs micromamba (or conda) for its own environment, and none was found or could be fetched."
    return 0
  fi
  local build status=0
  build="$(env_build_dir "${env_dir}")"
  local py="${build}/bin/python"
  if [ ! -x "${py}" ]; then
    log "creating the ${label} environment at ${build} with ${mamba} (${specs})..."
    if ! mamba_create "${mamba}" "${build}" "${specs}" "${log_file}"; then
      env_failed "${label}" "${env_dir}" "${build}" \
        "its environment could not be created (micromamba did not make it with every package asked for); see ${log_file}"
      return 0
    fi
  fi
  if [ -n "${deps}" ]; then
    log "installing the pinned dependencies of ${label} (${deps})..."
    # shellcheck disable=SC2086
    epic_mace_python "${py}" -m pip install --no-cache-dir ${deps} \
      2>&1 | tee -a "${log_file}" || status=$?
    if [ "${status}" != "0" ]; then
      env_failed "${label}" "${env_dir}" "${build}" "its pinned dependencies could not be installed; see ${log_file}"
      return 0
    fi
  fi
  local target="${pip_spec}"
  if [ -n "${sha}" ]; then
    target="${build}/${name}-${sha:0:12}.tar.gz"
    # a wheel keeps its file name: pip reads the Python and platform tags from it
    case "${pip_spec}" in *.whl) target="${build}/${pip_spec##*/}" ;; esac
    if ! fetch_checked "${pip_spec}" "${sha}" "${target}"; then
      env_failed "${label}" "${env_dir}" "${build}" "the archive could not be fetched and checked; see ${log_file}"
      return 0
    fi
  fi
  if [ "${layout}" = "project" ] && [ -n "${sha}" ]; then
    local project="${build}/project"
    rm -rf "${project}"
    mkdir -p "${project}"
    if ! tar -xzf "${target}" -C "${project}" --strip-components=1 >>"${log_file}" 2>&1; then
      env_failed "${label}" "${env_dir}" "${build}" "${target} could not be unpacked; see ${log_file}"
      return 0
    fi
    target="${project}"
    log "installing ${label} (${pip_spec}) into ${build}, editable from ${project}..."
    epic_mace_python "${py}" -m pip install --no-cache-dir --no-deps --use-pep517 -e "${target}" \
      2>&1 | tee -a "${log_file}" || true
  else
    log "installing ${label} (${pip_spec}) into ${build}..."
    epic_mace_python "${py}" -m pip install --no-cache-dir --no-deps "${target}" \
      2>&1 | tee -a "${log_file}" || true
  fi
  if epic_mace_python "${py}" -c "import ${module}" >/dev/null 2>&1; then
    env_done "${label}" "${env_dir}" "${build}" .delfin-pins "${specs}" "${deps}" || return 0
    log "${label} installed: ${env_dir}/bin/python"
  else
    env_failed "${label}" "${env_dir}" "${build}" "${module} does not import; see ${log_file}"
  fi
}

install_smiles_tools() {
  install_own_env INSTALL_RXEMBED rxembed rxembed rxembed \
    "${RXEMBED_CONDA_SPECS}" "${RXEMBED_PIP_DEPS}" "${RXEMBED_URL}" "${RXEMBED_SHA256}"
  install_own_env INSTALL_MOLASSEMBLER Molassembler molassembler scine_molassembler \
    "${MOLASSEMBLER_CONDA_SPECS}" "${MOLASSEMBLER_PIP_DEPS}" "${MOLASSEMBLER_URL}" "${MOLASSEMBLER_SHA256}"
  # Its dependencies (rdkit, numpy, scipy, cclib, pulp) come pinned from conda-forge above.
  install_own_env INSTALL_METALLOGEN MetalloGen metallogen MetalloGen \
    "${METALLOGEN_CONDA_SPECS}" "${METALLOGEN_PIP_DEPS}" "${METALLOGEN_URL}" "${METALLOGEN_SHA256}"
  install_own_env INSTALL_MECOBI MeCoBi mecobi "${MECOBI_MODULE}" \
    "${MECOBI_CONDA_SPECS}" "${MECOBI_PIP_DEPS}" "${MECOBI_URL}" "${MECOBI_SHA256}"
}

# orca-mlips (MIT), the program ORCA's ExtOpt starts as ProgExt for an MLIP GOAT
# or optimisation (delfin/mlp_tools/orca_mlips.py), in an environment of its own:
# it needs a CUDA build of PyTorch, and its MLIP stacks pin numpy and friends
# beyond what DELFIN's own environment holds. Only the two plugins whose weights
# are licence-clean for any use go in: aimnet2 (MIT) and orb (Apache-2.0); the
# uma (gated) and mace (non-commercial) plugins are not installed here.
# ExtOpt names ${ROOT}/.mamba_env/orca_mlips/bin/orca-mlips-<backend> by its
# absolute path, so a compute node needs nothing on its PATH;
# DELFIN_ORCA_MLIPS_PYTHON points DELFIN at another environment.
# Every version is exact, as resolved by pip for orca-mlips[aimnet2,orb]==1.3.0:
# aimnet 0.2.6 needs nvalchemi-toolkit-ops >= 0.4.1, which orb-models 0.7 excludes,
# so orb-models is the newest release that installs beside it. The PyPI torch
# wheel is the CUDA build (it runs on the CPU where a job has no GPU).
ORCA_MLIPS_SPEC="${ORCA_MLIPS_SPEC:-orca-mlips==1.3.0}"
ORCA_MLIPS_CONDA_SPECS="${ORCA_MLIPS_CONDA_SPECS:-python=3.12.16 pip}"
ORCA_MLIPS_PIP_DEPS="${ORCA_MLIPS_PIP_DEPS:-torch==2.15.0 aimnet==0.2.6 orb-models==0.5.5 ase==3.29.0 numpy==2.4.6}"

# The two plugins whose weights are not licence-clean for any use, opt-in
# (INSTALL_ORCA_MLIPS_MACE / INSTALL_ORCA_MLIPS_UMA, never INSTALL_ALL), each
# saying its terms before anything is fetched.
# MACE goes into the environment above: mace-torch 0.3.17 needs torch>=2.5 and
# e3nn==0.4.4, and pip's resolution in that environment only adds packages
# (torch 2.15.0, numpy 2.4.6, aimnet and orb-models stay as they are).
ORCA_MLIPS_MACE_PIP_DEPS="${ORCA_MLIPS_MACE_PIP_DEPS:-mace-torch==0.3.17 e3nn==0.4.4 torch==2.15.0 numpy==2.4.6}"
# UMA has an environment of its own: fairchem-core 2.25.0 pins torch~=2.13.0 and
# e3nn>=0.5, which the torch above and MACE's e3nn==0.4.4 both exclude (pip:
# ResolutionImpossible). orca-mlips goes in with --no-deps after them, as above.
ORCA_MLIPS_UMA_CONDA_SPECS="${ORCA_MLIPS_UMA_CONDA_SPECS:-python=3.12.16 pip}"
ORCA_MLIPS_UMA_PIP_DEPS="${ORCA_MLIPS_UMA_PIP_DEPS:-torch==2.13.0 fairchem-core==2.25.0 ase==3.29.0 numpy==2.4.6}"

install_orca_mlips() {
  # The MACE plugin goes into this environment, so it is built first.
  if [ "${INSTALL_ORCA_MLIPS_MACE}" = "1" ]; then
    INSTALL_ORCA_MLIPS=1
  fi
  install_own_env INSTALL_ORCA_MLIPS orca-mlips orca_mlips orca_mlips_plugins \
    "${ORCA_MLIPS_CONDA_SPECS}" "${ORCA_MLIPS_PIP_DEPS}" "${ORCA_MLIPS_SPEC}" ""
  install_orca_mlips_mace
  install_orca_mlips_uma
}

install_orca_mlips_mace() {
  if [ "${INSTALL_ORCA_MLIPS_MACE}" != "1" ]; then
    log "INSTALL_ORCA_MLIPS_MACE: skipped (INSTALL_ORCA_MLIPS_MACE=0)"
    return 0
  fi
  if ! env_lock_held orca_mlips; then
    # pip adds to the orca-mlips environment: under its lock, as an update of it
    with_env_lock orca_mlips orca-mlips-MACE install_orca_mlips_mace
    return 0
  fi
  log "LICENCE: MACE foundation-model weights (MACE-OMOL-0, MACE-OFF, MACE-MP) are under the"
  log "LICENCE: Academic Software License -- non-commercial (academic) use only."
  log "LICENCE: See the MACE documentation, section Foundation Models (mace-docs.readthedocs.io)."
  local env_dir="${ROOT}/.mamba_env/orca_mlips"
  local py="${env_dir}/bin/python"
  local log_file="${LOG_DIR}/orca_mlips_mace_install.log"
  if [ ! -x "${py}" ]; then
    ENV_FAILURES="${ENV_FAILURES} orca-mlips-MACE"
    warn "orca-mlips MACE plugin: the orca-mlips environment (${env_dir}) is not there; see ${LOG_DIR}/orca_mlips_install.log"
    return 0
  fi
  if epic_mace_python "${py}" -c "import mace, orca_mlips_plugins" >/dev/null 2>&1 \
      && [ "${FORCE_REINSTALL}" != "1" ]; then
    log "orca-mlips MACE plugin: already installed (${py})"
    return 0
  fi
  log "installing the MACE stack of orca-mlips (${ORCA_MLIPS_MACE_PIP_DEPS}) into ${env_dir}..."
  # shellcheck disable=SC2086
  epic_mace_python "${py}" -m pip install --no-cache-dir ${ORCA_MLIPS_MACE_PIP_DEPS} \
    2>&1 | tee -a "${log_file}" || true
  if epic_mace_python "${py}" -c "import mace, orca_mlips_plugins" >/dev/null 2>&1; then
    # pip only adds to that environment, it is not rebuilt: its stamp beside the environment's own.
    printf 'conda=\npip=%s\n' "${ORCA_MLIPS_MACE_PIP_DEPS}" > "${env_dir}/.delfin-pins-orca_mlips_mace" || true
    log "orca-mlips MACE plugin installed: ${env_dir}/bin/orca-mlips-mace"
  else
    ENV_FAILURES="${ENV_FAILURES} orca-mlips-MACE"
    warn "orca-mlips MACE plugin installation failed; see ${log_file}"
  fi
}

install_orca_mlips_uma() {
  if [ "${INSTALL_ORCA_MLIPS_UMA}" != "1" ]; then
    log "INSTALL_ORCA_MLIPS_UMA: skipped (INSTALL_ORCA_MLIPS_UMA=0)"
    return 0
  fi
  log "LICENCE: UMA weights are under the FAIR Chemistry licence and gated on HuggingFace."
  log "LICENCE: They download only with YOUR OWN HuggingFace login, after you accept the model"
  log "LICENCE: terms at https://huggingface.co/facebook/UMA. Log in once with"
  log "LICENCE:   ${ROOT}/.mamba_env/orca_mlips_uma/bin/hf auth login"
  log "LICENCE: (older huggingface_hub: huggingface-cli login). DELFIN never handles the token."
  install_own_env INSTALL_ORCA_MLIPS_UMA orca-mlips-uma orca_mlips_uma "orca_mlips_plugins, fairchem.core" \
    "${ORCA_MLIPS_UMA_CONDA_SPECS}" "${ORCA_MLIPS_UMA_PIP_DEPS}" "${ORCA_MLIPS_SPEC}" ""
}

# orca-external-tools (FACCTs, GPL-3.0; github.com/faccts/orca-external-tools),
# the ExtOpt provider with a server: `oet_server aimnet2` keeps the model
# resident for a whole job and `oet_client` (ORCA's ProgExt) only forwards each
# request (its README, "Server"; ORCA 6.1 tutorial "ORCA with External
# Methods"). Installed in an environment of its own like orca-mlips, from the
# pinned release v2.1.0 held to its SHA-256 (it is not on PyPI); DELFIN starts
# its commands and never ships its code. Only the aimnet2 extra (MIT weights):
# its mace (non-commercial weights) and uma (gated weights; conflicts with
# aimnet2) extras belong in installations of their own. Every version is exact,
# as pip resolved oet[aimnet2] 2.1.0 with torch 2.15.0 (the PyPI CUDA build).
# The archive has no git metadata, so its version is told to setuptools_scm.
OET_REF="${OET_REF:-v2.1.0}"
OET_URL="${OET_URL:-https://github.com/faccts/orca-external-tools/archive/refs/tags/${OET_REF}.tar.gz}"
OET_SHA256="${OET_SHA256:-c939a392232ce418fafc4007319326328109b65ce8ecb4d2a96cac3f4d1a7492}"
OET_CONDA_SPECS="${OET_CONDA_SPECS:-python=3.12.16 pip}"
OET_PIP_DEPS="${OET_PIP_DEPS:-torch==2.15.0 aimnet==0.2.6 numpy==2.5.4 flask==3.1.3 waitress==3.0.2 requests==2.34.2 psutil==7.2.2}"

install_oet() {
  export SETUPTOOLS_SCM_PRETEND_VERSION_FOR_OET="${OET_REF#v}"
  install_own_env INSTALL_ORCA_EXTERNAL_TOOLS orca-external-tools oet oet \
    "${OET_CONDA_SPECS}" "${OET_PIP_DEPS}" "${OET_URL}" "${OET_SHA256}"
  unset SETUPTOOLS_SCM_PRETEND_VERSION_FOR_OET
}

# REINVENT4, MatterGen, CDVAE and AiZynthFinder, each in an environment of its
# own, the way rxembed is: pip cannot put any of them beside DELFIN. REINVENT4
# (Apache-2.0), MatterGen (MIT) and CDVAE (MIT) come from a pinned GitHub
# archive held to its SHA-256 (REINVENT4 and CDVAE are not on PyPI, and the
# MatterGen wheel there leaves out the sampling_conf/ it reads; MatterGen and
# CDVAE are installed editable from the unpacked archive, beside the configs
# they read). MatterGen pins a CUDA 11.8 build of torch 2.2.1 and numpy<2;
# AiZynthFinder (MIT) needs Python < 3.13 and numpy<2; CDVAE needs Python 3.8,
# torch 1.8 and torch-geometric 2.0. DELFIN finds them at
# ${ROOT}/.mamba_env/<name>/bin/python (delfin/common/external_builders.py,
# PROGRAMS); DELFIN_<NAME>_PYTHON points it elsewhere.
#
# Every version is exact, as pip resolved each tool in a clean environment of
# this Python, and the tool itself goes in with --no-deps after them. Some pins
# fill gaps in the tools' own metadata, each found by running the tool:
# REINVENT4 4.9 imports scipy without naming it; AiZynthFinder 4.4.1 (numpy<2)
# gets a pyarrow that needs numpy 2 unless it is held below 20; MatterGen's
# pytorch-lightning 2.0 imports pkg_resources, gone from setuptools 81 on; and
# CDVAE (December 2021 code) needs the torchmetrics, monty, ruamel.yaml, numpy,
# sentry-sdk and protobuf of its time, and wandb, which its default config logs to.
REINVENT_REF="${REINVENT_REF:-v4.9}"
REINVENT_URL="${REINVENT_URL:-https://github.com/MolecularAI/REINVENT4/archive/refs/tags/${REINVENT_REF}.tar.gz}"
REINVENT_SHA256="${REINVENT_SHA256:-729ebdfa934bce598fc08a5b6b0dbc13d884f14fa54cda1756d922b8581cdf5b}"
REINVENT_CONDA_SPECS="${REINVENT_CONDA_SPECS:-python=3.12.16 pip}"
REINVENT_PIP_DEPS="${REINVENT_PIP_DEPS:-torch==2.13.0 torchvision==0.28.0 tensorboard==2.22.0 rdkit==2026.9.3 numpy==2.5.5 molvs==0.1.1 xxhash==3.8.2 pydantic==2.14.4 python-dotenv==1.2.4 matplotlib==3.11.2 apted==1.0.3 mmpdb==2.1 pandas==3.1.2 polars==1.44.2 Pillow==13.0.0 PyYAML==6.0.4 psutil==7.2.2 requests==2.34.2 tqdm==4.70.1 pytest==9.2.0 pytest-mock==3.17.0 setuptools==84.2.1 scipy==1.18.1}"
AIZYNTHFINDER_SPEC="${AIZYNTHFINDER_SPEC:-aizynthfinder==4.4.1}"
AIZYNTHFINDER_CONDA_SPECS="${AIZYNTHFINDER_CONDA_SPECS:-python=3.12.16 pip}"
AIZYNTHFINDER_PIP_DEPS="${AIZYNTHFINDER_PIP_DEPS:-dask==2026.11.0 deprecated==1.3.1 ipywidgets==7.8.5 jinja2==3.1.6 jupyter==1.1.1 jupytext==1.19.8 matplotlib==3.11.2 networkx==2.8.8 notebook==6.5.7 numpy==1.26.4 onnxruntime==1.32.0 pandas==2.3.3 paretoset==1.2.5 pillow==12.3.0 rdchiral==1.1.0 rdkit==2023.9.6 reaction-utils==1.9.4 requests==2.34.2 seaborn==0.13.2 tables==3.11.1 tqdm==4.70.1 pyarrow==19.0.1}"
MATTERGEN_REF="${MATTERGEN_REF:-v1.0.3}"
MATTERGEN_URL="${MATTERGEN_URL:-https://github.com/microsoft/mattergen/archive/refs/tags/${MATTERGEN_REF}.tar.gz}"
MATTERGEN_SHA256="${MATTERGEN_SHA256:-e2f1a651f6b777346c515e746f817f0a9837ccb7586ed6482d993054b408c96b}"
MATTERGEN_CONDA_SPECS="${MATTERGEN_CONDA_SPECS:-python=3.10.22 pip}"
MATTERGEN_PIP_DEPS="${MATTERGEN_PIP_DEPS:---extra-index-url https://download.pytorch.org/whl/cu118 -f https://data.pyg.org/whl/torch-2.2.0+cu118.html torch==2.2.1+cu118 torchvision==0.17.1+cu118 torchaudio==2.2.1+cu118 torch_cluster==1.6.3+pt22cu118 torch_scatter==2.1.2+pt22cu118 torch_sparse==0.6.18+pt22cu118 torch_geometric==2.8.1 ase==3.29.0 autopep8==2.3.2 cachetools==7.3.6 contextlib2==21.6.0 emmet-core==0.85.1 fire==0.7.1 huggingface-hub==2.6.0 hydra-core==1.3.1 hydra-joblib-launcher==1.1.5 jupyterlab==4.6.7 lmdb==3.0.0 matplotlib==3.8.4 matscipy==1.1.1 mattersim==1.1.2 monty==2024.7.30 notebook==7.6.6 numpy==1.26.4 omegaconf==2.3.0 pymatgen==2024.10.29 pylint==4.1.5 pytest==9.2.0 pytorch-lightning==2.0.6 seaborn==0.13.2 setuptools==80.9.0 SMACT==3.2.0 sympy==1.14.0 tqdm==4.70.1 wandb==0.31.3}"
CDVAE_REF="${CDVAE_REF:-f857f598d6f6cca5dc1ea0582d228f12dcc2c2ea}"
CDVAE_URL="${CDVAE_URL:-https://github.com/txie-93/cdvae/archive/${CDVAE_REF}.tar.gz}"
CDVAE_SHA256="${CDVAE_SHA256:-0d2d535cce1a50787f0ea49fd2f6ed1efc69d9122e01696862f14d130246133e}"
CDVAE_CONDA_SPECS="${CDVAE_CONDA_SPECS:-python=3.8.20 pip}"
CDVAE_PIP_DEPS="${CDVAE_PIP_DEPS:--f https://download.pytorch.org/whl/torch_stable.html -f https://data.pyg.org/whl/torch-1.8.0+cu111.html torch==1.8.1+cu111 torch-scatter==2.0.8 torch-sparse==0.6.12 torch-cluster==1.5.9 torch-spline-conv==1.2.1 torch-geometric==2.0.1 pytorch-lightning==1.3.8 torchmetrics==0.5.1 hydra-core==1.1.0 hydra-joblib-launcher==1.1.5 pymatgen==2020.12.31 monty==2021.8.17 ruamel.yaml==0.17.21 numpy==1.23.5 scikit-learn==1.3.2 ase==3.22.1 smact==2.2.1 p-tqdm==1.3.3 python-dotenv==1.0.1 wandb==0.10.33 sentry-sdk==1.45.1 protobuf==3.20.3}"

install_generative_tools() {
  install_own_env INSTALL_REINVENT REINVENT4 reinvent reinvent \
    "${REINVENT_CONDA_SPECS}" "${REINVENT_PIP_DEPS}" "${REINVENT_URL}" "${REINVENT_SHA256}"
  install_own_env INSTALL_MATTERGEN MatterGen mattergen mattergen \
    "${MATTERGEN_CONDA_SPECS}" "${MATTERGEN_PIP_DEPS}" "${MATTERGEN_URL}" "${MATTERGEN_SHA256}" project
  install_own_env INSTALL_CDVAE CDVAE cdvae cdvae \
    "${CDVAE_CONDA_SPECS}" "${CDVAE_PIP_DEPS}" "${CDVAE_URL}" "${CDVAE_SHA256}" project
  cdvae_dotenv
  install_own_env INSTALL_AIZYNTHFINDER AiZynthFinder aizynthfinder aizynthfinder \
    "${AIZYNTHFINDER_CONDA_SPECS}" "${AIZYNTHFINDER_PIP_DEPS}" "${AIZYNTHFINDER_SPEC}" ""
}

# CDVAE reads PROJECT_ROOT, HYDRA_JOBS and WABDB_DIR (its spelling) from a .env
# that python-dotenv finds by walking up from the cdvae package: one at the
# environment's root names its project, and the runs and logs go beside it.
cdvae_dotenv() {
  [ "${INSTALL_CDVAE}" = "1" ] || return 0
  local env_dir="${ROOT}/.mamba_env/cdvae"
  [ -d "${env_dir}/project/conf" ] || return 0
  mkdir -p "${env_dir}/runs/hydra" "${env_dir}/runs/wandb"
  printf 'PROJECT_ROOT=%s\nHYDRA_JOBS=%s\nWABDB_DIR=%s\n' \
    "${env_dir}/project" "${env_dir}/runs/hydra" "${env_dir}/runs/wandb" > "${env_dir}/.env"
  log "CDVAE: its project (conf/, scripts/) is ${env_dir}/project, named in ${env_dir}/.env"
}

# GeoMol, torsional-diffusion and LocalRetro are repositories of training and
# sampling scripts with no package, and ADMETlab 3.0 is a web service: there is
# nothing to install. pip was asked for names no index has, which only failed.
not_packaged() {
  # not_packaged SWITCH LABEL WHERE
  local switch="$1" label="$2" where="$3"
  if [ "${!switch:-0}" != "1" ]; then
    log "${switch}: skipped (${switch}=0)"
    return 0
  fi
  log "${label}: no package exists to install (${where}); skipped"
}

# ---------------------------------------------------------------------------
main() {
  local python_bin
  python_bin="$(detect_python)" || die "python/python3 not found"
  mkdir -p "${LOG_DIR}"

  # Foundation Models (MoLFormer and ChemBERTa both use transformers)
  pip_install "${python_bin}" INSTALL_MOLFORMER  "transformers" transformers torch
  pip_install "${python_bin}" INSTALL_CHEMBERTA  "transformers" transformers torch
  pip_install "${python_bin}" INSTALL_UNIMOL     "unimol_tools" unimol_tools

  # Generative (REINVENT4), crystal generation (MatterGen, CDVAE) and
  # retrosynthesis (AiZynthFinder), each in an environment of its own
  install_generative_tools
  pip_install "${python_bin}" INSTALL_SYNTHEMOL     "synthemol"      synthemol

  # Conformers
  not_packaged INSTALL_GEOMOL GeoMol "github.com/PattanaikL/GeoMol: scripts only"
  not_packaged INSTALL_TORSIONAL_DIFFUSION torsional-diffusion "github.com/gcorso/torsional-diffusion: scripts only"

  # Retrosynthesis
  not_packaged INSTALL_LOCALRETRO LocalRetro "github.com/kaist-amsg/LocalRetro: scripts only"
  pip_install "${python_bin}" INSTALL_RXNMAPPER     "rxnmapper"      rxnmapper

  # Screening
  pip_install "${python_bin}" INSTALL_DEEPCHEM  "deepchem"   deepchem
  not_packaged INSTALL_ADMETLAB ADMETlab "admetlab3.scbdd.com: a web service"

  # Metal Complex ML
  pip_install "${python_bin}" INSTALL_MOLSIMPLIFY "molSimplify" molSimplify
  pip_install "${python_bin}" INSTALL_ARCHITECTOR "architector"  architector
  install_epic_mace
  install_smiles_tools
  install_orca_mlips
  install_oet

  # Visualization
  pip_install "${python_bin}" INSTALL_PLOTLY "plotly" plotly

  # Summary
  log "============================================"
  log "  AI tools installation summary"
  log "============================================"
  for mod_label in \
    "transformers:MoLFormer/ChemBERTa" \
    "unimol_tools:Uni-Mol" \
    "synthemol:SyntheMol" \
    "rxnmapper:RXNMapper" \
    "deepchem:DeepChem" \
    "molSimplify:molSimplify" \
    "architector:architector" \
    "plotly:plotly"; do
    local mod="${mod_label%%:*}"
    local label="${mod_label##*:}"
    if python_has_module "${python_bin}" "${mod}"; then
      printf "  %-24s %s\n" "${label}" "installed"
    else
      printf "  %-24s %s\n" "${label}" "not installed"
    fi
  done
  if [ -x "${ROOT}/.mamba_env/epic_mace/bin/python" ] \
      && epic_mace_python "${ROOT}/.mamba_env/epic_mace/bin/python" -c "import mace" >/dev/null 2>&1; then
    printf "  %-24s %s\n" "epic-MACE" "installed (own environment)"
  else
    printf "  %-24s %s\n" "epic-MACE" "not installed"
  fi
  for env_label in "rxembed:rxembed:rxembed" "molassembler:scine_molassembler:Molassembler" \
      "metallogen:MetalloGen:MetalloGen" "mecobi:${MECOBI_MODULE}:MeCoBi" "orca_mlips:orca_mlips_plugins:orca-mlips" \
      "orca_mlips:mace:orca-mlips MACE" "orca_mlips_uma:fairchem.core:orca-mlips UMA" \
      "oet:oet:orca-external-tools" "reinvent:reinvent:REINVENT4" "mattergen:mattergen:MatterGen" \
      "cdvae:cdvae:CDVAE" "aizynthfinder:aizynthfinder:AiZynthFinder"; do
    local env_name="${env_label%%:*}" rest="${env_label#*:}"
    local env_module="${rest%%:*}" env_shown="${rest#*:}"
    if [ -x "${ROOT}/.mamba_env/${env_name}/bin/python" ] \
        && epic_mace_python "${ROOT}/.mamba_env/${env_name}/bin/python" -c "import ${env_module}" >/dev/null 2>&1; then
      printf "  %-24s %s\n" "${env_shown}" "installed (own environment)"
    else
      printf "  %-24s %s\n" "${env_shown}" "not installed"
    fi
  done
  if [ -n "${ENV_FAILURES}" ]; then
    warn "not installed or not updated:${ENV_FAILURES}"
    return 1
  fi
}

main "$@"
