#!/usr/bin/env bash

set -euo pipefail

# Where the tools go. Beside this script unless told otherwise -- and it was
# never told otherwise, which is the whole of the problem: the Settings tab
# ran a staged copy and filled the user's own directory, the Submit tab ran
# the packaged copy and filled the package, and only one of the two was being
# searched. A user pressed Install, the tools arrived, and they were reported
# missing. Both callers now name the directory the resolver reads.
ROOT="${DELFIN_QM_TOOLS_ROOT:-${DELFIN_QM_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
mkdir -p "${ROOT}"
ROOT="$(cd "${ROOT}" && pwd)"
BIN_DIR="${ROOT}/bin"
DOWNLOAD_DIR="${ROOT}/downloads"
BUILD_DIR="${ROOT}/build"
SHARE_DIR="${ROOT}/share"
XTB4STDA_SHARE_DIR="${SHARE_DIR}/xtb4stda"
MAMBA_ENV="${ROOT}/.mamba_env"
ORCA_LOCAL_DIR="${ROOT}/third_party/orca"

# g-xTB ships as a statically linked xtb 6.7.1 of its own -- the method is not
# in a released tblite yet, and the ordinary xtb accepts --gxtb and silently
# runs GFN2 -- so it is installed beside xtb rather than instead of it.
GXTB_TAG="${GXTB_TAG:-v2.0.1}"
GXTB_ASSET="${GXTB_ASSET:-xtb-6.7.1-gxtb-140526-linux-x86_64.tar.xz}"
GXTB_URL="${GXTB_URL:-https://github.com/grimme-lab/g-xtb/releases/download/${GXTB_TAG}/${GXTB_ASSET}}"
# The SHA-256 of each v2.0.1 asset, read 2026-10-16 from the release's
# <asset>.sha256 files and equal to the digest GitHub records for the
# asset. It used to be fetched beside the tarball from the same place --
# which detects a truncated download, not a replaced one -- and a host
# without sha256sum installed it unchecked. Another asset or tag needs
# GXTB_SHA256.
gxtb_sha256() {
  case "$1" in
    xtb-6.7.1-gxtb-140526-linux-x86_64.tar.xz) printf '%s\n' cdfb81164f8d3300fc451dbbf2414528b533e71f7a30ec824b564cd30d6d9e5c ;;
    xtb-6.7.1-gxtb-140526-macos-arm64.tar.gz) printf '%s\n' 035a37f241a24067eb854177ea0dd3e1d1b48aca2155cf934aae315351e098af ;;
    xtb-6.7.1-gxtb-140526-macos-x86_64.tar.gz) printf '%s\n' 3f5f7ee80a66bce911cd51dcca894fa087e7039b51e8c2e036ba74208a8e3b62 ;;
    *) return 1 ;;
  esac
}
GXTB_SHA256="${GXTB_SHA256:-$(gxtb_sha256 "${GXTB_ASSET}" || true)}"
# xtb4stda and stda_v1.6.1: the two binaries of the xtb4stda v1.0 release
# and the runtime parameter files at the commit that tag names
# (e72e89bc...). Each file is held to its SHA-256 and nothing that fails
# the check is installed. The runtime files used to come from the moving
# master branch; the 15 files are byte-identical at v1.0 and at master
# 238db6c7 (git blob ids compared, 2026-10-15), so pinning the tag changes
# no byte that is installed. The binary digests were computed from the
# release downloads on 2026-10-15 and agree with the RECORD of the
# delfin_complat 1.1.12 wheel on PyPI (2026-03-27), which shipped the same
# two files. Override a URL to use a mirror; the digests still apply. Move
# a digest only after checking the new file.
XTB4STDA_REF="${XTB4STDA_REF:-e72e89bc797a0d04a4436e970370490cce354e75}"
XTB4STDA_URL="${XTB4STDA_URL:-https://github.com/grimme-lab/xtb4stda/releases/download/v1.0/xtb4stda}"
STDA_URL="${STDA_URL:-https://github.com/grimme-lab/xtb4stda/releases/download/v1.0/stda_v1.6.1}"
XTB4STDA_RUNTIME_BASE_URL="${XTB4STDA_RUNTIME_BASE_URL:-https://raw.githubusercontent.com/grimme-lab/xtb4stda/${XTB4STDA_REF}}"
XTB4STDA_SHA256="${XTB4STDA_SHA256:-7ece5b7b8959a8a4067709f6df23480eb302c48e57a20b1d77367c76336d302b}"
STDA_SHA256="${STDA_SHA256:-3875e203acafa7c2fdb23fb1f2a410a28afccba7f915839b4b2dda8c7fe5bb7e}"
# The v2.0.1 tag this used to fetch is gone from GitHub (404, with no tags left
# at all), so a fresh install could not build std2. A commit of master is
# pinned instead: the same source every time, until STD2_REF is moved on
# purpose.
STD2_REF="${STD2_REF:-8d50f9f2a4b66b534e19bb8a99524be6b7153a47}"
STD2_TAG="${STD2_TAG:-${STD2_REF:0:12}}"
STD2_SRC_URL="${STD2_SRC_URL:-https://codeload.github.com/grimme-lab/std2/tar.gz/${STD2_REF}}"
# The SHA-256 of that archive, computed 2026-10-16 from two downloads that
# agreed byte for byte. GitHub generates the archive; if it ever changes
# the compression the check fails closed and names both digests -- verify
# the new archive against the commit and set STD2_SHA256.
STD2_SHA256="${STD2_SHA256:-c1ad90fcac3d87654f73b10225d27aef5ede4ff435b28b33167e66e53bcf856b}"

# Whether a tool already on this system may stand in for one of ours at all.
USE_SYSTEM_TOOLS="${USE_SYSTEM_TOOLS:-1}"
# Whether it is *preferred* over building the managed environment. Off: an
# install should install. See install_xtb.
PREFER_SYSTEM_TOOLS="${PREFER_SYSTEM_TOOLS:-0}"
# The build we know answers. Unpinned, "install xtb" means whatever
# conda-forge published this morning, so two machines set up a week apart run
# two different programs -- and a fault inside xtb is a fault of one build, not
# of the structure. Measured on this one: water GFN2 -5.070325081194 Eh,
# GFN-FF -0.327252352397 Eh, and a doublet optimisation that finishes.
# Override to move deliberately, not by accident.
# The oldest xtb we are willing to run. 6.6.1 has a formatting fault inside
# its own optimiser -- a doublet optimisation dies with "Fortran runtime
# error: Missing comma between descriptors" at optimizer.f90:639 while 6.7.1
# finishes the same job normally. A floor rather than a pin, so newer builds
# are still taken.
XTB_MINIMUM="${XTB_MINIMUM:-6.7.1}"
# The conda specs themselves. A deployment that pins one build per host
# (scripts/pi/pi_install.sh: xtb==6.7.1, crest==3.0.2) names them here;
# the defaults are the floor above and the newest CREST.
XTB_SPEC="${XTB_SPEC:-xtb>=${XTB_MINIMUM}}"
CREST_SPEC="${CREST_SPEC:-crest}"
INSTALL_STD2_FROM_SOURCE="${INSTALL_STD2_FROM_SOURCE:-0}"
FORCE_REDOWNLOAD="${FORCE_REDOWNLOAD:-0}"
FORCE_CONDA_UPDATE="${FORCE_CONDA_UPDATE:-0}"
STD2_BIN="${STD2_BIN:-}"

log() {
  printf "[qm_tools] %s\n" "$*"
}

warn() {
  printf "[qm_tools] WARNING: %s\n" "$*" >&2
}

die() {
  printf "[qm_tools] ERROR: %s\n" "$*" >&2
  exit 1
}

have() {
  command -v "$1" >/dev/null 2>&1
}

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
  if have python; then
    command -v python
    return 0
  fi
  if have python3; then
    command -v python3
    return 0
  fi
  return 1
}

python_has_module() {
  local python_bin="$1"
  local module="$2"

  "${python_bin}" -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('${module}') else 1)" >/dev/null 2>&1
}

ensure_dirs() {
  mkdir -p "${BIN_DIR}" "${DOWNLOAD_DIR}" "${BUILD_DIR}" "${SHARE_DIR}" "${XTB4STDA_SHARE_DIR}" "${ROOT}/third_party" "${ROOT}/docs" "${ROOT}/logs"
}

download_file() {
  local url="$1"
  local dest="$2"

  if [[ -f "${dest}" && "${FORCE_REDOWNLOAD}" != "1" ]]; then
    log "reuse download ${dest}"
    return
  fi

  have curl || die "curl not found"
  log "download ${url}"
  curl -fL --retry 3 --retry-delay 2 -o "${dest}" "${url}"
}

sha256_of() {
  # The digest alone on stdout; status 1 when no tool can compute one.
  if have sha256sum; then
    sha256sum "$1" | awk '{print $1}'
  elif have shasum; then
    shasum -a 256 "$1" | awk '{print $1}'
  elif have python3; then
    python3 -c 'import hashlib, sys; print(hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest())' "$1"
  else
    return 1
  fi
}

fetch_verified() {
  # download_file, then the SHA-256 check; fails closed. A download kept
  # from an earlier run that does not match is fetched once more (a
  # truncated file from an interrupted run is the ordinary cause); a fresh
  # download that does not match is removed and the tool is not installed.
  # A fourth argument names the file in the message of a failed download.
  local url="$1" dest="$2" want="$3" label="${4:-$(basename "$2")}" got reused=0
  [[ -f "${dest}" && "${FORCE_REDOWNLOAD}" != "1" ]] && reused=1
  download_file "${url}" "${dest}" || { rm -f "${dest}"; die "${label} could not be downloaded from ${url}"; }
  got="$(sha256_of "${dest}")" \
    || die "no sha256sum, shasum or python3 to verify $(basename "${dest}"); an unchecked download is not installed"
  if [[ "${got}" != "${want}" && "${reused}" == "1" ]]; then
    log "the kept download $(basename "${dest}") does not match its checksum; fetching it again"
    rm -f "${dest}"
    download_file "${url}" "${dest}" || { rm -f "${dest}"; die "${label} could not be downloaded from ${url}"; }
    got="$(sha256_of "${dest}")"
  fi
  if [[ "${got}" != "${want}" ]]; then
    rm -f "${dest}"
    die "checksum mismatch for $(basename "${dest}") from ${url}: expected ${want}, got ${got}. The file was removed and nothing was installed from it. If upstream replaced the file on purpose, check the new one and set the matching *_SHA256 variable at the top of install_qm_tools.sh."
  fi
  log "checksum verified: $(basename "${dest}")"
}

xtb4stda_runtime_sha256() {
  # A case rather than an associative array: bash 3.2 (macOS) has none.
  case "$1" in
    .xtb4stdarc)               echo 2807a07a2eb793bb782c8fd3bfcce36efba54b932bbcb1c2a781414f08c71019 ;;
    .param_stda1.xtb)          echo 51932398d21887a846b5e3d8c7b0039594db0f2ee0bf9846313a3440fe0856e3 ;;
    .param_stda2.xtb)          echo 070c732715329a961780e6e3f14bc316db8a25b9579bf2605d47efa8917b8323 ;;
    .param_gbsa_acetone)       echo ba83a1f806023d4389e190ff852a9e5f3c7903f53b6dae52dcb7fb823bbd9d35 ;;
    .param_gbsa_acetonitrile)  echo 0988753566d38e09c7920ea6988605bd6073d9649015d083b282bc4d9ea0dc66 ;;
    .param_gbsa_benzene)       echo 4759f26883e92bf98cd3e06ab6429bee1c644151deef4bf4fb7feb52b1a64afa ;;
    .param_gbsa_ch2cl2)        echo 5be38f01c79e894086d2a8d20cb8bc3c2472e32cc671001b6f2a91a0872783cb ;;
    .param_gbsa_chcl3)         echo 5be38f01c79e894086d2a8d20cb8bc3c2472e32cc671001b6f2a91a0872783cb ;;
    .param_gbsa_cs2)           echo 37f42196f1e49b5670f139cb3851ab26e8a49cb631392697d29e335a5e15fe42 ;;
    .param_gbsa_dmso)          echo 4d03df68c4a0a9cca4428ccbf304ccd5c2b17835753b78fb3a2b87f0a443d1f8 ;;
    .param_gbsa_ether)         echo e037323e0fa4d0a616e19d3007b703a07c4f81b136bd8361dcafea8db61739f2 ;;
    .param_gbsa_h2o)           echo 7a7287fad9b85ee7a9022ac56107298a7a0e994ff9afed590a6ca151cd2c4274 ;;
    .param_gbsa_methanol)      echo 0c9c9c7f94dea948efb8e66e6dc8a672c2424a4d290dec5835bcf1379ebfadf1 ;;
    .param_gbsa_thf)           echo 2e55dc9be60a3b6a8792d498b8c5c3101e5f68d9ada316b5aa9a948bd6824112 ;;
    .param_gbsa_toluene)       echo 4759f26883e92bf98cd3e06ab6429bee1c644151deef4bf4fb7feb52b1a64afa ;;
    *) return 1 ;;
  esac
}

link_into_bin() {
  local source_path="$1"
  local target_name="${2:-$(basename "${source_path}")}"
  local target_path="${BIN_DIR}/${target_name}"

  [[ -e "${source_path}" ]] || die "source path missing: ${source_path}"
  ln -sfn "${source_path}" "${target_path}"
  log "linked ${target_name} -> ${source_path}"
}

install_file_into_bin() {
  local source_path="$1"
  local target_name="${2:-$(basename "${source_path}")}"
  install -m 755 "${source_path}" "${BIN_DIR}/${target_name}"
  log "installed ${target_name}"
}

detect_existing_tool() {
  local prog="$1"
  local detected="" resolved=""
  if [[ "${USE_SYSTEM_TOOLS}" == "1" ]] && have "${prog}"; then
    detected="$(command -v "${prog}")"
    if [[ -n "${detected}" ]]; then
      if resolved="$(readlink -f "${detected}" 2>/dev/null)"; then
        if [[ -n "${resolved}" && -x "${resolved}" && "${resolved}" != "${BIN_DIR}/${prog}" ]]; then
          printf "%s\n" "${resolved}"
          return 0
        fi
      fi
      if [[ "${detected}" != "${BIN_DIR}/${prog}" && -x "${detected}" ]]; then
        printf "%s\n" "${detected}"
        return 0
      fi
    fi
  fi
  return 1
}

# Where micromamba actually is, which is not always on the PATH.
#
# It is commonly installed as a **shell function** -- that is what its own
# installer sets up -- so `command -v micromamba` answers in an interactive
# shell and answers nothing in a script, while the binary sits in the home
# directory the whole time. Measured on a machine where xtb, crest and dftb+
# were all installed and mopac would not be: the function was there, the
# binary was at ~/micromamba/bin/micromamba, and this function found neither.
#
# So the places it is usually put are looked in as well, and the variables its
# own installer exports are honoured.
ensure_micromamba() {
  local candidate
  for candidate in "${MAMBA_EXE:-}" "${CONDA_EXE:-}"; do
    if [[ -n "${candidate}" && -x "${candidate}" ]]; then
      printf "%s\n" "${candidate}"
      return 0
    fi
  done
  if have micromamba; then
    printf "%s\n" "$(command -v micromamba)"
    return 0
  fi
  for candidate in \
      "${MAMBA_ROOT_PREFIX:-${HOME}/micromamba}/bin/micromamba" \
      "${HOME}/micromamba/bin/micromamba" \
      "${HOME}/.local/bin/micromamba" \
      "${HOME}/bin/micromamba" \
      "/opt/micromamba/bin/micromamba" \
      "/usr/local/bin/micromamba"; do
    if [[ -x "${candidate}" ]]; then
      printf "%s\n" "${candidate}"
      return 0
    fi
  done
  if have conda; then
    printf "%s\n" "$(command -v conda)"
    return 0
  fi
  for candidate in \
      "${ROOT}/bin/micromamba" \
      "${CONDA_PREFIX:-}/bin/conda" \
      "${HOME}/miniforge3/bin/conda" \
      "${HOME}/miniconda3/bin/conda" \
      "${HOME}/anaconda3/bin/conda" \
      "/opt/conda/bin/conda"; do
    if [[ -x "${candidate}" ]]; then
      printf "%s\n" "${candidate}"
      return 0
    fi
  done
  return 1
}

# One environment per tool, not one environment for all of them.
#
# Solved together, conda-forge answers **xtb 6.6.1** -- the build whose
# optimiser dies with a Fortran format error -- because that is the newest xtb
# compatible with crest and dftbplus *at the same time*. Solved apart, each
# tool gets its own newest: xtb 6.7.1, crest 3.0.2, dftbplus 25.1. Measured
# with three dry runs of the solver, and it is why a user could press Install
# and end up with a broken xtb while the person beside them, whose xtb came
# from somewhere else, had no trouble at all.
#
# Pinning xtb inside the joint environment would have worked too, and it costs
# dftbplus 25.1 -> 21.1. Separate environments cost nothing but disk.
install_conda_tool() {
  local prog="$1" spec="$2" env_dir="${MAMBA_ENV}/$3" binary="${4:-$1}"
  local mamba

  mamba="$(ensure_micromamba)" || mamba="$(bootstrap_micromamba)" || return 1

  if [[ ! -x "${env_dir}/bin/${binary}" ]]; then
    log "create ${prog} environment at ${env_dir}"
    "${mamba}" create -y -p "${env_dir}" -c conda-forge "${spec}" || return 1
  elif [[ "${FORCE_CONDA_UPDATE}" == "1" ]]; then
    log "update ${prog} in ${env_dir}"
    # 'update', not 'install': an unversioned 'install xtb' is a no-op when
    # xtb is already there -- the spec is satisfied -- so it never replaces an
    # outdated build.
    "${mamba}" update -y -p "${env_dir}" -c conda-forge "${spec}" \
      || log "WARNING: update of ${prog} did not complete"
  fi

  [[ -x "${env_dir}/bin/${binary}" ]] || return 1
  link_into_bin "${env_dir}/bin/${binary}" "${prog}"
  # Now that this tool has one of its own, the shared environment may have
  # nothing left in it worth keeping.
  retire_legacy_env
}

# The environment the tools used to share, once nothing points into it.
#
# Leaving it costs more than the disk. A binary that is still on disk can
# still be reached: an explicit path saved in the settings, a PATH somebody
# exported, a hard-coded fallback. So the xtb whose optimiser dies with
# "Missing comma between descriptors" can go on being the one that runs, long
# after a working one has been installed beside it.
#
# Removed only after the replacement is in place and only when no link in
# bin/ resolves into it any more -- a cleanup that runs first would leave a
# failed install with nothing at all.
retire_legacy_env() {
  local marker="${MAMBA_ENV}/conda-meta"
  [[ -d "${marker}" ]] || return 0

  local link resolved
  for link in "${BIN_DIR}"/*; do
    [[ -e "${link}" || -L "${link}" ]] || continue
    resolved="$(readlink -f "${link}" 2>/dev/null)" || continue
    case "${resolved}" in
      "${MAMBA_ENV}/bin/"*)
        log "keeping the shared environment: ${link##*/} still uses it"
        return 0
        ;;
    esac
  done

  local freed=""
  if have du; then
    freed="$(du -sh "${MAMBA_ENV}/bin" "${MAMBA_ENV}/lib" "${MAMBA_ENV}/share" \
             2>/dev/null | awk '{s+=$1} END {print ""}')"
  fi
  log "removing the shared environment nothing uses any more: ${MAMBA_ENV}"
  local part
  for part in bin lib share include conda-meta ssl etc libexec man sbin; do
    rm -rf "${MAMBA_ENV:?}/${part}"
  done
}

install_conda_stack() {
  # Kept for callers that want all three; each still gets its own environment.
  local failed=0
  install_conda_tool xtb "xtb>=${XTB_MINIMUM}" xtb || failed=1
  install_conda_tool crest crest crest || failed=1
  install_conda_tool dftb+ "$(dftbplus_spec)" dftbplus "dftb+" || failed=1
  return "${failed}"
}

# Install the build we know, and only adopt somebody else's if we cannot.
#
# Adopting first was the default, and it means "install" mostly did not
# install: it found whatever xtb stood first on the PATH and made a symlink to
# it. Two accounts on one cluster then run two different xtb builds from the
# same button -- one of them optimises and the other stops with a Fortran
# format error inside xtb's own optimiser, on the same structure. Pressing
# Install again cannot help, because it adopts the same broken build again.
#
# So the managed environment comes first and the system tool is the fallback,
# which keeps the case that made adoption the default in the first place: a
# cluster with no network and xtb behind a module. Whichever happened is said
# out loud, because "installed" and "adopted" are not the same claim.
# Fetch micromamba itself, when there is none and one is needed.
#
# Telling a user that Settings can install it, and then not installing it, is
# the shape of problem this whole layer exists to remove. It is one file of
# about 18 MB; it goes into the tool directory beside everything else rather
# than into the home directory, so it is as removable as the tools it builds.
AUTO_MICROMAMBA="${AUTO_MICROMAMBA:-1}"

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

bootstrap_micromamba() {
  # Whatever this function prints to stdout is its answer -- the path. Every
  # word of explanation goes beside it, or the caller runs the explanation:
  # measured, "[qm_tools] no micromamba on this machine; fetching one" was
  # captured into the variable and then executed as a command.
  [[ "${AUTO_MICROMAMBA}" == "1" ]] || return 1
  local target="${ROOT}/bin/micromamba" fetcher
  if [[ -x "${target}" ]]; then
    printf "%s\n" "${target}"
    return 0
  fi
  if ! fetcher="$(micromamba_fetcher)"; then
    log >&2 "fetch_micromamba.sh is missing beside this installer, so micromamba is not fetched"
    return 1
  fi
  log >&2 "no micromamba on this machine; fetching the pinned release"
  if ! bash "${fetcher}" "${target}" >&2; then
    log >&2 "micromamba could not be fetched and verified"
    return 1
  fi
  printf "%s\n" "${target}"
  return 0
}

install_managed_or_adopt() {
  local prog="$1" spec="$2" env_name="$3"
  local path binary="${prog}"
  if install_conda_tool "${prog}" "${spec}" "${env_name}" "${binary}"; then
    return 0
  fi
  if ! ensure_micromamba >/dev/null 2>&1; then
    log "WARNING: no micromamba or conda, so no environment can be built for ${prog}"
  else
    log "WARNING: no managed environment could be built for ${prog}"
  fi
  if path="$(detect_existing_tool "${prog}")"; then
    log "adopting the ${prog} already on this system: ${path}"
    log "  (it was not installed by DELFIN, and DELFIN cannot vouch for it)"
    link_into_bin "${path}" "${prog}"
    return 0
  fi
  die "${prog} could not be installed and none was found on this system"
}

install_xtb() {
  if [[ "${PREFER_SYSTEM_TOOLS}" == "1" ]]; then
    local path
    if path="$(detect_existing_tool xtb)"; then
      log "using the xtb already on this system: ${path}"
      link_into_bin "${path}" xtb
      return
    fi
  fi
  install_managed_or_adopt xtb "${XTB_SPEC}" xtb
}

# MOPAC: PM6, PM7 and PM6-D3H4. Two megabytes from conda-forge, its own
# environment like the others.
install_mopac() {
  if [[ "${PREFER_SYSTEM_TOOLS}" == "1" ]]; then
    local path
    if path="$(detect_existing_tool mopac)"; then
      log "using the mopac already on this system: ${path}"
      link_into_bin "${path}" mopac
      return
    fi
  fi
  install_managed_or_adopt mopac mopac mopac
}

install_gxtb() {
  local archive="${DOWNLOAD_DIR}/${GXTB_ASSET}"
  local target="${ROOT}/third_party/gxtb"

  if [[ -x "${target}/bin/xtb" && "${FORCE_REDOWNLOAD}" != "1" ]]; then
    log "reuse g-xTB in ${target}"
    link_into_bin "${target}/bin/xtb" xtb-gxtb
    return
  fi

  [[ -n "${GXTB_SHA256}" ]] \
    || die "no SHA-256 is pinned for ${GXTB_ASSET}; set GXTB_SHA256 to the digest of the file, checked against the release"
  fetch_verified "${GXTB_URL}" "${archive}" "${GXTB_SHA256}"

  rm -rf "${target}"
  mkdir -p "${target}"
  # One directory deep in the tarball (xtb-6.7.1/), stripped so the layout
  # here does not depend on the version in its name.
  tar -xf "${archive}" -C "${target}" --strip-components=1
  [[ -x "${target}/bin/xtb" ]] || die "g-xTB archive did not contain bin/xtb"
  link_into_bin "${target}/bin/xtb" xtb-gxtb
}

install_crest() {
  if [[ "${PREFER_SYSTEM_TOOLS}" == "1" ]]; then
    local path
    if path="$(detect_existing_tool crest)"; then
      log "using the crest already on this system: ${path}"
      link_into_bin "${path}" crest
      return
    fi
  fi
  install_managed_or_adopt crest "${CREST_SPEC}" crest
}

# conda-forge's dftbplus 26.1 needs libmvec from glibc 2.35 without saying so
# (no __glibc constraint), so micromamba installs it on RHEL 9 (glibc 2.34),
# where it stops at load: "/lib64/libmvec.so.1: version `GLIBC_2.35' not
# found". 25.1 needs GLIBC_2.29 at most. Below 2.35 the spec keeps to it; a
# newer glibc gets the newest dftbplus as before.
host_glibc_below() {
  local want="$1" have
  have="$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')"
  [[ -n "${have}" ]] || return 1
  [[ "$(printf '%s\n%s\n' "${have}" "${want}" | sort -V | head -n 1)" == "${have}" && "${have}" != "${want}" ]]
}

dftbplus_spec() {
  if host_glibc_below 2.35; then
    printf '%s\n' "dftbplus<26"
  else
    printf '%s\n' "dftbplus"
  fi
}

# A binary the loader refuses (a library or symbol version this system lacks).
# Its output is read first: dftb+ --version exits 1 on a good build too, and
# under pipefail that status, not grep's, would be the pipeline's.
binary_fails_to_load() {
  local said
  said="$("$1" --version 2>&1 </dev/null || true)"
  grep -q -E 'not found \(required by|error while loading shared libraries' <<<"${said}"
}

install_dftbplus() {
  if [[ "${PREFER_SYSTEM_TOOLS}" == "1" ]]; then
    local path
    if path="$(detect_existing_tool dftb+)"; then
      log "using the dftb+ already on this system: ${path}"
      link_into_bin "${path}" dftb+
      return
    fi
  fi
  local env_dir="${MAMBA_ENV}/dftbplus"
  if [[ -x "${env_dir}/bin/dftb+" ]] && binary_fails_to_load "${env_dir}/bin/dftb+"; then
    log "the dftb+ in ${env_dir} does not load on this system; it is installed again as $(dftbplus_spec)"
    rm -rf "${env_dir}"
  fi
  install_managed_or_adopt dftb+ "$(dftbplus_spec)" dftbplus
}

install_xtb4stda_bundle() {
  local xtb4stda_dl="${DOWNLOAD_DIR}/xtb4stda"
  local stda_dl="${DOWNLOAD_DIR}/stda_v1.6.1"
  local runtime_files=(
    ".xtb4stdarc"
    ".param_stda1.xtb"
    ".param_stda2.xtb"
    ".param_gbsa_acetone"
    ".param_gbsa_acetonitrile"
    ".param_gbsa_benzene"
    ".param_gbsa_ch2cl2"
    ".param_gbsa_chcl3"
    ".param_gbsa_cs2"
    ".param_gbsa_dmso"
    ".param_gbsa_ether"
    ".param_gbsa_h2o"
    ".param_gbsa_methanol"
    ".param_gbsa_thf"
    ".param_gbsa_toluene"
  )
  local runtime_file

  fetch_verified "${XTB4STDA_URL}" "${xtb4stda_dl}" "${XTB4STDA_SHA256}"
  fetch_verified "${STDA_URL}" "${stda_dl}" "${STDA_SHA256}"
  for runtime_file in "${runtime_files[@]}"; do
    fetch_verified "${XTB4STDA_RUNTIME_BASE_URL}/${runtime_file}" "${XTB4STDA_SHARE_DIR}/${runtime_file}" \
      "$(xtb4stda_runtime_sha256 "${runtime_file}")"
  done

  install_file_into_bin "${xtb4stda_dl}" xtb4stda
  install_file_into_bin "${stda_dl}" stda_v1.6.1
  link_into_bin "${BIN_DIR}/stda_v1.6.1" stda

  [[ -f "${XTB4STDA_SHARE_DIR}/.xtb4stdarc" ]] || die "xtb4stda runtime incomplete: missing .xtb4stdarc"
  [[ -f "${XTB4STDA_SHARE_DIR}/.param_stda1.xtb" ]] || die "xtb4stda runtime incomplete: missing .param_stda1.xtb"
  [[ -f "${XTB4STDA_SHARE_DIR}/.param_stda2.xtb" ]] || die "xtb4stda runtime incomplete: missing .param_stda2.xtb"
}

build_std2_from_source() {
  local std2_tar="${DOWNLOAD_DIR}/std2-${STD2_TAG}.tar.gz"
  local src_dir="${BUILD_DIR}/std2-${STD2_TAG}"
  local build_dir="${src_dir}/_build"
  local meson_bin ninja_bin fc_bin cc_bin std2_built

  # A failed download used to go on into tar and meson, which then reported
  # errors about directories that were never there instead of the cause.
  fetch_verified "${STD2_SRC_URL}" "${std2_tar}" "${STD2_SHA256}" "std2 source"
  rm -rf "${src_dir}"
  mkdir -p "${src_dir}"
  tar -xzf "${std2_tar}" -C "${src_dir}" --strip-components=1

  if have meson && have ninja && have gfortran && have gcc; then
    meson_bin="$(command -v meson)"
    ninja_bin="$(command -v ninja)"
    fc_bin="$(command -v gfortran)"
    cc_bin="$(command -v gcc)"
  else
    die "std2 source build requested, but meson/ninja/gfortran/gcc are not all available"
  fi

  rm -rf "${build_dir}"
  FC="${fc_bin}" CC="${cc_bin}" "${meson_bin}" setup "${build_dir}" "${src_dir}" -Dla_backend=openblas
  # ninja runs nproc+2 jobs unless told; MAKE_JOBS caps it as it caps make
  # (a cluster install on a shared login node gives one or two).
  "${meson_bin}" compile -C "${build_dir}" ${MAKE_JOBS:+-j "$MAKE_JOBS"}

  std2_built="${build_dir}/std2"
  [[ -x "${std2_built}" ]] || die "std2 build finished without executable at ${std2_built}"
  link_into_bin "${std2_built}" std2
}

install_std2() {
  local path

  if [[ -n "${STD2_BIN}" ]]; then
    link_into_bin "${STD2_BIN}" std2
    return
  fi

  if path="$(detect_existing_tool std2)"; then
    link_into_bin "${path}" std2
    return
  fi

  if [[ "${INSTALL_STD2_FROM_SOURCE}" == "1" ]]; then
    build_std2_from_source
    return
  fi

  warn "std2 not found in PATH. Set STD2_BIN=/path/to/std2 or INSTALL_STD2_FROM_SOURCE=1"
}

summary() {
  local python_bin=""

  log "installation summary"
  for prog in xtb xtb-gxtb crest std2 stda xtb4stda dftb+ mopac; do
    if [[ -x "${BIN_DIR}/${prog}" ]]; then
      printf "  %-12s %s\n" "${prog}" "${BIN_DIR}/${prog}"
    else
      printf "  %-12s %s\n" "${prog}" "missing"
    fi
  done
  printf "  %-12s %s\n" "xtb4stda-data" "${XTB4STDA_SHARE_DIR}"
  printf "  %-12s %s\n" "orca" "not managed by this installer"
  printf "\n"
  printf "Activate with:\n"
  printf "  source %s/env.sh\n" "${ROOT}"
  printf "Verify with:\n"
  printf "  %s/check_qm_tools.sh\n" "${ROOT}"
  printf "Workflow preflight:\n"
  printf "  python -m delfin.cli tadf_xtb --check\n"

  if python_bin="$(detect_python)"; then
    if ! python_has_module "${python_bin}" "rdkit"; then
      warn "RDKit is missing in ${python_bin}; 'delfin tadf_xtb --smiles ...' will fail until project Python dependencies are installed"
    fi
  else
    warn "python/python3 not found in PATH; cannot validate RDKit for the tadf_xtb workflow"
  fi
}

# What each tool was before we touched it, so an update can say what it did.
#
# The tool is not always called what its binary is called, and g-xTB is the
# one where they differ: it is asked for as "gxtb" and installed as
# "xtb-gxtb", because an ordinary xtb accepts --gxtb and silently runs GFN2,
# so the two builds must never be confused for one another. Looked for under
# the name it was asked for there is nothing in bin/ -- so a g-xTB that had
# just been downloaded, checksummed, unpacked and linked was reported in the
# closing summary as "gxtb absent", which is the one line a user reads.
version_of() {
  local prog="$1" binary
  case "$1" in
    gxtb|g-xtb) prog="xtb-gxtb" ;;
    dftbplus)   prog="dftb+" ;;
  esac
  binary="${BIN_DIR}/${prog}"
  [[ -x "${binary}" ]] || { printf "absent\n"; return; }
  # Never a failure. crest 3.0.2 says "crest 3.0.2", not "version 3.0.2", so
  # the grep found nothing, the pipeline failed under pipefail, and `set -e`
  # ended the whole run straight after crest was installed -- dftb+, xtb4stda
  # and std2 never tried, and no summary.
  local found=""
  case "${prog}" in
    xtb|xtb-gxtb) found="$({ "${binary}" --version 2>&1 | grep -oE "xtb version [0-9.]+" \
                    | head -1 | awk '{print $3}'; } || true)" ;;
    crest)        found="$({ "${binary}" --version 2>&1 | grep -oiE "(version|crest) [0-9][0-9.]*" \
                    | head -1 | awk '{print $2}'; } || true)" ;;
    dftb+)        found="$({ "${binary}" --version 2>&1 | grep -oE "[0-9]+\.[0-9.]+" | head -1; } || true)" ;;
  esac
  printf "%s\n" "${found:-present}"
}

# One tool at a time, and one that fails takes only itself down.
#
# Everything used to run in one breath under `set -e`: no micromamba and the
# whole thing stopped at the first tool, so xtb4stda and stda -- which need
# nothing but curl -- were never even attempted. And std2, which is built from
# source and wants a compiler, is last, so on a machine without one four
# successful installs were reported as "exit code 1" with no summary at all.
# The reverse happened too: tools that quietly installed nothing returned 0.
#
# So each one runs in a subshell, its outcome is recorded, and the run goes on.
INSTALLED=()
FAILED=()

attempt() {
  local tool="$1" was
  was="$(version_of "${tool}")" || was="unknown"
  log "--- ${tool}"
  if ( set +e; install_one "${tool}" ) ; then
    local now
    now="$(version_of "${tool}")" || now="unknown"
    if [[ "${was}" != "${now}" && "${was}" != "absent" ]]; then
      INSTALLED+=("${tool} ${was} -> ${now}")
    elif [[ "${was}" == "absent" ]]; then
      INSTALLED+=("${tool} ${now}")
    else
      INSTALLED+=("${tool} ${now} (unchanged)")
    fi
  else
    FAILED+=("${tool}")
    warn "${tool} could not be installed; the others are still being tried"
  fi
}

install_one() {
  case "$1" in
    xtb)            install_xtb ;;
    mopac)          install_mopac ;;
    gxtb|g-xtb)     install_gxtb ;;
    crest)          install_crest ;;
    dftb+|dftbplus) install_dftbplus ;;
    xtb4stda|stda)  install_xtb4stda_bundle ;;
    std2)           install_std2 ;;
    *) die "Unknown tool: $1. Available: xtb, gxtb, mopac, crest, dftb+, xtb4stda, stda, std2, all" ;;
  esac
}

main() {
  ensure_dirs

  local wanted=()
  if [[ $# -eq 0 ]]; then
    wanted=(xtb crest dftb+ xtb4stda std2)
  else
    for tool in "$@"; do
      if [[ "${tool}" == "all" ]]; then
        # All of them. g-xTB and MOPAC were missing here, so "all" left out
        # two tools the dashboard offers.
        wanted+=(xtb gxtb mopac crest dftb+ xtb4stda std2)
      else
        wanted+=("${tool}")
      fi
    done
  fi

  local tool
  for tool in "${wanted[@]}"; do
    attempt "${tool}"
  done

  summary

  if ((${#INSTALLED[@]})); then
    printf "\nInstalled:\n"
    printf "  %s\n" "${INSTALLED[@]}"
  fi
  if ((${#FAILED[@]})); then
    printf "\nNot installed: %s\n" "${FAILED[*]}"
    printf "The rest of the list was still installed -- see above.\n"
    return 1
  fi
  return 0
}

main "$@"
