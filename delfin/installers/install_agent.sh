#!/usr/bin/env bash
# ============================================================================
# One command for the agent on Linux, macOS and WSL.
#
# Creates an isolated environment, installs the pinned wheel, connects a
# model interactively or by flag, and ends with a first answer.
#
# Usage:
#   bash install_agent.sh                        wheel install, then connect
#   bash install_agent.sh --from-source DIR      install the checkout in DIR
#   bash install_agent.sh --wheel FILE.whl       install that wheel (CI, offline)
#   bash install_agent.sh --model kit.<id> --provider kit --key-name NAME
#   bash install_agent.sh --model <id>           provider inferred from the id
#   bash install_agent.sh --fake-model           scripted turns, no model, no key
#   bash install_agent.sh --dry-run              print the plan, change nothing
#   bash install_agent.sh --uninstall            remove the launcher
#
# The script is idempotent: running it again reuses the environment and
# repairs what is missing. WSL is detected and named; the Linux path runs
# unchanged under it. No curl-pipe-to-shell: clone or download the repo,
# then run this file. Check it first if you like: `sha256sum` the file
# against the digest the release records (docs/RELEASING.md, supply-chain
# rule).
#
# Started with sh (dash on Debian and Ubuntu) or zsh, the bash below stops
# at its first line ("Illegal option -o pipefail"); bash takes over instead
# (the same guard install_delfin.sh runs).
if [ -z "${BASH_VERSION:-}" ]; then exec bash "$0" "$@"; fi
set -euo pipefail

log()  { printf '[delfin-agent-install] %s\n' "$*"; }
warn() { printf '[delfin-agent-install] WARNING: %s\n' "$*" >&2; }
die()  { printf '[delfin-agent-install] ERROR: %s\n' "$*" >&2; exit 1; }
have() { command -v "$1" >/dev/null 2>&1; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"

# ---- What the installer pins ------------------------------------------------
PINNED_VERSION="1.4.0"          # the wheel release; kept in step with pyproject.toml
CONSTRAINTS="$SCRIPT_DIR/agent-constraints.txt"
LAUNCHER="$HOME/.local/bin/delfin-agent"
ENV_DIR="${DELFIN_AGENT_ENV:-$HOME/.delfin-agent-env}"

# ---- Options ----------------------------------------------------------------
FROM_SOURCE=""
WHEEL=""
MODEL=""
PROVIDER=""
KEY_NAME=""
FAKE=0
DRY_RUN=0
UNINSTALL=0
while [ $# -gt 0 ]; do
    case "$1" in
        --from-source) [ $# -ge 2 ] || die "--from-source needs a directory"; FROM_SOURCE="$2"; shift 2 ;;
        --wheel)       [ $# -ge 2 ] || die "--wheel needs a wheel file"; WHEEL="$2"; shift 2 ;;
        --model)       [ $# -ge 2 ] || die "--model needs an id"; MODEL="$2"; shift 2 ;;
        --provider)    [ $# -ge 2 ] || die "--provider needs a name"; PROVIDER="$2"; shift 2 ;;
        --key-name)    [ $# -ge 2 ] || die "--key-name needs a credential name"; KEY_NAME="$2"; shift 2 ;;
        --fake-model)  FAKE=1; shift ;;
        --dry-run)     DRY_RUN=1; shift ;;
        --uninstall)   UNINSTALL=1; shift ;;
        *) die "unknown option: $1 (try --from-source DIR, --model ID, --provider P, --key-name NAME, --fake-model, --dry-run, --uninstall)" ;;
    esac
done

# The key a provider reads is a credential NAME the product knows
# (delfin/agent/credentials.py, _WELL_KNOWN_KEYS); `credentials set` refuses
# to store anything without one, so the installer infers it the way the
# provider does and only a non-standard key has to be named.
credential_name() {
    local p="$1" m="$2"
    if [ -n "$KEY_NAME" ]; then printf '%s' "$KEY_NAME"; return; fi
    case "$p" in
        kit) printf 'KIT_TOOLBOX_API_KEY' ;;
        openai) printf 'OPENAI_API_KEY' ;;
        claude|anthropic) printf 'ANTHROPIC_API_KEY' ;;
        *)
            # provider inferred from the model id, as `run` does
            case "$m" in
                kit.*)    printf 'KIT_TOOLBOX_API_KEY' ;;
                gpt-*|o[1-9]*|o[1-9]-*) printf 'OPENAI_API_KEY' ;;
                claude-*) printf 'ANTHROPIC_API_KEY' ;;
                *)        printf '' ;;
            esac ;;
    esac
}

# ---- WSL: the Linux path runs, and the output says where it is -------------
is_wsl() {
    if have wsl.exe; then return 0; fi
    case "$(uname -r 2>/dev/null || true)" in
        *microsoft*|*WSL*) return 0 ;;
        *)                  return 1 ;;
    esac
}
WSL_NOTE=""
if is_wsl; then
    WSL_NOTE="WSL detected: running the Linux path under it"
fi

plan() {
    log "plan:"
    log "  1. detect uv or python3 (3.10-3.12) for the isolated environment at $ENV_DIR"
    if [ -n "$FROM_SOURCE" ]; then
        log "  2. install from source: pip install -e \"$FROM_SOURCE\" -c agent-constraints.txt"
    elif [ -n "$WHEEL" ]; then
        log "  2. install the wheel file: pip install \"$WHEEL\" -c agent-constraints.txt"
    else
        log "  2. install the pinned wheel from the package index: pip install delfin-complat==$PINNED_VERSION -c agent-constraints.txt"
    fi
    log "  3. write the launcher at $LAUNCHER"
    if [ "$FAKE" = 1 ]; then
        log "  4. no key stored (the fake engine answers scripted turns without a model)"
        log "  5. first answer: the fake engine, through delfin-agent's own worker (--fake)"
    elif [ -n "$MODEL" ]; then
        log "  4. store the key as $(credential_name "$PROVIDER" "$MODEL" || true) (from \$DELFIN_API_KEY, or a hidden prompt; never echoed)"
        log "  5. first answer: delfin-agent run \"say hello in one line\" --model $MODEL${PROVIDER:+ --provider $PROVIDER}"
    else
        log "  4. connect a model interactively: delfin-agent credentials set <NAME> (hidden prompt, never echoed)"
        log "  5. first answer: delfin-agent run \"say hello in one line\""
    fi
    log "  6. delfin-agent doctor  (pre-flight report)"
}

step() { log "-- $*"; }

# ---- Uninstall: the launcher only; the env dir is the person's call ----------
if [ "$UNINSTALL" = 1 ]; then
    step "uninstall: removing the launcher"
    if [ -f "$LAUNCHER" ]; then
        rm "$LAUNCHER"
        log "removed $LAUNCHER"
    else
        log "no launcher at $LAUNCHER (already removed)"
    fi
    if [ -d "$ENV_DIR" ]; then
        warn "the environment stays at $ENV_DIR; delete it yourself when you are done with it"
    fi
    log "stored keys are managed with: delfin-agent credentials list"
    exit 0
fi

[ -n "$WSL_NOTE" ] && log "$WSL_NOTE"
plan

if [ "$DRY_RUN" = 1 ]; then
    log "-- dry run: nothing was changed"
    exit 0
fi

# ---- 1. detect uv or python3 -------------------------------------------------
step "detecting the interpreter"
if have uv; then
    log "uv found: creating the environment at $ENV_DIR"
    uv venv --python 3.11 "$ENV_DIR" || die "uv venv failed"
else
    if [ -x "$ENV_DIR/bin/python" ]; then
        PY="$ENV_DIR/bin/python"   # idempotent re-run: reuse what is there
    else
        PY="$(command -v python3 || true)"
        [ -n "$PY" ] || die "no python3 and no uv on this machine; install python 3.10-3.12 first"
    fi
    PYVER="$("$PY" -c 'import sys; print("%d.%d" % sys.version_info[:2])')"
    case "$PYVER" in
        3.10|3.11|3.12) ;;
        *) die "python 3.10-3.12 is required (found $PYVER); install uv, or a supported python3" ;;
    esac
    if [ -d "$ENV_DIR" ] && [ -x "$ENV_DIR/bin/python" ]; then
        log "environment already at $ENV_DIR (python $PYVER): reusing it"
    else
        log "creating the venv at $ENV_DIR (python $PYVER)"
        "$PY" -m venv "$ENV_DIR" || die "python3 -m venv failed"
    fi
fi
VENV_PY="$ENV_DIR/bin/python"
[ -x "$VENV_PY" ] || die "no interpreter in $ENV_DIR"
"$VENV_PY" -m pip --version >/dev/null 2>&1 || "$VENV_PY" -m ensurepip >/dev/null 2>&1 || die "pip is missing in $ENV_DIR"
"$VENV_PY" -m pip install --upgrade pip

# ---- 2. install the pinned wheel, or the checkout ----------------------------
step "installing DELFIN"
if [ -n "$FROM_SOURCE" ]; then
    [ -d "$FROM_SOURCE" ] || die "--from-source: no directory at $FROM_SOURCE"
    "$VENV_PY" -m pip install -e "$FROM_SOURCE" -c "$CONSTRAINTS" \
        || die "install from $FROM_SOURCE failed"
elif [ -n "$WHEEL" ]; then
    [ -f "$WHEEL" ] || die "--wheel: no file at $WHEEL"
    "$VENV_PY" -m pip install "$WHEEL" -c "$CONSTRAINTS" \
        || die "install of $WHEEL failed"
else
    [ -f "$CONSTRAINTS" ] || die "constraints file missing at $CONSTRAINTS"
    "$VENV_PY" -m pip install "delfin-complat==$PINNED_VERSION" -c "$CONSTRAINTS" \
        || die "wheel install failed"
fi

# ---- 3. the launcher ---------------------------------------------------------
step "writing the launcher at $LAUNCHER"
mkdir -p "$(dirname "$LAUNCHER")"
cat > "$LAUNCHER" <<EOF
#!/usr/bin/env bash
exec "$VENV_PY" -m delfin.agent.cli "\$@"
EOF
chmod +x "$LAUNCHER"
[ -x "$LAUNCHER" ] || die "launcher was not written"

# ---- 4. the key ---------------------------------------------------------------
# `delfin-agent credentials set NAME` reads the value through getpass, which
# opens /dev/tty -- a pipe cannot feed it. With DELFIN_API_KEY in the
# environment (a CI runner, a script) the value goes to the SAME store the
# CLI writes, through the same function; on a terminal it stays the CLI's own
# hidden prompt. Either way the value is never echoed and never in argv.
if [ "$FAKE" != 1 ] && { [ -n "$MODEL" ] || [ -t 0 ]; }; then
    CRED_NAME="$(credential_name "$PROVIDER" "$MODEL" || true)"
    step "connecting the model key"
    if [ -z "$CRED_NAME" ]; then
        warn "cannot tell which key the provider reads; store it yourself:"
        warn "  delfin-agent credentials set <NAME>"
    elif [ -n "${DELFIN_API_KEY:-}" ]; then
        log "storing $CRED_NAME from \$DELFIN_API_KEY (never echoed)"
        "$VENV_PY" -c 'import sys; from delfin.agent import credentials as c; sys.exit(0 if c.set_credential(sys.argv[1], sys.argv[2]) else 1)' \
            "$CRED_NAME" "$DELFIN_API_KEY" || die "could not store $CRED_NAME"
    elif [ -n "$MODEL" ]; then
        "$LAUNCHER" credentials set "$CRED_NAME" || die "key was not stored"
    else
        log "no --model given: connect one now, or later with"
        log "  delfin-agent credentials set $CRED_NAME"
        "$LAUNCHER" credentials set "$CRED_NAME" || true
    fi
fi

# ---- 5. doctor and the first answer -------------------------------------------
step "delfin-agent doctor"
"$LAUNCHER" doctor || warn "doctor reported FAILs; read them before the first turn"

step "first answer"
if [ "$FAKE" = 1 ]; then
    log "scripted turns through the fake engine (no model, no key)"
    # The documented headless scripted entry (worker.py --fake): one
    # JSON-RPC session over stdin. The shapes are measured on the product
    # (2026-12-03), not guessed: initialize MUST carry protocolVersion
    # (without it the worker answers -32602 and the prompt never runs);
    # every message is ONE line (a JSON body split over lines reads as two
    # bad lines); an immediate session.shutdown races the idle session and
    # ends it "eof" with exit 129 unanswered; ifIdle:true is refused while
    # a turn runs; stdin EOF alone is the same hangup (worker.py reader:
    # finally shutdown("eof", 129)) — so stdin must stay open until the
    # session ends BY SHUTDOWN, and the transcript is written to a file
    # and checked after the pipeline, because `grep -m1` on the pipe would
    # SIGPIPE the worker mid-answer and pipefail would call the answered
    # first turn a failed install.
    TRANSCRIPT="$(mktemp "${TMPDIR:-/tmp}/delfin-first-answer.XXXXXX")"
    # errexit and pipefail OFF for this one pipeline: the driver's printf
    # is EXPECTED to hit a closed stdin once the worker is gone, and the
    # worker's own exit must reach the named check below rather than kill
    # the script silently at the pipeline. Set in the parent, before the
    # pipe — a `set` inside the group would only reach the group's own
    # subshell. (`|| true` would not do either: it is itself a command and
    # overwrites PIPESTATUS before it can be read.)
    set +e
    set +o pipefail
    {
        printf '%s\n' \
            '{"jsonrpc":"2.0","id":0,"method":"initialize","params":{"protocolVersion":1,"client":"installer"}}' \
            '{"jsonrpc":"2.0","id":1,"method":"session.prompt","params":{"text":"say hello in one line","how":"queue"}}'
        # Wait for the turn to end (the writer flushes every line, so the
        # transcript is readable while the pipe runs), then ask for the
        # shutdown until the session says it ended — a shutdown answered
        # while a turn still runs only defers.
        i=2
        while [ "$i" -lt 62 ]; do          # poll every 5 s, <= 5 min
            sleep 5
            grep -q '"type":"session.ended"' "$TRANSCRIPT" 2>/dev/null && break
            printf '{"jsonrpc":"2.0","id":%d,"method":"session.shutdown","params":{"ifIdle":true}}\n' "$i" 2>/dev/null
            i=$((i + 1))
        done
    } | "$VENV_PY" -m delfin.agent.service.worker --fake --cwd "$REPO_DIR" \
        > "$TRANSCRIPT"
    WORKER_RC="${PIPESTATUS[1]}"
    set -e
    set -o pipefail
    if [ "$WORKER_RC" != 0 ]; then
        warn "the fake worker exited $WORKER_RC before the first answer ended; see $TRANSCRIPT"
        exit 1
    fi
    grep -q '"type":"text.ended"' "$TRANSCRIPT" \
        || { warn "the fake engine answered nothing on the protocol; see $TRANSCRIPT"; exit 1; }
    log "first answer: the fake engine answered on the protocol"
else
    "$LAUNCHER" run "say hello in one line" \
        ${MODEL:+--model "$MODEL"} ${PROVIDER:+--provider "$PROVIDER"}
fi

log "done -- delfin-agent is at $LAUNCHER"
