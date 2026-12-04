#!/usr/bin/env bash
set -euo pipefail

# ============================================================================
# delfin-accounts: one Linux account per person (the Pi's accounts variant).
#
# The default Pi setup puts everyone into the one account `delfin` (people
# mode, ~/people/<name>): one Unix user, an overview and no boundary. This
# variant gives each person an account of their own, with its own home
# (0700), API key, sessions, dashboard and SSH keys; the DELFIN installation
# is shared, read only, from the deploy account's $DELFIN_SHARED_ROOT
# (pi_bootstrap.sh with DELFIN_PI_ACCOUNTS=1 sets it up and installs this
# script as /usr/local/sbin/delfin-accounts, root-owned).
#
# Run by the admin (pi) with sudo:
#   sudo delfin-accounts add NAME [--host HOST] [--hours N] [--no-invite]
#        the account (no password, keys only), SSH allowed, the shared
#        install in its login shell, and an invitation DELFIN-NAME.zip in
#        the admin's ~/invites (as `delfin-people --invite`, into NAME's
#        own account)
#   sudo delfin-accounts invite NAME [--host HOST] [--hours N]
#        a new invitation (another PC, or the first one expired)
#   sudo delfin-accounts adopt NAME FOLDER
#        what NAME had in people mode (~DEPLOY_USER/people/FOLDER) into
#        their own home: what is missing is copied, links into the agent
#        account removed, its paths rewritten, the agent's project memory
#        renamed to the new paths; the folder itself stays
#   sudo delfin-accounts lock NAME     no login, processes stopped, phone
#        messenger bridge stopped and phones unpaired; files kept
#   sudo delfin-accounts unlock NAME   (the phone is paired again with /pair)
#   sudo delfin-accounts remove NAME [--keep-home]
#        lock, archive the home to $ARCHIVE_DIR (root only), delete the account
#   sudo delfin-accounts bridges
#        every active person's own phone messenger bridge enabled and
#        (re)started, every locked person's stopped (pi_messenger.sh and
#        delfin-deploy run it; nothing happens without the messenger)
#   sudo delfin-accounts list
# `delfin-people --add-person NAME` (and --invite-person, --lock-person,
# --unlock-person, --remove-person, --persons) is the same through sudo.
#
# Only accounts in the group $GROUP are persons: lock and remove refuse
# every other account (pi, delfin, system users).
# ============================================================================

CONF="${DELFIN_ACCOUNTS_CONF:-/etc/delfin/accounts.conf}"
GROUP="delfin-people"
# Who may read the shared installation: the persons and the agent account.
READERS="delfin-shared"
# What an invitation is built from: root's copy, written by delfin-deploy
# from the deployed tree. Never a path in the shared tree or an account.
LAUNCHER_ZIP="${DELFIN_ACCOUNTS_LAUNCHER_ZIP:-/usr/local/lib/delfin/delfin-windows-launcher.zip}"
SSHD_CONF="/etc/ssh/sshd_config.d/40-delfin-hardening.conf"
PEOPLE_TOOL="/usr/local/lib/delfin/delfin-people"
ARCHIVE_DIR="/var/backups/delfin-people"
# The phone messenger (scripts/pi/pi_messenger.sh): each person's own bridge
# is an instance of this template, running with the person's uid.
UNIT_DIR="${MESSENGER_UNIT_DIR:-/etc/systemd/system}"
BRIDGE_TEMPLATE="delfin-messenger-bridge@.service"
# The gateway's CLI (its user, its state) for unpairing a person's phones.
GW_USER="${MESSENGER_GATEWAY_USER:-delfin-gw}"
GW_PYTHON="${MESSENGER_GATEWAY_PYTHON:-/opt/delfin-messenger/bin/venv/bin/python}"
GW_STATE="${MESSENGER_STATE_DIR:-/var/lib/delfin-messenger}"
# revoke's exit code for "this person had no phone" (delfin/messenger/__main__.py NONE_PAIRED).
GW_NONE_PAIRED=3
# Where each person's bridge socket directory and the starter's requests are
# (pi_messenger.sh: delfin-messenger-bridge@.service, delfin-account-start).
BRIDGE_RUN="${MESSENGER_BRIDGE_RUN:-/run}"
ACCOUNT_STARTS="${MESSENGER_ACCOUNT_STARTS:-/run/delfin-account-start}"
SELF="$(readlink -f "$0")"
INVITE_HOURS=48

die() { echo "delfin-accounts: $*" >&2; exit 1; }

# A Linux user name that is also a launcher person name (remote_bootstrap.sh,
# delfin_people.sh): lower case, digits, _ and -, starting with a letter or
# _ (useradd's default rule, and never a leading dash or digit).
valid_name() { [[ "$1" =~ ^[a-z_][a-z0-9_-]{0,31}$ ]]; }

# The login-shell lines of a person: the shared installation, read only.
# Printed (not root): the launcher finds DELFIN through the active venv
# (remote_bootstrap.sh, VIRTUAL_ENV), the agent gets the box's sandbox
# settings (agent.env) and the dashboard/agent defaults (settings-defaults.json),
# under the person's own settings. All three are outside the agent account's
# reach: agent.env and settings-defaults.json are root's (delfin-deploy), the
# venv is the install account's.
shell_block() {
    local root="$1"
    [[ "$root" =~ ^/[A-Za-z0-9._/-]+$ ]] || die "invalid shared root: $root"
    cat <<EOF
# >>> delfin-accounts: the shared DELFIN installation (read only) >>>
export PATH="\$HOME/.local/bin:\$PATH"
if [ -f '$root/agent.env' ]; then . '$root/agent.env'; fi
if [ -f '$root/.venv/bin/activate' ]; then . '$root/.venv/bin/activate'; fi
if [ -f '$root/settings-defaults.json' ]; then export DELFIN_SETTINGS_DEFAULTS='$root/settings-defaults.json'; fi
# <<< delfin-accounts <<<
EOF
}

# Run as the person, with a clean environment: files in their home are
# written by them, so a link they placed there is never followed by root.
# Reading a person's file goes through here too: `run_as NAME cat FILE` reads
# with the person's rights, so a link to a file only root may read yields
# nothing.
run_as() {
    local who="$1" home
    shift
    home="$(getent passwd "$who" | cut -d: -f6)"
    runuser -u "$who" -- env -i HOME="$home" USER="$who" LOGNAME="$who" \
        PATH=/usr/local/bin:/usr/bin:/bin LANG=C.UTF-8 "$@"
}

# The person's home, as the person (called through run_as).
setup_home() {
    local root="$1" keep="$2"
    umask 077
    mkdir -p "$HOME/.delfin" "$HOME/.config/delfin" "$HOME/.ssh"
    # What the dashboard's Home tab shows and the agent works in, as the
    # agent account's home has them: a new person starts where everyone did.
    mkdir -p "$HOME/agent_workspace" "$HOME/calc" "$HOME/archive" "$HOME/office"
    # Sessions the person starts from their phone (neu NAME) get folders here.
    mkdir -p "$HOME/DELFIN-Handy"
    touch "$HOME/.ssh/authorized_keys"
    chmod 700 "$HOME/.ssh"
    chmod 600 "$HOME/.ssh/authorized_keys"
    if ! grep -qs '^# >>> delfin-accounts' "$HOME/.bashrc"; then
        shell_block "$root" >> "$HOME/.bashrc"
    fi
    if [[ "$keep" == 1 && ! -f "$HOME/.config/delfin/launcher-keep.conf" ]]; then
        printf '%s\n' "# Windows launcher: every connection keeps its dashboard (delfin-accounts)." \
            > "$HOME/.config/delfin/launcher-keep.conf"
    fi
    if ! grep -qs '^set -sg escape-time' "$HOME/.tmux.conf"; then
        printf '%s\n' "# Over SSH/VPN: wait long enough for the terminal's answers." \
            "set -sg escape-time 50" >> "$HOME/.tmux.conf"
    fi
}

shared_root() {
    local root=""
    [[ -f "$CONF" ]] || die "no $CONF: this box was not set up for one account per person (pi_bootstrap.sh with DELFIN_PI_ACCOUNTS=1)"
    root="$(sed -n 's/^DELFIN_SHARED_ROOT=//p' "$CONF" | head -n 1)"
    [[ "$root" =~ ^/[A-Za-z0-9._/-]+$ ]] || die "$CONF: no valid DELFIN_SHARED_ROOT"
    printf '%s' "$root"
}

deploy_user() {
    sed -n 's/^DELFIN_DEPLOY_USER=//p' "$CONF" 2>/dev/null | head -n 1
}

members() {
    getent group "$GROUP" | cut -d: -f4 | tr ',' ' '
}

is_person() {
    [[ " $(members) " == *" $1 "* ]]
}

require_person() {
    valid_name "$1" || die "NAME: a-z, 0-9, _ and -, starting with a letter or _"
    id "$1" >/dev/null 2>&1 || die "no account $1"
    is_person "$1" || die "$1 is not a DELFIN person (not in group $GROUP); nothing changed"
}

# Locked = the account's expiry date is reached (lock sets day 1). sshd's PAM
# account check refuses an expired account even with a valid key; a locked
# password ('!') alone does not stop a key login.
locked() {
    local expire today
    expire="$(getent shadow "$1" | cut -d: -f8)"
    today=$(( $(date +%s) / 86400 ))
    [[ -n "$expire" && "$expire" -le "$today" ]]
}

active_people() {
    local u out=""
    for u in $(members); do
        locked "$u" || out+=" $u"
    done
    printf '%s' "$out"
}

# sshd's allow-list (pi_harden_host.sh writes `AllowUsers pi delfin`): every
# person who is not locked is added, every other person taken out; the
# accounts that are not persons stay as they are. Checked with sshd -t before
# the reload, and put back when the check fails. The line is edited in that
# drop-in, not added in one of its own: sshd keeps the first AllowUsers it
# reads, so a second file's names were ignored (measured, OpenSSH 10.0).
sync_ssh() {
    local line word base="" person backup
    [[ -f "$SSHD_CONF" ]] || { echo "note: no $SSHD_CONF (host not hardened): no SSH allow-list to keep"; return 0; }
    line="$(grep -m1 -E '^[[:space:]]*AllowUsers[[:space:]]' "$SSHD_CONF" || true)"
    [[ -n "$line" ]] || return 0
    # A name without an account goes too: a removed person is no member any
    # more and would otherwise stay in the list as if it were pi or delfin.
    for word in ${line#*AllowUsers}; do
        is_person "$word" && continue
        id "$word" >/dev/null 2>&1 || continue
        base+=" $word"
    done
    person="$(active_people)"
    backup="$(mktemp "$SSHD_CONF.bak.XXXXXX")"
    cp -p "$SSHD_CONF" "$backup"
    awk -v new="AllowUsers${base}${person}" \
        'BEGIN{done=0} /^[[:space:]]*AllowUsers[[:space:]]/ && !done {print new; done=1; next} {print}' \
        "$backup" > "$SSHD_CONF.tmp"
    chmod 644 "$SSHD_CONF.tmp"
    mv -f "$SSHD_CONF.tmp" "$SSHD_CONF"
    if ! sshd -t; then
        mv -f "$backup" "$SSHD_CONF"
        die "sshd refused the new allow-list; the previous one is back"
    fi
    rm -f "$backup"
    systemctl reload ssh 2>/dev/null || systemctl reload sshd 2>/dev/null \
        || echo "warning: reload sshd yourself (systemctl reload ssh)" >&2
    echo "==> SSH allow-list: AllowUsers${base}${person}"
}

admin_invites() {
    local admin="${SUDO_USER:-root}" home
    home="$(getent passwd "$admin" | cut -d: -f6)"
    [[ -n "$home" ]] || { admin=root; home=/root; }
    install -d -m 700 -o "$admin" -g "$(id -gn "$admin")" "$home/invites"
    printf '%s %s' "$admin" "$home/invites"
}

invite() {
    local name="$1" host="$2" hours="$3" root package home out admin dir valid
    require_person "$name"
    locked "$name" && die "$name is locked: unlock first (delfin-accounts unlock $name)"
    package="$LAUNCHER_ZIP"
    [[ -f "$package" && ! -L "$package" ]] || die "launcher package not found: $package (deploy DELFIN first: deploy_pi.sh --shared)"
    [[ "$(stat -c %U "$package")" == root ]] || die "$package is not root's; nothing was made"
    [[ -x "$PEOPLE_TOOL" ]] || die "$PEOPLE_TOOL missing: run pi_bootstrap.sh with DELFIN_PI_ACCOUNTS=1 again"
    home="$(getent passwd "$name" | cut -d: -f6)"
    # delfin-people --invite, run as the person: the invitation's key and
    # its forced --enroll land in the person's own authorized_keys, the
    # server in the file is NAME@HOST, and the enroll command is the
    # root-owned copy, which the person cannot change.
    local args=(--invite "$name" --hours "$hours")
    [[ -n "$host" ]] && args+=(--host "$host")
    if ! out="$(run_as "$name" DELFIN_LAUNCHER_ZIP="$package" "$PEOPLE_TOOL" "${args[@]}" 2>&1)"; then
        printf '%s\n' "$out" >&2
        die "invitation for $name not made"
    fi
    read -r admin dir <<<"$(admin_invites)"
    # The file lies in the person's home: read and removed with the person's
    # rights (a link there to a root-only file reads as nothing), written by
    # root into the admin's directory under a name root chose.
    local tmp
    tmp="$(mktemp "$dir/.DELFIN-$name.XXXXXX")"
    if ! run_as "$name" cat -- "$home/invites/DELFIN-$name.zip" > "$tmp" || [[ ! -s "$tmp" ]]; then
        rm -f "$tmp"
        die "the invitation file for $name could not be read as $name"
    fi
    chown "$admin:$(id -gn "$admin")" "$tmp"
    chmod 600 "$tmp"
    mv -f "$tmp" "$dir/DELFIN-$name.zip"
    run_as "$name" rm -f -- "$home/invites/DELFIN-$name.zip"
    run_as "$name" rmdir -- "$home/invites" 2>/dev/null || true
    valid="$(grep -m1 -o 'Valid once, until [^ ]*' <<<"$out" || true)"
    echo "Invitation for $name: $dir/DELFIN-$name.zip"
    echo "  $(grep -m1 -o 'Server: [^ .]*@[^ ]*' <<<"$out" | sed 's/\.$//'). ${valid:-Valid once}."
    echo "  Give the file to $name like a temporary password: extract it, double-click"
    echo "  Install.cmd, press Start in DELFIN. It leads into $name's own account."
    echo "  Withdraw it: sudo delfin-accounts lock $name (or a new one replaces nothing: each is used once)."
}

# The python that runs the small fix-ups as the person: the shared
# installation's, or the system's before the first deploy.
pyexe() {
    local root="$1"
    if [[ -x "$root/.venv/bin/python" ]]; then printf '%s' "$root/.venv/bin/python"; else command -v python3; fi
}

# A copy of the agent account's literature index with its paths into the
# agent account's checkout moved to the shared installation (stdin -> the
# person's ~/.delfin/doc_index.json). argv: old prefix, new prefix.
INDEX_PY='
import json, os, sys
old, new = sys.argv[1], sys.argv[2]
home = os.path.expanduser("~")
data = json.load(sys.stdin)
text = json.dumps(data).replace(old, new)
path = os.path.join(home, ".delfin", "doc_index.json")
tmp = path + ".new"
with open(tmp, "w", encoding="utf-8") as fh:
    fh.write(text)
os.chmod(tmp, 0o600)
os.replace(tmp, path)
print("  literature index: own copy, %s documents" % data.get("document_count"))
'

# The person's own literature index (data, its paths rewritten), from the
# agent account, where the person has none or only a link into the agent
# account (people mode linked it; /home/<agent> is 0700, so a person reads
# nothing through it). Read as the agent account, written as the person.
own_runtime() {
    local name="$1" root="$2" deployer="$3" home dhome py
    [[ -n "$deployer" ]] || return 0
    home="$(getent passwd "$name" | cut -d: -f6)"
    dhome="$(getent passwd "$deployer" | cut -d: -f6)"
    [[ -n "$dhome" ]] || return 0
    py="$(pyexe "$root")"
    if run_as "$deployer" test -f "$dhome/.delfin/doc_index.json" \
        && { run_as "$name" test -L "$home/.delfin/doc_index.json" || ! run_as "$name" test -e "$home/.delfin/doc_index.json"; }; then
        run_as "$name" rm -f "$home/.delfin/doc_index.json"
        run_as "$deployer" cat "$dhome/.delfin/doc_index.json" \
            | run_as "$name" "$py" -I -c "$INDEX_PY" "$dhome/delfin/src/" "$root/src/"
    fi
    # The terminal's bun is NOT copied: nothing the agent account can write
    # may be executed by a person's account. A link into the agent account
    # goes; the person's DELFIN installs its own, pinned and checksummed
    # (delfin/agent/service/tui_setup.py), on first use.
    if run_as "$name" test -L "$home/.delfin/tools"; then
        run_as "$name" rm -f "$home/.delfin/tools"
        echo "  terminal runtime: the link into the agent account removed; installed on first use"
    fi
}

# What adopt leaves in the agent account: its own checkout, the index
# own_runtime rebuilds, the runtime the person installs itself, and every
# key store. Every other top-level dot entry is left too (adopt_skip):
# shell startup files, .config (autostart, user units) and the like are
# code a person's login would run, and the folder they come from was
# writable by the agent account. Only .delfin and .delfin_settings.json
# are taken.
ADOPT_SKIP=(delfin .delfin/doc_index.json .delfin/tools .delfin/credentials.json .delfin/credentials.json.bak .delfin/keyring)

# ADOPT_SKIP plus the top-level dot entries of FOLDER other than .delfin
# and .delfin_settings.json (listed as the agent account).
adopt_skip() {
    local deployer="$1" old="$2" e
    printf '%s\n' "${ADOPT_SKIP[@]}"
    run_as "$deployer" find "$old" -mindepth 1 -maxdepth 1 -name '.*' -printf '%f\n' 2>/dev/null \
        | while IFS= read -r e; do
            [[ "$e" == .delfin || "$e" == .delfin_settings.json ]] || printf '%s\n' "$e"
        done
    run_as "$deployer" find "$old/.delfin" -mindepth 1 -maxdepth 1 -name 'credentials*' -printf '.delfin/%f\n' 2>/dev/null || true
}

# Run as the person after the copy. argv: old folder, own home, agent home,
# shared root. Links into the agent account go (they lead nowhere this
# account may read); DELFIN's records get the new paths; the agent's
# project memory (~/.delfin/projects/<workspace path, / as ->) follows.
ADOPT_PY='
import os, re, shutil, sys
old, home, agent, root = (p.rstrip("/") for p in sys.argv[1:5])

def slug(p):
    return "-" + p.strip("/").replace("/", "-")

gone = 0
for d, dirs, files in os.walk(home):
    if d == os.path.join(home, ".cache"):
        dirs[:] = []
        continue
    for n in list(dirs) + files:
        p = os.path.join(d, n)
        if os.path.islink(p):
            target = os.readlink(p)
            if target == agent or target.startswith(agent + "/"):
                os.unlink(p)
                gone += 1
    dirs[:] = [x for x in dirs if not os.path.islink(os.path.join(d, x)) and os.path.isdir(os.path.join(d, x))]

pairs = [(re.compile(re.escape(old) + r"(?=[/\"\x27\s]|$)"), home),
         (re.compile(re.escape(agent + "/delfin/.venv/bin/python")), root + "/.venv/bin/python"),
         (re.compile(re.escape(agent + "/delfin/src/")), root + "/src/")]
files = [os.path.join(home, ".delfin_settings.json")]
for d, dirs, names in os.walk(os.path.join(home, ".delfin")):
    files += [os.path.join(d, n) for n in names
              if n.endswith((".json", ".jsonl")) and n != "doc_index.json"]
rewritten = 0
for p in files:
    if os.path.islink(p) or not os.path.isfile(p):
        continue
    try:
        with open(p, encoding="utf-8") as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError):
        continue
    new = text
    for pattern, to in pairs:
        new = pattern.sub(to, new)
    if new != text:
        mode = os.stat(p).st_mode & 0o777
        tmp = p + ".adopt-new"
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(new)
        os.chmod(tmp, mode)
        os.replace(tmp, p)
        rewritten += 1

moved = 0
projects = os.path.join(home, ".delfin", "projects")
if os.path.isdir(projects):
    o, h = slug(old), slug(home)
    for e in sorted(os.listdir(projects)):
        if e != o and not e.startswith(o + "-"):
            continue
        src, dst = os.path.join(projects, e), os.path.join(projects, h + e[len(o):])
        if not os.path.exists(dst):
            os.rename(src, dst)
        else:
            for d, dirs, names in os.walk(src):
                rel = os.path.relpath(d, src)
                os.makedirs(os.path.join(dst, rel), exist_ok=True)
                for n in names:
                    to = os.path.join(dst, rel, n)
                    if not os.path.exists(to):
                        shutil.copy2(os.path.join(d, n), to)
            # The copy under the old name goes only when every file of it
            # is in the new one with the same bytes; otherwise it stays.
            same = True
            for d, dirs, names in os.walk(src):
                rel = os.path.relpath(d, src)
                for n in names:
                    a, b = os.path.join(d, n), os.path.join(dst, rel, n)
                    try:
                        with open(a, "rb") as fa, open(b, "rb") as fb:
                            same = same and fa.read() == fb.read()
                    except OSError:
                        same = False
            if same:
                shutil.rmtree(src)
            else:
                print("  project memory %s kept beside %s: some files differ" % (e, os.path.basename(dst)))
        moved += 1
print("  links into the agent account removed: %d; files with new paths: %d; "
      "project memories moved: %d" % (gone, rewritten, moved))
'

adopt() {
    local name="$1" folder="$2" root deployer dhome home old py e missing
    require_person "$name"
    [[ "$folder" =~ ^[A-Za-z0-9_][A-Za-z0-9_.-]{0,63}$ ]] || die "FOLDER: the person's folder in people mode (~/people/FOLDER)"
    root="$(shared_root)"
    deployer="$(deploy_user)"
    [[ -n "$deployer" ]] || die "$CONF names no DELFIN_DEPLOY_USER"
    dhome="$(getent passwd "$deployer" | cut -d: -f6)"
    home="$(getent passwd "$name" | cut -d: -f6)"
    old="$dhome/people/$folder"
    run_as "$deployer" test -d "$old" || die "no folder $old"
    py="$(pyexe "$root")"
    echo "==> $name: what $old holds, into $home"
    local skip=() skips=()
    mapfile -t skips < <(adopt_skip "$deployer" "$old" | sort -u)
    for e in "${skips[@]}"; do skip+=("--exclude=./$e"); done
    # Read as the agent account, written as the person; nothing in the home
    # is overwritten (a file the person changed since stays theirs).
    run_as "$deployer" tar -C "$old" "${skip[@]}" -cf - . \
        | run_as "$name" tar -C "$home" --keep-old-files --no-same-owner -xf - 2>&1 \
        | grep -v -e 'File exists' -e 'Exiting with failure' >&2 || true
    run_as "$name" "$py" -I -c "$ADOPT_PY" "$old" "$home" "$dhome" "$root"
    own_runtime "$name" "$root" "$deployer"
    local prune=()
    for e in "${skips[@]}"; do prune+=(-path "$old/$e" -o); done
    # The project memory is compared under its new name (ADOPT_PY moved it).
    local oslug hslug
    oslug="-$(printf '%s' "${old#/}" | tr / -)"
    hslug="-$(printf '%s' "${home#/}" | tr / -)"
    missing="$(LC_ALL=C comm -23 \
        <(run_as "$deployer" find "$old" -xdev \( "${prune[@]}" -false \) -prune -o -type f -printf '%P\n' 2>/dev/null \
            | awk -v o=".delfin/projects/$oslug" -v h=".delfin/projects/$hslug" \
                'index($0, o) == 1 { r = substr($0, length(o) + 1); c = substr(r, 1, 1); if (r == "" || c == "-" || c == "/") { print h r; next } } { print }' \
            | LC_ALL=C sort) \
        <(run_as "$name" find "$home" -xdev -type f -printf '%P\n' 2>/dev/null | LC_ALL=C sort))"
    if [[ -n "$missing" ]]; then
        echo "  not in $home (left in $old):" >&2
        printf '%s\n' "$missing" | head -20 | sed 's/^/    /' >&2
    else
        echo "  everything of $old is in $home"
    fi
    echo "  the agent account keeps $old as it was; a running dashboard of $name keeps what it loaded until it is stopped"
}

# --- the phone messenger: each person's own bridge -------------------------
messenger_here() { [[ -f "$UNIT_DIR/$BRIDGE_TEMPLATE" ]]; }

# The instance's own settings: the person's home writable for it (sessions
# from the phone, /sync records) and their phone folder. systemd's %h would
# be root's home in a system unit.
bridge_dropin() {
    local name="$1" home="$2"
    cat <<EOF
# Written by delfin-accounts: $name's own phone messenger bridge.
[Service]
ReadWritePaths=$home
Environment=DELFIN_MESSENGER_WORKSPACES=$home/DELFIN-Handy
EOF
}

bridge_on() {
    local name="$1" home dir
    messenger_here || return 0
    home="$(getent passwd "$name" | cut -d: -f6)"
    [[ "$home" =~ ^/[A-Za-z0-9._/-]+$ ]] || { echo "warning: $name: no usable home; no phone bridge" >&2; return 0; }
    run_as "$name" mkdir -p -m 700 "$home/DELFIN-Handy"
    dir="$UNIT_DIR/delfin-messenger-bridge@$name.service.d"
    install -d -m 755 "$dir"
    bridge_dropin "$name" "$home" > "$dir/10-account.conf.new"
    chmod 644 "$dir/10-account.conf.new"
    mv -f "$dir/10-account.conf.new" "$dir/10-account.conf"
    systemctl daemon-reload
    systemctl enable "delfin-messenger-bridge@$name.service" >/dev/null 2>&1 || true
    if systemctl restart "delfin-messenger-bridge@$name.service"; then
        echo "==> $name: own phone messenger bridge running (delfin-messenger-bridge@$name)"
    else
        echo "warning: delfin-messenger-bridge@$name did not start (journalctl -u delfin-messenger-bridge@$name)" >&2
    fi
}

# The person's bridge socket directory, not only the socket: /run is root's,
# so no process of the person can make the directory again and bind a socket
# of its own where the gateway looks for their bridge.
bridge_dir_off() {
    local dir="$BRIDGE_RUN/delfin-messenger-bridge-$1"
    rm -rf --one-file-system -- "$dir" 2>/dev/null || true
    [[ ! -e "$dir" && ! -L "$dir" ]] || { echo "warning: $dir is still there" >&2; return 1; }
}

# The person's start requests (pi_messenger.sh delfin-account-start): every
# entry they own, by uid, whatever it is called.
starts_off() {
    local uid
    uid="$(getent passwd "$1" | cut -d: -f3)"
    [[ "$uid" =~ ^[0-9]+$ && -d "$ACCOUNT_STARTS" ]] || return 0
    find "$ACCOUNT_STARTS" -mindepth 1 -maxdepth 1 -uid "$uid" -exec rm -rf --one-file-system -- {} + 2>/dev/null || true
}

bridge_off() {
    local name="$1"
    messenger_here || [[ -d "$UNIT_DIR/delfin-messenger-bridge@$name.service.d" ]] || return 0
    systemctl disable --now "delfin-messenger-bridge@$name.service" >/dev/null 2>&1 || true
    rm -rf "$UNIT_DIR/delfin-messenger-bridge@$name.service.d"
    systemctl daemon-reload 2>/dev/null || true
    bridge_dir_off "$name" || true
    starts_off "$name"
    echo "==> $name: phone messenger bridge stopped"
}

# The person's phones unpaired in the gateway's store (as the gateway's user,
# its own CLI); the running gateway removes them from their chats. Without
# the messenger there is nothing to unpair; with it, anything but "unpaired"
# or "no phone was paired" is an error: the phones may still be bound.
phones_off() {
    local name="$1" rc=0
    messenger_here || [[ -e "$GW_PYTHON" ]] || return 0
    if [[ ! -x "$GW_PYTHON" ]]; then
        echo "ERROR: $name: phones NOT unpaired: the gateway's python $GW_PYTHON is missing" \
             "(sudo bash pi_messenger.sh --revoke-account=$name once it is back)" >&2
        return 1
    fi
    if ! id "$GW_USER" >/dev/null 2>&1; then
        echo "ERROR: $name: phones NOT unpaired: no gateway user $GW_USER" >&2
        return 1
    fi
    runuser -u "$GW_USER" -- env -i HOME="$GW_STATE" PATH=/usr/bin:/bin LANG=C.UTF-8 \
        DELFIN_MESSENGER_DIR="$GW_STATE/pairing" "$GW_PYTHON" -I -m delfin.messenger revoke --account "$name" \
        || rc=$?
    case "$rc" in
        0) return 0 ;;
        "$GW_NONE_PAIRED") echo "==> $name: no paired phone"; return 0 ;;
        *) echo "ERROR: $name: phones NOT unpaired (revoke exit $rc); they stay bound" \
                "(sudo bash pi_messenger.sh --revoke-account=$name)" >&2
           return 1 ;;
    esac
}

bridges() {
    local u
    messenger_here || { echo "no phone messenger with per-person bridges here (pi_messenger.sh)"; return 0; }
    for u in $(members); do
        if locked "$u"; then bridge_off "$u"; else bridge_on "$u"; fi
    done
}

add() {
    local name="$1" host="$2" hours="$3" no_invite="$4" root home keep=0 deployer
    valid_name "$name" || die "NAME: a-z, 0-9, _ and -, starting with a letter or _"
    root="$(shared_root)"
    deployer="$(deploy_user)"
    local existed=0
    if id "$name" >/dev/null 2>&1; then
        is_person "$name" || die "an account $name exists and is not a DELFIN person; nothing changed"
        existed=1
    fi
    getent group "$GROUP" >/dev/null || groupadd --system "$GROUP"
    # No password at all (the shadow entry stays '!'): keys only, and the
    # first key comes through the invitation. Run again for an existing
    # person, add only re-applies the setup below (nothing is replaced, a
    # lock stays) and makes no new invitation.
    if [[ "$existed" == 0 ]]; then
        useradd --create-home --shell /bin/bash --user-group --groups "$GROUP,$READERS" \
            --comment "DELFIN person" "$name"
    fi
    getent group "$READERS" >/dev/null || die "no group $READERS: run pi_bootstrap.sh with DELFIN_PI_ACCOUNTS=1 again"
    usermod -aG "$READERS" "$name"
    home="$(getent passwd "$name" | cut -d: -f6)"
    chmod 700 "$home"
    # The box's default for the launcher (pi_install.sh, DELFIN_PI_KEEP) is
    # the agent account's: a person gets the same. A file's existence only,
    # tested as that account (root follows no link of its).
    if [[ -n "$deployer" ]]; then
        local dhome
        dhome="$(getent passwd "$deployer" | cut -d: -f6)"
        [[ -n "$dhome" ]] && run_as "$deployer" test -f "$dhome/.config/delfin/launcher-keep.conf" && keep=1
    fi
    run_as "$name" bash "$SELF" _setup-home "$root" "$keep"
    echo "==> account $name: $home (0700), group $GROUP, no password login"
    own_runtime "$name" "$root" "$deployer"
    [[ -x "$root/.venv/bin/python" ]] \
        || echo "note: $root/.venv has no python yet: deploy DELFIN (deploy_pi.sh) before $name starts" >&2
    sync_ssh
    locked "$name" || bridge_on "$name"
    if [[ "$existed" == 1 ]]; then
        echo "$name was already a person: setup checked, no new invitation (delfin-accounts invite $name)"
    elif [[ "$no_invite" == 0 ]]; then
        invite "$name" "$host" "$hours"
    fi
}

stop_processes() {
    loginctl terminate-user "$1" >/dev/null 2>&1 || true
    pkill -KILL -u "$1" >/dev/null 2>&1 || true
}

lock() {
    local phones=0
    require_person "$1"
    usermod --expiredate 1 "$1"
    sync_ssh
    # The bridge first: systemd would start a killed bridge again. Then the
    # person's processes, then their phones; every step runs, whatever one
    # before it reported.
    bridge_off "$1"
    stop_processes "$1"
    if messenger_here; then bridge_dir_off "$1" || true; fi
    phones_off "$1" || phones=1
    if [[ "$phones" == 1 ]]; then
        echo "==> $1 locked: no login (SSH, keys included), processes stopped, files kept;" \
             "phones NOT unpaired (above)." >&2
        echo "    Undo: sudo delfin-accounts unlock $1"
        return 1
    fi
    echo "==> $1 locked: no login (SSH, keys included), processes stopped, phones unpaired, files kept."
    echo "    Undo: sudo delfin-accounts unlock $1"
}

unlock() {
    require_person "$1"
    chage --expiredate -1 "$1"
    sync_ssh
    bridge_on "$1"
    echo "==> $1 unlocked (a phone is paired again with /pair)"
}

remove() {
    local name="$1" keep_home="$2" home archive phones=0
    require_person "$name"
    home="$(getent passwd "$name" | cut -d: -f6)"
    # Out of sshd's list while still a member, then the account goes.
    usermod --expiredate 1 "$name"
    sync_ssh
    bridge_off "$name"
    stop_processes "$name"
    if messenger_here; then bridge_dir_off "$name" || true; fi
    phones_off "$name" || phones=1
    if [[ "$keep_home" == 1 ]]; then
        userdel "$name"
        echo "==> account $name removed; home kept: $home (owner is now a bare uid; sudo chown -R or rm -rf it)"
    else
        install -d -m 700 -o root -g root "$ARCHIVE_DIR"
        archive="$ARCHIVE_DIR/$name-$(date +%Y%m%d-%H%M%S).tar.gz"
        (umask 077 && tar --one-file-system -C "$(dirname "$home")" -czf "$archive" "$(basename "$home")")
        # Exit 12 is "mail spool not found": the account and home are gone.
        userdel --remove "$name" || true
        id "$name" >/dev/null 2>&1 && die "userdel did not remove $name"
        echo "==> account $name removed; its home is archived (root only): $archive"
    fi
    if [[ "$phones" == 1 ]]; then
        echo "==> $name: phones NOT unpaired (above): they stay bound to acct:$name" >&2
        return 1
    fi
}

list() {
    local u home state keys pending procs
    printf '%-16s %-8s %-5s %-8s %s\n' PERSON STATE KEYS INVITE PROCS
    for u in $(members); do
        home="$(getent passwd "$u" | cut -d: -f6)"
        if locked "$u"; then state=locked; else state=active; fi
        # The person's file, read with the person's rights (it may be a link).
        keys="$(run_as "$u" grep -c '^restrict,port-forwarding,pty ' "$home/.ssh/authorized_keys" 2>/dev/null || true)"
        if run_as "$u" grep -qs ' delfin-invite-' "$home/.ssh/authorized_keys"; then pending=pending; else pending=-; fi
        procs="$(pgrep -c -u "$u" 2>/dev/null || true)"
        printf '%-16s %-8s %-5s %-8s %s\n' "$u" "$state" "${keys:-0}" "$pending" "${procs:-0}"
    done
}

usage() {
    sed -n '/^# Run by the admin/,/^# every other account/p' "$SELF" | sed 's/^# \{0,1\}//' >&2
    exit 2
}

cmd="${1:-}"
[[ $# -gt 0 ]] && shift
case "$cmd" in
    shell-block) shell_block "${1:-}"; exit 0 ;;
    _setup-home) setup_home "${1:?}" "${2:-0}"; exit 0 ;;
    add|invite|adopt|lock|unlock|remove|list|bridges) ;;
    *) usage ;;
esac
name="" host="" hours="$INVITE_HOURS" no_invite=0 keep_home=0 folder=""
if [[ "$cmd" != list && "$cmd" != bridges ]]; then
    name="${1:-}"
    [[ $# -gt 0 ]] && shift
    [[ -n "$name" ]] || usage
    valid_name "$name" || die "NAME: a-z, 0-9, _ and -, starting with a letter or _"
fi
if [[ "$cmd" == adopt ]]; then
    folder="${1:-}"
    [[ $# -gt 0 ]] && shift
    [[ -n "$folder" ]] || usage
fi
while [[ $# -gt 0 ]]; do
    case "$1" in
        --host) host="${2:-}"; shift 2 || usage ;;
        --hours) hours="${2:-}"; shift 2 || usage ;;
        --no-invite) no_invite=1; shift ;;
        --keep-home) keep_home=1; shift ;;
        *) echo "unknown option: $1" >&2; usage ;;
    esac
done
[[ "$hours" =~ ^[0-9]{1,4}$ && "$hours" -ge 1 ]] || die "--hours: a whole number of hours"
[[ -z "$host" || "$host" =~ ^[A-Za-z0-9][A-Za-z0-9.-]{0,200}$ ]] || die "--host: a host name or IP"
[[ $EUID -eq 0 ]] || die "run with sudo"

case "$cmd" in
    add) add "$name" "$host" "$hours" "$no_invite" ;;
    invite) invite "$name" "$host" "$hours" ;;
    adopt) adopt "$name" "$folder" ;;
    lock) lock "$name" ;;
    unlock) unlock "$name" ;;
    remove) remove "$name" "$keep_home" ;;
    list) list ;;
    bridges) bridges ;;
esac
