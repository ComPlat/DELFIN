#!/usr/bin/env bash
# ============================================================================
# A real run of per-account phone pairing on a TEST host (never a real box).
#
#   sudo DELFIN_REALRUN_TEST_HOST=1 UV=/path/to/uv bash messenger_accounts_realrun.sh [--keep]
#
# Needs root, systemd and uv on a throw-away Linux (a VM, WSL). It refuses a
# host with /etc/delfin/accounts.conf or any delfin-messenger unit: those are
# real boxes. Everything it makes is named dt* or lives under /opt/dtest and
# is removed at the end (--keep leaves it for a look).
#
# What runs for real: two Linux accounts made by delfin-accounts add
# (dtanna, dtdirk), the units pi_messenger.sh writes for one account per
# person (delfin-messenger-bridge@.service, delfin-account-start.path and
# .service, the tmpfiles line), each person's bridge as a systemd instance
# with their uid, the root starter starting a person's own agent service
# (the real supervisor), the person's own `delfin-agent messenger pair`
# (pairing.cli_main), the real gateway with its store and router as its own
# user (dtgw). Only the SimpleX daemon is a fake (messenger_accounts_realrun_
# gw.py): no phone, no network.
#
# Each check prints PASS or FAIL; the exit code is the number of FAILs.
# ============================================================================
set -uo pipefail

KEEP=0
[[ "${1:-}" == "--keep" ]] && KEEP=1
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
T=/opt/dtest
GW=dtgw
A=dtanna
B=dtdirk
UNIT_DIR=/etc/systemd/system
FAILS=0

die() { echo "realrun: $*" >&2; exit 100; }
step() { printf '\n=== %s\n' "$*"; }
pass() { echo "PASS: $*"; }
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
check() { local what="$1"; shift; if "$@"; then pass "$what"; else fail "$what"; fi; }

[[ $EUID -eq 0 ]] || die "run as root"
[[ "${DELFIN_REALRUN_TEST_HOST:-}" == 1 ]] || die "set DELFIN_REALRUN_TEST_HOST=1: this is for a throw-away test host only"
# The cleanup deletes these accounts with their homes: never ones this run
# did not make.
for u in "$GW" "$A" "$B"; do
    ! id "$u" >/dev/null 2>&1 || die "a user $u exists already: not this run's to delete. Refused."
done
[[ ! -e "$T" && ! -L "$T" ]] || die "$T exists already: not this run's to delete. Refused."
[[ ! -e /etc/delfin/accounts.conf ]] || die "/etc/delfin/accounts.conf exists: a real box. Refused."
for u in delfin-messenger-gateway.service delfin-messenger-bridge.service delfin-messenger-bridge@.service; do
    [[ ! -e "$UNIT_DIR/$u" ]] || die "$UNIT_DIR/$u exists: a real messenger host. Refused."
done
UV="${UV:-$(command -v uv || true)}"
[[ -x "$UV" ]] || die "uv not found (UV=/path/to/uv)"
state="$(systemctl is-system-running 2>/dev/null || true)"
[[ "$state" == running || "$state" == degraded ]] || die "systemd is not running ($state)"

as_gw() {
    runuser -u "$GW" -- env -i HOME="$T/gw" PATH=/usr/bin:/bin LANG=C.UTF-8 DELFIN_MESSENGER_LANG=en \
        DELFIN_MESSENGER_DIR="$T/gw/pairing" DELFIN_MESSENGER_ACCOUNT_BRIDGES=/run \
        DELFIN_MESSENGER_SOCKET=/run/dtest-no-service-bridge/messenger.sock \
        "$T/venv/bin/python" -I "$T/src/scripts/pi/messenger_accounts_realrun_gw.py" "$@"
}
as_person() {
    local who="$1"; shift
    runuser -u "$who" -- env -i HOME="/home/$who" USER="$who" PATH="$T/venv/bin:/usr/bin:/bin" \
        LANG=C.UTF-8 "$@"
}

# The users this run made (added right before each is created); the cleanup
# touches no other account.
OURS=()
ours() { local u; for u in "${OURS[@]}"; do [[ "$u" == "$1" ]] && return 0; done; return 1; }

cleanup() {
    step "cleanup"
    local u
    for u in "$A" "$B"; do
        ours "$u" || continue
        systemctl disable --now "delfin-messenger-bridge@$u.service" >/dev/null 2>&1
        systemctl stop "delfin-account-$u.service" >/dev/null 2>&1
        pkill -KILL -u "$u" >/dev/null 2>&1
        id "$u" >/dev/null 2>&1 && userdel --remove "$u" >/dev/null 2>&1
        rm -rf "$UNIT_DIR/delfin-messenger-bridge@$u.service.d" "/run/delfin-messenger-bridge-$u"
    done
    systemctl disable --now delfin-account-start.path >/dev/null 2>&1
    rm -f "$UNIT_DIR/delfin-messenger-bridge@.service" "$UNIT_DIR/delfin-account-start.service" \
        "$UNIT_DIR/delfin-account-start.path" /etc/tmpfiles.d/delfin-account-start.conf
    rm -rf /run/delfin-account-start
    systemctl daemon-reload
    ours "$GW" && id "$GW" >/dev/null 2>&1 && userdel "$GW" >/dev/null 2>&1
    getent group delfin-people >/dev/null && [[ -z "$(getent group delfin-people | cut -d: -f4)" ]] && groupdel delfin-people
    getent group delfin-shared >/dev/null && [[ -z "$(getent group delfin-shared | cut -d: -f4)" ]] && groupdel delfin-shared
    rm -rf "$T" /var/backups/delfin-people
    echo "removed the test accounts, units and $T"
}
[[ "$KEEP" == 1 ]] || trap cleanup EXIT

# --------------------------------------------------------------------------
step "the installation under $T (root-owned code, Python 3.11, websockets pinned)"
rm -rf "$T"
install -d -m 755 "$T" "$T/src" "$T/shared" "$T/bin"
cp -R "$SRC/delfin" "$T/src/delfin"
install -d -m 755 "$T/src/scripts/pi"
cp "$SRC"/scripts/pi/*.sh "$SRC"/scripts/pi/*.py "$SRC"/scripts/pi/messenger-requirements.txt "$T/src/scripts/pi/" 2>/dev/null
find "$T/src" -name __pycache__ -prune -exec rm -rf {} +
chown -R root:root "$T/src" && chmod -R u=rwX,go=rX "$T/src"
UV_PYTHON_INSTALL_DIR="$T/python" "$UV" python install -q 3.11 || die "uv python install"
"$UV" venv -q --python "$(UV_PYTHON_INSTALL_DIR="$T/python" "$UV" python find 3.11)" "$T/venv" || die "uv venv"
"$UV" pip install -q --python "$T/venv/bin/python" --require-hashes --no-deps \
    -r "$SRC/scripts/pi/messenger-requirements.txt" || die "websockets"
# The agent engine's client for an OpenAI-compatible server (the shared
# installation of a real box has it): a session can be made, no model is asked.
"$UV" pip install -q --python "$T/venv/bin/python" "openai>=1.0" pyyaml psutil || die "the engine's packages"
site="$("$T/venv/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')"
echo "$T/src" > "$site/delfin-realrun.pth"
chmod -R go+rX "$T/python" "$T/venv"
ln -sfn "$T/venv" "$T/bin/venv"          # the gateway venv of pi_messenger.sh (PREFIX/bin/venv)
ln -sfn "$T/venv" "$T/shared/.venv"      # the shared installation's venv
: > "$T/shared/agent.env"; chmod 644 "$T/shared/agent.env"
# Every account's defaults (delfin-deploy writes the real one): a local
# model server that is never asked -- a session can be made without a key.
printf '{"agent": {"backend": "api", "provider": "ollama", "model": "realrun-none"}}\n' \
    > "$T/shared/settings-defaults.json"; chmod 644 "$T/shared/settings-defaults.json"
printf 'DELFIN_SHARED_ROOT=%s\n' "$T/shared" > "$T/accounts.conf"
getent group delfin-shared >/dev/null || groupadd --system delfin-shared
getent group delfin-people >/dev/null || groupadd --system delfin-people
OURS+=("$GW")
id "$GW" >/dev/null 2>&1 || useradd --system --home-dir "$T/gw" --create-home --shell /usr/sbin/nologin "$GW"
install -d -m 700 -o "$GW" -g "$GW" "$T/gw" "$T/gw/pairing"

step "the units pi_messenger.sh writes for one account per person"
render="$(mktemp)"
sed -n '1,/^# --- main ---/p' "$T/src/scripts/pi/pi_messenger.sh" \
    | sed 's/^\[ "$(id -u)" = "0" \] || die "run as root"$/:/' > "$render"
cat >> "$render" <<EOF
GW_USER=$GW
install_account_units
EOF
DELFIN_ACCOUNTS_CONF="$T/accounts.conf" MESSENGER_PREFIX="$T" MESSENGER_UNIT_DIR="$UNIT_DIR" \
    MESSENGER_SERVICE_HOME=/nonexistent bash "$render" || die "rendering the units"
rm -f "$render"
systemctl daemon-reload
systemctl enable --now delfin-account-start.path
check "the template unit is installed" test -f "$UNIT_DIR/delfin-messenger-bridge@.service"
check "/run/delfin-account-start is root:delfin-people 1730" \
    test "$(stat -c '%U:%G %a' /run/delfin-account-start)" = "root:delfin-people 1730"

ACC=(env DELFIN_ACCOUNTS_CONF="$T/accounts.conf" MESSENGER_UNIT_DIR="$UNIT_DIR"
     MESSENGER_GATEWAY_USER="$GW" MESSENGER_GATEWAY_PYTHON="$T/venv/bin/python"
     MESSENGER_STATE_DIR="$T/gw" bash "$T/src/scripts/pi/delfin_accounts.sh")

step "delfin-accounts add $A and $B: each gets their own bridge"
OURS+=("$A" "$B")
"${ACC[@]}" add "$A" --no-invite
"${ACC[@]}" add "$B" --no-invite
sleep 2
for u in "$A" "$B"; do
    check "delfin-messenger-bridge@$u is active" systemctl is-active --quiet "delfin-messenger-bridge@$u.service"
    check "the bridge of $u runs with $u's uid" \
        test "$(ps -o user= -p "$(systemctl show -p MainPID --value "delfin-messenger-bridge@$u.service")")" = "$u"
    check "/run/delfin-messenger-bridge-$u is $u:$GW 2750" \
        test "$(stat -c '%U:%G %a' "/run/delfin-messenger-bridge-$u")" = "$u:$GW 2750"
done
ls -la "/run/delfin-messenger-bridge-$A" "/run/delfin-messenger-bridge-$B"

step "one account cannot reach another account's bridge"
PROBE='import socket,sys
s=socket.socket(socket.AF_UNIX)
s.settimeout(5)
try:
    s.connect(sys.argv[1]); s.sendall(b"{\"cmd\":\"status\"}\n"); print("connected:", s.recv(200) or b"closed without an answer")
except OSError as e:
    print("refused:", type(e).__name__, e)'
out="$(as_person "$B" "$T/venv/bin/python" -I -c "$PROBE" "/run/delfin-messenger-bridge-$A/messenger.sock")"
echo "$B -> $A's socket: $out"
check "$B cannot connect to $A's bridge socket (the directory is closed)" grep -q "refused: PermissionError" <<<"$out"
out="$(as_person "$B" ls "/run/delfin-messenger-bridge-$A" 2>&1)"
check "$B cannot even list $A's bridge directory" grep -qi "permission denied" <<<"$out"
out="$(as_person "$A" "$T/venv/bin/python" -I -c "$PROBE" "/run/delfin-messenger-bridge-$A/messenger.sock")"
echo "$A -> $A's own socket: $out"
check "the bridge admits only the gateway's uid (even its own person gets no answer)" \
    bash -c '! grep -q "connected: b.{" <<<"$1"' _ "$out"
out="$(as_gw ask '{"cmd": "status", "person": "acct:'"$A"'"}')"
echo "gateway -> $A's bridge: $out"
check "the gateway reaches $A's bridge" bash -c '! grep -q refused <<<"$1"' _ "$out"

step "$A pairs a phone from her own account (delfin-agent messenger pair)"
fifo="$T/code-$A"; mkfifo -m 600 "$fifo"; chown "$A" "$fifo"
pairlog="$T/pair-$A.log"; : > "$pairlog"; chown "$A" "$pairlog"
as_person "$A" bash -c "exec '$T/venv/bin/python' -I -u -c 'import sys; from delfin.messenger.pairing import cli_main; sys.exit(cli_main([\"pair\"], timeout=60))' < '$fifo' > '$pairlog' 2>&1" &
pairpid=$!
exec 7>"$fifo"                       # keeps the CLI's stdin open until the code is written
sleep 2
as_gw round
sleep 1
check "the CLI was offered an invitation through $A's bridge" grep -q "REALRUNFAKE" "$pairlog"
as_gw connect 41
check "the phone is bound to acct:$A, unverified" bash -c 'grep -q "\"person\": \"acct:'"$A"'\", \"state\": \"unverified\"" <<<"$1"' _ "$(as_gw contact 41)"
sleep 2
code="$(as_gw code 41)"
echo "code sent to the fake phone: $code"
echo "$code" >&7
sleep 2
as_gw round
wait "$pairpid"; rc=$?
exec 7>&-
cat "$pairlog" | sed 's/REALRUNFAKE[0-9]*/<link>/'
check "the CLI says verified (exit 0)" test "$rc" = 0
check "the phone is verified for acct:$A" bash -c 'grep -q "\"person\": \"acct:'"$A"'\", \"state\": \"verified\"" <<<"$1"' _ "$(as_gw contact 41)"

step "$B pairs too (for the cross checks)"
fifo="$T/code-$B"; mkfifo -m 600 "$fifo"; chown "$B" "$fifo"
pairlog="$T/pair-$B.log"; : > "$pairlog"; chown "$B" "$pairlog"
as_person "$B" bash -c "exec '$T/venv/bin/python' -I -u -c 'import sys; from delfin.messenger.pairing import cli_main; sys.exit(cli_main([\"pair\"], timeout=60))' < '$fifo' > '$pairlog' 2>&1" &
pairpid=$!
exec 7>"$fifo"; sleep 2; as_gw round; sleep 1; as_gw connect 51; sleep 2
as_gw code 51 >&7; sleep 2; as_gw round; wait "$pairpid"; rc=$?; exec 7>&-
check "$B's phone is verified for acct:$B" test "$rc" = 0

step "a phone starts a session: in its own person's account, under their HOME"
for i in 1 2 3 4 5 6 7 8 9 10 11 12; do
    out="$(as_gw ask '{"cmd": "sessions", "person": "acct:'"$A"'"}')"
    grep -q '"sessions"' <<<"$out" && break
    sleep 3
done
echo "gateway -> $A's sessions: $out"
check "$A's agent service was started for the phone (root starter, as $A)" \
    test "$(ps -o user= -p "$(systemctl show -p MainPID --value "delfin-account-$A.service")" 2>/dev/null)" = "$A"
as_gw say 41 @41 "neu Probe"
sleep 3
as_gw sent @41 | tail -3
check "the session folder is in $A's home" test -d "/home/$A/DELFIN-Handy/Probe"
check "the folder is $A's" test "$(stat -c %U "/home/$A/DELFIN-Handy/Probe")" = "$A"
check "nothing was made in $B's home" test ! -e "/home/$B/DELFIN-Handy/Probe"
out="$(as_gw ask '{"cmd": "sessions", "person": "acct:'"$A"'"}')"
echo "gateway -> $A's sessions now: $out"
check "the new session runs in $A's own agent service" grep -q Probe <<<"$out"
out="$(as_gw ask '{"cmd": "sessions", "person": "acct:'"$B"'"}')"
check "$B's service lists no session of $A" bash -c '! grep -q Probe <<<"$1"' _ "$out"

step "no TCP port: the accounts' and the gateway's processes listen on none"
uids="$(id -u "$A")|$(id -u "$B")|$(id -u "$GW")"
tcp="$(ss -tlnpeH | grep -E " uid:($uids) " || true)"
echo "${tcp:-<none>}"
check "no TCP listener of $A, $B or $GW" test -z "$tcp"
ss -xlpH | grep -E "delfin-messenger-bridge-|delfin-$(id -u "$A")|delfin-$(id -u "$B")" | awk '{print $5}' | sort -u

step "lock $B: bridge stopped, phones unpaired, cut off"
"${ACC[@]}" lock "$B"
check "delfin-messenger-bridge@$B is no longer active" bash -c '! systemctl is-active --quiet "delfin-messenger-bridge@$1.service"' _ "$B"
check "$B's phone is unpaired" test "$(as_gw contact 51)" = "null"
out="$(as_gw ask '{"cmd": "sessions", "person": "acct:'"$B"'"}')"
echo "gateway -> $B after lock: $out"
check "the gateway reaches nothing of $B" grep -q refused <<<"$out"
systemctl start "delfin-messenger-bridge@$B.service" 2>/dev/null
mkdir -p "$UNIT_DIR/delfin-messenger-bridge@$B.service.d"
printf '[Service]\nReadWritePaths=/home/%s\n' "$B" > "$UNIT_DIR/delfin-messenger-bridge@$B.service.d/10-account.conf"
systemctl daemon-reload
systemctl start "delfin-messenger-bridge@$B.service" 2>/dev/null
sleep 1
check "even started by hand, a locked person's bridge does not run (ExecCondition)" \
    bash -c '! systemctl is-active --quiet "delfin-messenger-bridge@$1.service"' _ "$B"
check "$A is untouched by $B's lock" systemctl is-active --quiet "delfin-messenger-bridge@$A.service"
check "$A's phone stays verified" bash -c 'grep -q "\"state\": \"verified\"" <<<"$1"' _ "$(as_gw contact 41)"

step "result"
echo "$FAILS check(s) failed"
exit "$FAILS"
