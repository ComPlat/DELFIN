#!/usr/bin/env bash
# delfin-review's setup, in both Pi layouts (run as root):
#   delfin_review_setup.sh AGENT PYTHON [ADMIN]
# AGENT   the agent account (people mode: everyone's folders are its own)
# PYTHON  the DELFIN python that redacts each file as its account: the
#         shared installation's (one account per person) or the agent
#         account's own (one account)
# ADMIN   optional: the admin's login (pi). It may then read the copy
#         without its password -- delfin-review --list, --list FOLDER,
#         --show PATH and a refresh, nothing else -- so a reviewer (the
#         admin's own agent on another machine) can study the chats.
# Installs delfin_review.py (next to this script) as /usr/local/sbin/
# delfin-review, writes /etc/delfin/review.conf (the notice every person
# sees, the agent account, the python), makes the copy root's alone
# (/var/lib/delfin-review 0700, files 0600) and the access log
# (/var/log/delfin-review.log 0600), and starts the hourly timer.
set -euo pipefail
[[ $EUID -eq 0 ]] || { echo "delfin-review setup: run as root" >&2; exit 1; }
HERE="$(cd "$(dirname "$0")" && pwd)"
agent="${1:?agent account}"
py="${2:?DELFIN python}"
[[ "$agent" =~ ^[a-z_][a-z0-9_-]{0,31}$ ]] || { echo "delfin-review setup: invalid account $agent" >&2; exit 1; }
[[ "$py" =~ ^/[A-Za-z0-9._/-]+/python3?$ ]] || { echo "delfin-review setup: invalid python $py" >&2; exit 1; }
src="$HERE/delfin_review.py"
[[ -f "$src" ]] || src="$HERE/delfin-review.py"
install -D -m 755 -o root -g root "$src" /usr/local/sbin/delfin-review

install -d -m 755 -o root -g root /etc/delfin
tmp="$(mktemp /etc/delfin/.review.conf.XXXXXX)"
cat > "$tmp" <<EOF
# delfin-review (scripts/pi/delfin_review.py): the admin's redacted copy of
# every account's agent chats. notice= is shown to every person (dashboard
# Settings, invitation guide).
notice=On this DELFIN box the administrators can read your conversations with the DELFIN agent, to find out where the agent goes wrong and to improve it. Keys and passwords are removed from the copy, and every read of it is logged. Keep personal or confidential data out of your chats.
agent=$agent
python=$py
EOF
chown root:root "$tmp"
chmod 644 "$tmp"
mv "$tmp" /etc/delfin/review.conf

# The copy: root's alone. An earlier version let a group read it; its files
# are closed too (-P: no link is followed).
install -d -m 700 -o root -g root /var/lib/delfin-review
chown -R -P root:root /var/lib/delfin-review
chmod -R go-rwx /var/lib/delfin-review
[[ -e /var/log/delfin-review.log ]] || install -m 600 -o root -g root /dev/null /var/log/delfin-review.log
chown root:root /var/log/delfin-review.log
chmod 600 /var/log/delfin-review.log

cat > /etc/systemd/system/delfin-review.service <<'EOF'
[Unit]
Description=DELFIN: the admin's redacted copy of every account's agent chats

[Service]
Type=oneshot
ExecStart=/usr/local/sbin/delfin-review
Nice=10
IOSchedulingClass=idle
EOF
cat > /etc/systemd/system/delfin-review.timer <<'EOF'
[Unit]
Description=DELFIN: refresh the admin's copy of the agent chats every hour

[Timer]
OnBootSec=10min
OnUnitActiveSec=1h
Persistent=true

[Install]
WantedBy=timers.target
EOF
systemctl daemon-reload
systemctl enable --now delfin-review.timer >/dev/null 2>&1 || true

# The admin's password-free read. Named to sort after the hardening's
# 95-delfin-login-password (ADMIN ALL=(ALL) ALL): sudo takes the LAST rule
# that matches, so a reader rule sorted before it never applied (the Pi,
# 2026-12-01). The temporary file has a dot in its name: sudo skips it.
admin="${3:-}"
if [[ -n "$admin" && "$admin" != root ]]; then
    if [[ ! "$admin" =~ ^[a-z_][a-z0-9_-]{0,31}$ ]] || ! id -u "$admin" >/dev/null 2>&1; then
        echo "delfin-review setup: invalid admin $admin" >&2; exit 1
    fi
    install -d -m 750 -o root -g root /etc/sudoers.d
    rule=/etc/sudoers.d/97-delfin-review-reader
    tmp="$(mktemp /etc/sudoers.d/.97-delfin-review-reader.XXXXXX)"
    cat > "$tmp" <<EOF
# delfin-review: $admin reads the redacted copy of the agent chats without a
# password (list, list one folder, show one file, refresh). Every read is
# logged in /var/log/delfin-review.log with the admin's login.
Cmnd_Alias DELFIN_REVIEW_READ = /usr/local/sbin/delfin-review --list, /usr/local/sbin/delfin-review --list *, /usr/local/sbin/delfin-review --show *, /usr/local/sbin/delfin-review ""
$admin ALL=(root) NOPASSWD: DELFIN_REVIEW_READ
EOF
    chown root:root "$tmp"
    chmod 440 "$tmp"
    if visudo -cf "$tmp" >/dev/null; then
        mv "$tmp" "$rule"
        rm -f /etc/sudoers.d/40-delfin-review-reader
        echo "==> review: $admin reads the copy without its password (delfin-review --list / --show only)"
    else
        rm -f "$tmp"
        echo "delfin-review setup: the reader rule does not parse, not installed" >&2
    fi
fi
echo "==> review: agent chats of $agent and every person, redacted, hourly to /var/lib/delfin-review (root only; read with sudo delfin-review --list / --show, logged in /var/log/delfin-review.log)"
