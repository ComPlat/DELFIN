"""Paths outside the roots that a read without a question never reaches.

``bypass_scope.reads_anywhere`` lets bypassPermissions read outside the
session's roots without a grant. The secret deny globs, the process files
and the directories the cage masks are refused before it in every mode;
this module is the one list of what ELSE stays out of a grantless read,
because it holds credentials or another person's data although no secret
glob names it: shell start-up files and histories (exported keys), the
token files of other tools, browser, mail and chat profiles, keyrings, the
system's key material, DELFIN's own state, and every other account's home.

A path on this list is not forbidden: it falls back to the rule of every
other mode (the dialog, or a refusal with nobody to ask), and the user's
allow rules (``permission_rules``) still answer it. The cage masks and the
workspace deny globs are deliberately left as they are -- masking a shell's
rc file or a tool's token would cost legitimate commands their function.

Input of :func:`kept`: a resolved absolute path. Output: True when the
path, or a directory above it, is on the list. Fails closed.
"""

from __future__ import annotations

import fnmatch
import functools
import os
import re
from pathlib import Path

#: Relative to each home of this account. An entry covers the path and
#: everything below it.
HOME_KEPT: tuple[str, ...] = (
    # Shell start-up files (and their backups, ``.bashrc.bak``), their
    # environment and histories: where keys are exported and typed.
    ".bashrc*", ".bash_profile*", ".bash_login*", ".bash_logout*",
    ".bash_aliases*", ".profile*", ".zshrc*", ".zshenv*", ".zprofile*",
    ".zlogin*", ".zlogout*", ".kshrc*", ".cshrc*", ".tcshrc*", ".envrc",
    ".config/fish", ".config/zsh", ".pam_environment",
    ".config/environment.d", ".xprofile", ".xsessionrc", ".zhistory",
    ".zsh_sessions", ".local/share/zsh", ".local/share/fish",
    ".local/share/atuin", ".histdb",
    # Client and tool credentials no secret glob names.
    ".my.cnf", ".mylogin.cnf", ".codex", ".gemini", ".config/openai",
    ".claude.json", ".config/claude", ".huggingface",
    ".cache/huggingface/token", ".cache/huggingface/stored_tokens",
    ".vault-token", ".config/rclone", ".config/sops", ".age", ".config/age",
    ".config/hub", ".config/op", ".op", ".config/pip", ".pip",
    ".cargo/credentials", ".cargo/credentials.toml",
    ".gem/credentials", ".terraform.d", ".config/Code/User/globalStorage",
    ".condarc", ".boto", ".s3cfg", ".kaggle", ".config/wandb", ".netrc*",
    ".databrickscfg", ".oci", ".dbt", ".snowsql", ".mc", ".config/doctl",
    ".config/hcloud", ".config/glab-cli", ".terraformrc", ".m2/settings.xml",
    ".gradle/gradle.properties", ".composer/auth.json",
    ".config/composer/auth.json", ".config/pypoetry/auth.toml",
    ".config/containers/auth.json", ".yarnrc.yml", ".pulumi",
    ".config/exercism", ".continuum", ".config/binstar", ".vnc/passwd",
    ".smbcredentials", ".cifs", ".davfs2", ".subversion/auth",
    ".config/keepassxc", ".local/share/python_keyring", ".config/anthropic",
    ".anthropic", ".ansible/vault_pass*", ".vault_pass*", ".curlrc",
    ".wgetrc", ".gitconfig", ".config/git", ".rhosts", ".config/filezilla",
    ".lftp", ".ncftp", ".config/Nextcloud", ".config/Postman", ".ecryptfs",
    ".local/share/delfin",
    ".vscode-server/data/User/globalStorage", ".local/share/recently-used.xbel",
    # Browser, mail and chat profiles; keyrings and password stores.
    ".mozilla", ".config/google-chrome", ".config/chromium",
    ".config/BraveSoftware", ".config/microsoft-edge", ".config/vivaldi",
    ".config/opera", ".thunderbird", ".config/evolution",
    ".local/share/evolution", ".config/Slack", ".config/discord",
    ".config/Signal", ".config/Element", ".config/simplex", ".simplex",
    ".local/share/simplex", ".local/share/TelegramDesktop",
    ".local/share/keyrings", ".password-store", ".Xauthority",
    ".ICEauthority", ".jupyter", ".local/share/jupyter/runtime", ".ipython",
    ".msmtprc", ".fetchmailrc", ".muttrc", ".mutt", ".mailrc", ".purple",
    ".irssi", ".weechat", ".config/weechat", ".config/teams",
    ".config/Microsoft", ".config/joplin-desktop",
    # DELFIN's own state, wherever DELFIN_STATE points this run, and the
    # swarm's control directories.
    ".delfin", ".delfin-swarm", "delfin-swarm/ops",
)

#: Matched against every component of the path.
NAME_KEPT: tuple[str, ...] = (
    "*_history", ".*_history", ".histfile", ".lesshst", ".viminfo",
    ".wget-hsts", "history.sqlite", "*.keystore", "*.jks", "*.kdbx",
    "*.keytab", "wallet.dat", "id_rsa*", "id_dsa*", "id_ecdsa*",
    "id_ed25519*", "*api_key*", "*apikey*", "*api-key*", "*.token",
    "token.txt", "*_token", ".htpasswd", "krb5cc_*", "*.ovpn",
    "*.nmconnection", "jpserver-*.json", "kernel-*.json",
)

#: Absolute; an entry covers the path and everything below it.
SYSTEM_KEPT: tuple[str, ...] = (
    "/etc/shadow*", "/etc/gshadow*", "/etc/sudoers*", "/etc/security",
    "/etc/ssh/ssh_host_*", "/etc/ssl/private", "/etc/pki/tls/private",
    "/etc/wireguard", "/etc/NetworkManager/system-connections",
    "/etc/krb5.keytab", "/etc/ipsec.secrets", "/etc/ppp/*-secrets",
    "/var/lib/sss", "/var/lib/NetworkManager", "/var/log/auth.log*",
    "/var/log/secure*", "/var/spool/cron", "/var/mail", "/var/spool/mail",
    "/run/user", "/var/run/user", "/tmp/ssh-*", "/tmp/krb5cc_*",
    "/run/secrets", "/var/run/secrets", "/root",
    "/etc/postfix/sasl_passwd*", "/etc/mysql/debian.cnf", "/etc/openvpn",
    "/etc/kubernetes", "/etc/rancher", "/etc/sssd", "/etc/docker",
    "/var/lib/docker", "/var/lib/kubelet", "/etc/letsencrypt", "/etc/munge",
    "/etc/ldap.secret", "/etc/nslcd.conf", "/etc/slurm/slurmdbd.conf",
)


#: Entries a directory may hold before the walk stops and refuses.
WALK_LIMIT = 5000


def _prefixes(parts: tuple[str, ...]) -> list[str]:
    return ["/".join(parts[:i]) for i in range(1, len(parts) + 1)]


@functools.lru_cache(maxsize=1)
def _people_homes() -> tuple[Path, ...]:
    """Homes of a person's account (uid 0 or >= 1000) in the password
    database."""
    try:
        import pwd
        return tuple(Path(e.pw_dir) for e in pwd.getpwall()
                     if (e.pw_uid >= 1000 or e.pw_uid == 0)
                     and len(Path(e.pw_dir).parts) > 2
                     and Path(e.pw_dir).name != "nonexistent")
    except Exception:
        return ()


def own_homes() -> list[Path]:
    """This account's homes: HOME, the people-mode account home, and the
    home of the user id in the password database."""
    homes: list[Path] = []
    try:
        from .sandbox import _account_homes
        homes += _account_homes(Path.home())
    except Exception:
        pass
    try:
        import pwd
        homes.append(Path(pwd.getpwuid(os.getuid()).pw_dir).resolve())
    except Exception:
        pass
    return homes


def _other_home(path: Path, mine: list[Path]) -> bool:
    """*path* lies in the home of another account: under ``/home/<x>`` or
    a person's home in the password database, that is neither one of this
    account's homes nor holds one. ``/root`` is in :data:`SYSTEM_KEPT`."""
    homes = set(_people_homes())
    if len(path.parts) > 2 and path.parts[1] == "home":
        homes.add(Path("/home") / path.parts[2])
    for home in homes:
        if not (path == home or home in path.parents):
            continue
        if any(home == m or home in m.parents or m in home.parents
               for m in mine):
            continue
        return True
    return False


def kept(path: Path) -> bool:
    """Whether a grantless read of *path* (resolved) stays refused."""
    try:
        path = Path(path)
        if any(_NAME_RE.match(c) for c in path.parts[1:]):
            return True
        text = "/" + "/".join(path.parts[1:])
        if any(fnmatch.fnmatchcase(p, g) for p in _prefixes(
                tuple(text.split("/"))[1:]) for g in
               (s.lstrip("/") for s in SYSTEM_KEPT)):
            return True
        mine = own_homes()
        for home in mine:
            if path == home or home in path.parents:
                rel = path.relative_to(home).parts
                if any(fnmatch.fnmatchcase(p, g) for p in _prefixes(rel)
                       for g in HOME_KEPT):
                    return True
        return _other_home(path, mine)
    except Exception:
        return True


def _literal_head(pattern: str) -> str:
    return re.split(r"[*?\[]", pattern, maxsplit=1)[0]


def holds_kept(path: Path, secret_names: tuple[str, ...] = ()) -> bool:
    """Whether the directory *path* (resolved) holds something a grantless
    read may not reach: a home, a location of :data:`HOME_KEPT` or
    :data:`SYSTEM_KEPT` below it, or -- found by a walk that does not
    follow links -- an entry named like :data:`NAME_KEPT` or one of
    *secret_names* (the deny globs without a slash). True past
    :data:`WALK_LIMIT` entries, and on any error."""
    try:
        path = Path(path)
        if os.path.islink(path) or not os.path.isdir(path):
            return False
        prefix = str(path).rstrip("/") + "/"
        mine = own_homes()
        places = [str(h) + "/" for h in (*mine, *_people_homes())]
        places += ["/home/", *(_literal_head(s) for s in SYSTEM_KEPT)]
        places += [str(h) + "/" + e for h in mine for e in HOME_KEPT]
        if any(p.startswith(prefix) for p in places):
            return True
        names = re.compile("|".join(
            fnmatch.translate(g) for g in (*NAME_KEPT, *secret_names)))
        seen = 0
        for _dir, dirs, files in os.walk(path, followlinks=False):
            seen += len(dirs) + len(files)
            if seen > WALK_LIMIT or any(names.match(n) for n in (*dirs, *files)):
                return True
        return False
    except Exception:
        return True


_NAME_RE = re.compile("|".join(fnmatch.translate(g) for g in NAME_KEPT))
