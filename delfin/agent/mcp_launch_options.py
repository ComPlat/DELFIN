"""Option tables of the package runners ``mcp_launch_line`` reads.

Data only. A runner's option is read through these tables and nothing
else: an option a table does not name is a launch line the parser cannot
read (``unresolved``), never a switch guessed to take no value.

npm rows are copied from npm 11.6.0 (``@npmcli/config`` definitions and
shorthands, ``lib/utils/cmd-list.js``, ``bin/npx-cli.js``). uv, pipx,
pnpm, yarn and bun rows follow their command-line references; an option
missing here makes a line unresolved, which fails closed.
"""
from __future__ import annotations

#: npm options whose type is Boolean (``@npmcli/config`` definitions).
NPM_SWITCHES = frozenset({
    "all", "allow-same-version", "audit", "bin-links", "browser",
    "color", "commit-hooks", "description", "dev",
    "diff-ignore-all-space", "diff-name-only", "diff-no-prefix",
    "diff-text", "dry-run", "engine-strict", "expect-results", "force",
    "foreground-scripts", "format-package-lock", "fund",
    "git-tag-version", "global", "global-style", "if-present",
    "ignore-scripts", "include-staged", "include-workspace-root",
    "init-private", "install-links", "json", "legacy-bundling",
    "legacy-peer-deps", "link", "long", "offline",
    "omit-lockfile-registry-resolved", "optional", "package-lock",
    "package-lock-only", "parseable", "prefer-dedupe", "prefer-offline",
    "prefer-online", "production", "progress", "provenance",
    "read-only", "rebuild-bundle", "save", "save-bundle", "save-dev",
    "save-exact", "save-optional", "save-peer", "save-prod",
    "shrinkwrap", "sign-git-commit", "sign-git-tag", "strict-peer-deps",
    "strict-ssl", "timing", "unicode", "update-notifier", "usage",
    "version", "versions", "workspaces", "workspaces-update", "yes"})

#: npm options that take a value.
NPM_VALUE_OPTIONS = frozenset({
    "_auth", "access", "also", "audit-level", "auth-type", "before",
    "ca", "cache", "cache-max", "cache-min", "cafile", "call", "cert",
    "cidr", "cpu", "depth", "diff", "diff-dst-prefix",
    "diff-src-prefix", "diff-unified", "editor", "expect-result-count",
    "fetch-retries", "fetch-retry-factor", "fetch-retry-maxtimeout",
    "fetch-retry-mintimeout", "fetch-timeout", "git", "globalconfig",
    "heading", "https-proxy", "include", "init-author-email",
    "init-author-name", "init-author-url", "init-license",
    "init-module", "init-type", "init-version", "init.author.email",
    "init.author.name", "init.author.url", "init.license",
    "init.module", "init.version", "install-strategy", "key", "libc",
    "local-address", "location", "lockfile-version", "loglevel",
    "logs-dir", "logs-max", "maxsockets", "message", "node-gyp",
    "node-options", "noproxy", "omit", "only", "os", "otp",
    "pack-destination", "package", "prefix", "preid", "provenance-file",
    "proxy", "registry", "replace-registry-host", "save-prefix",
    "sbom-format", "sbom-type", "scope", "script-shell",
    "searchexclude", "searchlimit", "searchopts", "searchstaleness",
    "shell", "tag", "tag-version-prefix", "umask", "user-agent",
    "userconfig", "viewer", "which", "workspace"})

#: npm's shorthands, expanded before an option is read.
NPM_SHORTHANDS: dict[str, tuple[str, ...]] = {
    "?": ("--usage",),
    "B": ("--save-bundle",),
    "C": ("--prefix",),
    "D": ("--save-dev",),
    "E": ("--save-exact",),
    "H": ("--usage",),
    "L": ("--location",),
    "O": ("--save-optional",),
    "P": ("--save-prod",),
    "S": ("--save",),
    "a": ("--all",),
    "c": ("--call",),
    "d": ("--loglevel", "info"),
    "dd": ("--loglevel", "verbose"),
    "ddd": ("--loglevel", "silly"),
    "desc": ("--description",),
    "enjoy-by": ("--before",),
    "f": ("--force",),
    "g": ("--global",),
    "h": ("--usage",),
    "help": ("--usage",),
    "iwr": ("--include-workspace-root",),
    "l": ("--long",),
    "local": ("--no-global",),
    "m": ("--message",),
    "n": ("--no-yes",),
    "no": ("--no-yes",),
    "p": ("--parseable",),
    "porcelain": ("--parseable",),
    "q": ("--loglevel", "warn"),
    "quiet": ("--loglevel", "warn"),
    "readonly": ("--read-only",),
    "reg": ("--registry",),
    "s": ("--loglevel", "silent"),
    "silent": ("--loglevel", "silent"),
    "v": ("--version",),
    "verbose": ("--loglevel", "verbose"),
    "w": ("--workspace",),
    "ws": ("--workspaces",),
    "y": ("--yes",),
}

#: npm's commands (``lib/utils/cmd-list.js``).
NPM_COMMANDS = frozenset({
    "access", "adduser", "audit", "bugs", "cache", "ci", "completion",
    "config", "dedupe", "deprecate", "diff", "dist-tag", "docs",
    "doctor", "edit", "exec", "explain", "explore", "find-dupes",
    "fund", "get", "help", "help-search", "init", "install",
    "install-ci-test", "install-test", "link", "ll", "login", "logout",
    "ls", "org", "outdated", "owner", "pack", "ping", "pkg", "prefix",
    "profile", "prune", "publish", "query", "rebuild", "repo",
    "restart", "root", "run", "sbom", "search", "set", "shrinkwrap",
    "star", "stars", "start", "stop", "team", "test", "token",
    "undeprecate", "uninstall", "unpublish", "unstar", "update",
    "version", "view", "whoami"})

#: npm's command aliases (``lib/utils/cmd-list.js``).
NPM_ALIASES: dict[str, str] = {
    "add": "install",
    "add-user": "adduser",
    "author": "owner",
    "c": "config",
    "cit": "install-ci-test",
    "clean-install": "ci",
    "clean-install-test": "install-ci-test",
    "create": "init",
    "ddp": "dedupe",
    "dist-tags": "dist-tag",
    "find": "search",
    "hlep": "help",
    "home": "docs",
    "i": "install",
    "ic": "ci",
    "in": "install",
    "info": "view",
    "innit": "init",
    "ins": "install",
    "inst": "install",
    "insta": "install",
    "instal": "install",
    "install-clean": "ci",
    "isnt": "install",
    "isnta": "install",
    "isntal": "install",
    "isntall": "install",
    "isntall-clean": "ci",
    "issues": "bugs",
    "it": "install-test",
    "la": "ll",
    "list": "ls",
    "ln": "link",
    "ogr": "org",
    "r": "uninstall",
    "rb": "rebuild",
    "remove": "uninstall",
    "rm": "uninstall",
    "rum": "run",
    "run-script": "run",
    "s": "search",
    "se": "search",
    "show": "view",
    "sit": "install-ci-test",
    "t": "test",
    "tst": "test",
    "udpate": "update",
    "un": "uninstall",
    "unlink": "uninstall",
    "up": "update",
    "upgrade": "update",
    "urn": "run",
    "v": "view",
    "verison": "version",
    "why": "explain",
    "x": "exec",
}
#: npx's own rule (``bin/npx-cli.js``): what takes no value, what always
#: takes one, and the options npx removes (``-n`` drops its value too).
NPX_SWITCHES = NPM_SWITCHES | frozenset({
    "always-spawn", "ignore-existing", "shell-auto-fallback", "no-install",
    "quiet", "q", "version", "v", "help", "h"})
NPX_VALUE_OPTIONS = frozenset({
    "npm", "node-arg", "n", "package", "p", "cache", "userconfig", "call",
    "c", "shell"})
NPX_REMOVED = frozenset({"always-spawn", "ignore-existing",
                         "shell-auto-fallback", "npm", "node-arg", "n"})

#: npm options that change where a package is fetched from, how the
#: fetch is trusted, or what runs beside it: a line using one is read as
#: unresolved, whatever package it names.
NPM_FETCH_OPTIONS = frozenset({
    "registry", "userconfig", "globalconfig", "proxy", "https-proxy",
    "noproxy", "strict-ssl", "ca", "cafile", "cert", "key", "_auth",
    "replace-registry-host", "call", "shell", "script-shell",
    "node-options", "local-address"})

#: npm commands that install packages (their install scripts run).
NPM_INSTALL_COMMANDS = frozenset({"install", "ci", "install-test",
                                  "install-ci-test", "update"})

#: uv (``uvx`` / ``uv tool run`` / ``uv run``): options taking a value,
#: switches, and the ones that change the index or add packages.
UV_VALUE_OPTIONS = frozenset({
    "--from", "--with", "--with-editable", "--with-requirements",
    "--overrides", "--override", "--python", "-p",
    "--index", "--default-index", "--index-url", "-i", "--extra-index-url",
    "--find-links", "-f", "--index-strategy", "--keyring-provider",
    "--resolution", "--prerelease", "--fork-strategy", "--exclude-newer",
    "--exclude-newer-package", "--no-build-package", "--no-binary-package",
    "--config-setting", "-C", "--no-build-isolation-package", "--link-mode",
    "--refresh-package", "--reinstall-package", "--upgrade-package", "-P",
    "--cache-dir", "--python-preference", "--color", "--directory",
    "--project", "--config-file", "--allow-insecure-host", "--trusted-host",
    "--env-file", "--torch-backend", "--python-platform", "--extra",
    "--no-extra", "--group", "--no-group", "--only-group", "--package"})
UV_SWITCHES = frozenset({
    "--isolated", "--upgrade", "-U", "--reinstall", "--refresh",
    "--no-build", "--no-binary", "--no-sources", "--no-index", "--offline",
    "--no-cache", "-n", "--managed-python", "--no-managed-python",
    "--no-python-downloads", "--allow-python-downloads", "--quiet", "-q",
    "--verbose", "-v", "--native-tls", "--no-progress", "--no-config",
    "--help", "-h", "--version", "-V", "--no-env-file", "--preview",
    "--no-preview", "--compile-bytecode", "--no-build-isolation",
    "--show-resolution", "--all-extras", "--no-dev", "--dev", "--only-dev",
    "--all-groups", "--no-default-groups", "--module", "-m", "--script",
    "-s", "--gui-script", "--all-packages", "--no-project", "--no-sync",
    "--locked", "--frozen", "--active", "--no-active", "--no-editable",
    "--exact"})
UV_FETCH_OPTIONS = frozenset({
    "--index", "--default-index", "--index-url", "-i", "--extra-index-url",
    "--find-links", "-f", "--config-file", "--allow-insecure-host",
    "--trusted-host", "--env-file", "--overrides", "--override",
    "--keyring-provider", "--with-editable", "--with-requirements",
    # constraint files: their contents (a path, maybe a URL) pick releases
    "--constraints", "--constraint", "-c", "--build-constraints",
    "--build-constraint", "-b"})
#: uv options that add a package to the run.
UV_WITH_OPTIONS = frozenset({"--with", "-w"})

#: pipx (``pipx [global] run [opts] <spec|app>``).
PIPX_VALUE_OPTIONS = frozenset({"--spec", "--from", "--python", "--backend",
                                "--preinstall", "--pip-args", "--index-url",
                                "-i"})
PIPX_SWITCHES = frozenset({"--verbose", "-v", "--quiet", "-q", "--version",
                           "--help", "-h", "--editable", "-e",
                           "--system-site-packages", "--fetch-missing-python",
                           "--no-cache", "--path"})
PIPX_FETCH_OPTIONS = frozenset({"--pip-args", "--index-url", "-i"})

#: pnpm (global options, then ``dlx`` / ``create``).
PNPM_VALUE_OPTIONS = frozenset({"--dir", "-C", "--filter", "-F",
                                "--reporter", "--loglevel", "--package",
                                "--allow-build"})
PNPM_SWITCHES = frozenset({"--recursive", "-r", "--workspace-root", "-w",
                           "--silent", "-s", "--stream", "--aggregate-output",
                           "--color", "--no-color", "--use-stderr", "--help",
                           "-h", "--version", "-v"})
PNPM_FETCH_OPTIONS = frozenset({"--registry", "--shell-mode", "-c",
                                "--userconfig", "--globalconfig"})

#: yarn (berry: ``yarn dlx`` / ``yarn create``).
YARN_VALUE_OPTIONS = frozenset({"--package", "-p", "--cwd"})
YARN_SWITCHES = frozenset({"--quiet", "-q", "--help", "-h", "--version",
                           "-v"})
YARN_FETCH_OPTIONS = frozenset({"--registry"})

#: bun (``bunx`` / ``bun x`` / ``bun create``).
BUN_VALUE_OPTIONS = frozenset({"--package", "-p", "--cwd", "--revision"})
BUN_SWITCHES = frozenset({"--bun", "--no-install", "--verbose", "--silent",
                          "--help", "-h", "--version", "-v"})
BUN_FETCH_OPTIONS = frozenset({"--registry", "--config", "-c"})

#: Install verbs of pnpm, yarn and bun.
JS_INSTALL_VERBS = frozenset({"add", "install", "i", "update", "up",
                              "upgrade"})

#: Environment variable names (lower-cased) that, set by the launch line
#: or the server's own ``env``, change where a runner fetches from, how
#: the fetch is trusted, or what code runs with it.
FETCH_ENV_PREFIXES = ("npm_config_", "yarn_", "bun_", "pnpm_", "corepack_",
                      "uv_", "pip_", "pipx_", "node_", "dyld_",
                      "ssl_cert_")
FETCH_ENV_SUFFIXES = ("_proxy",)
FETCH_ENV_NAMES = frozenset({
    "home", "userprofile", "appdata", "localappdata", "xdg_config_home",
    "xdg_cache_home", "xdg_data_home", "path", "pythonpath", "pythonhome",
    "pythonuserbase", "requests_ca_bundle", "curl_ca_bundle", "ld_preload",
    "ld_library_path", "ld_audit",
    # npm's global prefix ($PREFIX/etc/npmrc); uv's system config
    # ($XDG_CONFIG_DIRS/uv/uv.toml, %PROGRAMDATA%\uv\uv.toml) and the
    # Windows names its directories are derived from
    "prefix", "xdg_config_dirs", "programdata", "allusersprofile",
    "systemdrive"})
#: Names inside those families that only change output or a choice the
#: launch line already shows; they do not move the fetch.
HARMLESS_ENV_NAMES = frozenset({
    "npm_config_loglevel", "npm_config_yes", "npm_config_update_notifier",
    "npm_config_fund", "npm_config_audit", "npm_config_progress",
    "npm_config_color", "uv_no_progress", "uv_python", "uv_link_mode",
    "uv_compile_bytecode", "pip_disable_pip_version_check", "pip_no_input",
    "node_env", "node_no_warnings"})
#: Names a shell reads at start-up to define or run commands.
SHELL_ENV_PREFIXES = ("bash_func_",)
SHELL_ENV_NAMES = frozenset({"bash_env", "env", "zdotdir", "shellopts",
                             "bashopts", "ps4", "ifs", "prompt_command"})
