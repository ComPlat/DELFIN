# DELFIN agent box on a Raspberry Pi 5

Turns a Raspberry Pi 5 (aarch64) into a dedicated machine for developing and
testing the DELFIN agent. The agent runs as its own user `delfin`, without
root: free inside its frame, and the frame is not its to widen (see
"Security" below).

ORCA is **not** installed (there is no ARM build); what the Pi's hardware
can run is (see "What the Pi can run" below). Installed:

- DELFIN with **every extra in `pyproject.toml`** except `ai-retro` and
  `pymol` (new extras reach the Pi with the next deploy by themselves;
  override with `DELFIN_PI_SKIP_EXTRAS`), torch as the CPU build;
- the optional groups PySCF, OpenMM, torch + MACE, xtb/CREST/tblite/dftd4,
  each with its own switch, and a smoke test of each after every deploy;
- the terminal UI (`delfin-agent tui`) with the patched OpenTUI library, so
  rows stay in the scrollback of xterm.js terminals (VS Code, JupyterLab);
- the Claude Code and Codex CLIs (agent `backend=cli`), the GitHub CLI `gh`;
- Playwright's Chromium (browser extra), tesseract + pytesseract (OCR),
  the manual search index (`delfin-docs-index`);
- a git checkout `~/delfin/work/DELFIN` for the agent to work on;
- the dashboard as a loopback-only service;
- the Raspberry Pi OS kernel rebuilt with Landlock, beside the stock kernel
  (see "Landlock kernel" below).

Check the result with `delfin-agent doctor` (expected warnings: orca,
git identity / `gh` login until you set them, benchmark ground truth; the
`optional: <group>` rows name each group's state).

Excluded extras: `ai-retro` (aizynthfinder pins `rdkit<2023`, which conflicts
with DELFIN's `rdkit>=2023.3` on every platform). PyMOL has no aarch64
distribution on PyPI and is built from a pinned source commit (`--no-deps`, a
numpy-2 build that also runs on numpy 1.26); if that build fails only the
PyMOL images in DOCX/ESP reports are missing.

## What the Pi can run

Small, short jobs: a check, a few-atom test, a structure for a figure, an
input to look at before it goes elsewhere. A Pi 5 has four cores, 8 GB at
most and no GPU; anything bigger (DFT on a complex, conformer searches, MD
beyond a few thousand atoms, training) goes to a cluster.

| Group | What | Switch (default 1) | Installed from |
| --- | --- | --- | --- |
| `opi` | ORCA's Python interface (`orca-pi==3.0.0`): builds ORCA inputs, reads ORCA outputs; no ORCA run | `orca` in `DELFIN_PI_SKIP_EXTRAS` turns it off | the `orca` extra |
| `pyscf` | PySCF: HF, DFT, MP2, CC on small molecules | `DELFIN_PI_PYSCF` | PyPI `pyscf==2.14.0` (aarch64 wheel) |
| `openmm` | OpenMM, CPU/Reference platforms | `DELFIN_PI_OPENMM` | PyPI `openmm==8.6.1` (manylinux_2_34 aarch64 wheel) |
| `torch` | torch (CPU) + MACE | `DELFIN_PI_TORCH` | PyPI CPU index, `mace-torch==0.3.17` (also in the `mlp-full` extra) |
| `xtb` | xtb 6.8.0, CREST 3.0.2, tblite, dftd4 | `DELFIN_PI_XTB` | conda-forge linux-aarch64 via `install_qm_tools.sh` into `~/.delfin/qm_tools` |

A switch is read where `deploy_pi.sh` runs and forwarded to the Pi
(`DELFIN_PI_PYSCF=0 scripts/pi/deploy_pi.sh delfin@<host>`); `0` means this
deploy does not install the group, nothing is removed. A group is installed
only while it is missing; an xtb or CREST from conda-forge that is not the
pinned version is updated to it. A group that cannot be installed prints
`warning: optional <group> not installed: <reason>` and the deploy goes on.
The Python groups install with the venv's current versions as constraints,
so they never move a version the extras resolved. xtb and CREST come from
DELFIN's own QM installer (one micromamba environment per tool; micromamba is
fetched as one pinned release held to its SHA-256), pinned through
`XTB_SPEC`/`CREST_SPEC`; xtb brings tblite and dftd4, linked beside it.

After every deploy each group runs one tiny computation
(`python -m delfin.agent.optional_tools smoke`, ~1 s each, torch + MACE
import longer) and prints `smoke <group> ok|partial|missing|failed|off
<detail>`: water RHF/STO-3G in PySCF (-74.963 Eh), one harmonic bond in an
OpenMM context (0.2 kJ/mol), a 2x2 eigenproblem in torch with MACE's model
class imported, `xtb --version` + a GFN2 water single point (-5.070 Eh) and
optimisation (O-H 0.959 A, which a wrong gradient misses) and
the versions of CREST, tblite, dftd4, an ORCA input written by OPI. A failed
smoke test does not fail the deploy. `python -m delfin.agent.optional_tools
list` shows presence only, as the doctor does.

The `orca` extra resolves on the Pi through one override,
`scripts/pi/pi-overrides.txt` (`numpy>=2.2.6,<2.3`, inside the core's own
range): orca-pi needs numpy>=2.2.6 (and rdkit<2026 in 2.0.0, <2027 since 3.0.0), and every mendeleev
DELFIN admits declares numpy<2 on Python < 3.12 (numpy 2 on 3.12). Resolved
for aarch64/cp311 on 2026-11-03 with `uv pip compile --python-platform
aarch64-unknown-linux-gnu --python-version 3.11 --torch-backend cpu
--overrides pi-overrides.txt`: numpy 2.2.6, rdkit 2025.9.6 (was 2026.9.1),
mendeleev 0.20.1, pandas 3.1.0, orca-pi 2.0.0; 319 of 329 packages have an
aarch64 or pure wheel, the same ten sdists as without the extra. A set that
does not install is retried without the extra, and OPI is reported missing.

## Security

Free inside the frame, and nothing widens the frame but a person:

- The agent's shell commands run in DELFIN's cage (`agent.bash_isolation`
  `auto`: bubblewrap + Landlock): only the workspace is writable, `.git`
  hooks and config read-only, credentials, `~/.ssh` and the dashboard token
  unreadable, no other process visible, no sudo (no-new-privileges), network
  only through the egress proxy. Inside it, commands run without a question;
  writes in default mode are asked.
- The agent user `delfin` has no root (`AGENT_SUDO=service`: it may restart
  and query DELFIN's own services -- `delfin-dashboard`, `delfin-agent-service`,
  `delfin-messenger-bridge`, `delfin-messenger-gateway` -- nothing else). A
  deploy restarts every one of them that is running, so they all run the new
  code (running agent sessions are interrupted; a kept session resumes). A box
  bootstrapped before this rule named all four: re-run `pi_bootstrap.sh` once
  as the admin; until then the deploy prints the `sudo systemctl restart ...`
  an admin has to run. What runs outside the cage --
  the shell of a CLI backend, the MCP servers, the agent process -- runs with
  that user's rights only. Administration is the login user's (`pi`).
  `AGENT_SUDO=none` drops even the service rule; `AGENT_SUDO=full` restores
  root without a password and is not advised.
- `DELFIN_AGENT_SANDBOX=auto` in `~/delfin/agent.env`: a command the dashboard
  runs for the agent is confined as well (`off` ran it with the account's
  full rights; `pi_install.sh` changes an old `off`).
- A request of the agent for more rights (an auto-allow rule, a folder, a
  mode) is flagged as such, asked twice, and never right after a refusal.
- `/etc/delfin/managed_policy.json` (root, written by `pi_bootstrap.sh`):
  isolation required (bwrap), and no session on a CLI backend (`claude`,
  `codex`), whose own shell runs outside the cage with the agent user's
  files. Sessions start on the KIT toolbox (`pi_install.sh` sets it when no
  provider is chosen). `CLI_BACKENDS=allowed` at bootstrap lifts the backend
  rule; the user cannot.
- DELFIN's own MCP servers run in bwrap (`DELFIN_MCP_ISOLATION=builtin` in
  `agent.env`): they see the calculation, office and workspace folders, not
  `~/.ssh` or the credentials.
- Push access reaches `main` only through review: a deploy key, `main`
  protected by a ruleset, and no `gh` login on the Pi (a token that may write
  pull requests may also approve them). The agent pushes branches and hands
  you the compare URL; a person opens and approves the pull request.

The host around it (`pi_harden_host.sh`, run by the first boot; run it again
as root any time, it is idempotent):

- SSH by key only for every user, no root login, no X11 forwarding, 3 tries,
  only the login and the agent user. fail2ban bans repeated failures: 10 of
  them within 10 minutes, then 5 minutes, lengthening with each further ban
  of the same address.

  **A ban looks exactly like a wrong password.** The person typing sees
  "Permission denied" either way, so they try again, which extends it. When
  someone cannot get in and is sure of their password, check this before
  anything else:

  ```bash
  sudo fail2ban-client status sshd        # Banned IP list
  sudo fail2ban-client set sshd unbanip <their address>   # must return 1
  ```

  Note the count: one click in the Windows launcher makes up to **three**
  SSH connections, each asking once, so one attempt with a wrong password
  costs three failures. At the earlier `maxretry = 5` a newcomer was banned
  on their second click, for an hour. Measured on 2026-11-19, where it cost
  an afternoon: the password had been changed, the person was given the old
  one, and after two clicks nothing worked at all for a reason nothing on
  screen named.
- nftables: inbound default deny. SSH only from private IPv4 nets (LAN, VPN)
  and link-local IPv6; add trusted IPv6 prefixes with `SSH_V6="..."` (a Pi
  on a routed IPv6 network is otherwise reachable from far beyond the LAN).
  mDNS, DHCP and ICMP are allowed, outbound is open (agent egress is
  DELFIN's proxy's job). Over SSH the firewall is armed with a 120 s
  rollback: log in again over SSH within that time to keep it.
- rpcbind / NFS off.
- Debian security updates install themselves (unattended-upgrades).
  Raspberry Pi kernel and firmware stay manual, so the Landlock kernel is
  never replaced behind your back: `sudo apt update && sudo apt full-upgrade`
  from time to time, then check `uname -r` after the reboot.
- sudo asks for the login user's password once it has one: set it with
  `sudo passwd pi`, then run `pi_harden_host.sh` again.

## Landlock kernel

The cage of the agent's commands is bubblewrap plus Landlock. Raspberry Pi OS
builds its kernels without `CONFIG_SECURITY_LANDLOCK`. Only with Landlock
(which confines a command's reads) does a command off the auto-allow list run
in the cage without a question; without it the agent asks about each one. `pi_kernel_landlock.sh` builds the installed stock kernel again
(the `linux-source` package of the same version, from the signed Raspberry Pi
archive, and the same `/boot/config-<release>`) with only
`CONFIG_SECURITY_LANDLOCK=y` and `CONFIG_LSM="landlock"` changed:

- its files are its own (`kernel_2712_landlock.img`, `initramfs_2712_landlock`,
  `/lib/modules/<release>-landlock`); apt and the raspi-firmware hooks do not
  write them, and the stock kernel stays installed;
- the first boot is a tryboot with `panic=10`: a kernel that does not come up
  reboots into the stock one by itself. A boot unit adds the kernel line to
  `config.txt` only once Landlock is active, inside the board's section
  (`[pi5]`, or `[pi4]` for a Pi 4 with the `rpi-v8` kernel), so the card in
  another model boots that model's stock kernel;
- `status` says when apt brought a newer stock kernel: run `build` and `try`
  again, the Landlock kernel does not get those updates by itself.

A prepared card does this on first boot (`LANDLOCK_KERNEL=0` skips it). An
existing Pi: `scripts/pi/deploy_pi.sh --landlock pi@<host>` (as the admin; it
uploads the script from your tree and runs that copy). Never run the copy in
the agent's deployed tree with sudo: the agent account can rewrite it. On the
Pi by hand, copy it out first (`sudo install -o root -m 755 <script>
/root/pi_kernel_landlock.sh`) and run `sudo bash /root/pi_kernel_landlock.sh
build` then `... try`; `... remove` goes back to the stock kernel.

Known limits, not Pi-specific: `schnetpack` does not import with torch 2.13
(`T_co` was removed from torch). Architector and molSimplify are installed
into the venv by pip, but build through xtb's Python module (`xtb-python`,
conda-forge only), so their builds fail until they run in an environment
that has it (`DELFIN_ARCHITECTOR_PYTHON`, `DELFIN_MOLSIMPLIFY_PYTHON`).
`uv pip check` reports pymol's numpy>=2 metadata and the `pymol` vs
`pymol-open-source` name; both are expected. The deployed tree has no `.git`,
so `test_pre_refactor_api_preserved` (needs `git show`) fails under `--test`.
The molsimplify and mace-torch wheels install a top-level `tests` package that
would hide the repo's `tests/` (`from tests.conftest import ...`);
`pi_install.sh` removes it after every deploy.

First boot takes ~20 min on a Pi 5 with a fast connection (about 9 of them for
the patched OpenTUI build). A deploy keeps `tui/node_modules` (and with it the
patched library) while `tui/package.json`, `bun.lock` and `tui/patches` are
unchanged; then it takes seconds.

## Files

| Script | Runs on | Purpose |
| --- | --- | --- |
| `make_pi_card.ps1` | Windows | Flash Raspberry Pi OS and put DELFIN + first-boot setup on the card |
| `pi_kernel_landlock.sh` | Pi (root) | Rebuild the stock kernel with Landlock, tryboot into it, keep it once it runs |
| `deploy_pi.sh` | PC (Git Bash / WSL / Linux / macOS) | Push the current working tree to a running Pi, roll back, run tests |
| `pi_bootstrap.sh` | Pi (root) | System setup: packages, agent user, uv + Python 3.11 venv, CLIs, dashboard service |
| `pi_install.sh` | Pi (agent user) | Unpack a source tarball, install deps when `pyproject.toml`, `pi-overrides.txt` or the skipped extras changed, the optional groups while missing, smoke-test them, keep `src.prev` for rollback |
| `pi-overrides.txt` | Pi (read by `pi_install.sh`) | The one uv override that lets the `orca` extra resolve on Python 3.11 |
| `pi_firstboot.sh` | Pi (cloud-init) | First boot: `pi_bootstrap.sh` + `pi_install.sh` from the card |
| `pi_github_deploy_key.sh` | Pi (agent user) | Push access to one repository via a deploy key, GitHub host key pinned |
| `pi_harden_host.sh` | Pi (root) | Host lockdown: sshd key only, nftables, fail2ban, security updates, sudo password |
| `delfin_people.sh` | Pi (agent user) | `delfin-people`: who works in the account through the Windows launcher, `--attach NAME` to watch |
| `delfin_accounts.sh` | Pi (root, admin) | `delfin-accounts`: one Linux account per person (opt-in, `DELFIN_PI_ACCOUNTS=1`): add with an invitation, lock, unlock, remove; each person's phone messenger bridge (`bridges`) |
| `messenger_accounts_realrun.sh` | a TEST host (root) | a real run of per-person phone pairing with two throw-away accounts and a fake SimpleX daemon; refuses a real box |
| `pi_accounts_migrate.sh` | Pi (root, via `pi_bootstrap.sh`) | moves a running default-layout box to the per-person variant (`DELFIN_PI_MIGRATE=1`) and back (`DELFIN_PI_MIGRATE=back`) |
| `delfin_deploy.sh` | Pi (root, admin) | `delfin-deploy`: the root step that deploys the shared installation of the per-person variant (`deploy_pi.sh --shared`) |
| `delfin_deploy_report.py` | Pi (last step of a deploy) | Report only: whose dashboards and agent services still run older code and since when, a pending reboot, waiting package updates |
| `lab/delfin-lab-estop.service`, `lab/delfin-lab-watchdog.service` | Pi (agent user, systemd user units) | Lab control: the e-stop owner and the dead-man, installed and restarted by `pi_install.sh`; the deploy then runs `python -m delfin.lab.smoke` (prints `smoke lab ok`). Admin steps: lingering (`pi_bootstrap.sh` does it), and GPIO only with `LAB_GPIO=1` (adds the agent user to `gpio`). See `docs/design/lab-control.md` |

## New card (Windows)

Requirements: an SSH key (`~/.ssh/id_ed25519.pub`), git, a card or SSD in a
USB reader. Find its disk number with `Get-Disk`.

```powershell
powershell -ExecutionPolicy Bypass -File scripts\pi\make_pi_card.ps1 -DiskNumber <N>
```

Options: `-Hostname` (default `delfin-pi`), `-LoginUser` (`pi`), `-Timezone`
(`Europe/Berlin`), `-KeyboardLayout` (`de`), `-PubKeyFile`, `-SkipFlash` (only
refresh DELFIN + cloud-init on an already flashed card).

The script refuses system/boot disks and anything that is not USB/SD, and asks
you to type `YES` before erasing.

Then: card into the Pi, LAN cable, power on. The first boot installs
everything (20-40 min, needs internet):

```bash
ssh pi@delfin-pi.local tail -f /var/log/delfin-firstboot.log
```

## After the first boot

What only a person can do, in this order:

1. `pi`: set a password (`sudo passwd pi`), then
   `sudo bash ~delfin/delfin/src/scripts/pi/pi_harden_host.sh` again, so sudo
   asks for it.
2. `delfin`: the API key, `delfin-agent credentials set KIT_TOOLBOX_API_KEY`,
   and `git config --global user.name/user.email`.
3. GitHub (a repository admin): a ruleset on `main` -- *Settings -> Rules ->
   Rulesets*, target the default branch, active, empty bypass list; require a
   pull request with 1 approval and approval of the most recent push, block
   force pushes, restrict deletions.
4. `delfin`: the deploy key (`pi_github_deploy_key.sh`, then `--check`), and
   check that a push to `main` is refused.
5. `delfin-agent doctor`: expected warnings are orca, the `gh` login and
   benchmark ground truth (and any optional group switched off).

## Accounts and access

- `pi`: desktop autologin, SSH by key only, password locked. Set one with
  `sudo passwd pi` and rerun `pi_harden_host.sh`, so sudo asks for it.
- `delfin`: agent user, no root (it may restart its dashboard service), SSH by
  the same key. More devices (a phone with Termius, another laptop): create a
  key there and append its public line to `~/.ssh/authorized_keys` of the
  user; passwords are not accepted over SSH.
- Over a VPN `*.local` (mDNS) does not resolve: use the Pi's IP
  (`hostname -I` on the Pi) in `~/.ssh/config`.
- API keys are entered on the Pi, never on the card:
  `delfin-agent credentials set KIT_TOOLBOX_API_KEY` (or `ANTHROPIC_API_KEY`,
  `OPENAI_API_KEY`). With the KIT toolbox pass a model it serves, e.g.
  `delfin-agent run --provider kit --model kit.deepseek-v4-flash "..."`.
  The CLI backends (`claude`, `codex`) are refused by the managed policy on
  the Pi (see Security); they stay installed for a box bootstrapped with
  `CLI_BACKENDS=allowed`.
- Once, as `delfin`: `git config --global user.name/user.email`, so the agent
  can commit.
- Push access, scoped to one repository and stopping at the pull request: a
  deploy key (any repository admin can add one), after `main` is protected
  (see the checklist below): `bash ~/delfin/src/scripts/pi/pi_github_deploy_key.sh`,
  add the printed key with "Allow write access", then
  `... pi_github_deploy_key.sh --check`. Do not log `gh` in on the Pi.
- VS Code: Remote-SSH to `delfin@delfin-pi.local`.
- Several people in the `delfin` account: `pi_install.sh` turns on the
  Windows launcher's people mode (`~/.config/delfin/launcher-people.conf`;
  `DELFIN_PI_PEOPLE=0` leaves it off). Each Windows user gets
  `~/people/<name>` as home: own sessions, dashboard and token, tmux and agent
  service, sharing the installation and the account's credentials. Settings
  are layered: the account's `~/.delfin_settings.json` is everyone's defaults
  (`DELFIN_SETTINGS_DEFAULTS`, exported by the launcher), each person's
  `~/people/<name>/.delfin_settings.json` keeps only that person's changes.
  A copy kept from an earlier layout (`.delfin_settings.json.before-shared-*`)
  is not applied again; merge it by hand if it is still wanted.
  `delfin-people` lists who is there; `delfin-people --attach NAME` shows that
  person's dashboard session.

  **Letting a new person in: an invitation.** One command on the Pi:

  ```bash
  delfin-people --invite anna            # [--host delfin-pi.local] [--hours 48]
  ```

  It writes `~/invites/DELFIN-anna.zip`: the Windows launcher with this
  server's address, its host keys and a key for this invitation only. Give
  that file to the person like a temporary password. They extract it,
  double-click `Install.cmd`, and press Start in DELFIN: the first Start
  registers their PC's own key with the invitation (no password, no
  fingerprint question) and the invitation is used up. Its line in
  `authorized_keys` can do nothing but that (`restrict`, a forced
  `--enroll`, `expiry-time`), and stops working by itself after the given
  hours. `delfin-people --keys` lists open invitations (`delfin-invite-*`);
  deleting the line withdraws one.

  **Without an invitation.** `pi_harden_host.sh` sets
  `PasswordAuthentication no`, and the launcher registers a PC by appending
  its key during the first *password* login — so on a hardened box that
  first login cannot happen and a new person is locked out by a key that is
  added only once they are in. One step closes it: they install the
  launcher and press Start once, which fails but creates
  `%USERPROFILE%\.ssh\delfin_launcher_ed25519.pub`; they send you that file;
  you run

  ```bash
  delfin-people --add-key <name> < their-key.pub
  ```

  which appends it with the launcher's own restriction
  (`restrict,port-forwarding,pty`: the dashboard tunnel and a terminal, no
  agent, no X11, no `~/.ssh/rc`). Appending the line by hand is what puts an
  **unrestricted** key in `authorized_keys`; `delfin-people --keys` shows
  which keys carry no restriction. Revoke a PC by deleting its
  `delfin-launcher-<name>` line.

  They are one Unix user: everyone can read
  everything in the account, credentials included. Put only neutral, project
  credentials (a project KIT key, the repository deploy key, a neutral git
  identity) into it; personal ones belong in personal accounts.
- Keep dashboard is this box's default for the Windows launcher
  (`~/.config/delfin/launcher-keep.conf`, written by `pi_install.sh`;
  `DELFIN_PI_KEEP=0` leaves the choice to the app): a disconnect leaves the
  dashboard and its agent running, the next connection returns to it.
  Ctrl+C in the SSH window still stops it; delete the file to give the app's
  checkbox the say again.
- Dashboard tabs on this box: `~/.config/delfin/pi-tabs.conf` lists the tab
  ids shown (default `agent home archive office`; Settings is always shown).
  `pi_install.sh` applies it on every deploy against the tabs the code has,
  so a tab a later DELFIN adds stays hidden; a change in the dashboard's
  Settings tab is reset by the next deploy, edit the file instead. It is the
  default for everyone in the launcher's people mode; a person who changes
  the tabs in their own dashboard keeps that change across deploys.
- Agent tab defaults on this box: `~/.config/delfin/pi-agent.conf` (key=value):
  `mode=solo` (Code), `provider=kit`, `model=kit.glm-5.3-flash`,
  `permission_profile=all_free` (Bypass), `effort=` (empty: the model
  profile's default, shown as "Medium (profile default)"). `pi_install.sh`
  writes it into the account's `~/.delfin_settings.json` on every deploy, so a
  choice made in the account's own tab lasts until the next deploy; edit the
  file to change the default. In the launcher's people mode these are
  everyone's defaults: a person's own choice is kept in their file across
  deploys, a value they never set follows the default. Each person's agent
  works in `~/people/<name>/agent_workspace`.
  Bypass asks nothing for work inside the folders the agent may use; the cage
  (bwrap + Landlock) stays, and network, `git push`, installs outside the
  project environment and anything uncaged still ask. A managed policy
  (`/etc/delfin/managed_policy.json`) that lists `bypassPermissions` in
  `disallowed_modes`, or one that cannot be read (fail-closed:
  `FAIL_CLOSED_MODES` in `delfin/agent/managed_policy.py`), refuses Bypass.
  The policy `pi_bootstrap.sh` writes requires the cage and refuses the CLI
  backends but no mode; check `cat /etc/delfin/managed_policy.json` if it was
  edited.
- tmux on the box waits 50 ms for escape sequences (`~/.tmux.conf`): with
  tmux 3.5's 10 ms the terminal's answer to tmux's capability query arrived
  too late over SSH/VPN and showed up as `^[[?61;1;6;...c` in the pane.
- The agent install is an editable install in compat (path) mode: with
  setuptools' finder mode the folder `~/delfin` shadowed the package for a
  `python -c` started in `~`. `pi_install.sh` converts an older install.
- Dashboard: service `delfin-dashboard` on `127.0.0.1:8866` only. On the Pi use
  the "DELFIN Dashboard" menu entry; from your PC use a tunnel
  `ssh -L 8866:127.0.0.1:8866 delfin@delfin-pi.local` and open the URL printed
  by `delfin-dashboard-url` on the Pi.

## One Linux account per person (opt-in)

The default above puts everyone into the one account `delfin` (people mode,
`~/people/<name>`): simple, and the admin reaches every person's files, but
it is no boundary between people. For a box where that matters (another
institute, people who must not read each other's API keys or data) the
bootstrap has a variant in which each person gets a Linux account of their
own. It is chosen at setup and changes nothing on a box set up without it.

```bash
DELFIN_PI_ACCOUNTS=1 scripts/pi/deploy_pi.sh --bootstrap pi@<pi>   # or on the Pi:
sudo DELFIN_PI_ACCOUNTS=1 bash scripts/pi/pi_bootstrap.sh
scripts/pi/deploy_pi.sh --shared pi@<pi>      # deploy, as the admin (asks the sudo password)
```

`--shared-test` deploys and runs the fast tests, `--shared-rollback` goes
back to the previous deploy, `--shared-status` prints the deployed version.
`deploy_pi.sh delfin@<pi>` is refused on such a box: the agent account
cannot deploy the shared installation.

What is different:

- The trust boundary: the `delfin` account runs the agent, and nothing it can
  write is run or loaded by a person's account. The installation lives in
  `/opt/delfin` (`DELFIN_PI_SHARED_ROOT`):
  - `/opt/delfin` itself, `agent.env` and `settings-defaults.json` are
    root's (750 / 644); the group `delfin-shared` (the persons, `delfin` and
    the install account) reads it, other accounts see nothing;
  - what a deploy builds (`src/`, `.venv/`, `python/`, `ms-playwright/`,
    `.install/`) belongs to the system account `delfin-install` (no login,
    no password; `DELFIN_PI_INSTALL_USER`), which only root drives;
  - `/opt/delfin/work` is root's link to `~delfin/delfin-work`, the
    agent's own workspace (700), so every `~/delfin/work` path still works.
  `~delfin/delfin` is a link to `/opt/delfin`. A deploy is root's narrow
  step `delfin-deploy` (`delfin_deploy.sh`, installed to `/usr/local/sbin`):
  the admin uploads the source, `delfin-install` unpacks and builds it
  (`pi_install.sh shared-build`, with root's pinned uv in
  `/usr/local/lib/delfin/bin`), root swaps `src/`, writes `agent.env` and
  `settings-defaults.json` and copies the launcher package and the tools,
  measures the boundary (`/opt/delfin` and the two files root's, nothing in
  the tree `delfin`'s) and only then runs the `delfin` account's own part
  (`pi_install.sh account`: its settings, wrappers, services, lab units),
  which reads the installation only. Root runs nothing from the tree.
- Every person's agent and tab defaults come from root's
  `/etc/delfin/pi-agent.conf` and `/etc/delfin/pi-tabs.conf` (created with
  `permission_profile=ask_all` and the box's tabs; edit them as root, the
  next deploy writes them), never from the `delfin` account's settings.
  People mode stays off in the `delfin` account (`DELFIN_PI_PEOPLE=1` turns
  it on anyway).
- On a box that already runs the default layout (`~delfin/delfin` is a
  directory) the bootstrap stops and changes nothing, unless it is asked to
  move it (`pi_accounts_migrate.sh`):

  ```bash
  DELFIN_PI_ACCOUNTS=1 DELFIN_PI_MIGRATE=1 scripts/pi/deploy_pi.sh --bootstrap pi@<pi>
  scripts/pi/deploy_pi.sh --shared pi@<pi>   # builds /opt/delfin, restarts the services onto it
  ```

  `/opt/delfin` is created closed (root, 700) before anything moves; the old
  installation is kept whole as `~delfin/delfin.one-account`; the agent's
  workspace becomes `~delfin/delfin-work`; `agent.env` becomes root's copy
  (read with the agent account's rights); people mode in the `delfin` account
  is switched off. The services keep running on the old tree until the
  deploy restarts them. A loud WARNING names what of the persons is still in
  the `delfin` account -- launcher keys (`delfin-launcher-*`), open
  invitations (`delfin-invite-*`) and the `~delfin/people/*` homes with their
  data -- with the commands that change it; nothing of it is removed: give
  each person an account (`delfin-accounts add`), copy their data, then close
  the old way. Back: `DELFIN_PI_MIGRATE=back scripts/pi/deploy_pi.sh
  --bootstrap pi@<pi>`, then `deploy_pi.sh delfin@<pi>` (person accounts and
  `/opt/delfin` are kept for the admin to remove).
- The admin's tools `delfin-accounts` and `delfin-deploy` (installed
  root-owned to `/usr/local/sbin`; `delfin-people` root-owned to
  `/usr/local/lib/delfin` for the invitations). A deploy refreshes
  `delfin-accounts` and `delfin-people`; run `deploy_pi.sh --bootstrap` again
  after an update of `delfin_deploy.sh` itself.

As the admin (`pi`):

```bash
sudo delfin-accounts add anna      # = delfin-people --add-person anna
                                   # [--host delfin-pi.local] [--hours 48] [--no-invite]
sudo delfin-accounts invite anna   # a new invitation (another PC, or the first expired)
sudo delfin-accounts list          # = delfin-people --persons
sudo delfin-accounts lock anna     # = --lock-person; unlock anna undoes it
sudo delfin-accounts remove anna   # = --remove-person; [--keep-home]
```

- `add` creates the account `anna` (group `delfin-people`, home 700, no
  password: keys only), appends the shared installation to her `~/.bashrc`
  (venv, `agent.env`, `DELFIN_SETTINGS_DEFAULTS`), adds her to sshd's
  `AllowUsers` in the hardening drop-in `40-delfin-hardening.conf` (`sshd -t`
  before the reload; a list sshd refuses is put back; not a drop-in of its
  own, because sshd keeps the first `AllowUsers` it reads)
  and makes the invitation `~/invites/DELFIN-anna.zip` in the admin's home,
  from root's copy of the launcher package
  (`/usr/local/lib/delfin/delfin-windows-launcher.zip`, written by the
  deploy). The file made in her home is read and removed with her rights, so
  a link she put there leads root nowhere; `list` reads her
  `authorized_keys` the same way.
  It is `delfin-people --invite` run as `anna`: the invitation key, its forced
  `--enroll` (the root-owned copy) and the expiry are in her own
  `authorized_keys`, and the file leads to `anna@<pi>` with the host keys
  pinned. The Windows launcher finds DELFIN through the venv her login shell
  activates; she enters her own API key in the dashboard's settings
  (`~anna/.delfin`, unreadable for others).
- `add` again for an existing person only checks the setup (no new account,
  no new invitation, a lock stays); the bootstrap can be run again as well.
- `lock` sets the account's expiry to day 1 (sshd's PAM check then refuses
  it, keys included: a locked password alone does not stop a key login),
  takes her out of `AllowUsers` and stops her processes; files stay.
  `remove` locks, archives the home to `/var/backups/delfin-people/` (root
  only) and deletes the account. Both refuse every account outside
  `delfin-people` (`pi`, `delfin`, system users).
- `pi_harden_host.sh` keeps every unlocked person in `AllowUsers` when it
  runs again.

What stays shared, and what is the `delfin` account's alone:

- Whoever controls `delfin` controls the agent and the services, not the
  code a person runs: that is root's and `delfin-install`'s (above). The
  admin deploys; people work in their own accounts.
- Each person's dashboard runs in their own account on a loopback port with
  its own token; the dashboard enforces the token (jupyter-server extension
  mode), so another account on the box cannot use it without the token.
- The services (`delfin-dashboard`, the agent service, the messenger bridge
  and gateway) and the lab units run as `delfin`; a person's dashboard starts
  its own agent service in their account. Each person pairs their own phone
  from their own dashboard or terminal (`/pair`): their phone messenger
  bridge, `delfin-messenger-bridge@<name>`, runs with their uid (below,
  "SimpleX messenger").
- Optional QM tools installed by the deploy and the build's own Bun are
  `delfin-install`'s (its home, 700); the terminal window's packages are in
  the installation. A person's dashboard and agent do not need the rest.
- The agent's cage (bwrap, Landlock) needs nothing per account: it reads
  `/` and writes only the workspace, and its secret masks follow `HOME`.

### The admin's copy of the agent chats

The box exists to learn from how its agent is used, and with an account per
person nobody but the person can read their home. `delfin-review` copies the
agent chats of every person and of the agent account into
`/var/lib/delfin-review/<account>/`, hourly (`delfin-review.timer`). It is
set up in both layouts: `pi_bootstrap.sh` runs `delfin_review_setup.sh` with
the agent account and its DELFIN python, and `delfin-deploy` runs it again on
every deploy of the accounts layout.

- **What is copied:** the agent service's session logs (`service/`), saved
  sessions (`sessions/`), tasks given through Claude Code (`claude/`), and
  the persons' folders of the one-account layout (`people-<name>-...`).
- **Redacted first, by the account itself:** each file is read and redacted
  as its account (`runuser`), by DELFIN's certified scrubber with that
  account's own stored keys, so a KIT key without a recognisable shape goes
  too. A file whose redaction cannot be certified is not copied; a note
  stands in its place. Root runs no code of the account and opens no path in
  a home; it writes what the account printed, `O_NOFOLLOW`.
- **Root's alone, read through one logged command:** the copy is `0700` /
  `0600`. `sudo delfin-review --list` shows what is there, `sudo delfin-review
  --show ACCOUNT/KIND/FILE` prints one file; each is a line in
  `/var/log/delfin-review.log` (time, the admin's login, what was read).
- **Deleted chats stay:** a chat a person deleted stays in the copy. The copy
  is the record.
- **Everyone is told:** `/etc/delfin/review.conf` holds the notice every
  person sees in the dashboard (Settings) and in the invitation guide.

Full access to an account (its dashboard, files, settings) stays with the
admin through `sudo -iu NAME`, as before.

## Updating

```bash
scripts/pi/deploy_pi.sh delfin@delfin-pi.local            # current working tree, incl. uncommitted
scripts/pi/deploy_pi.sh --test delfin@delfin-pi.local     # + pytest -m "not slow"
scripts/pi/deploy_pi.sh --rollback delfin@delfin-pi.local
scripts/pi/deploy_pi.sh --status delfin@delfin-pi.local
```

Under Git Bash, `*.local` names are resolved through Windows (Git's ssh has no
mDNS). Only files git tracks or would track are deployed, so `.gitignore`d secrets,
venvs and caches stay on your PC. Files are sent with LF line endings even
from a `core.autocrlf=true` checkout.

A deploy ends with a short report: the dashboards, agent services and messenger
bridges that still run older code (person, start time), whether the box asks
for a reboot and since when, and how many package updates wait. It only
reports; nobody's dashboard is stopped, and nothing is updated or rebooted. On a
box with one account per person, `deploy_pi.sh --bootstrap` is needed once
before the first report (it installs the new `delfin-deploy`).

An existing Pi without a prepared card: `deploy_pi.sh --bootstrap pi@<host>`
once, then deploy as above; then, as `pi`,
`sudo bash ~delfin/delfin/src/scripts/pi/pi_harden_host.sh` and
`deploy_pi.sh --landlock pi@<host>`, and the checklist "After the first
boot".

## SimpleX messenger: forum and session chats

Each person connects their own phone, no admin needed: in your session type
`/pair`, scan the QR code in SimpleX, type the 6-digit code the phone receives
(`/pair 123456`). Then `hol NAME` on the phone brings a running session, `neu
NAME` starts one, `/sync` in a session connects it. A phone reaches only its
person's sessions (people mode: one Unix user, so an application-level
boundary). Admin: `--people` lists every person's phones, `--revoke=NAME`
unpairs a person's, `--revoke-owner` the account owner's (lost phone: revoke,
then `/pair` again). Details:
[several people](../../docs/design/messenger-simplex.md#several-people-one-account-people-mode).

With one Linux account per person (`delfin-accounts`), every person has a
bridge of their own, `delfin-messenger-bridge@<name>`, running with their
uid: `/pair` in their own dashboard or terminal pairs their phone, and the
phone reaches only that account -- an operating-system boundary, not only an
application one. `pi_messenger.sh` installs the template when
`/etc/delfin/accounts.conf` exists; `delfin-accounts add` and `unlock` start
a person's bridge, `lock` and `remove` stop it and unpair their phones,
`delfin-accounts bridges` (run by `pi_messenger.sh` and every deploy) brings
all of them in step. Unpair one person's phones by hand:
`sudo bash pi_messenger.sh --revoke-account=NAME`. Details:
[one account per person](../../docs/design/messenger-simplex.md#one-linux-account-per-person).

Installing the messenger (once, by the admin):

Set up in one run on the Pi (or any Linux with systemd and glibc >= 2.34),
after a deploy, as the admin user (`pi`; the agent user has no sudo):

```bash
sudo bash ~delfin/delfin/src/scripts/pi/pi_messenger.sh --whisper --pair --name=Pi
```

On a box with one account per person the deployed tree is
`/opt/delfin/src`: `sudo bash /opt/delfin/src/scripts/pi/pi_messenger.sh
--whisper --name=Pi`. The bridge and agent service of `delfin` then run the
shared installation (`/opt/delfin/.venv`, which deploys update), no longer
`~delfin/delfin/.venv`.

`--pair` pairs the account owner's phone (sessions outside `~/people`); it asks
for the code the phone receives (later: `--verify`).
`--name=` labels the bot (`DELFIN-Pi`) and every chat, for a phone paired with
several machines; the default is the host name. The bot keeps the name of its
first start. Each phone is answered in its person's language: English for a new
phone (`--lang=de`: German), then German after two German messages in a row and
back after two English ones; `language en|de|auto` (`sprache ...`) fixes it.

The script waits for the SimpleX daemon, then prints the QR code and, last,
the link (on a phone's terminal: copy the link and paste it in SimpleX under
+ > paste link). Once the phone connects it prints the security code -- compare
it on the phone under the contact > Verify security code -- the bot says
hello in SimpleX and invites you to the forum for all agents. The script installs the pinned simplex-chat build (its daemon creates the bot
profile), the gateway venv (hashed), the units including the agent service, and
with `--whisper` local speech recognition (pinned faster-whisper-small, every
file digest-checked, about 0.5 GB). After a DELFIN update run it again.

Then, as `delfin`, in a project folder: `delfin-agent tui` and `/sync` in the
session; within a few seconds the gateway creates the session's chat and
invites you, nothing to type on the phone. The group is named after
machine and session (an untitled session after its folder). A closed TUI
leaves its session running: `delfin-agent tui --continue` in the same folder
joins it again.

On the phone, `neu NAME` (or `neu NAME: task`) starts a session in
`~/DELFIN-Handy/NAME` (a person: `~/people/<name>/DELFIN-Handy/NAME`) and invites you to its chat; it asks before commands and
edits. A session started at the computer joins with `/sync` there. Reply to a
question/approval with SimpleX's Reply gesture and `ja/nein`, an offered option or
a text answer -- spoken or typed; a spoken sentence frees nothing. A shell
command can be changed before it runs: reply `ändern: NEW COMMAND` (typed only);
your version runs once, exactly as typed. Late replies
never approve the next action. `status`, `update`, `pending`, `stop`, `name NAME`,
`dateien`, `datei NAME`, `forum on/off`, `meldungen kurz/fragen/aus`; files and
images up to 8 MiB.

See [setup, security boundaries and command reference](../../docs/design/messenger-simplex.md).

## Schedules

The agent service runs your schedules (a task at set times) as sessions:

```bash
delfin-agent schedule add täglich 07:30 --cwd ~/proj Fasse die Jobs zusammen
delfin-agent schedule            # list, with the next run
```

In a session: `/schedule add mo-fr 18:00 <task>`. On the phone: `zeitpläne`
opens the chat "<machine> · Zeitpläne"; there `neu alle 2h <task>` proposes one
(in `~/DELFIN-Handy/zeitplaene`) and `ok N` starts it; in a session's chat
`plan täglich 07:30 <task>` proposes one in that session's folder. Every run is
reported there. Asked "every day at 7:30 ...", the agent proposes one; it runs
only after your `ok`. Ceilings: $1 and 30 min a run, $2 a day per schedule.
Watchers start a task on an event instead of a time: `neu wenn datei
out.txt erscheint <task>`, `wenn job 123 fertig`, `wenn datei calc.log sich
ändert`, `wenn ausgabe "squeue -u NAME" sich ändert`; without a task only a
report.
See [schedules](../../docs/design/schedules.md).
