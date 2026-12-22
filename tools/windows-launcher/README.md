# DELFIN Windows Launcher

**New here?** `START-HERE.txt` beside this file is the short path from the
ZIP to a working agent: clearing the download mark, install, connect, put in
your API key, start. Plain text, because a .md file has no reliable handler
on Windows. This page is the full reference behind it.

Copy this entire folder to your Windows PC. DELFIN and calculations stay on your
Linux server. Windows does not need Python or a local DELFIN installation.
The app includes the DELFIN logo, a desktop shortcut, saved SSH connections,
automatic environment discovery, automatic port selection, and uninstall support.
All app text, terminal messages and instructions are in English.

## What happens when you start

1. One Windows OpenSSH connection checks the launcher's two server scripts
   (`remote_bootstrap.sh`, `remote_launcher.py`) in
   `~/.delfin-launcher/<version>/` on the server and, when they are
   there, runs the dashboard from them on that same connection. The first
   start of a launcher version from this PC copies them first (its own `ssh`
   login, the two files on its standard input, written into a fresh
   owner-only folder), then starts; once the browser opens,
   the PC notes that the server has them and later starts skip the copy. If a
   start still finds them missing or changed, the app copies and connects once
   more.
   Enter your password and OTP when the server requests them. The app does
   not store credentials or bypass MFA.
2. DELFIN and its environment are discovered automatically. A verified existing
   dashboard is reused; otherwise the app starts a new dashboard in tmux.
3. The same SSH connection carries the browser tunnel. The browser signs in using
   DELFIN's mandatory access token. Server and Windows ports are selected automatically.
4. If **Working shell (Ctrl+B, then N)** is enabled, an additional tmux window provides a
   working shell through the **same SSH login**. Switch between dashboard and
   working shell with **Ctrl+B, then N**. These are terminal views inside one
   Windows window, not two separately authenticated Windows SSH windows.

With **Remember login** (on by default) only the first connection to a server
asks for the password; later connections log in with the remembered key.
Without a key (first login, Remember login off, or a server that also requires
a password/OTP for keys, such as a cluster with one-time codes), OpenSSH asks
once per start. Only the first start of a launcher version from this PC asks
twice: the copy of the server scripts, then the dashboard connection. A
one-time code works only once, so the second question needs the NEXT code.
The SSH window comes to the front for these questions. The server can still
request multiple authentication factors, retries or jump-host logins.
Closing the browser does not close SSH or stop the dashboard.

## App, dashboard terminal and browser

The installer creates ordinary Windows shortcuts (`.lnk`, through the standard
`WScript.Shell` object) that start Windows PowerShell on the installed
`DELFIN.ps1`:
`powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -WindowStyle Hidden
-File "...\DELFIN.ps1"`.
Nothing is compiled and nothing is downloaded. The shortcut hides the
PowerShell console that hosts the app: it showed nothing anyone could read,
and started minimized it was still an empty black taskbar entry that people
took for a second, broken program. The DELFIN window is the app. That switch
is used **here and nowhere else** in the package -- in particular not for the
SSH connection, which stays visible because that is where OpenSSH asks for a
password. A test pins the exception to that one line.

A separate dashboard terminal appears for native OpenSSH password/OTP and
host-key prompts and stays visible after the browser opens. This is the only
SSH terminal; it uses the PowerShell icon and an SSH title. The DELFIN logo
belongs to the settings app, not a second terminal. It is a classic Windows
console: to paste a password or OTP there, **right-click** in the window.
Ctrl+V does not paste at OpenSSH's password prompt in this console; it sends a
control character, and the server answers "Permission denied" for a correct
password. The app never reads or stores the password itself. Use Ctrl+C there to
stop the dashboard explicitly, including with Keep ON. The optional working
terminal is still OFF by default. Keep the DELFIN app open while using the browser.
The window lists the saved connections; a connected one is marked
"● connected". **New...** adds an address (`name@host`: a Pi, a server or a
cluster login node), **Remove** takes the picked one off this PC (nothing on
the server changes), and a double-click connects. **Connect** sits above
**Disconnect**; each control is enabled only when it can act: Connect for a
connection that is not open, Disconnect for the picked one while it is open,
Remove only while it is not connected. Several connections can be open at
the same time, each with its own SSH window; the window says how many others
are open. **Disconnect** ends the picked connection; closing the app ends all
connections it started, including a pending login. Keep OFF stops dashboards
created by those connections; Keep ON (the default) leaves the server for
reconnecting, and the dashboard's own Keep switch decides from then on.
Pre-existing dashboards keep their lifetime. The status line shows
Connecting, Connected, Disconnecting or Not connected.
**⋯ More** holds what is needed only now and then: *Stop the dashboard on
this server* (`delfin-voila stop` there), *Stop all agents on this server*
(`delfin-agent stop-all`, the emergency stop; cluster jobs keep running) and
*Connect Claude Code...* (once per PC). Both stops ask first.
Only one settings app instance runs per Windows login; clicking the desktop
shortcut again brings that existing window forward. Connecting a connection
that is already open does not start another one.
Closing a browser tab alone does not disconnect SSH. Authentication/startup
failures remain visible. Enable the optional working terminal to keep the SSH
window visible and switch tmux windows. Reinstall to update the shortcuts; unpin
a taskbar entry of an earlier version (it pointed to `DELFIN.exe`, which this
version removes) and pin the new DELFIN shortcut.

## Taskbar shortcut

The installer creates DELFIN shortcuts with the logo on the desktop and in the
current user's Start menu. Find **DELFIN** in Start, right-click it and select
**Pin to taskbar** (under **More** on some Windows versions).
Pin the **shortcut**, not the open window: the app runs in Windows
PowerShell, so the open window's taskbar entry is PowerShell's and groups with
other PowerShell windows. Earlier versions gave the window an identity of its
own through a compiled helper; this version uses no compiled code and leaves
the grouping to Windows.
This installer does not force a taskbar pin or change your taskbar layout.
Updates preserve the shortcut location. Before uninstalling, right-click a pinned
DELFIN icon and select **Unpin from taskbar**; the uninstaller removes the desktop
and Start menu shortcuts.

## Session controls

Two options are visible without opening Advanced settings:

- **Working shell (Ctrl+B, then N)**: disabled by default for new saved
  connections. Enable it to open/reuse a tmux window named `DELFIN-work`.
- **Remember login on this PC (SSH key)** (advanced settings, on by default):
  the app makes one key per Windows user inside the PC's security chip (TPM),
  marked not exportable: there is no key file to copy, and a login needs this
  PC and this Windows user. Without such a chip, Windows' own key store holds
  it (not exportable, but not hardware). Only where neither works is it a file
  (`%USERPROFILE%\.ssh\delfin_launcher_ed25519`, no passphrase). Software
  running as this Windows user can still ask the chip to log in while it runs
  here; it cannot take the key away. The app sends the public half with every
  connection. The
  first connection still asks for the password; `remote_bootstrap.sh` then adds
  the key to the server's `~/.ssh/authorized_keys` as
  `restrict,port-forwarding,pty ...` (only the dashboard tunnel and a terminal:
  no agent, no X11, no `~/.ssh/rc`). Later connections log in with the key.
  A server that requires a password or OTP as well keeps asking for it. Revoke
  a PC by deleting its `delfin-launcher-<name>` line on the server; a server
  account with `~/.config/delfin/launcher-no-keys.conf` never adds keys.

  A PC that already has the key file moves by itself, over three dashboard
  connections per server: the first registers the chip's key, the second logs
  in with it alone, the third has the server drop the file's key. The file is
  deleted once every saved connection got that far and `~/.ssh/config` does
  not name it. If a login fails on the way, the file is offered again. After
  that, an older version of the app cannot log in without a password, and
  neither can this PC after its chip was cleared or Windows was reinstalled:
  a server that takes keys only then needs a new invitation.
- **Keep dashboard after disconnect**: disabled by default for new saved connections.
  It is the same thing as the **Keep dashboard** switch in the dashboard (top
  right), and only its starting value: once the dashboard is open, that switch
  decides.
  A server whose account has `~/.config/delfin/launcher-keep.conf` (the
  Raspberry Pi agent box sets it) keeps every connection's dashboard, whatever
  this checkbox says; Ctrl+C still stops it.
  When off, disconnecting ends the **new dashboard started by this connection**
  the way Ctrl+C does (agent sessions with Keep session on move to the agent
  service), then its tmux shell windows. It stays instead when Keep dashboard
  was switched on in the dashboard, or when another connection is still
  attached to it; the SSH window says which.
  When on, it uses DELFIN `--keep`: the first dashboard window starts with
  Keep dashboard on and is the one a reconnect returns to. Further windows
  (a second tab) start with it off, so one checkbox keeps one dashboard and
  not every window ever opened; switch it on in such a window to keep it too.

The app never kills a dashboard that existed before this connection. Its previous
lifetime settings remain in effect even if the app's Keep checkbox is off; the
terminal explicitly reports this exception. Stop such a server deliberately in
its original/dashboard terminal if needed.

**Ctrl+C is an explicit stop**, even with Keep enabled. If pressed in the working
shell, it normally interrupts that shell's foreground command; if pressed in the
dashboard view, it stops the dashboard process. To keep the server, disconnect or
use **Ctrl+B, then D** rather than Ctrl+C.

The server DELFIN installation must include the launcher release with
`delfin-voila --strict-port`. The app checks this before creating a dashboard.
Updating the Windows app alone does not update the server code. After the release
is merged, update the server checkout using your normal update process
(`git pull --ff-only` for a clean checkout on main).

Automatic discovery also checks the current user's `~/software/delfin`,
`~/software/DELFIN`, `~/delfin` and `~/DELFIN`, and a Conda or micromamba
environment named `delfin` or `delfin-voila` under `$MAMBA_ROOT_PREFIX`,
`~/micromamba`, `~/miniforge3`, `~/mambaforge`, `~/miniconda3` or `~/anaconda3`,
when no usable environment was found in the login environment or current
directory. Of these environments, one that can serve the dashboard (has voila)
is preferred over one that only imports DELFIN. A local `.venv`/`venv` does not
need to be activated permanently. Source checkouts work without an editable
package install when their environment has the required dependencies. Multiple
usable conventional installations require an explicit location in Advanced.
For another installation path, set **DELFIN location** to that repository or its
Python environment; discovery does not scan the whole filesystem.
The selected PATH, Python source path and virtual-environment variables are
passed explicitly into tmux for the dashboard and working shell.

## Requirements

### Windows

- Windows 10/11, Windows PowerShell 5.1 and the optional **OpenSSH Client**
  (`ssh.exe` and `scp.exe` in `C:\Windows\System32\OpenSSH`).
- Check with `Get-Command ssh.exe`. Install the client through Windows Settings
  → Optional features if it is missing.
- A default browser, network access to the SSH server and any required VPN.
- Your organization must permit these scripts. No global execution policy is
  changed. Organization policies take precedence; obtain IT approval/signatures
  if required. The app uses process-scoped `RemoteSigned`, never `Bypass`.

### Server

- Current DELFIN including the `--strict-port` option and a working dashboard.
- An SSH server allowing TCP-to-Unix-socket forwarding (OpenSSH streamlocal forwarding).
- Bash, `sha256sum` (GNU coreutils), and tmux for new persistent dashboards.
- `head`, `tail`, `mktemp` and `mv -T` (GNU coreutils), for writing the
  launcher's two scripts into `~/.delfin-launcher/`. The home folder must be
  the account's own and not writable by group or others (`chmod go-w ~`). Each launcher version uses its own
  folder (about 40 kB); old folders can be deleted at any time, and so can a
  `~/.cache/delfin-launcher/` left by an older launcher. `scp` or the SFTP
  subsystem is needed only for **Update**, which downloads the app package.
- A Python environment containing DELFIN and its dashboard dependencies.
- Any explicitly selected working directory must exist.

Server checks in your usual SSH session:

```bash
command -v tmux
command -v delfin-voila
delfin-voila --help
```

A Windows app update does not update DELFIN on the server. Use your normal server
installation procedure in the existing DELFIN environment when necessary.

## Install on Windows

1. Download the ZIP and extract it into a new folder.
2. Review `README.md`, `DELFIN.ps1`, `Install.ps1`, `Uninstall.ps1`,
   `remote_launcher.py` and `remote_bootstrap.sh`. If Windows marks downloaded
   scripts as blocked, use Properties → Unblock only after verifying their
   origin and contents. Do not bypass organization policies.
3. **Double-click `Install.cmd`** in the extracted `windows-launcher` folder.
   It runs the checks first, then installs the app, and finally asks whether
   to start DELFIN right away. No PowerShell commands need to be typed.
   - Started from inside the ZIP (not extracted), it says so and installs nothing.
   - Without Windows' SSH client (OpenSSH Client), it says where to add it and
     opens that Settings page.
   - If DELFIN is open (an update), it asks before closing it; open connections
     end, a session kept on the server stays there. Without a yes nothing changes.
   PowerShell remains the underlying Windows runtime; this wrapper does not
   bypass script blocking, SmartScreen, or organization policies.

   Alternatively, open the folder in Explorer. Enter `powershell`
   in the address bar and press Enter. Run:

   ```powershell
   powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\Test-Launcher.ps1
   powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\Install.ps1
   ```

4. The installer copies the app into `%LOCALAPPDATA%\DELFIN Launcher`, creates
   the **DELFIN** desktop shortcut, and registers **DELFIN SSH Launcher** under
   Windows Settings → Apps → Installed apps. Administrator rights are not needed.
5. Open DELFIN, click **New...** and enter the server as **user@host**, for
   example `alice@login.example.org`. This is the only required field.
6. Click **Connect** and complete the SSH login when prompted.

Saved connections contain no passwords or tokens. They are stored in
`%LOCALAPPDATA%\DELFIN Launcher\profiles.json`. **Connect** saves the picked
connection with its options.

## Optional advanced settings

Normally **Advanced settings** can stay closed.

| Field | Default and examples |
|---|---|
| Working directory | Empty = your server home; otherwise a project/repository directory such as `~/projects/delfin` |
| DELFIN location | Empty = discovery; otherwise a repository, venv/Conda directory, Python executable or delfin-voila path |
| Starting port | `0` = automatic OS assignment; alternatively a starting port such as `8866` |

Absolute paths, `~`, `~/...`, and relative Linux paths are supported. Surrounding
quotes are removed. A relative working directory resolves from the login shell
directory; a relative DELFIN location resolves from the selected working directory.
Do not enter Windows paths such as `C:\Users\...`. These fields are paths, not shell commands.
Existing saved connections from previous versions are preserved during upgrades.
Missing optional fields are filled with automatic defaults when loading older profiles.

### Automatic environment discovery

The app starts an interactive Bash login shell, allowing your usual automatic
venv, Conda or module activation to run. It checks:

1. An explicit DELFIN location, if provided.
2. An active `VIRTUAL_ENV` or `CONDA_PREFIX`.
3. `.venv`, `venv`, `env` or `.env` in the working/repository directory and its
   parent directories, using Python environments that can import DELFIN.
4. The conventional locations and environments named `delfin` listed above.
5. `delfin-voila`, `python` or `python3` available through PATH with DELFIN. A
   `delfin-voila` that is a link (for example `/usr/local/bin/delfin-voila` to
   `/opt/<environment>/bin/delfin-voila`) is followed to its environment.

When the only DELFIN found is too old for the launcher (it has no agent
dashboard), or the chosen environment lacks voila and so cannot serve the
dashboard, the message names it before anything starts, so you know which
installation to update.

A discovered conventional venv is activated. The dashboard starts through
`delfin.cli_voila` using its Python interpreter; a fixed console-script path is
not required. Repository source can be used with a compatible environment.
The initial interactive login shell loads your normal startup files once. An
already active matching venv is preserved; a discovered inactive venv is activated
only when required. The final working shell inherits the environment and prompt
and does not run `.bashrc` again. Non-exported shell functions and aliases from
the initial shell are not automatically inherited by that final shell.

If you normally change into the repository and activate its local environment,
set that repository as the optional working directory once. If an installation
is not visible through login/PATH or the selected repository, provide its location.
The app cannot guess arbitrary dormant installations, custom shell functions,
module names or Conda environment names. Multiple matching repository environments
produce an explicit error instead of a random choice. No dependencies are installed.

Every probe and start runs Python without the current directory on its path:
a plain folder named `delfin` in your home or working directory (an install
root, a repository root) would otherwise shadow the installed package as an
empty namespace package, and discovery reported "Not found".

### Several people on one server account

On a server account that several people share (for example a lab's agent
box), the account owner can give each person a home of their own:

```bash
mkdir -p ~/.config/delfin && touch ~/.config/delfin/launcher-people.conf
```

From then on the app sends the Windows user name (lower case, `a-z0-9_-`),
and the server uses `~/people/<name>` as that connection's home: own DELFIN
sessions and chats, own dashboard with its own port and token, own agent
service (`DELFIN_RUNTIME_DIR`), own agent workspace `~/people/<name>/agent_workspace` (the dashboard agent's working folder)
and tmux sessions named `delfin-win-<name>-<port>-...`. Reconnecting from the
same Windows user returns to that person's dashboard. Shared by link with the
account: the installation, credentials, tools, caches, git and SSH setup.
Without the file the name is ignored and nothing changes.

DELFIN's settings come in two layers. The account's `~/.delfin_settings.json`
holds the defaults; the launcher exports `DELFIN_SETTINGS_DEFAULTS` naming it,
and DELFIN reads it under the person's own `~/people/<name>/.delfin_settings.json`.
A change a person makes in the dashboard is written to their own file only,
and only what differs from the defaults is kept there, so a later change of a
default (for example by `pi_install.sh`) reaches everyone who did not set that
value themselves. A person file that was a link to the account's file (the
earlier layout) is replaced by an empty file of its own on the next connection;
its content was the account's, so nothing is lost. A copy kept from before that
layout (`.delfin_settings.json.before-shared-<date>`) is **not** applied again;
take what you want from it in the dashboard's Settings tab, or merge it into
the person's file by hand.

This keeps people from getting in each other's way; it does **not** keep
them apart. They are one Unix user: everyone can read every file of the
account, including the credentials stored there. Keep personal secrets in
personal accounts.

### Automatic port selection

With `0`, the OS assigns a free port. With a starting port such as `8866`, the app
tries that port and up to 100 subsequent ports before requesting an OS-assigned
port. Windows and server ports can differ; the tunnel connects the selected pair.

When reusing a dashboard, its existing server port is preserved and only a new
Windows port is selected. Ports are displayed in the dashboard terminal.
A race where a selected port becomes occupied causes a safe startup failure via
`--strict-port` or `ExitOnForwardFailure`, rather than switching to another service.
Start again if this happens. Port selection never bypasses MFA or host checking.

## SSH configuration and login nodes

Your trusted `%USERPROFILE%\.ssh\config` may contain usernames, SSH ports,
keys and ProxyJump settings:

```sshconfig
Host delfin-cluster
    HostName specific-login-node.example.org
    User alice
    Port 22
    # IdentityFile ~/.ssh/id_ed25519
    # ProxyJump alice@gateway.example.org
```

Use a specific stable login node: tmux and the dashboard run on that node.
A rotating cluster alias can connect to a different node next time. The app
reports a dashboard record on another node and asks you to connect there.
`delfin-agent where` shows the dashboard location.
Use only trusted SSH configurations; do not add unknown ProxyCommand scripts,
RemoteCommand settings or extra forwardings. Jump hosts have their own login rules.

## Returning to a kept session

Enable Keep session before connecting, then Disconnect without Ctrl+C. Later,
start the same saved connection again, complete SSH/password/OTP authentication,
and connect to the same login node. The browser resumes the latest live kept
kernel authenticated to that server, even if the local tunnel port has changed.
Keep settings do not bypass a fresh SSH login.

Inside the Agent area, **Resume a saved session…** selects saved agent
conversations/workspaces. That is distinct from restoring a whole live notebook
kernel; the launcher chooses the newest eligible kept kernel automatically.
The dashboard's per-session Keep switch controls whether that browser session
survives a closed page. The launcher's Keep switch controls the server surviving
disconnect. Stopping the server with Ctrl+C ends its kernels.

## Disconnect, reconnect and stop

| Action | Result |
|---|---|
| Close the browser | SSH and dashboard remain running; reopen the local URL while connected |
| Close the SSH window / detach with Ctrl+B, D; Keep off | The dashboard created by this connection and its tmux shell windows are stopped |
| Close the SSH window / detach; Keep on | The local tunnel ends; tmux dashboard remains on the server |
| Connect again | Authenticate again, rebuild tunnel and return to an eligible live kept kernel |
| Ctrl+C in the dashboard view | Explicitly stops that dashboard, regardless of Keep |
| `exit` in the working shell | Closes that tmux working window; does not end the dashboard window |

Keep the DELFIN app open for browser access. Closing it disconnects connections
started by that app instance, including pending logins. Existing non-tmux dashboards
continue to depend on their original terminal; the app monitors rather than moves
those processes. A working tmux window is only offered when the dashboard has tmux.
Server restarts or terminated kernels may require a new session.

Stopping a dashboard is not a blanket cancellation of already submitted SLURM or
other independent cluster jobs. Use DELFIN's normal job cancellation controls for
those. Existing agent permissions and cleanup/lifeline behavior remain in effect.

## Connect Claude Code

Claude Code on this PC can use your DELFIN agent on the server like a helper: give it
tasks, continue its sessions, move files in and out of one working folder. No terminal:

1. In the DELFIN dashboard: **Settings > Claude Code access**, tick *Allow Claude Code
   to use my DELFIN agent*, choose how far it may go (*Ask before changes* is the
   default; *Ask nothing* is meant for the agent box), **Save**.
2. In this app: select the connection, press **Connect Claude Code**. It makes a key on
   this PC (`%USERPROFILE%\.ssh\delfin_claude_ed25519`), registers its public half
   through your normal login, and adds the server to Claude Code as `delfin-<host>`.
3. Start a new Claude Code session; the tools `delfin_task`, `delfin_result`,
   `delfin_jobs`, `delfin_cancel`, `delfin_files`, `delfin_upload` and
   `delfin_download` are there.

The key can start nothing but DELFIN's agent door (`delfin.agent.remote_gate`): no
shell, no terminal, no forwarding. Approvals the agent asks for still come to you in
the dashboard, terminal or phone. Revoke a PC in the same Settings section. It works
for one account shared by people and for one Linux account per person alike.

## Update

Close the app window and SSH terminals. With Keep session off, this stops a
new dashboard started by the connection. Enable Keep session before connecting
if you want it to survive disconnecting; Ctrl+C stops the dashboard regardless.
The simplest way: **Update** in the app, or **DELFIN Update** in the Start
menu. It takes the app the connected server carries (see Connect Claude Code
above for how the server is reached) and installs it only when it is exactly
the package published on DELFIN's `main` branch. The PC asks GitHub for that
package's fingerprint over HTTPS; the program itself comes from the server. A
server whose DELFIN is older or newer than the published one, a changed
package, or no internet access: nothing is unpacked and nothing is installed.
The package is checked and run in a temporary folder only your Windows account
can open. With a new ZIP instead: extract it
into a new folder, then **double-click `Update.cmd`** (or `Install.cmd`, which
does the same). It runs the checks and updates the installation. The
PowerShell commands above remain available.
Program files are replaced, saved connections and their IDs are preserved. No uninstall is needed.
The server installation is updated separately.
Existing saved checkbox choices are preserved. For an existing connection,
uncheck **Working shell (Ctrl+B, then N)** and save/connect to use dashboard-only mode.

## Uninstall

Uninstalling this Windows app does not stop or uninstall anything on the server.
If you also want to stop the server dashboard, stop it in its dashboard
terminal beforehand.

Use Windows Settings → Apps → Installed apps → **DELFIN SSH Launcher** → Uninstall,
or **double-click `Uninstall.cmd`** (in the extracted ZIP folder or in
`%LOCALAPPDATA%\DELFIN Launcher`). Both open the same window and ask once:

- **Y** removes the app and its saved connections,
- **K** removes the app and keeps the saved connections for a later install,
- **N** cancels.

If DELFIN is still open, the uninstaller asks before closing it. The result
window stays open until you press a key.

Alternatively, run this from the extracted ZIP folder:

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\Uninstall.ps1
```

To preserve saved connections for a future installation:

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File .\Uninstall.ps1 -KeepProfiles
```

The uninstaller also removes stale DELFIN desktop shortcuts, including standard
and OneDrive desktop locations. If Explorer still shows a deleted icon, press F5
on the desktop. You can rerun `Uninstall.cmd` from the extracted ZIP even when
the app folder has already been removed.

Use `-WhatIf` to preview without removing anything. The download/extraction folder
is not deleted. For an older installation without an uninstall script, install
this updated package first; saved connections are preserved.

## Antivirus

The package is plain text: PowerShell, batch, Bash and Python scripts, a
README, a PNG and an ICO. It compiles nothing, uses no encoded command,
downloads nothing, writes no autostart entry and changes no security
setting. One window is hidden, and only one: the PowerShell console that
hosts the app itself, through `-WindowStyle Hidden` in the desktop
shortcut's command line, which is visible in the shortcut's properties.
Reputation engines weigh that shape, since malware uses it to run unseen;
here it hides the app's own empty host console and nothing is launched
behind it. Its only registry entry is the per-user
Installed apps registration.

Reputation-based engines (Norton Insight, reported as `WS.Reputation.1`,
Microsoft SmartScreen) still warn about any file that is new, rare and
unsigned, whatever it contains: the verdict means "few users have this file",
not "this file does something harmful". Two things remove it:

1. **A signed release.** With a code-signing certificate configured,
   `build_package.py` adds an Authenticode signature with a timestamp to every
   `.ps1` before it computes `SHA256SUMS.txt` and the ZIP (a signature changes
   the file):

   ```bash
   # Linux, osslsigncode >= 2.6
   DELFIN_SIGN_PFX=/secure/codesign.pfx DELFIN_SIGN_PASSWORD_FILE=/secure/codesign.pass \
   DELFIN_SIGN_TIMESTAMP_URL=<RFC 3161 timestamp URL of the certificate issuer> \
   python build_package.py
   ```

   On Windows, `DELFIN_SIGN_THUMBPRINT` (a certificate in
   `Cert:\CurrentUser\My`) with the same `DELFIN_SIGN_TIMESTAMP_URL` signs
   through `Set-AuthenticodeSignature`. The key and its password never belong
   in the repository. Without these variables the build is unsigned and works
   the same. `.cmd` files cannot carry an Authenticode signature; they are two
   short wrappers that start the signed scripts. Check a signature on Windows
   with `Get-AuthenticodeSignature .\DELFIN.ps1`. A signed script also
   satisfies `RemoteSigned` without unblocking.
2. **A false-positive report** for each release, with the ZIP and its
   SHA-256 (`Get-FileHash` on Windows, `sha256sum` on Linux):
   - Norton / Gen Digital: <https://submit.norton.com/> (choose a false
     positive, attach the ZIP);
   - Microsoft Defender and SmartScreen:
     <https://www.microsoft.com/wdsi/filesubmission> (as software developer
     or customer, "incorrectly detected");
   - other vendors run comparable forms (search "<vendor> false positive
     submission"); a scan result from a multi-engine service shows which
     engines to contact.

**Institutions** can allow the release centrally instead: the IT department
adds the SHA-256 of the ZIP and of each extracted file (`SHA256SUMS.txt`
lists them) or, for a signed release, the signing certificate to the
antivirus allow list. Each new release has new digests; a certificate rule
covers every release signed with it.

## Security and verification

- OpenSSH handles passwords, OTP, keys and host verification. Credentials are
  never stored by the app. Changed host keys are not automatically accepted.
  Agent/X11 forwarding, LocalCommand and connection multiplexing are disabled,
  for the script check and copy as for the dashboard connection.
- The server scripts are plain files in an owner-only folder named after
  their SHA-256 digests, directly in the home folder: a folder such as
  `~/.cache` may be writable by others, and whoever can rename entries in a
  folder on the path could swap a script between check and start. A copy is
  written into a fresh owner-only folder and takes the version's place only
  once both digests match; no existing folder's mode is changed except the
  launcher's own. The home folder must belong to the account and must not be
  writable by its group or others (as sshd's StrictModes requires for key
  logins); otherwise copy and start stop with a message and change nothing.
  Before every start the app checks, on the server, that both
  folders belong to the account and are owner-only, that both scripts are
  plain files of the account that nobody else can write, and both full
  digests; a failing step stops the start (nothing runs) and a missing or
  changed copy is copied again. The SSH command line carries only file paths
  and quoted data, no encoded code.
- Dashboard and tunnel bind to loopback only. Mandatory dashboard token
  authentication remains enabled. Metadata ownership and private permissions
  are checked before handing off the token over authenticated SSH. A per-connection remote Unix
  socket lives in a random owner-only `/tmp/delfin-win-tunnel-<ID>` directory. It
  relays only to the verified dashboard port and is removed on normal disconnect.
  Abrupt server termination can leave an inert private socket directory behind.
  The tunnel does not expose a SOCKS proxy or allow arbitrary destinations.
- Tokens are used in memory, not stored in Windows token files or transcripts.
  Browsers may retain the login URL and cookies in their own profiles. Protect
  your Windows account and never share token URLs or terminal screenshots.
- Temporary `connection-<ID>.json` files contain only the dashboard SSH process ID
  for checking tunnel ownership; they are removed when that terminal exits.
- New dashboards use `DELFIN_AGENT_SANDBOX=auto` and
  `DELFIN_AGENT_SANDBOX_NETWORK=0`. Existing agent permissions, configuration and
  resumed sessions are preserved. Actual isolation depends on server capabilities
  (bubblewrap, firejail or DELFIN fallback); the app does not certify an existing
  server/agent configuration. A working terminal has your normal server rights.

`Test-Launcher.ps1` checks syntax, connection input, SSH options, the server
script check and remote command, port discovery, browser destinations, native
argument quoting, the icon, and starts the real settings window once. The **Windows launcher**
CI workflow runs it using Windows PowerShell 5.1. Neither replaces a real login test.
The repository's Python tests cover environment discovery, port conflicts and reuse.
Before release, test password/OTP, both tmux terminal views, both Keep settings, browser startup, occupied ports,
existing dashboards, and disconnect/reconnect to the same kept kernel on Windows.

On errors the terminal stays open. For a new default-port session, inspect it with
`delfin-agent where` to find the actual session name. For an existing session use `delfin-agent where`.
SSH/VPN/MFA failures and cluster policies are never bypassed.

**Validation status:** Windows PowerShell 5.1 CI and repository CI have passed.
Real cluster login has been exercised. Full Keep/reconnect and the latest exit
correction still require end-to-end confirmation; CI does not certify a cluster
configuration.

References: [Microsoft OpenSSH key management](https://learn.microsoft.com/en-us/windows-server/administration/openssh/openssh_keymanagement),
[OpenSSH configuration options](https://man.openbsd.org/ssh_config).
