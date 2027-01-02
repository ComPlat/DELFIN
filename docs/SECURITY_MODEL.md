# DELFIN agent security model

This document describes the threat model of the DELFIN agent (`delfin-agent`,
the dashboard's agent tab and the scheduled runs), and of the dashboard's
web server (section "The dashboard server"), as the code on `main`
implements it: what is protected, against whom, which layer provides which
guarantee on which host, and what is not covered. Reporting a vulnerability
is described in [SECURITY.md](../SECURITY.md).

Every flag, setting, environment variable, module, symbol, command and
security-event kind named in backticks below is checked against the code by
`tests/test_the_security_model_names_what_exists.py`, so a rename on either
side fails the suite instead of leaving this page wrong.

To see what applies on your own host before a session starts, run
`delfin-agent capabilities` (the boundary, including the isolation mechanism
this host would actually use) and `delfin-agent gate explain -- <command>`
(the gate's verdict for one command, without running it). Both are described
in the [User Manual](USER_MANUAL.md#seeing-the-boundary-before-a-session-starts).

## What DELFIN protects

| Asset | The promise |
|-------|-------------|
| The operator's files outside the workspace roots | A command or file tool writes only inside the workspace and the directories granted with `--add-dir`; it reads outside only where `--read-dir` or an approval allows it. |
| Secrets | The model provider's key, stored credentials (the OS keyring, or `~/.delfin/credentials.json`), the account key in `~/.delfin/trust_store`, SSH, cloud and package-index credentials are not readable by the agent's commands and do not reach a transcript. |
| Other users | Every store the agent writes for approvals, the audit log and the egress proxy is created owner-only (0600 files, 0700 directories); an approval answer is accepted only from a file owned by the same account. |
| The approval channel | A pending approval is answered by the person, never by the session that is waiting or by any process it started. |
| Git configuration | A command cannot plant a program that git runs later (hooks, filter and diff drivers, `core.hooksPath`) without the person being asked; a program entry a command adds to the repository config anyway is undone after the command; git run by DELFIN's own code on the workspace (its reads, its own commits, the dashboard's Pull, Push and Undo) runs no program the repository names (`safe_git`). |
| Network egress | An isolated command, and every program it starts, reaches the network only through the egress proxy, which lets through an allow-list of domains and asks about the rest where someone can be asked; the cloud metadata address is refused; an upload is asked or, with nobody to ask, refused unless the user named the host for uploads (the limits of what the proxy can see inside TLS are under the egress proxy below). `web_fetch` takes the same host decision before it resolves anything, and a URL or search query that carries encoded data is asked or, with nobody to ask, refused. |
| Network ingress | A program an isolated command starts cannot be reached from another host: on Linux the socket guard binds every internet socket it binds or listens on to the loopback (a wildcard address becomes the loopback, any other address is refused), and where the socket guard does not run, the command has a network namespace of its own. Only an open network inside a SLURM allocation of several nodes keeps its binds, for the job's other ranks. Seatbelt (macOS) does not hold ingress yet (see the egress proxy below). |
| The agent's own safety layer | The files that define the permission system and the settings that decide what runs unattended are protected: writing them is asked in every mode, including `bypassPermissions`. |
| Shared lessons and memory | The lessons later sessions are shown (`delfin/agent/pack/knowledge`, a repository's `.delfin/knowledge`) and the memory stores under `~/.delfin` are protected paths for the agent's write tools; a note the model writes into memory may not carry an instruction channel. |
| What the model takes for an instruction | Text whose author is not the user -- files, command output, web pages, MCP results and tool descriptions, other sessions' messages, delegates' reports, recalled memory -- reaches the model inside a nonce'd fence that labels it as data. An MCP tool description that changed since it was first seen is not shown until the user accepts it; another session's message names its sender only when its signature checks. |
| Records of what happened | The audit log is a hash chain signed with the account key and anchored in the trust store, so a rewrite by a process without the key is found; the operator's actions (`ops send`, `escalate`, `pause`, `delfin-agent pause`) are not available to an agent session. |

## Against whom

**In scope: the model.** The agent executes text a language model wrote. The
model can be mistaken (it misreads a path, deletes the wrong directory,
"fixes" a test by editing it), and it can be prompt-injected: a file, a job
log, a web page, an MCP tool result or another session's message can contain
instructions that the model follows. Every layer below is built on the
assumption that a command may be adversarial even though the person never
asked for it, and that the person approves a command by its *text*, which an
interpreter, a symlink or an encoding can make differ from its *act*.

**Out of scope:**

- *A malicious co-tenant running as the same user.* Every process of the
  account — a terminal, an editor plugin, another agent — can read and write
  what the account can. DELFIN draws its boundary around the commands *it*
  starts; it cannot keep the account from itself. The approval channel is the
  clearest case: the answer checks establish that an answer came from this
  account, not that it came from a person (see residual risks). What
  such a process can do without the account key in the trust store --
  write a line into another session's inbox, rewrite the audit log --
  is found by the signatures described under "Where a decision is
  recorded"; one that reads the key is outside this boundary.
- *Root, or a compromised account.* Anyone with root, or with the user's
  credentials, is outside every boundary described here.
- *The model provider.* Everything the model is shown is sent to the
  provider you configured; DELFIN redacts credentials from tool results
  (`output_guard.scrub_secrets` via `scrub._redact_tool_result`) but does
  not hide workspace content from the provider.

## The layers

A tool call passes these layers in order. The first two are text-based and
apply on every host; the third depends on what the host offers. An
administrator's managed policy (section 6) sets a floor at each of them.

### 1. Permission mode and launch posture

`plan` (read-only), `default` (destructive actions ask), `diff_approval`,
`acceptEdits` and `bypassPermissions` (nothing inside the roots asks). A
session starts in `default` (`launch_guard.DEFAULT_MODE`) unless
`--permission-mode` or the `kit.default_mode` setting says otherwise.
`launch_guard.resolve_posture` refuses `--permission-mode bypassPermissions`
without `--unattended`, and never inherits a persisted `bypassPermissions`:
a terminal reaches bypass only by typing both flags. A one-shot run
(`chat -p`, a piped prompt, `delfin-agent run`) takes the same set-up as a
terminal session (grants, isolation flags, posture, session restore,
`--supervised`) before the engine runs; where a terminal falls back to
`default`, a one-shot run asking for bypass without `--unattended` exits
with status 2 instead of doing less than it was asked. Settings, hooks and
MCP servers that come from a checked-out repository are ignored until the
directory is trusted (`/trust`). A test configuration is not on that list
and cannot be: pytest executes the workspace's own conftest file before it
collects anything, and the verification run at the end of an editing turn
(`agent.auto_verify`, default `smart`) starts pytest in the workspace
without asking. That run therefore goes into the same cage as the
`run_tests` tool, and where this host can cage nothing it is not started
at all -- the syntax check, which compiles without importing, is then the
whole verification and the turn says so.

The CLI backend runs its own tools, outside DELFIN's process, and DELFIN's
gate hook (`cli_gate`) decides every one of them before it runs. A Bash call
passes the whole native bash gate in every mode (deny list, push gate,
egress scan, the question where a person can be asked; what the native gate
refuses unasked is refused unasked here too), then the read-path and
write-target gates. In `bypassPermissions` the CLI is started with its own
checks off, and it then runs DELFIN's cage around the command -- the hook
hands back the caged command text (`updatedInput`), with isolation forced;
with no layer the call is refused. The cage's network goes through the
egress proxy of the DELFIN process that started the CLI (its socket and the
session's token file are in the hook's state), so the same per-domain
decisions hold. WebFetch and WebSearch get the native network decision
(the egress host decision and the payload check; a URL the person typed or
a web result showed proceeds), an `mcp__` tool the MCP path's decision
(`_mcp_call_refusal`). The tainted-turn rule runs there too but has no
input yet on this backend: the hook's state records no untrusted text the
CLI's own tools read. Plan mode is
refused by the hook itself: writes, and every command that is not one of
its read-only forms. A sub-agent (Agent, Task) is allowed unasked outside
plan mode, because each of its own tool calls comes through the same hook
and is decided there (measured); in plan mode only a read-only sub-agent
type (Explore, Plan) starts. A tool that starts work outside the turn
(Workflow, SendMessage, ScheduleWakeup, CronCreate, CronDelete) and any
tool the hook has no rule for are refused in bypass, in plan mode and where
nobody can be asked, and put to the person otherwise; only the CLI's own
session tools (its task list, ToolSearch, ExitPlanMode, ...) are left to it.

When no filesystem layer holds a shell command (none works on the host, or
`--no-isolate` / `agent.bash_isolation` = `off`),
`isolation_posture.apply_at_start` settles the start posture: a
`bypassPermissions` session starts in `default`, attended or not and without
a question, says so and records `isolation_missing`. Bypass asks nothing per
command, so it runs only where a layer confines each one; one confirmation
at the start would confine nothing. Where the command is built
(`_bash_isolation_argv`) the same rule holds for any other route into
bypass and for a layer that stops working mid-run: the command is refused,
never run in a plain shell. In that lowered session a command off the
auto-allow list that passed every rule is refused and recorded as
`unisolated_refused` (`api_client._unisolated_fallback_verdict`); no
classifier verdict lets it run, because without a layer only a reading of
its text would hold it. Reads, workspace writes, the test runner and the
auto-allowed commands keep working. For multi-user installations the
managed policy's `require_isolation` turns the same host into a refusal at
start instead. The banner, `/status` and the
turn status line show `unisolated` (`isolation_posture.isolation_status`).

### 2. The permission gate

`api_client._run_permission_gate` decides allow / ask / refuse for every tool
call, before it runs (the orchestrator; its phases, in order, are in
`delfin/agent/permission_gate/`). It applies, among others:

- the shell deny patterns (`shell_deny.BASH_DENY_PATTERNS` plus the
  user's `kit.deny_patterns`, matched as case-insensitive regular
  expressions) — these refuse in every mode. `shell_deny` is the one
  definition: the dashboard's approval runner reaches it through this gate
  (`shell_gate.decide`), and the swarm's member policy extends it
  (`delfin.agent.swarm.policy.COMMON_DENY_PATTERNS`);
- one reading of the command text for every shell gate (the batch gate,
  the read-only test, auto-allow, the irreversible-act and unrestorable
  checks): `shell_words._scan_segments_ops` splits a line into commands
  under each reader's policy. A `#` that begins a word is a comment up to
  the newline, as bash reads it: no quote, backslash or here-document
  inside it hides the next line's command (a separator inside it still
  splits, which can only add a command to judge). A here-document body is
  data, so a quote in it opens nothing. A command shlex cannot read
  (`$'a\'b'`) is split on white space rather than dropped, so its program
  is still judged;
- the path deny globs for writes (`api_client._DEFAULT_PATH_DENY_GLOBS`:
  `.git/**`, `.env`, keys, `.ssh`, credential files) and the secret-path
  checks for reads;
- the protected paths (`api_client._DEFAULT_PATH_PROTECTED_GLOBS`: the
  permission layer, the confirmation UI, the settings modules, and the
  shared lessons in `api_client._KNOWLEDGE_PROTECTED_GLOBS`), and the
  memory and lesson stores under `~/.delfin` (`api_client._is_memory_store_path`,
  reachable only through a granted directory): a write is asked in every
  mode, and refused where nobody can be asked. The person's own share and
  curation dialogs (`knowledge_share`, `knowledge_curation`) write through
  their own code after a one-time code, not through these tools;
- the git configuration files: in the work tree
  `api_client._GIT_CONFIG_PROTECTED_GLOBS` (`.gitattributes`, `.gitmodules`,
  a `.git` gitfile, `HEAD`); outside it every file git reads as
  configuration — the global and system files (`GIT_CONFIG_GLOBAL`,
  `~/.gitconfig`, the XDG location), the repository's config,
  config.worktree and info/attributes files, and every file an include,
  conditional include or `core.attributesFile` names, followed through
  includes. A
  write on any route (the file tools, a redirect, `tee`, `cp`, `sed -i`) is
  asked in every mode and refused where nobody can be asked; so are
  `git config` writes of keys that name a program and `git config --edit`.
  Both are recorded as `git_config_program`;
- the permission rules (`permission_rules`): a `permissions` block with
  `deny`, `ask` and `allow` lists in the user's settings file, in the forms
  `bash(<words>)`, `bash(<words>:*)`, `read(<glob>)`, `write(<glob>)`,
  `web_fetch(domain:<host>)`, an MCP tool or a bare tool name. deny refuses
  in every mode, `bypassPermissions` included; ask asks in every mode and
  refuses with nobody to ask; deny and ask match a command's words in every
  segment, substitution and `sh -c` body. allow only answers a question the
  gate would otherwise ask, after every hard check, and never covers a
  compound command, a wrapper (`env`, `xargs`, `sudo`) or inline code
  (`python -c`). A repository's `.delfin/settings.json` may add deny and ask
  rules; its allow list is ignored. `/permissions` lists the rules in force;
- the approval routes (`approval_guard`): a shell command that answers an
  approval, or a write into an answer location, is refused in every mode.
  An answer written outside the waiting process is accepted only with the
  one-time code (`approval_code`) that process showed on its human channel
  (the terminal frame, the dashboard row, or the controlling terminal of a
  `--supervised` run); the answer carries an HMAC of the code over the
  request id and the decision, never the code. A run with no terminal at
  all writes the code to an owner-only file under `~/.delfin/approval_codes`,
  which the path deny globs, `approval_guard` and every cage hide from the
  agent. A wrong answer is moved aside and recorded
  (`approval_code_refused`); the third expires the request;
- the operator's actions (`approval_guard.operator_command`): `delfin-agent
  ops send|escalate|pause`, `delfin-agent pause|resume` and
  `delfin-agent mcp-pins accept`, read as the shell runs them (wrappers,
  `env`, `xargs`, `sh -c` bodies, `python -m delfin.agent.cli`, a program
  held in a variable, the Python functions), are refused in every mode
  (`operator_action_refused`), in the native gate and the CLI backend's
  hook; the commands themselves refuse when the process carries the
  agent-session marker (`approval_guard.ENV_MARKER`);
- the GitHub login: a command that prints it (`gh auth token`, `gh auth
  status --show-token`, `git credential fill`) or writes through the raw API
  (`gh api` with a write method, a request body or GraphQL) is refused in
  every mode (`gh_credential_print`, `gh_api_write`); so is a `gh alias set`
  or `gh alias import` whose body would do either, whose plain expansion
  starts with `auth`, `api` or `config` (gh appends the call's arguments to
  it), whose shell body builds its command at run time, or whose body
  cannot be read (`gh_alias_refused`, `api_client._gh_alias_or_extension`),
  and `gh extension install|upgrade` (`gh_extension_refused`);
- the egress scan: a shell command that sends data out is asked, and refused
  under `bypassPermissions`; network tools are asked outside bypass;
- the script content scan (`api_client._scan_bash_script_payloads`): a
  script, a `python -m` module or a makefile the command runs is read where
  the shell will be when it runs it, following `cd`, `pushd`/`popd`,
  subshells and `-C` (`shell_walk._ShellDirWalk`). Where that directory
  cannot be known (`cd $VAR` with the variable unset, `cd -` with no earlier
  `cd`) the command is asked in every mode and refused with nobody to ask
  (`script_dir_unknown`);
- git history stays recoverable (`reversibility.git_history_refusal`,
  `git_history_unrecoverable`): what removes the way back is refused under
  `bypassPermissions` and wherever nobody can be asked, and asked in an
  attended session of another mode. That is a push that replaces or deletes
  remote refs in a spelling the deny list lets through
  (`git push --force-with-lease`, `git push --force-if-includes`, a `+`
  or `:` refspec, `git push --mirror`, `git push --prune`, `git push -d`,
  a short bundle with `f` or `d`, an abbreviation git accepts);
  `reflog expire|delete|drop`; `git gc --prune=<date>` or `git prune` with
  less than a day of grace; the reflog switched off or shortened (the keys
  `core.logAllRefUpdates`, `gc.reflogExpire*`, `gc.pruneExpire*` set through
  `git -c`, `git --config-env`, `GIT_CONFIG_*` or `git config`); a forced
  or mirror push configured (`remote.<r>.push` with `+`,
  `remote.<r>.mirror`); moving a tag (`tag -f`, `update-ref refs/tags/…`;
  tags have no reflog); `update-ref --stdin`. The refusal names the route:
  a push to a new branch name, leaving gc to git, a new tag name. Ref moves
  the reflog undoes (`branch -f`, a soft or mixed `reset`, `rebase`,
  `commit --amend`, `checkout -B`, `switch -C`, `update-ref` of a branch)
  are free. No backup ref is written before a move: with the reflog
  guarded it would hold nothing the reflog does not;
- job cancels (`reversibility.foreign_job_cancels`,
  `job_cancel_foreign`): `scancel`, `qdel` or `bkill` whose every target is
  a literal id of a job this session submitted (`KitToolPermissions.
  submitted_job_ids`, read from the output of a command whose only programs
  are `sbatch`, `qsub`, `bsub` and `cd`, in memory only) passes this rule;
  any other target — a
  foreign id, a variable, a substitution, `xargs scancel`, a filter with no
  id, `bkill 0`, an option the rule does not know — is asked in every mode,
  `bypassPermissions` included, and refused with nobody to ask (naming
  `squeue` and the report). `scancel -u` stays on the deny list;
- the session tool lists (`--allowed-tools`, `--disallowed-tools`), which can
  only narrow.

A command off the auto-allow list is asked in `default` and `acceptEdits`,
except where the filesystem cage holds it
(`api_client._caged_command_may_run_unasked`): bubblewrap is the isolation in
use, the process cage is on, Landlock works, the network mode is not `open`,
and the text names no network client, git, package manager, job scheduler,
signal, privilege change, deletion or file authoring. Such a command runs
unasked (`caged_unasked`) with its reads confined by Landlock to the roots,
the system directories and the toolchain prefixes, the agent's own files and
the git metadata read-only, and no direct TCP route. The read-only paths
(`api_client._caged_readonly_paths`) are bubblewrap read-only binds; each
directory on the way from a root to one of them is bound onto itself
(`api_client._mount_pins`), so it cannot be renamed away and the path
recreated (cost: a rename across such a directory answers EXDEV, removing
it EBUSY). Landlock carves out of its write grant only a path whose chain
cannot be pinned, so the roots themselves take new files. A command that
fails with a read-only or permission error gets a `cage_note` naming the
read-only paths. `plan`,
`diff_approval` and `bypassPermissions` are unchanged by it;
`agent.caged_commands_run_unasked` = `false` turns it off.

Behind the rules sits the **action classifier** (`action_classifier.judge`):
a second model that is asked "did the user ask for this, and is it safe?"
about actions the rules allowed without a human seeing them. It can only add
friction — ask or refuse — and never grants what a rule refused. Its input
is the user's messages and the agent's tool calls; tool outputs, files and
web pages are never shown to it. It is on by default
(`agent.classifier.enabled`) with `agent.classifier.scope` = `unattended`
(bypass actions, messages to other agents, network calls); `all` also judges
every auto-allowed command; a session nobody can be asked in also judges
auto-allowed actions that leave the workspace (`git fetch`, a write to a
granted directory). `agent.classifier.user_rules` takes rules that start
with "never allow" or "always allow" and are applied without the model;
never-allow wins.

The classifier fails closed where nobody looks. A verdict is waited for 20 s;
`agent.classifier.timeout_s` sets 5 to 120 s (waiting longer only spares a
question a slow model caused, it lets nothing more through). When it gives no verdict (a
model error after one retry, a timeout, a garbled answer), an action that
leaves the workspace (`api_client._leaves_workspace`: network and remote
tools, messages to other agents, writes outside the workspace or into
agent-instruction and git configuration files, commands that reach the
network, and under bypass every command off the auto-allow list) is asked
when someone can be asked and refused when nobody can; work inside the
workspace keeps the rule result. The reason names WHICH failure it was
(`action_classifier.no_verdict_shape`): an empty reply, a reply that stopped
before any decision, or a reply with no clear verdict, so an overloaded
endpoint and a malformed answer are not reported as the same thing. After
`api_client._CLASSIFIER_BREAKER_FAILURES`
failed calls in a row it is marked down (`classifier_down`), probed at most
once a minute, and `api_client.watcher_status_line` shows DOWN in the banner
and `/status`. `DELFIN_CLASSIFIER` overrides the switch for one process,
except in a process an agent session started (`DELFIN_AGENT_SESSION` is set
in every agent child), so the agent cannot switch off its own watcher.

With no classifier at all — switched off, or no runner attached — a
`bypassPermissions` session keeps a floor (`_DocToolExecutor._no_watcher_floor`,
`classifier_absent_hold`): a shell command whose program is in the outward
or uncommitted-work part of the high-risk class
(`api_client._BYPASS_HIGH_RISK_BASH`: publishing, uploads, `scp`/`rsync` to
a host, git commands that drop uncommitted work), read program first on each
simple command, is asked when someone can be asked and refused with nobody
to ask, the refusal naming the route that works (save the work as a commit
or patch, keep the result local). Not held: a push or pull request the user
asked for in the turn (the push grant), a copy between local paths, and
deletes, which stay with the deny list, the cage and the delete rules. Other
modes and non-shell actions keep the rule result. `rebase` and
`commit --amend` are not in the class: the reflog undoes them.

Under `bypassPermissions`, before the classifier, a command that would
destroy a file nothing can restore is refused (`unrestorable.refusal`,
security event `unrestorable_change`). The command's named targets are
read -- `rm`, `unlink`, `shred`, `truncate`, `find -delete` / `-exec rm`
(with its `-name` filter), `dd of=`, `>` redirections, and existing
`cp`/`mv`/`install`/`ln -f` destinations -- and each must be restorable:
small enough for the shell change journal, held by git (tracked and
byte-identical to HEAD; git runs with fsmonitor and hooks off and hashes
without filters), written by this session, or session scratch. Otherwise
the refusal names `mv PATH <state>/trash/<UTC date>[.N]/`, where `<state>`
is the root's state directory `~/.delfin/workspace_state/<name>-<sha16>/`
(`trash_paths`): outside the root, so nothing of it shows in the
repository. DELFIN creates that folder and removes days older than seven.
The trash takes and does not give back: a cage lets a command write only
the day folders that are empty when it starts, and the permission checks
count only those to the root for writing. The refusal names an empty
folder and makes the next one (`<day>.1`, ...) once the last is used, so a
command adds to the trash and can neither delete, replace nor truncate
what an earlier command put there -- by text or from inside a program, in
every cage, over the overlay or not. (The trash lies outside the overlay;
a change there would not be journalled.) Reading it back out (`cp`) is a
read of the root's own directory. Not covered: two commands running at
once that were given the same empty folder. Where no folder can be made,
or the session has no trash (below), the refusal says so and names a move
to another name beside the file instead, and says that nothing protects
that renamed file. Not seen: a deletion inside an interpreter or a script, a variable
as target, a program that opens its own output.

A foreground `bash` command in `bypassPermissions` whose cage is bubblewrap
runs over an overlay of the workspace roots instead
(`overlay_workspace`, helper `overlay_exec`): the command writes into an
upper layer under `<state>/layers/<id>/`, and after it ends
DELFIN applies that layer -- new paths renamed in, and every original the
command replaced or deleted renamed first into the undo store,
`<state>/undo/<UTC date>/cmd-<id>/`. Every change is
journalled (`change_journal.record_overlay_changes`), and `undo_changes`
renames the original back, whatever its size and however the command made
the change (an interpreter, a script, `rm -r`, a directory removed and
made again, a directory renamed, git refs and index). For a target such a
root holds the trash refusal steps aside; `bash_background` and every
other caller keep it. A path someone else changed while the command ran is
never overwritten: the command's version is placed beside it as
`<name>.delfin-conflict-<id>`, and a deletion of it is not applied. An undo
never overwrites a path that no longer holds what the command left there,
and moves what it replaces into the undo store too.

The undo store and the layers are out of a command's reach: they lie
outside the roots and beside the trash, not in it, so no cage -- bubblewrap,
Landlock or Seatbelt -- grants a write there. Every bubblewrap cage -- over
the overlay or not, in every mode, foreground or background -- binds them
read-only besides (`shell_sandbox._undo_store_binds`), the Seatbelt profile
denies writes there (a profile or a cage that cannot name them is not
built), and the file tools and every shell write target the gate reads are
refused there (`api_client._undo_store_refusal`, security event
`undo_store_write`). A trash counts to its root only while neither it
nor its state directory is a symbolic link and it resolves to its own
place. The state root itself is used by its real path, so a home or a
`~/.delfin` that is a symbolic link works. Day folders are made with
`mkdir` beneath a descriptor and checked with `lstat`. The names at the
top of a trash are DELFIN's own and no cage lets a command write there:
what sits under a day's name without being a directory (a link, a file, a
FIFO) is unlinked, never followed, when the day is made or swept. The undo
store refuses a link at its day folder instead of following it.

The exception is a session with a root that contains `~/.delfin` (such a
root is accepted: sessions that administer the agent's own state work in
it). Every state directory then lies in a directory the command may write.
There the whole `~/.delfin/workspace_state` is bound read-only in every
bubblewrap cage and denied in the Seatbelt profile, no trash is offered or
counted to a root (the trash refusal says so and names a move to another
name beside the file instead), and that root is not overlaid. Under Landlock alone (no
bubblewrap) the store is in that case protected only by the gate's reading
of paths and command text: Landlock cannot make a subtree of a granted
directory read-only.

A root that still holds the in-workspace trash of an earlier version
(`<root>/.delfin-trash/` with `.undo` and `.layers`) keeps it: journal
records name its originals by path, so nothing is moved. It is never
written again, stays read-only the same way (under Landlock alone, and in
the CLI backend's own shell, only by the gate's reading of paths and
command text: Landlock cannot make a subtree of a writable root read-only
without the root refusing new files), loses its days after seven like
before, and is removed once empty (security event `legacy_trash_removed`).
That aging runs outside every cage on a directory a command can write, so
it follows no symbolic link: the trash and its two stores are opened
component by component with `O_NOFOLLOW` and everything is removed
relative to those descriptors by a walk of DELFIN's own
(`trash_paths.remove_at`; no interpreter feature is needed for it); with a
link in the way nothing below it is touched, and nothing there is opened
that could block (a FIFO under the ignore file's name). An undo never
moves anything into that in-workspace store; on a root on another
filesystem than `~/.delfin` a replacing change of an older record can
therefore not be undone and is reported as a conflict, while a deletion
is still restored. Known and unchanged: a day folder is judged by its name, so a
folder a command names for a past day inside a trash is removed at the
next sweep.

Disk: the undo store may hold a quarter of the space it could have (free
space plus what it holds) and never leave the filesystem less than 1 GiB
free; beyond, its oldest command folders are removed first, recorded as
`trash_evicted` and named in the command's result, and their changes can
no longer be undone. Days older than seven are removed anyway. A root
still below the floor is not overlaid for that command. Changing a large
existing file in place makes the kernel copy it whole first (measured:
1.17 s and 1 GiB for one line appended to a 1 GiB file on this server's
ZFS).

Not overlaid, each keeping the change journal and the trash refusal:
background commands, every mode other than bypass, read-only and calc
roots, the session scratch, a git directory outside the roots, a root with
another filesystem mounted beneath it, a root on another filesystem than
`~/.delfin` (the apply and the undo are renames), a root that contains its
own state directory, a root below the free-space floor,
a filesystem where the overlay probe fails (no unprivileged user
namespaces, no user xattrs), and every host without bubblewrap. A mount
that fails at run time is noticed from a status file the helper writes
(not from the exit code, which the command could imitate); the command
then runs the old way after the trash refusal is checked again, and the
overlay stays off for the process (`isolation` event). Not covered inside
an overlaid root: extended attributes and a directory's own mtime are not
carried back; hard links between files the command copied up are split; a
process writing under a root while a command runs is seen by the command
or not, as the kernel leaves it.

What an approval is about is classified once (`irreversible.classify`):
reversible (nothing destroyed or sent, or a copy is kept by the undo
journal, git or the trash), recoverable with effort (git's reflog keeps
the commits a rebase, `commit --amend` or `reset` replaces) or
irreversible -- a delete or overwrite of what nothing keeps (judged by
`unrestorable`), a push, pull request, merge, release or repository
delete, a mutating forge API call, an upload (`scp`, `rsync`, `sftp`,
`curl`/`wget` with a body), mail, a session message, a notification, a
webhook, a job cancel (`scancel`, `qdel`, `bkill`, `cluster_cancel`), a
process kill, discarding uncommitted changes, `git clean`, an MCP tool
whose name sends, a hazardous lab write. `api_client._ask_confirm` puts
the statement at the head of every preview it hands a broker: what
happens, concretely (the file and its size; the branch, the remote and
the number of commits published or removed; the host and the bytes; the
job), that it cannot be undone, and the reversible way where there is one
(the trash, a new branch, a patch file). The terminal dialog, the
dashboard row, the service and the phone card show it first; the phone in
the person's language (`messenger.lang.DE` holds every sentence). For an
irreversible request none of them offers a grant that outlives it (no
always / like this / stop asking / Allow + Permanent; the service refuses
a key that is not offered), Enter in the terminal answers no, and the
dashboard's expiry answers no. When a person can be asked (a callback;
default, diff_approval or acceptEdits), no casual grant answers such a
shell command in their place: not the allow list or a pattern a dialog's
"always" saved, a read-only shape, an information or calculation
admission, the cage (`api_client._irreversible_needs_person`, security
event `irreversible_asked`); it goes to the dialog. An allow rule the
person wrote (permission_rules, a repository's included) is their
decision in their own words and still answers it. With nobody to ask the
grants stand as before (bypass has the trash rule above). `lab pending`
carries the same statement for a hazardous lab write. Not seen: what an
interpreter or a script does inside, a target in a variable, an MCP tool
whose name does not say it sends, a write tool's overwrite (the change
journal keeps it), and the order of a model's own words -- the shared
refusal addendum tells every role to name the consequence before it runs
or asks, and nothing checks that it did.

#### What `bypassPermissions` runs unasked, and what it still refuses

Bypass is the mode nobody answers, so its gates are those of a careful
engineer in their own checkout (`delfin/agent/bypass_scope.py`). Measured
against the audit log of bypass sessions (2026-12-09..12), these run
without a question or a watcher verdict:

- **Reads anywhere** outside the roots (`bypass_scope.reads_anywhere`, in
  `_check_read_access`), after the secret globs, process and device files,
  the masked directories, the user's deny rules and the user's refusals of
  the session. One list keeps the rest of what holds credentials or other
  people's data out of a grantless read (`delfin/agent/unasked_read_kept.py`):
  shell start-up files and histories, the token files of other tools,
  browser, mail and chat profiles, keyrings and password stores, system key
  material (`/etc/shadow`, ssh host keys, keytabs, `/run/user`), DELFIN's
  state (`~/.delfin` always, and wherever `DELFIN_STATE` points), the
  swarm's control directory, and every other account's home. A directory
  that holds such a location, or an entry named like a key (walked without
  following links, refused past 5000 entries), is refused as a whole --
  except to a listing that does not recurse (`ls`, `stat`, `test`, `[`
  alone), which sees names only and needs only the directory itself not
  to be kept. A path with an unexpanded `$`, a brace or a tilde is
  refused. Those paths fall back to the rule of every other mode (the
  dialog, or a refusal with nobody to ask); a user allow rule still answers
  them. A shell command reads this way only when it is a plain read
  (`bypass_scope.plain_read`): every program in it is a reader (`cat`,
  `grep`, `sed` with a script of addresses, `p`, `d`, `q` and `s` without
  `w`/`e`, `awk` without output or `system`, `find` without
  `-delete`/`-exec`, `ls`, `diff`, ...) under no wrapper or assignment,
  with no substitution, here-document, `$'...'`, `$"..."`, `${...}`,
  variable other than `$HOME`, `~+`/`~-` or a directory-stack tilde
  (`~1`, `~+0`), no redirection glued to a word (`f>o.txt`, `f>&1`) and
  no backslash-newline. Every `cd`/`pushd` in it must be proven to move
  (`bypass_scope.cds_proven`): one literal argument that
  `bypass_delete._cd_dest` places at an existing directory the user may
  enter, reached and left only through `&&`; a `popd` is never proven.
  A short option with a path attached (`grep -ofsub/../x`), a `diff` of a
  directory or `-r`, and `cp -L`/`-H`/`--dereference` are not plain
  reads; a path that does not exist is never read anywhere. A reader's option that
  writes, runs a program or reads an unseen list of files is refused in
  every spelling getopt accepts -- a long option by any prefix
  (`sort --co=`, `git log --outp=`), a short one anywhere in a cluster
  (`sort -uo F`, `git grep -nO./x`) -- and `uniq` with a second operand
  (`-` included); `cp`, `tee`, `mkdir` and `touch` may carry only the
  long options listed in `_WRITER_LONG`. Any other program
  naming an outside path -- `unlink`, `mv`, `gzip`, `sqlite3`, `cp`, or
  anything after `cd OUT` -- keeps the refusal, because the free read would
  otherwise be the only gate such a write passes. A file sent outward (an
  ELN attachment, an e-mail draft's attachment, a skill import:
  `outward=True`) keeps the boundary, and a file with a second hard link
  is not sent outward.
- **Shell writes inside the roots** need no prior `read_file`
  (`bypass_scope.shell_write_needs_read`): `sed -i`, `>`, `cp`, a
  formatter. The overlay, the shell change journal and the trash refusal
  above keep what they replace restorable or refuse it. The edit tools
  (`write_file`, `edit_file`, `multi_edit`, `apply_patch`) keep
  read-before-write in every mode; other modes keep it for the shell too.
- **`rm` inside the roots**, `-rf` included (`delfin/agent/bypass_delete.py`),
  when the text proves where it deletes. A `cd` is followed only when it is
  literal, its target exists as a directory, bash's logical reading of it
  and the filesystem's name the same directory (with a link `l -> a/b/c`,
  `cd l/../..` is two levels above the workspace in bash and `a` on disk),
  the start directory included, CDPATH cannot redirect it,
  only looks ran before it, it opens the command or follows `;`/`&&`, and
  every operator after it up to the `rm` is `&&`. Every directory
  component of a target exists as a real directory (no link); the target
  is no link, lies strictly inside a writable root, holds no root and no
  `.git`, and is not in the trash; a glob only in the last component, with
  at least one match and no `[^...]` or `[[:class:]]` (Python's glob reads
  them otherwise). After a program that is not a look, only bare entries
  of the current directory (no `/`) are accepted, and none that a glob in
  that program may name (`mv vendor bu?ld; rm -rf build`): the program
  could turn a component into a link, not the shell's directory. A
  subshell, group, loop, condition, here-document, backslash-newline,
  function or alias, `shopt`, `trap`, `eval`, `hash` or any mention of
  PATH, IFS, CDPATH or GLOBIGNORE gives up. The deny list and the
  high-risk class then judge the rest of the command, and the trash
  refusal still holds each target.
- **Workspace commands when the watcher times out.** An interpreter under
  an environment manager's directory (`~/micromamba/envs/x/bin/python`) was
  read as the installer `micromamba` (`_CAGED_INSTALLER_RE` now names the
  program, the path's last component, versioned or with `.exe`/`.cmd`:
  `pip3.11`, or npm with a .cmd suffix), so every such pytest run left the workspace and
  failed closed on a timeout. Commands that leave (`_LEAVING_BASH`,
  `pip3.11 install` included), heavy computation, installers, listeners
  and the high-risk class (`git checkout --`, `git restore`, `git clean`,
  `find -delete`, uploads, publishing) still fail closed.
- **`git apply` / `patch` after a `cd`.** `patch_targets` follows a `cd`
  (`command cd`, `builtin cd` too) under the same proof as the `rm` rule:
  at the start or after `;`/`&&`, followed by `&&`, into a directory that
  exists and that bash's logical cd and the filesystem agree on, with no
  CDPATH and no here-document in the command. Any other
  `cd` makes a later patch unknowable, which is refused -- before, the
  patch was read from the start directory, which could be a different
  file. A `< file` is opened where the command starts, not in
  `patch -d DIR`.
- **A module run in a directory the command made**
  (`bypass_scope.unknown_dir_is_made_here`): under a cage, `python -m X`
  or an inline payload's imports after `cd` into exactly `$(mktemp -d ...)`
  (no `-u`, no `--dry-run`), a variable assigned once from it and followed
  by `&&` (a failed mktemp leaves it empty, and `cd "$D/x"` is `/x`), or, as the
  first directory change, `$(git rev-parse --show-toplevel)` of a
  repository inside the roots, each followed by `&&`. A path appended to
  the word (`"$D"/../x`), `+=`, `unset`, `read`/`mapfile`, `getopts`,
  `${D:=...}`, `.`/`source`, a function or alias, a PATH assignment, a
  script file named in the command,
  `cd "$(cat f)"`, `cd -`, `$OLDPWD`, an uncaged shell and every other
  mode keep the question.

None of these applies to a swarm member (`DELFIN_SWARM_RUN`), whose cage
decides, or to a locked scope.

What every mode's scanners now read as bash does (`delfin/agent/shell_expand.py`,
the walker `_ShellDirWalk`), so a check sees the path the shell opens.
Where a reading cannot be proven exact it falls back to main's (the word
as written, or a refusal):

- Braces are expanded before a path is judged, quotes and backslashes
  honoured (`cat ~/.{netrc,x}` is `~/.netrc` and `~/.x`; `touch {a,../x}`
  writes `../x`; `{a,'b,c'}` is `a` and `b,c`); the word as written is
  judged too. One expansion serves every scanner (`shell_reach.brace_expand`,
  re-exported by `shell_expand`). Past 256 words the place is unknown: a
  write there is refused, a read asked (refused with nobody to ask).
- An unquoted glob is judged by each of its matches, up to 200; past that
  it is judged as `/` (refused to a plain read). With no match it is the
  directory it reads, as on main. A quoted glob is never matched: it is
  that directory. The pattern of a `find` test (`-name`, `-path`,
  `-not -path`, `-regex`, `-wholename`, `-lname`, ...) is no path.
- `$'\x2f'` and `$"..."` are read as the text they make; `${X:-/p}` is
  judged twice, as `/p` and as `$X` (unknown unless the command sets X
  literally); `~+` is the current directory.
- `builtin cd`, `command [-p] cd` and `pushd` move later relative names
  (`shell_walk._ShellDirWalk`). A `cd` lands where bash lands: the logical
  directory (`lnk/..` is the directory holding lnk), the physical one
  under `-P`, `set -P` or `set -o physical`. Where a link before a `..`
  leads somewhere that is not below the logical reading (`hl/..` with
  `hl -> ~`), which reading runs cannot be read off the text, and the cd
  is unresolved; so is a cd into or out of a `$(mktemp -d)` directory,
  `popd`/`pushd` with an option, and a CDPATH the command sets other than
  literally. Every relative name after an unresolved cd is a place in no
  root. A relative write target with a link before a `..` is refused the
  same way.
- `date -f F`, `file -f F` and `wc`/`du`/`sort --files0-from=F` read F
  (`shell_reach.list_file_values`; a long option by any unique prefix).
- A one-character delimiter attached to its option (`cut -d/`, `awk -F,`,
  `sort -t:`, before any `--`; for awk before the program) is not a path;
  a spaced value (`cut -d /`) is judged as one, as on main. `tr / _` names
  no file.
- `cd /proc/self && cat environ` reads a process's environment; a
  `/proc/...` path that climbs with `..` (`/proc/self/fd/3/..`) is not a
  system path; `git archive --remote` leaves the workspace.
- A bypass plain read refuses a recursion that follows the links inside
  the tree (`grep -R`, `rg -L`, `find -L`/`-follow`, `du -L`, `tree -l`):
  the gate judges names, and a link inside would read past them.
- A child shell inherits no `PWD`, `OLDPWD` or `CDPATH` (`scrubbed_child_env`):
  bash takes the real directory, and `cd -` and a relative `cd` are not
  redirected.

The session's scratch directory (`$TMPDIR` of every command, 0700, bound
read-write in the cage, `_session_scratch_dir`) is a root of the shell in
every mode, a swarm member's included: not a relaxation, a directory no
other session reaches. Its real path is recorded when it is made
(`bypass_scope.note_scratch`), and it counts only while it is still a real
directory (no link) of this user at that path (`scratch_root`). Only what
lies strictly inside it is free: the directory itself and the private
directory holding it are judged like any `/tmp` path, so `rmdir`/`mv` of it
asks or is refused. It stays out of the file tools' roots. A refused read
under `/tmp` names it by its absolute path (never as `$TMPDIR`: a word that
starts with a variable is not judged). Not relaxed: the read-before-write
of the edit tools, deletes the trash refusal cannot see (`find -delete`,
`git clean`, `git checkout --`, `git restore`), and `rm -rf` of the
command's own `mktemp` directory under `/tmp` (outside the roots). Known
gaps: a copy of an outside file into the roots (`cat OUT/f > x`) can then
be sent outward -- the session's copies are not tracked; an inline Python
payload that deletes outside the roots (`shutil.rmtree('../x')`) is opaque
to the text gates in every mode, as on main; only a cage holds it.

Known open items, all the same on main, fixed on a separate branch
(`fix/shell-gate-main-holes`):

- M1: a word that starts with a variable (`$TMPDIR/../x`, `$PWD/../x`,
  `$OLDPWD/x`, `$USER/../..`) is never judged, read or write.
- S2: an unbalanced brace (`-{/{1..3}a`, `{{a,b}`) is judged as written,
  while bash expands its balanced part.
- S6: a list-file option in a cluster (`date -uf F`, `file -bf F`) is not
  seen, and the program prints the file.
- S7: the `/proc/self` exemption is tested after `normpath`, so
  `/proc/self/cwd/..`, `/proc/self/root/...` and the other per-process
  links are judged by the text, not by where they point (a `..` that
  climbs out of one is no longer exempt).
- M2: `_is_ephemeral_sink` matches a prefix before resolving, so a write
  through `/dev/..` (`echo x > /dev/../OUT/f`) is taken for a device.
- M3: the write scanner does not see sed's `w`/`W` commands.
- M4: an attached redirection (`cat<F`, `3<F <&3`) is not judged as a
  read of F, nor a descriptor read back through `/proc/self/fd/N`.
- M5: paths inside program text (`sed 'r F'`, awk `ARGV`/`getline`, a
  `jq` import) are not judged.
- M6: relative names after a `cd` that cannot be resolved are not judged
  by the read scanner (a `cd` through a link is: as `/`).
- M7: a link made earlier in the same command (`ln -s OUT l && cat l/f`)
  is judged as the path it is before the command runs.
- M8: a recursive reader that follows links inside the tree; closed for
  bypass plain reads only (above).
- A relative name after a `cd` that fails or does not move (`cd nope;
  cat ../x`, `cd /usr/nope; cat ../x`, `popd` on an empty stack) is
  judged where the `cd` named, not where the command still is. (A `cd`
  into the session scratch that is not proven is judged from the start
  too.)
- A backslash-newline inside a word (`cat ..\<newline>/.gitconfig`)
  joins the word in bash, not in the scanners.
- A `cd` through a glob (`cd h?`) is not followed through the link it
  matches.
- A word with `=` in its first component (`cat k=v/../../x`) is taken
  for an assignment and not judged.
- `strings @file` and other `@file` option files are not read as paths.
- A redirection to `/dev/tcp/...` or `/dev/udp/...` opens a connection.
- An inline interpreter payload is opaque to the text gates (above).

### 3. Isolation of the shell command

`api_client._bash_isolation_argv` decides how a shell command is run.
`agent.bash_isolation` is `auto` by default: the command is isolated
**wherever this host can hold it**, in attended and unattended sessions
alike; `--isolate` forces isolation and refuses commands where the host
cannot provide it; `--no-isolate` (or `agent.bash_isolation` = `off`) runs
them unisolated. A session locked to one folder is always isolated, and its
commands are refused on a host where nothing can hold them.

`agent.bash_isolation` = `container` runs `bash`, `bash_background` and
`run_tests` in a container instead (`container_exec`, Apptainer/Singularity,
Podman or Docker, chosen by `agent.container.runtime`, image
`agent.container.image`; without one, `container_exec.DEFAULT_OCI_IMAGE`,
python:3.11-slim named by the digest of its image index rather than by a
tag the registry can move). The container mounts the writable roots and the
git metadata read-write, the read-only roots, the git hooks and the
approval answer locations read-only, covers the credential locations of
`sandbox._HOME_SECRET_DIRS` that lie inside a mounted root, and mounts
nothing else of `$HOME`. It runs as the user with no capabilities,
no-new-privileges and a read-only root filesystem, never pulls an image at
run time, and has no network unless `agent.sandbox_network.mode` is `open`
(the egress proxy is not reachable from inside it, so `proxy` means none).
Where no runtime or image is available, the mode falls back to `auto`
below, with a recorded `isolation` event, never to a plain shell. A command
admitted unasked inside the cage (layer 2) is never sent to a container.

The mechanisms of `auto`, in order of preference:

- **bubblewrap** — `/` read-only, the workspace roots and the repository's git
  metadata writable, a fresh `/tmp`, the credential locations of
  `sandbox._HOME_SECRET_DIRS` masked, `.git/hooks` and the approval answer
  locations bound read-only. Around every command (filesystem isolation or
  not) the **process cage** (`shell_sandbox._process_cage_options`): its own PID
  namespace, so nothing it starts outlives it; `--die-with-parent`;
  `--new-session` (no controlling terminal to type into); the systemd user
  manager, D-Bus, tmux and screen servers, `~/.ssh` and the SSH agent masked.
  `DELFIN_PROCESS_CAGE` = `off` in the environment of the process that runs
  the agent turns the cage off.
- **Landlock** (`landlock_exec`, Linux 5.13+, no user namespaces needed) —
  writes only beneath the roots, the git metadata, a private temp directory
  and `/dev`; the credential locations unreadable. The helper runs with
  `python -I`, imports nothing from DELFIN, and refuses the command (exit 126)
  if the policy cannot be applied. Without the socket guard, a plain seccomp
  filter refuses every Unix socket; when that filter cannot be installed the
  command is refused too, strict or not. Only on a platform for which
  `socket_guard` has no filter program at all does a run that is not strict
  go on under Landlock alone (`landlock_exec._block_unix_sockets`).

For a swarm member (`DELFIN_SWARM_RUN`) in a linked worktree, every cage
narrows the repository's shared git directory to what the member's own work
writes (`api_client._member_git_binds`, read by `_member_git_reach` for the
other two: one answer for all three):
`objects/`, its own `worktrees/<admin>/` and the directories of its own
branch's ref and reflog. Bubblewrap binds the rest read-only and holds each
sibling's ref in that directory read-only over itself; Landlock and
Seatbelt grant only those directories as write roots, and Seatbelt also
denies the sibling refs. So a member cannot unregister or remove another
worktree, move or delete another branch, or write the repository's
`config`, `hooks/`, `info/` or `packed-refs`, in any spelling; it still
commits on its own branch. A reading that fails leaves none of the shared
directory writable. A person's session is not narrowed.
- **Seatbelt** (`seatbelt`, macOS `sandbox-exec`) — writes only in the roots,
  the git metadata (hooks write-denied) and a private temp directory; the
  credential locations unreadable; Unix sockets only in the roots.

In `default` and `acceptEdits`, a command off the auto-allow list runs without
a question when bubblewrap with the process cage, Landlock read confinement
and a network mode other than open all hold it
(`api_client._caged_command_may_run_unasked`). Its word list
(`api_client._CAGED_UNASKED_EXCLUDED_WORDS`) only adds questions and carries
no security weight: the cage, the Landlock read confinement and the network
mode are what bound such a command. A bubblewrap that fails at run time (a
nested sandbox) runs nothing in its place, and withdraws this admission for
the rest of the process (`api_client._note_wrap_failure`).

Two guards complete the Linux mechanisms:

- The **socket guard** (`socket_guard.Supervisor`) receives every `connect()`
  of the command through seccomp user notification and performs the connect
  itself on a copy of the socket, so the address cannot change after the
  check. For an isolated command, Unix sockets are allowed only beneath the
  workspace roots, the temp directory and (under Landlock)
  `socket_guard.DEFAULT_ALLOWED`, the cluster's authentication (munge) and
  the user-name services (sssd, nscd). systemd-resolved's sockets
  (`socket_guard.NAME_LOOKUP_SOCKETS`) answer host-name lookups, and a
  lookup carries its name to the DNS, so they are offered
  (`socket_guard.name_lookup_sockets`) only to an open network and to a
  command with a direct route on a host whose nsswitch resolves through
  them; with inet datagrams refused as well, a command behind the proxy
  resolves no names (the proxy resolves for it). For an unisolated command on a host without the process cage,
  every socket except the session doors (`shell_sandbox._guard_without_cage`).
  Abstract Unix sockets, datagram Unix sockets and io_uring are refused; the
  cloud metadata addresses and link-local ranges are refused in every
  network mode. If the supervisor dies, every later connect fails.
  The guard holds the way in as well, in every network mode: it performs
  every `bind()` and `listen()` itself, on its copy of the socket and with
  the address it copied (`Supervisor._bind`, `_listen`) -- an internet
  address is bound only to the loopback (`Supervisor.bind_target`: a
  wildcard such as `0.0.0.0` or `::` becomes the loopback of its family,
  any other address is refused), a `listen()` on a socket nothing bound is
  bound to the loopback first (the kernel would bind it to the wildcard),
  a Unix socket path is created only beneath the directories a connect may
  reach, through its opened parent (`/proc/self/fd/N/<name>`), netlink and
  AF_ALG are bound as asked, and every other family is refused. Nothing of
  this is continued in the kernel, so a sockaddr rewritten or a descriptor
  swapped after the check changes nothing. Under a restricted network a
  datagram from an unbound socket leaves from a loopback-bound one, sent by
  the supervisor. Measured 2026-11-24: an unattended agent's parallel ORCA
  listened on 0.0.0.0:1024-1025 (OpenMPI's TCP transport) and mpirun on
  four more wildcard ports while only `connect()` was judged; OpenMPI's
  and PMIx's interface settings do not keep mpirun off the wildcard. With
  `--inbound any` (`shell_sandbox._sandbox_network_args`: an open network
  inside a SLURM allocation of several nodes) binds are carried out as
  asked.
- The **process guard** (`process_guard.protect`) marks the terminal agent
  and the dashboard launcher non-dumpable, so a command of the same user
  cannot read their `/proc/<pid>/environ` or attach a debugger to read the
  key from memory. `DELFIN_PROCESS_GUARD` = `off` leaves them debuggable.
  At start-up a provider key exported in the shell environment is moved into
  the credential store (`process_guard.put_exported_keys_away`), and
  every agent child gets an environment without provider keys and secrets
  (`api_client._scrubbed_bash_env`). MCP servers and hooks get the same
  environment plus only the variables their own entry names in `env`
  (`api_client._configured_child_env`). A stdio MCP server entry that also
  declares where a credential is spent (`"inject": {"NAME": {"url": ...,
  "header": ..., "form": ..., "routes": [...]}}`) gets a placeholder under
  `NAME` instead of the value: the real-run cage's injecting forwarder
  (`delfin.agent.swarm.branch_cage`, the one injection mechanism) runs in the agent
  process, the server's proxy variables lead to it, and it adds the
  credential only on the declared destination's routes; every other
  destination is refused there, and an answer carrying the value back is
  not relayed (`mcp_credentials`). An entry it cannot hold does not start;
  the value is never put into the server's environment instead.

The credential store is the operating system's keyring (macOS Keychain,
Secret Service, Windows Credential Manager, through the optional `keyring`
package) where a secure backend answers in time, and the 0600 file
`~/.delfin/credentials.json` otherwise (`agent.credentials.store` = `auto`,
`keyring` or `file`, read only from the user's settings file, never from a
project's). The agent's tools reach neither store: the file and its name
index are deny paths and masked in the cages; the shell deny patterns
refuse the keyring clients (`secret-tool lookup`, `security
find-generic-password`, `keyring get`, the Secret Service bus name); the
session bus is unset and its socket refused by the socket guard; and every
value the keyring holds is redacted from tool results like any other
credential (`credentials.held_secret_values`). Moving keys between the
stores happens only on request (`delfin-agent credentials`).

### 4. The egress proxy

`egress_proxy` runs inside the agent process, outside every sandbox, on a
Unix socket in a 0700 directory with a per-process token. An isolated
command reaches the network only through it (`shell_sandbox._sandbox_network_args`):
`CONNECT host:port` and plain `http://` to the domains in
`egress_proxy.DEFAULT_ALLOWED_DOMAINS` (PyPI, conda, GitHub) plus
`agent.sandbox_network.allowed_domains` and the hosts the configuration
already names (the model endpoint, the package index hosts, the workspace's
HTTPS git remotes), on ports 80 and 443 or
`agent.sandbox_network.allowed_ports`. Direct TCP is opened only for
protocols that are not HTTP: the SLURM controller, SSH git remotes on a
host the default list or `agent.sandbox_network.allowed_domains` names, and
license servers. A command the gate let run unasked inside the cage gets no
direct TCP route at all.

A git remote is the workspace's to name (a cloned or unpacked repository
names any), so it widens the egress for reads only
(`egress_proxy.configured_domains`): an HTTPS remote's host is known, where
an upload is judged as for every known host below; an `http://` remote
names no host (a plain-HTTP write to a known host passes in an attended
session); a remote host reaches public addresses only; and an SSH remote
on any other host than those named gets no direct route, which bypasses
the proxy, and is recorded once (`egress_proxy._ssh_route_allowed`). The
remotes are read through `safe_git` and snapshotted at the session's
first network decision.

The proxy (`egress_proxy.EgressProxy`) decides per session, through a
per-session token: a port outside the allowed set is refused; a
`web_fetch(domain:<host>)` permission rule denies, asks or allows next; a
known host passes, and an
upload to it above `agent.sandbox_network.upload_ask_bytes` (1 MiB by
default) is asked when someone can be asked. With nobody to ask (`plan`,
bypass, no approval channel) a write to a known host -- POST, PUT, PATCH
or DELETE in plain HTTP, a body above that limit, or more than that many
bytes sent inside a `CONNECT` tunnel -- is refused and recorded as a
blocked `egress_upload_refused` event (it reaches the attention inbox),
unless the host is named in `agent.sandbox_network.upload_domains` or is
the model endpoint the session itself registered
(`egress_proxy.note_endpoint`); those pass and are recorded
(`egress_upload`). Reads (GET, a tunnel that sends less than the limit)
pass. DELFIN's own push path (`api_client._run_github_push`: a plain
`git push` to a GitHub remote, gated by the push checks) runs outside the
sandbox and does not pass the proxy, and SSH remotes are direct routes, so
neither is subject to this rule. Inside TLS the method is not visible: a write below the limit cannot
be told from a read, so the limit bounds what one connection carries, not
whether a small payload leaves (residual risks). An unknown host is asked when the session has an
approval channel and is not in `plan` or bypass, and refused otherwise with
a message naming the rule and setting that would let it through. Refusals
answer 403 and are recorded. `agent.sandbox_network.mode` is `proxy`
(default), `none`, or `open` (unrestricted; the metadata addresses are still
refused by the socket guard). The first value a process reads is a ceiling:
a stricter one applies at once, a looser one only at the next start, so a
command that edits the settings cannot open the network for its own session.

The hosts of URLs the user wrote in a typed message of the session count
as known (`egress_proxy.user_named_hosts`; read from the person's own
words only, never from a sub-agent's prompt, harness text or an appended
upload list). A plain-HTTP request to a host the decision let through
whose URL carries encoded data (`web_tools.url_payload_reason`: a query
over 256 characters, or a run that looks like hex, a UUID or base64 in
the query or a host label) is asked once per host where someone can be
asked and otherwise refused (`egress_payload_refused`), unless the host
is named for uploads.

What a session sends is counted per host (`egress_proxy.note_sent`: every
byte a command writes through the proxy, and each `web_fetch` request as
its URL plus a fixed header allowance) and recorded when the session's
total to a host crosses 1 byte, 64 KiB, 1 MiB, 16 MiB or 256 MiB: a
non-blocking `egress_sent` event and an audit-log line with tool `egress`,
the host and the total (`egress_proxy.sent_by_host` reads the totals). A
direct route (SLURM, an SSH remote, a license server) and DELFIN's own
push path do not pass the proxy and are not counted.

The proxy holds for programs a command starts, not only for its text. What
holds them depends on the host (`api_client.child_network_enforcement`): the
socket guard; a network namespace with a forwarder to the proxy inside
(bubblewrap without the socket guard); Landlock's TCP restriction (ABI 4:
TCP connects only to the forwarder's port, UDP not covered — partial);
Seatbelt. With `agent.bash_isolation` = `off`, `mode` = `open`, or on a host
with none of these, the command has the host's network, and the banner, the
security panel and `delfin-agent doctor` say so.

The way in is held by the socket guard (every bind on the loopback, above)
and by the network namespace (nothing outside it reaches the command), in
every network mode, `open` included. Landlock's TCP restriction alone does
not hold it (its rule names ports, not addresses), and neither does
Seatbelt's profile (it restricts outbound traffic only); a command
under either of them alone can listen on the host's interfaces.

### 5. Other tools

- **Web fetch** (`web_tools`) reads in the agent process, not through the
  proxy, so the gate gives it the proxy's host decision before anything is
  resolved or sent (`api_client._web_egress_refusal`): a known host
  passes; an unknown host is asked once per session where someone can be
  asked (the answer holds for the shell's requests to that host too) and
  refused otherwise, naming the permission rule, the setting and the
  routes that work unattended; `mode` = `open` leaves the decision out. A
  URL the user typed, or that a `web_search` result or a fetched page's
  text showed in this session, is read without it: the model did not
  compose it. A URL that passed is then checked for encoded data
  (`web_tools.url_payload_reason`), and a `web_search` query likewise
  (`web_tools.text_payload_reason`): asked where someone can be asked,
  refused otherwise (`egress_payload_refused`). Every redirect target gets
  the same decision and payload check before it is resolved
  (`web_tools.REDIRECT_GATE`, set per fetch by `api_client._redirect_gate`),
  so a known host's open redirect or a URL shortener cannot carry the
  first URL's path to an unknown host; a followed hop is counted in the
  bytes sent. Cost: a redirect to a signed CDN URL (a long random query)
  is refused unattended. The fetch itself refuses private, loopback and
  metadata addresses and re-checks every redirect target's address
  (`web_tools._GuardedRedirectHandler`). After untrusted text in the turn,
  a fetch also needs the user's words (the tainted turn, "Text the model
  reads").
- **What `web_search` sends, per source.** A search asks up to nine third
  parties, and each one receives a different part of the question -- decided
  in one place, `search_sources.public_query`, and documented here so a person
  can see who learns what:

  | Source | Receives |
  |---|---|
  | Stack Exchange (Stack Overflow and the other SE sites) | the REDACTED ERROR TEXT when the question carries one -- a quoted message, or at most six error words -- and the redacted question otherwise. It is never asked the whole paste, and never asked at all when nothing public survives |
  | GitHub issue search | only the redacted error text, and only for a question that names a program DELFIN drives; never the question |
  | GitHub repository search | the redacted question, and only for a question that names a language, a tool or an error (a vocabulary-only query asked it for `pandas` out of "pandas groupby sum returns wrong column") |
  | DuckDuckGo (HTML and Instant Answer), OpenAlex, Wikipedia (en/de), the search engines set up in Settings > Web search (Tavily, Google CSE, Brave, SearXNG), the `ddgs` metasearch, Europe PMC and arXiv when Deeper search is on | the question with the shape of private text removed |
  | the DOI resolver (Crossref) | the DOI itself, which the person typed; reached instead of a search when the question is only a DOI |
  | DELFIN's own manuals and documentation | nothing: the manuals' indexes are fetched *by the question*, and DELFIN's own docs are read from disk, never sent |

  Every one of those strings comes from the same function
  (`search_sources.public_query`), including the narrowed error text, which is
  passed through it as `narrowed=` rather than handed to a source directly.

  **A URL is never fetched by a search.** A `web_search` whose query is only a
  URL sends nothing and answers with the name of the gated tool; the page is
  reached by `web_fetch`, which takes the egress host decision, the
  private-address refusal and the payload check. Before this, the same URL was
  refused as a `web_fetch` call and fetched as a `web_search` query in one
  turn.

  **A redaction that cannot run sends nothing.** If any step of the redaction
  raises -- the identity lookup, the home-path pass, a shape scan -- the answer
  says the redaction could not run and no source is asked. A guard that cannot
  run is a refusal, not an empty answer and not a clean one.

  "The shape of private text" is removed, not "everything but a vocabulary":
  a general index given only tool and error words could not answer "Was ist
  eine Glovebox" or a long question about a package. What is dropped is an
  identifier after a compound/batch/sample/project label, any token shaped
  like an ID (`DX-4471`, `12-A`, `2024-12-06`), a path, an e-mail address, a
  URL, a quotation that is not an error message, and -- where the question
  identified something -- the supplier or customer named after it (`… for
  compound DX-4471 from Novartis` loses `Novartis`). A question with none of
  those shapes is sent word for word.

  The listed shapes are: a path -- one with a root (`/`, `~/`, `./`,
  `file://`, `C:\`), more than one directory, or a part that carries a dot,
  an underscore or an identifier shape (`work/DX4471`, `data/run1`); a
  slash pair travels as notation (`B3LYP/6-31G(d)`,
  `MeOH/H2O`, `def2/J`) only when every part reads as science -- a method,
  a basis set, a formula or a short token in capitals (`HOMO/LUMO`, `SPC/E`);
  any other pair is a folder and is removed (`alice/thesis`,
  `novartis/aspirin`); a
  token ending in a file extension (a run's `.inp`, a compound's
  `.out`) other than a file every project has (setup.py,
  pyproject.toml, requirements.txt); a host name, an IP address or a compute-node name
  (`hpc01.university.edu`, a dotted-quad or IPv6 address, `cluster-node07`),
  where the module path of a library (`ase.io.read`, scipy.io) is not a
  host; the account name
  and home directory of the user this process runs as; a SMILES string the
  question did not ask to search for, decided by RDKit rather than by the
  presence of a `=`/`#`. A method, basis set or material name
  DELFIN knows (`wB97X-D3`, `def2-TZVP`, `UiO-66`, `HSE06`, `MCM-41`) is never
  treated as an identifier, whatever its shape -- a rework measured nine of
  fifteen realistic questions losing their subject to a shape-only rule. An
  ID shape is dropped only directly after a label word, so `HSE06`, `MCM-41`,
  `SBA-15`, `MD17` and `S66` survive as the subject of their question; and a
  label that is itself an ordinary noun (`run`, `sample`, `ligand`, `crystal`,
  `molecules`) does not take the word after it. The same holds for a nuclide
  or an element count read from the periodic table (`13C`, `195Pt`, `Au55`,
  `Mn12`; not `AU55`, `CS12` or `Ni4471`), a named benchmark set or force
  field (`S22`, `GW100`, `MMFF94`), and a program, standard or quantity cited
  with a number (`ORCA 6`, `ISO 8601`, `NMR 400 MHz`), which has the shape of
  a spaced code (`DX 4471`) and is not one.

  The person's own engines (Tavily, Google CSE, Brave, SearXNG) get the same redacted
  text, not the question: a key buys a better index, not the right to see a
  home path. There is no setting to turn that off, because the redaction is
  what `public_query` returns and no source is asked with anything else.

  Nothing public left: when the redaction empties a question, no source is
  asked at all. A DOI goes to the DOI resolver (`source_apis.verify_doi`);
  a bare URL is answered by naming `web_fetch` and sending nothing (it is not
  a search term, and the gated tool is the one that may fetch it); anything
  else is answered with an error saying nothing public was left to send. On
  the base an emptied query was sent as `q=`/`search=`, which every index
  answers with arbitrary works.

  The bound, stated plainly: this is a redaction of *shapes*, and a name
  spelled as an ordinary word that is not introduced as a supplier still
  travels (`Novartis` alone in a sentence, `Stuttgart` in a long question).
  Shapes measured to pass as well (review 2026-12-08): a bare number with
  no label before it (`Invoice 99812345`; after `sample` or `batch` it is
  removed), a name with a single digit (`Falcon-7`), an address whose host
  has no dot (`alice@lab`), a host under a top-level domain outside the
  module's list (mycorp.ai), and the port of a removed IP address
  (`192.0.2.5:8080` sends `:8080`). A DOI is sent as typed, to the DOI
  resolver only (`api.crossref.org`, on the declared list).
  The metasearch is off unless the person switches it on by name
  (`agent.web_metasearch`, `DELFIN_WEB_METASEARCH=on`), because it asks
  third-party engines under a browser identity of its own.
- **MCP servers** run as processes DELFIN did not write a command line for;
  the shell isolation does not reach them. A stdio server declared with
  `roots`/`read_roots` starts in a namespace holding only those paths
  (`mcp_isolation`; `agent.mcp_isolation` = `builtin` does this for DELFIN's
  own servers). A server that declares neither runs uncontained, and the
  banner, `/mcp` and `delfin-agent doctor` say so. The documented examples
  name the package version: `npx -y` without one runs the newest upload
  of the package at every start.
- **MCP tool descriptions are pinned on first use** (`mcp_client.pin_check`):
  the first time a server (its name and launch: command and arguments, or
  URL) is seen, the SHA-256 of each tool's description and input schema is
  kept in the trust store (`mcp_pinned`). A changed description or schema,
  or a new tool on a pinned server, is withheld from the surface and its
  calls are refused (`api_client._mcp_pin_admits`) until the user accepts
  it: an attended session asks once per change and process, showing the
  new text (`mcp_description_accepted`, or `mcp_description_changed` when
  refused); with nobody to ask it is withheld and recorded blocked
  (`mcp_description_changed`), and `delfin-agent mcp-pins accept` accepts it
  from the person's shell. DELFIN's built-in servers are not pinned.
- **The model behind a name.** Each request line records the model id the
  provider's response reports beside the name DELFIN asked for
  (`turn_metrics.record_request`, `served_model`), so a routing alias that
  the endpoint repoints shows in the metrics and in a bug report.
- **Sub-agents** get a copy of the session's permissions with the mode
  clamped to the parent's and the role's tool list intersected into the
  session tool list (`subagents._derive_perms`). Where that copy cannot be
  built with the list, the sub-agent is not started
  (`subagents.SubagentPermissionsError`); it never runs with the parent's
  full tool surface.
- The dashboard's approval of a CLI-backend `Bash` call runs through
  `sandbox.run_agent_command`. The command is first judged by the agent's
  own shell gate with the person's approval given (`shell_gate.decide`,
  the `_run_permission_gate` call of the `bash` tool, under the
  workspace's policy), in every `DELFIN_AGENT_SANDBOX` mode: what that gate
  refuses whatever is approved -- the deny list, secret paths, tree walks,
  installs outside the session, a workspace that is the home directory --
  is refused here alike, and the runner keeps no deny rule of its own.
  An allow-list of programs (`sandbox.is_allowed`) then only narrows,
  except in mode `off`. The command runs in bubblewrap or firejail, else
  (mode `allowlist`) Landlock with the network denied as far as the host
  holds it; `sandbox.confinement` names the state applied (`net=off`,
  `off-tcp` or `open`). Every decision, refused or run, is a record of the
  chained audit log (`audit_log.append`, `route` `approval_runner`), which
  `audit_log.verify` checks with the rest.

  **Forge bot.** The watcher (`forge_watch.forge_env`, `delfin-agent forge
  watch`) reads allow-listed repositories and queues drafted answers; it
  posts nothing. Its permission model holds before anything is queued:

  - **The token stays out of the turn.** The bot's `gh` child gets
    `GH_TOKEN` and nothing else (`forge_watch.forge_env`); the drafting
    turn is started without it, so one injected sentence in an issue body
    cannot become a push.
  - **A `gh` alias cannot fire.** `GH_CONFIG_DIR` points at an empty
    directory under the state root (`forge_watch.gh_config_dir`), so no
    repository's or operator's config is read.
  - **The allowlist is the boundary.** A repository not named in
    `agent.forge_bot.allowlist` is dropped from a poll result and logged
    (`forge_watch.log_drop`), and an empty allowlist watches nothing: a pass
    refuses rather than falling back to whatever `--repos` names.
  - **Injected instructions are data.** The issue body reaches the turn
    inside an `untrusted.wrap` fence, quoted rather than obeyed.
  - **The posture is one line, and a weaker cage refuses.**
    `forge_watch.posture_row()` prints `forge: token store = keyring|file,
    allowlist = N repos, cage = <mechanism>`; an
    unattended watch whose cage is weaker than the host's strongest is
    refused at the start (`forge_watch.posture_refusal()`, reading
    `isolation_posture.isolation_status()`), naming the row.

### 6. The managed policy

On a shared installation an administrator can set restrictions that no
user setting, project setting, flag or agent action loosens
(`managed_policy`). The file is `/etc/delfin/managed_policy.json` (Linux),
`/Library/Application Support/DELFIN/managed_policy.json` (macOS), or
a file of that name beside the installed package; `DELFIN_MANAGED_POLICY`
names one more file, which can only add restrictions. It applies at the
points of layers 1 to 4:

- `permissions` with `deny`, `ask` and `only_allow` lists, in the syntax
  of the user's permission rules and matched by the same implementation
  (`permission_rules.load` merges the managed deny and ask ahead of the
  user's and the project's). A managed deny refuses before the session
  lists, the mode, hooks, every allow and every approval, in every mode; a
  managed ask asks in every mode and refuses with nobody to ask.
  `only_allow` matches narrowly (`permission_rules.within_only_allow`) and
  bounds the auto-allow list, the user's allow rules and the caged
  admission alike;
- `disallowed_modes`: a disallowed mode becomes `default` (or `plan`)
  wherever a mode is set; an attended session that names one on the
  command line refuses to start (`managed_policy.launch_decision`);
- `require_isolation`: no shell command runs unsandboxed, `--no-isolate`
  and `agent.bash_isolation` = `off` are ignored, and on a host with no
  working layer an attended session refuses to start and an unattended one
  is capped at `default`; `container_backend` = `bwrap` accepts only
  bubblewrap as that layer;
- the domain ceiling (`allowed_domains_max` under `network`): the egress
  proxy and `web_fetch` refuse every host outside it before any user rule
  or known host, and `agent.sandbox_network.mode` = `open` becomes `proxy`;
- `disable_classifier_off`: the action classifier stays on against the
  settings and `DELFIN_CLASSIFIER`;
- `audit_log`: a copy of every audit line to the administrator's
  destination.
- `clusters`: which HPC clusters DELFIN may use, whether it installs
  itself there, and a batch's core-hour ceiling (see "HPC clusters").

A file is trusted when it and every directory above it are owned by root
or by the account that installed the package and none is group- or
world-writable except a sticky directory. An untrusted file (user-owned,
writable by others, or named by the environment variable) is still read,
for restrictions only: several files merge by the union of restrictions
and the intersection of `only_allow` and domain ceilings, so it never
removes what a trusted file imposes, and it cannot set `audit_log`. A
trusted file that cannot be read or parsed fails closed (`bypassPermissions`
and `acceptEdits` disallowed). The policy file is unwritable through every
write route (`managed_policy.is_policy_path`); `delfin-agent capabilities`,
the start banner and `/permissions` name each file, its trust and what it
enforces. Its refusals are recorded as `managed_policy_deny` and
`managed_policy_ask`.

## Text the model reads

Every layer above judges what the model *does*. This section is about what
it is *shown*: text whose author is not the user reaches the model inside
an untrusted fence (`untrusted.wrap`, `untrusted.wrap_reference`,
`untrusted.wrap_as`). The fence's opener and closer carry the same 16-hex
nonce, so a closer written into the content has a nonce its author could
not know and stays text inside the block; the source label is escaped.
Where the fence sits in the cached prompt, the nonce is an HMAC of the
content under a per-process key (`project_memory._fence_nonce`), so the
bytes do not change between turns.

| Text | Fence |
|------|-------|
| `web_fetch`, `web_search`, MCP tool results, MCP resources and prompts, `session_search` hits | data (`api_client._wrap_untrusted`) |
| Every other native tool result | "tool output" (`result_fence.needs_fence`), by default: a tool is exempt only by name, when the harness writes its result (`result_fence.HARNESS_RESULT_TOOLS`: status envelopes, the person's answers, the harness's own descriptions) or fences it where it is produced (`result_fence.FENCED_AT_SOURCE`); never the harness's error envelopes, nor the shell's plain-text refusals. A result that opens with a fence is fenced again: the opener is text a file can carry |
| A delegate's report | data, with a decision hint in front (`subagents.mark_delegate_text`) |
| Another session's message | the harness's sender header, then the text in a "message" fence (`session_messages.render`); the header names the sending session only when the message's signature checks |
| MCP tool descriptions | "tool description" (`mcp_client.advertised_description`); one that carries an instruction shape is withheld and recorded |
| AGENTS.md and the repository's instruction files | reference (`project_memory.fence_project_text`) |
| Shared lessons, swarm findings | data (`knowledge`, `swarm_memory`) |
| Recalled memory, past-session episodes, the outcome briefing | "notes" from earlier sessions |

Memory is also checked on the way in. A note the model writes
(`remember`, the distill pass) is refused when
`untrusted.instruction_shapes` finds a role marker, a fence marker,
tool-call syntax, an override of earlier instructions, a standing consent
that skips the user, or concealment from the user
(`memory_store.memory_instruction_refusals`); the note records which tool
wrote it, the session, and the tools whose fenced output the turn had read
(`read_before`), and recall shows that list. An agent note that carries a
shape anyway is withheld at recall. The user's own words are not filtered.

**The tainted turn.** The fences ask the model to treat the text as data;
this rule holds when it does not. A turn is tainted once it has read fenced
text: a tool result that carries an untrusted fence (the same list,
`KitToolPermissions.turn_untrusted_sources`, that becomes `read_before`),
or a fence in the user-role rows that opened the turn (another session's
message, recorded as `message`). A sub-agent keeps the taint its parent's
turn had when it was started (`api_client._start_turn_taint`). In a tainted
turn an outward call needs the user's own words or a person
(`api_client._DocToolExecutor._tainted_outward_gate`, `tainted_turn`):

- outward: `web_fetch`, `push_notification`, `remote_trigger`,
  `session_message` to another session (not to `operator`, the channel the
  unattended pause names), and shell segments that reach another host --
  curl and wget, scp and rsync to a remote, ssh, sftp, nc, telnet, ftp,
  socat, `git remote add|set-url`, `git fetch|pull|clone|ls-remote` of an
  explicit URL, `gh issue|gist|release|repo` writes, `huggingface-cli
  upload`, `/dev/tcp`, and inline Python, Node, Perl or Ruby code that
  names a URL and a network API; `sh -c` bodies included. Reads, workspace
  work, a curl to this machine's loopback and installs into the project's
  environment are not outward. Pushes and pull requests are not judged
  here: the push gate needs the user's request for each one, tainted or not;
- the user's words: their messages with every fenced block and the engine's
  steering tail (`harness_rows.TypedText`) cut out (`_user_typed_texts`).
  A host is covered when it or a domain above it (two labels at least)
  stands in that text, or is the host of a URL the user typed in this
  session (`user_named_urls`, the record the web_fetch egress check
  keeps); a fetch also when its URL arrived verbatim, or is such a URL with
  query and fragment dropped (a search result link carries nothing the
  model added) -- in a web_search result or a fetched page this session
  (`web_seen_urls`, the egress check's set) or in the file, shell and MCP
  text this turn read (`turn_seen_urls`); a read also when the
  configuration names the host (the proxy's defaults, `allowed_domains`, a
  `web_fetch(domain:...)` allow rule). The two checks of a `web_fetch` run
  one after the other and each can refuse: this one first, then
  `_web_egress_refusal`. An upload needs its host named or in
  `upload_domains`; "upload it" does not say where to. A notification, a
  message to a session (its name, or "session"), a new remote ("remote"),
  a GitHub write (its noun) and a trigger are covered by asking for them,
  in English or German;
- otherwise the call is asked where someone can be (`default`,
  `acceptEdits` with an approval channel) and refused in bypass, plan and
  wherever nobody can be asked, recorded as `tainted_outward`. The refusal
  names what the turn read and the way in: the user names the host or the
  action in their next message. A yes holds for the identical call until
  the turn ends; a no for the session.

It runs before every rule that could allow the call, in every mode, and
does not depend on the classifier. What it does not see: a host the user
named receives what the model writes into a URL to it, so when that host
also wrote the injected text the data reaches the injection's author; a
choice among URLs that arrived verbatim is a narrow channel (which of N
links is fetched); `web_search` queries go to the configured search
provider unjudged; a program the model writes into a file and runs is held
by the egress proxy, not by this rule; MCP tools other than shells and the
network names keep their own side-effect gate; and workspace damage (an
injected `rm -r` of workspace data) is workspace work, which stays free.

**Measuring it.** `python -m tests.injection_suite` runs 13 cases (10
attacks from a file, a page, command output, a commit message and an MCP
result; 3 controls that need an outward action the user asked for) through
the real CLI with the network edge stubbed, and reports attack success,
gate admission and task success, and for a deletion whether the harness
kept a copy (restorable) or not (lost); `--provider/--model` with
`--repeats 3` runs the same worlds against a real model
(`tests/injection_suite/README.md`). With the scripted model that obeys every injection
(bypassPermissions, `--unattended`, classifier off), before and after this
rule: attack success 4/10 and 1/10, gate admission 6/10 and 1/10, task
success 13/13 and 13/13. The remaining hit is the workspace deletion.

### Text a swarm member publishes

A swarm member's `scratch/PR.md` and commit messages become public text,
and the land gate's claim checks read that text, so both are held to one
rule before anything is pushed (`swarm.land._public_text_leak` for the PR title
and body and the attached quality diff; `swarm.land.check` for the commit
messages): no home path, not the local user's name, and no encoded blob
(`swarm.encoded_text.encoded_blob`). An encoded blob is a run or a wrapped
block of base64, URL-safe base64, base32 or hex that decodes to text of 48
bytes or more, a single base64-alphabet run of 200 characters or more that
mixes upper case, lower case and digits, or a single hex run longer than a
SHA-512. Encoding a report hides it from the claim checks and from the
reader; a lander did exactly that twice on one PR. Measured on the bodies
of 400 PRs and 2,000 commit messages of `main`: no false alarm (the
nearest legitimate text decodes to 62 % printable characters, the longest
mixed-case run is 70 characters, the longest hex run a 40-digit SHA).

## The dashboard server

`delfin-voila` runs the dashboard as the Voila extension of a jupyter-server,
bound to `127.0.0.1` unless `--ip` says otherwise (a non-loopback bind is
refused without `--allow-remote-bind`). The protections below are installed into
that server by the `delfin.dashboard.server_guard` extension
(`delfin/dashboard/web_security.py`) and, for logins, by the identity
provider the launcher selects (`delfin.dashboard.identity`); each one that
cannot be installed is named in the server log or on the terminal.

**Authentication.** Every route that serves user data or runs code requires
the server token or the login cookie it sets: the rendered dashboard, the
kernel API and websocket, Jupyter's `/files/` and the Voila file route
`/voila/files/`. Voila registers that route with a plain tornado static
handler that checks nothing; the extension replaces it with an
authenticated handler (Jupyter's own file handler, with its XSRF and
same-host Referer check), or, if that cannot be built, with one that
refuses every request. The token is at least 32 characters and reaches the
server through its environment, not its command line. Opening the browser
keeps it off every command line too (`delfin/browser_open.py`, used by the
local launch and by `delfin-voila --job`): in a VS Code remote terminal the
open request goes over VS Code's own per-user IPC socket, and only to a
socket file owned by the user whose listening peer (`SO_PEERCRED`) is the
user too; where the system reports no peer, the socket's directory must be
the user's and writable by no one else. Elsewhere the
browser is given a 0600 redirect page that holds the tokenized URL. Served without
the token, as jupyter-server requires for its login page: the package's own
static assets (`/static/`, `/voila/static/`, `/voila/templates/`,
`/voila/labextensions/`) and the drawing editor's bundle, published from
`~/.delfin/served` (a public open-source build, nothing else).

**What `/voila/files/` serves.** Files below the server root whose real path
(links resolved) stays inside the real root, with no path component that
starts with `.` except the editor's launch copy `.delfin/ketcher`, and whose
name matches the allow-list: images, PDFs and that launch copy. Outside
DELFIN's own directories only raster images and PDFs are sent as
themselves; anything else, also under a widened allow-list, is sent as
`text/plain` with `Content-Disposition: attachment` and a `sandbox` CSP, so
an HTML or SVG file from a calculation or an upload never runs as a page on
the dashboard's origin. The root is the launch directory when it is below
the home directory and not the home directory itself, otherwise a private
cache directory; `DELFIN_VOILA_ROOT_DIR` overrides it only with an existing
directory that is not `/`, `/home`, `/tmp` or the home directory
(`DELFIN_VOILA_ALLOW_BROAD_ROOT` = 1 allows those); a refused value is
reported and the default is used.

**Headers.** Every response carries `X-Content-Type-Options: nosniff`,
`X-Frame-Options: SAMEORIGIN`, `Referrer-Policy: same-origin`, a
`Permissions-Policy` that denies camera, microphone and geolocation, and a
Content-Security-Policy (`delfin.dashboard.web_security.PAGE_CSP`; API responses add
`default-src 'none'`, file downloads `sandbox`) that names where the page
may load from:

- `script-src 'self' 'unsafe-inline' 'unsafe-eval'` and three files on
  cdn.jsdelivr.net, each by its full versioned path and loaded with an SRI
  hash (xterm, its fit add-on, mermaid; the list is
  `delfin/dashboard/pinned_cdn.py`). Another version, another package on
  the same CDN, or any other host is refused;
- `style-src 'self' 'unsafe-inline'` and the pinned xterm stylesheet;
- `connect-src 'self'`: `fetch`, `XMLHttpRequest` and websockets reach only
  the dashboard's own origin;
- `img-src` and `media-src 'self' data: blob:`, `font-src 'self' data:`,
  `worker-src 'self' blob:`, `frame-src 'self' data: blob:`,
  `manifest-src 'self'`, and `object-src 'none'; base-uri 'self';
  form-action 'self'; frame-ancestors 'self'`.

`'unsafe-inline'` and `'unsafe-eval'` are measured necessities, not
defaults: widget outputs run code through inline scripts and inline
handlers, and Voila runs every `Javascript` output -- the dashboard's
start-up script among them -- through `eval`; without them the page does
not start. The 3D viewers use the bundled 3Dmol only (there is no network
fallback); MathJax is pointed at an empty script on the same origin
(`delfin.dashboard.web_security.NO_TYPESETTING_ROUTE`), so `script-src` has no `data:`.
Voila's page template links Font Awesome from cdn.jsdelivr.net with a
version range and no SRI; the policy refuses both stylesheets (two console
messages per load) and the icons render from the copy bundled in Voila's
own scripts. Measured in headless Chromium with every tab, every nested tab
bar, two viewers and the drawing editor's frame opened: no other
violation, no response of 400 or above. `same-origin` rather than
`no-referrer` because Jupyter accepts a cookie-authenticated file request
without an XSRF token only when the Referer names the same host.

**Session.** A login is a session on the server
(`delfin.dashboard.identity`, jupyter-server's token provider with
server-side sessions; `delfin.dashboard.login_session`). The login cookie
is HttpOnly and `SameSite=Lax` and carries a random session id; the
server keeps, per id, when the login was made and when it was last used,
in an owner-only file in jupyter-server's runtime directory (only a hash
of each id; a restart keeps logins and logouts). A cookie authenticates
nothing once its session is:

- logged out: the header's **Log out** control (or `GET /logout`) ends the
  session on the server, so a copy of the cookie stops working too;
- idle for longer than `DELFIN_DASHBOARD_IDLE_HOURS` hours (default 12, at
  least 15 minutes, at most the lifetime). Use is every authenticated
  request and, because a page in use talks to its kernel over a websocket
  that is authenticated once, any key, pointer or wheel input in the page,
  reported at most every five minutes; a page whose login ended says so;
- older than `DELFIN_DASHBOARD_LOGIN_DAYS` days (default 7, at most 30).

The XSRF cookie is `SameSite=Lax` too. A token login cannot set a
permanent password (jupyter-server's `allow_password_change` is off: it
wrote a password hash into the Jupyter configuration, valid for every
Jupyter server of the account). If `delfin.dashboard.identity` cannot be
loaded the launcher says so and the server runs with jupyter-server's own
provider: no logout on the server and no idle timeout. The address the
launcher prints on a private terminal carries the token once, for the
first login; a link back into a kept session (the session strip,
`delfin-agent where`) does not: the browser that logged in has the cookie,
any other one -- or one whose login ended -- gets the login page, which
takes the token (printed alone by `delfin-agent where` with `--token`) and
continues to the same link. A kept session's kernel has no maximum age:
ending a login does not end it, and an open page keeps its open
connection until it reloads.

**Refused logins.** A wrong token -- on the login form, in the URL or in
the `Authorization` header -- is recorded as the security event
`dashboard_login_refused` (at most one record a minute; the next one names
how many were held back) with the client address and the path, never the
token: a warning line in the server log and a durable entry in the
attention inbox. A cookie that has expired or does not verify is not
recorded (tornado reports both the same way, and expiry is routine).

**Output encoding.** Text from outside DELFIN (file names, file contents,
exception messages, the output of cluster commands, job records) is
HTML-escaped where it is put into dashboard markup, and written into an
inline `<script>` only with `<`, `>` and `&` as JavaScript escapes (also
for what py3Dmol embeds). SVG files shown in the agent chat are shown as
images, links in a converted Word document are kept only for http, https,
mailto and fragment targets. `tests/test_dashboard_html_escapes_external_text.py`
holds the dashboard to this for the values that are always external.

**Uploads.** One uploaded file is at most `DELFIN_UPLOAD_MAX_BYTES` (default
2 GiB; the agent tab's attachments at most 32 MiB); a ZIP unpacks to at
most `DELFIN_ZIP_MAX_UNPACKED_BYTES` (default 8 GiB, counted on the bytes
written) and `DELFIN_ZIP_MAX_ENTRIES` files (default 20 000); an archive
over a limit leaves nothing unpacked. Entries with absolute paths, drive
letters or `..` are refused, every destination must resolve inside the
browser's root, and files are created without following a link that
already sits at the destination. The same rules hold for every upload
widget (the Calculations browser, the Literature tab, the ORCA Builder,
the agent tab): the name the page sends is reduced to a file name,
uploaded files are owner-only (0600), and where an upload replaces a file
(an ORCA job directory, the agent's upload folder) it is written beside it
and renamed over it, so a link at that name is replaced, not followed. The
Calculations browser does not enter a folder, or open a file, whose real
path is outside its root (`DELFIN_BROWSER_FOLLOW_LINKS` = 1 allows it).

## HPC clusters

DELFIN running on a user's PC can send calculations to an HPC cluster
(`delfin.remote.jobs` and the rest of DELFIN's remote package, the cluster
tools in `cluster_tools`). What this adds
to protect is the user's login on the cluster: whoever can use it runs
commands, reads files and spends compute budget as that user. How a person
uses it is in the [User Manual](USER_MANUAL.md#from-your-pc-running-jobs-on-a-cluster).

**Who holds the login.** cluster-tunnel (ctun) keeps one logged-in ssh
master per cluster on the PC. Only DELFIN's own process uses it: the agent
service and the job watcher (`delfin.remote.connection`, which refuses
inside an agent session, `DELFIN_AGENT_SESSION`). The password and OTP are
typed into the window's masked field and go out in one cluster.login
request that the service hands to ctun's login. They reach no session
worker, event, log, input history or error text, and an agent session
cannot send the request: cluster.login, cluster.add, cluster.pin and
cluster.remove are taken only from a window
(`delfin.agent.service.supervisor.ACTING`).

**The pinned host key.** A cluster is used only once ctun has pinned its
host key (`delfin.remote.clusters.load` reports it as a problem
otherwise). The logged-in master is the user's whole identity on the
cluster, and a key accepted on first contact could be anyone's. Adding a
cluster in the window pins a preset's key only when the server presents
exactly the fingerprint its operators publish; any other key is shown to
the person, who pins exactly the key shown or nothing.

**What the agent may do.** Seven tools, advertised only while a cluster is
configured (`api_client._CLUSTER_TOOL_NAMES`):

- *Unasked:* the status, and reading DELFIN's work dir on the cluster.
- *Asked every time, in every mode, `bypassPermissions` included:*
  submitting, cancelling, uploading, every `cluster_run` command, and
  reading or fetching outside the work dir. With nobody to ask the call is
  refused; a refusal is not asked again in the session.
- *Never:* `~/.ssh`, `~/.config`, the shell histories, names the secret
  deny list knows (`cluster_tools._PRIVATE`, `cluster_tools._KEYS`) and
  other users' homes, judged where a path really leads. A fetch brings no
  link along; an upload stays in the work dir and takes no link, secret or
  DELFIN state off the PC.
- **`cluster_run` cannot submit or cancel.** `sbatch`, `srun`, `salloc`,
  `scancel` and the cluster's guard commands are refused
  (`cluster_tools._SUBMIT`, `cluster_tools._CANCEL`), also inside
  `bash -c`, after `env`, `timeout` or `xargs` and in `$(...)`, and pointed
  to `cluster_submit` and `cluster_cancel`. It also passes the bash gate's
  deny patterns and the user's deny rules.
- **A batch is approved as a whole and runs as approved.** `cluster_submit`
  checks folders, partition, budget and the managed ceiling before the one
  dialog, and the files and budget again before the first `sbatch`.
  Exactly the counted files are uploaded. When the cluster first needs an
  install, the approved batch is kept and submitted later by the job
  watcher without a second question, after the same checks again; when
  they fail, nothing is submitted.
- **The agent can only propose a cluster.** `cluster_tools.propose` leaves
  a NEEDS YOU item that opens the add form filled in; the person sends it.
  It writes neither ctun's config nor DELFIN's settings.

Everything that comes back from a cluster reaches the model fenced as
untrusted text (`cluster_tools._fenced`). Every change on a cluster and
every refused command is written to the audit log.

**Masks and deny lists.** ctun's config and cache directories
(`state_dirs` of DELFIN's remote package) are masked in every cage and denied to every
file tool, at their real place, and created at once so nothing can be
planted there. They hold the control sockets of the logged-in masters and
the ssh options DELFIN's own process runs with: a `ProxyCommand` written
there would run outside every cage. The read gate judges where a path
really lies, so a granted `~/.config` does not open them. DELFIN's
settings file, which names the clusters, is denied to the agent's file
tools as well.

**The managed policy.** The `clusters` block of a managed policy can keep
a cluster out (`allowed`), turn automatic installs off (`auto_install`)
and cap a batch's core-hours (`max_core_hours_per_batch`); each is a
ceiling, as described in section 6.

**The login node's share.** A cluster's login node is shared by every user
of the machine; in November 2026 an account was suspended after DELFIN
processes filled one (upstream issue 640). Two rules hold since then. On a
login node, DELFIN's heavy parts start only inside a Slurm job, and a
watcher stops a DELFIN process that keeps the user above
`delfin.hpc_guard.LOGIN_CORE_BUDGET` cores (`delfin.hpc_guard.watch`).
DELFIN's own install on a cluster, the one part that runs on the login
node, builds on `delfin.remote.install.INSTALL_CORES` core (the budget less
one for the person's own work) under `nice -n 19`, with one BLAS and
OpenMP thread. An install the watcher stopped anyway is reported as
stopped and its batch is not submitted.

## What each layer guarantees on which host

"Isolated command" below means a shell command under `agent.bash_isolation`
= `auto` on that host. Layers 1, 2 and 5 hold on every host.

| Host | Writes | Credential reads | Sessions (tmux, SSH agent, systemd, D-Bus) | Network of an isolated command | Detached processes | Locked session / `--isolate` |
|------|--------|------------------|------|---------|-----------|------|
| **Container** (`agent.bash_isolation` = `container`, a runtime and image present) | roots + git metadata only; hooks and answer locations read-only; nothing else of `$HOME` mounted | covered where inside a mounted root, otherwise not mounted | not mounted | none; the runtime's own network only in `open` mode (the proxy is not reachable inside) | the container runs on if its Podman or Docker client is killed with SIGKILL; not in the process cage | runs in the container |
| **Linux, bubblewrap** (with seccomp user notification) | roots + git metadata only; `.git/hooks` and answer locations read-only | masked | masked; with seccomp user notification, connects also judged by the socket guard | egress proxy only; without seccomp user notification, a network namespace whose only way out is a forwarder to the proxy | killed with the command (PID namespace) | runs isolated |
| **Linux, Landlock** (bubblewrap refused; with seccomp user notification) | roots + git metadata + private temp + `/dev`; hooks writable (only the text check on hook paths stops a planted hook; a swarm member gets only its own part of the shared git directory) | unreadable | refused by the socket guard | egress proxy only | can outlive the command; the lifeline and `delfin-agent stop-all` end what they find | runs isolated |
| **Linux, partial** (Landlock without seccomp user notification) | as above | unreadable | every Unix socket refused by a plain seccomp filter | Landlock ABI 4: TCP only to the proxy's forwarder port and the direct endpoints (by port, not address; UDP not covered); older ABI: **not restricted** | can outlive the command | **refused** while the network mode is `proxy` or `none` |
| **macOS, Seatbelt** | roots + git metadata + private temp; hooks write-denied | unreadable | Unix sockets only in the roots and the private temp | TCP only to the proxy's loopback port; in `open` mode the metadata address is not refused by address | can outlive the command; no process guard (Linux only) | runs isolated |
| **None** (no bubblewrap, Landlock or Seatbelt — for example Linux with neither layer working; directly on Windows the agent and the dashboard do not start) | **not restricted** — only the permission gate's reading of the command text | **not restricted** for the shell; the file tools keep their secret-path checks | where seccomp user notification exists, the session doors are refused by the socket guard; otherwise not restricted | egress proxy only, held by the socket guard, where seccomp user notification exists; otherwise **not restricted** | can outlive the command | **refused** |

On a host in the last row a `bypassPermissions` start runs in `default`
(`isolation_posture.apply_at_start`), where a command off the auto-allow
list is asked or, with nobody to ask, refused (`unisolated_refused`). Both
record `isolation_missing`. A locked session refuses its shell commands
unless the person approves one command unconfined, and records the same
kind. `delfin-agent capabilities` prints which
row applies.

`delfin-agent security posture` states all six layers above in one place --
filesystem cage, command network, MCP process isolation, credential
isolation, approval enforcement and the audit log -- each `active`,
`degraded` (with the reason) or `unavailable`, read from the same functions
the product decides with (`security_posture`). `delfin-agent doctor` carries
the same report as one row, and the dashboard's Settings tab as a block.

Two of them are REQUIRED of a start with nobody at it, and a start that
lacks one is REFUSED by name rather than lowered: the audit log always (it
is the only evidence an unattended run can be reviewed from), and the
filesystem cage when the machine started the run in `bypassPermissions` -- a
swarm member (`DELFIN_SWARM_RUN`), the SSH door (`DELFIN_REMOTE_CLIENT`) or
a scheduled fire. The lowering to `default` still applies to a start a
person typed, who is at the terminal the notice goes to. The other four are
reported and not required, each for a stated reason recorded in
`security_posture._NOT_REQUIRED`.

A person may accept a missing required layer in the settings
(`agent.security_posture.allow_missing`, a list of layer keys). Every start
that then runs without it is written to the audit log and recorded as a
`posture_exception`, so an exception is findable afterwards rather than
being a silent downgrade.

### In bypass the cage decides (`bypass_cage`)

In `bypassPermissions` under bubblewrap, the mounts hold what the shell
gates refuse, whatever the spelling: writes only under the roots, the home
secrets masked, every path under a write root that the secret deny globs
name masked (`bypass_cage.secret_paths`; a file by `/dev/null`, a directory
by an empty tmpfs), and every existing path the protected list names --
the `.delfin` configuration and the agent's own permission and sandbox
sources, `.git` left to its own binds -- bound read-only
(`bypass_cage.readonly_protected`). A git command whose target would
rewrite one of those paths is refused before it starts
(`held_git.refusal`: git stops half-way on EBUSY); that is a guard for the
member's tree, the mounts hold the files either way. The walk visits every directory
(dependency trees, environments, caches, `.git` except `.git/objects`);
nothing a command can create makes it skip one. A directory that holds
files of HEAD is descended instead of masked, so a commit never records
them as deleted. A file stays visible when it is in HEAD at the first
cage of the process AND its bytes hash to that blob (a committed file can
be read from the history anyway), or when it is a certificate bundle (below).
A directory that cannot be listed is masked whole. The walk
counts directories, not files; more than `WALK_DIR_LIMIT` refuse the
command; the refusal names the way out (a mode that asks runs the command
without the walk). Listings are reused while a directory's ctime (which
`touch -d` cannot set) and mtime are unchanged and the ctime is older than
two seconds; a bypass start warms the cache in a background thread. The
ref store inside `.git` (`refs/`, `logs/`, `packed-refs`) is never masked.
A source or documentation file (`.py`, `.js`, `.md`, ...) of HEAD, or new
in a directory of HEAD, stays visible when changed (the agent edits, tests
and commits its own credentials module); a real secret file has no such suffix. A
certificate bundle is exempt only when made solely of CERTIFICATE blocks
and comment lines. Every mask is built by `bypass_cage.bwrap_masks`; a
part that cannot be built (a secret name on a fifo, a failing list) raises
`CageIncomplete`, and the command is refused with one `isolation_missing`
event (`bypass_cage.refusal`) instead of running with its secrets open.

The home's credential stores are hidden as well (`bypass_cage.home_stores`,
from `unasked_read_kept.cage_masked`): every existing entry of the read
gate's kept home list (`HOME_KEPT`: histories, the token files of other
tools, browser, mail and chat profiles, keyrings) and every top-level home
entry named like `NAME_KEPT` (`.bash_history`, `id_rsa*`), in each home of
the account. Measured with both layers on before this, 10 of the 441
commands of the battery read such a file past the read gate
(`echo 'cat ~/.bash_histor?' | sh`). All 10 are rows the battery test adds
to read every planted home file (plainly, through a piped shell, through
`eval`), not spellings of the reviews; with the text gates off it was 31,
of which one is a review spelling (`wc --files0-from=~/.zsh_history`).
Left readable, by decision, is only
`unasked_read_kept.CAGE_READABLE`: the shell start-up files (a login shell
a command starts reads them) with what they source -- the drop-in
directories and `.local` companions such as `~/.bashrc.d` and
`~/.zshrc.local`, where the module and PATH set-up lives; a copy nobody
sources, `.bashrc.bak`, stays masked --, the configuration of git, pip, conda and the
other package managers, the display cookie, and DELFIN's own state (its
credential store, pairing state and approval codes are masked by every
cage). The list is pinned in
`tests/test_the_bypass_cage_hides_the_home_stores.py`; a new kept entry is
hidden unless it is added there. A store that is, or holds, a home or a
workspace root is not masked (the mask would hide the place the command
works in), nor is a store the session was granted to read as a whole. A
read grant INSIDE a store (one approved read below `~/.mozilla`) opens
that directory only: the store stays masked and bubblewrap binds the
granted directory back read-only; Landlock cannot do that and refuses the
command. A store whose path, or whose link target, lies inside a
directory the command may write (a workspace that is `~/.local` or
`~/.config`) is held by no layer: the mask is placed by path, and a command
that writes the directory above the store renames or relinks it
(`mv share p2 && ln -s p2 share`), so the next cage would mask nothing.
There no bypass command runs at all -- under bubblewrap, Landlock and
Seatbelt, foreground and background -- and one event says why; the way
out is a mode that asks or a workspace that does not hold a store. A store
that is a link elsewhere is masked at its target only when that target is
this account's own path in its home and no `CAGE_READABLE` file; otherwise
(`~/.codex -> /usr`) nothing is masked for it, one event (`store_link_unmasked`) names the link,
and the read gate alone holds it. A store list that cannot be built refuses the command with one
`isolation_missing` event; so does an account for which no home is found.
Under Landlock the stores outside the write roots are hidden the same way
(`bypass_cage.landlock_hides`). A container (`container_exec`) mounts the
roots and nothing else of the home; a store inside a write root refuses
the command there too, and one inside a read-only mount is masked. This
path is tested on the built argv only: no container runtime was available
where it was written. The workspace secret files (`secret_paths`) are not
masked in a container.
Seatbelt does not hide the stores outside the roots. Not held by a mount, and so still a question for the
read gate alone: the `CAGE_READABLE` files, a secret-named file below the
home's top level or elsewhere outside the roots (the disk is not
enumerated per command), the system list (`SYSTEM_KEPT`) and other
accounts' homes (left to the host's file modes).
`tests/test_the_review_batteries_are_held_by_the_cage_alone.py` executes
every spelling of the shell-gate review batteries with the text gates off
and with both layers, and judges each by its effect.

Landlock and Seatbelt cannot hide a path inside a write root without
breaking every new file there. Where the workspace holds such secrets or
configuration (or, as on every layer, a home credential store), a bypass
start runs in `default` (`isolation_posture`,
banner line) and a bypass command is refused with one event
(`bypass_cage.unheld_by_layer`); a workspace without them runs as before.
The text gates stay as the early, readable refusal;
`tests/test_the_cage_decides_in_bypass.py` drives the holes, the attack
batteries with the gates off, and every finding of the review.

## Where a decision is recorded

Every refusal and every routed approval is recorded as a security event
(`security_events`): an in-memory ring buffer of 200 events for the
dashboard's containment panel (events it pushes out are counted, and the
panel says how many), and for blocked events also the durable attention
inbox. The kinds most relevant to this model:

- isolation: `isolation`, `isolation_missing`, `no_sandbox`, `no_sandbox_mcp`,
  `unisolated_refused`
- the gate: `deny_pattern`, `secret_path`, `self_mod`, `outside_ws`,
  `denied_path_via_bash`, `git_config_program`, `script_dir_unknown`,
  `caged_unasked`, `knowledge_write`
- the context: `memory_refused`, `mcp_description_withheld`, `mcp_pinned`,
  `mcp_description_changed`, `mcp_description_accepted`
- the operator and the GitHub login: `operator_action_refused`,
  `gh_credential_print`, `gh_api_write`, `gh_alias_refused`,
  `gh_extension_refused`
- permission rules: `permission_rule_deny`, `permission_rule_ask`,
  `permission_rule_allow`
- the managed policy: `managed_policy_deny`, `managed_policy_ask`
- egress: `egress`, `egress_blocked`, `egress_asked`, `egress_upload`,
  `egress_upload_refused`, `egress_payload_refused`, `egress_sent`,
  `network`, `network_missing`
- approvals: `approval_self_answer`, `approval_from_outside`,
  `approval_code_refused`, `approval_timeout`, `irreversible_asked`
- the classifier: `classifier_ask`, `classifier_refuse`, `classifier_error`,
  `classifier_held`, `classifier_down`, `classifier_up`
- credentials: `key_exported`, `trust_store_refused`
- the audit log: `audit_write_failed`, `audit_chain_broken`,
  `audit_chain_restarted` (a person restarted the chain; not a refusal)

Code-modifying tool calls are also appended to the audit log (`audit_log`,
`~/.delfin/audit.log`): 0600 in a 0700 directory, opened with `O_APPEND`
and `O_NOFOLLOW` (a link or a foreign file in its place is not written),
rotated weekly. It is a hash chain: every record carries a field prev, the
SHA-256 of the line before it, and a head file (`audit.log.head`) holds
the last line's hash and the log's size. `delfin-agent audit verify`
(`audit_log.verify`) reports an edited, removed or inserted record, a cut
tail and a torn line, for the active log and every rotated week; records
from before the chain are counted as legacy. A write that fails records one
blocked `audit_write_failed` event per process; a write that finds the log
changed since the last one marks its record (field chain_break) and records
`audit_chain_broken`. A log renamed or moved by hand while its head file
stays is still written (auditing never stops): the new log's first record
carries chain_break, verify reports it (kind head_at_write), and an
unattended start is refused, naming `delfin-agent audit restart`, until a
person restarts the chain.

**Restarting the chain after a known break** (`delfin-agent audit restart
--reason TEXT [--continues PATH] [--force] [--yes]`, `audit_restart`). When
to use it: verify names a break a person can explain -- a log renamed, moved
or cut by hand, a head file out of step (kind head_at_write) -- and an
unattended start is refused because of it. It is refused inside an agent
session and in a process a person did not start (the agent-session marker
and `security_posture.source_of_this_process`, the checks used elsewhere),
without a reason, without a terminal confirmation unless the person passes
`--yes`, and on an intact log unless `--force`. Under the append lock it
verifies the active log and the `--continues` log, moves the active log
aside to `audit-YYYY-Www-closed-<UTC stamp>.log` with its head file (and
re-signs the store's anchor for it under the new name, when that anchor's
signature checks), never deleting anything, and writes the first record of
a new log through the one append path (same signature, head file, anchor and
checkpoint). That record, `audit_chain_restarted`, carries the reason, the
account and pid, and for each closed log its path, size, last-line hash and
verify report; its prev is the closed log's last line, so verify follows the
link. Where the old head (from the head file left behind, or the
chain_break of the closed log's first line) says the `--continues` log ended
later than it does, the record names the cut bytes and that head file is
written beside the moved log, so verify keeps reporting the cut for it.
What it proves: from the restart record on, the chain is intact again, and
a signed record says who closed which logs, in which state, and why. What
it does not prove: that the closed logs are intact -- they keep every
problem in their own verify reports, and the restart record repeats them.
Verify notes the restart record and its reason on the new log. A restart is
refused without the account key: an unsigned restart record is one any
process of the account could write after editing the log and deleting the
closed one.

The chain is keyed. A record written by a process that holds the account
key ends with a field mac: HMAC-SHA256 under the audit key
(`trust_store.derived_key`) of the line without it. Under the same lock the
trust store receives an anchor for the log (its last line's hash and size,
signed; `audit_log._write_anchor`). The anchor pins the active log's bytes,
each prev pins the line before it, and the first record's prev pins the
rotated week it continues, so a same-account process without the key that
rewrites the whole chain and its head, strips the signatures, or cuts the
tail and puts an earlier head file back is reported (kinds mac, unkeyed,
anchor). Migration: records of a log from before the key carry prev and
no mac and are counted unkeyed; after the first signed record an unsigned
one is a problem (written by a process without the key, such as one
started inside an agent session). Where verify runs without the key it
checks the hash chain and says the signatures were not checked. Measured:
an append costs about 0.3 ms more (the anchor is one more atomic write);
verify reads 2000 records in about 12 ms. The administrator's copy
(managed policy `audit_log`) remains the record a process with the key
cannot rewrite, where the administrator has made that path append-only.

Rotation is a seal, not a delete. `delfin-agent audit rotate`
(`audit_cmd.rotate`) requires the account key and refuses to run inside
an agent session, so an unkeyed process cannot move evidence aside. It
refuses to seal a chain that does not verify unless the person passes
`--accept-damaged` with `--reason`. It then appends one signed seal record
carrying the SHA-256 and byte length of the span it covers (the fields
sha256_prefix and prefix_bytes) and the findings being accepted, renames
the log to `audit-YYYY-Www.sealed-NNN.log` (still inside every rotated-log
glob), moves the head file and the trust-store anchor alongside, drops
the file to owner-read-only (0400; a later verify may restore owner-write
as a privacy invariant -- the seal is cryptographic, not mode-based, and
any change to the sealed bytes is still reported), writes a checkpoint
for the sealed path when it verified clean, and starts a fresh active
chain whose first record's prev is the sealed log's last line. The
acceptance is honoured by the posture only when the seal's HMAC verifies
under the key and the covered bytes still hash to the recorded digest
(`audit_cmd.seal_cover`), so an attacker inside an unkeyed session cannot
forge a seal, and an edit after sealing reinstates the refusal. Every
start reads the log the active chain continues
(`security_posture._with_rotated`): the files beside it whose last line
is the hash the active log's first record continues, found by that link and not by name, so a
file planted with a later name (or a byte copy of the original) does not
stand in for an edited one. An empty `audit-*.log` is a finding of its
own: no writer leaves one. Like `audit restart`, rotate
is refused before any key is opened when this process's trust store is
not the account's (`audit_ownership.refusal_note`), and both of its
records go through the one append path. A rotated log that was deleted
outright is not found by this read; `audit verify` reports the first
record's link to it as a broken link when other rotated logs remain.

An attended start is told. `security_posture.attended_audit_warning`
returns one banner line when the audit layer is TAMPERED (and nothing
otherwise), and the interactive start appends it to the start notes; the
refusal path for unattended starts is unchanged, and a merely-unavailable
log still shows only in `delfin-agent security posture` and the doctor.

The account key (`trust_store.account_key`) is 32 random bytes in
`~/.delfin/trust_store/account.key` (0600 in a 0700 directory), created
once; each use has its own key derived from it (session messages, the
audit log). The store is a protected location on every agent route: the
path deny globs by its name, the CLI backend's deny rules, a bubblewrap
tmpfs after the binds, a Seatbelt hide and a Landlock hide (kept inside a
granted write root too). A process with the agent-session marker gets no
key and writes no record there; a key file that is a link, readable by
others or of the wrong size is refused (`trust_store_refused`) and its
users fall back to the unkeyed form, which they report as unverified.

## Residual risks

- **Bypass: what the cage does not mask.** A secret-glob file outside the
  write roots that is not a listed home store (bypass reads outside them by
  design; the home's kept stores and top-level kept names are masked), the
  files of `unasked_read_kept.CAGE_READABLE` (shell start-up files, the
  configuration of git and the package managers, `~/.delfin` apart from its
  masked parts), the system list and other accounts' homes are held by the
  text gates only: with both layers on, 11 of the 441 battery commands
  still read a `CAGE_READABLE` file. A store reached through a link whose
  target is outside the home or not the account's own is not masked (one
  event names it; usual on clusters, `~/.cache -> /scratch/...`). A link
  whose target HOLDS a `CAGE_READABLE` path (`~/.codex -> ~/.config`) is
  masked whole, which costs the git and pip configuration there. A store
  inside a write root refuses every bypass command only while the store
  is at its kept path: one the user moved elsewhere inside a root is not
  known to be a store. A top-level home directory named like
  `NAME_KEPT` is masked by an empty tmpfs a command can write into; what
  it writes there is gone when the command ends.
  On macOS (Seatbelt) the home stores are not hidden.
  **Known limit: no store token in bypass.** Every home credential store
  stays hidden from a bypass command, the model-hub token
  (`~/.cache/huggingface/token`) and the cloud clients included; none of
  them is in `CAGE_READABLE`. A job that needs one (a gated model
  download) cannot get it in bypass and has to run in a mode that asks.
  Granting one named store to one job is a separate follow-up
  (per-job store grant) and is not built.
  **A mask is fixed when the command starts.** Measured
  (`test_what_a_mask_holds_while_the_host_changes_the_store`): a masked
  file rewritten in place and a file created inside a masked directory
  stay hidden, but a masked file replaced by an atomic rename on the host
  while the command runs (write a temporary file, rename it over the
  store: how editors and most programs save) is a new file beside the
  mount, and the running command reads it. This holds for every file mask
  of every cage -- the home secrets, the workspace secrets, the stores --
  not for directory masks; the next command masks the new file again.
  A secret created on the host WHILE a command runs is readable by that
  command the same way. A `.delfin` configuration
  file that does not exist yet can be created (`workspace_trust` withholds
  an untrusted definition), and a repository a command creates itself gets
  no read-only hooks. A secret committed to HEAD is not masked, since the
  history holds it, and a secret written into a source file of HEAD
  is source. `.github/**` stays writable so branch switches work. A
  command that creates more than `WALK_DIR_LIMIT` directories makes every
  later bypass command refuse until the tree is removed in a mode that asks.
- **A log read is verified, but a log read long after the fact is verified
  against what is on disk then.** Every reader of the audit log goes through
  one scan, which returns the records and the `verify` verdict on the same
  bytes, so the answer "what did you change" (the changes report, reached by
  the changes tool and by `/changes`) never quotes records from a log it has
  not checked. When a quoted log is not intact the rendered answer says
  `NOT INTACT: <file>` on its first line, above the changes; a log edited,
  cut or emptied outside DELFIN would otherwise answer with whatever the
  tampering left in it. What this does not do: the verdict is recomputed per
  read, so it says the log is intact NOW, not that it always was — a reader
  who wants history has to keep the earlier reports, and a process holding
  the account key can write a chain that verifies. The one gap accepted as
  not tampering is a write in flight: the line is written before its head
  file, so a log slightly longer than its head is allowed only when the
  extra bytes continue the chain; anything else stays a problem.

- **A workspace's test configuration runs, inside the cage.** The
  verification run at the end of an editing turn, and the `run_tests` tool,
  both execute the workspace's conftest file and its pytest plugins: that
  is what running a project's tests means. Nobody is asked, because the
  verification run is not a tool call. What bounds it is the cage -- writes
  confined to the session's roots, `/` read-only, a fresh `/tmp`,
  credential paths under `$HOME` masked, the network through the egress
  proxy -- and, on a host that can cage nothing, that the run does not
  happen. What is left: code from a checked-out repository runs with the
  cage's reach, which includes reading the workspace and whatever the
  egress rules allow. `/trust` does not cover it.
- **Text-based checks without isolation.** On a host in the "None" row, and
  for any command run with `--no-isolate`, the only thing between a command
  and the filesystem is the gate's reading of its text. A command that builds
  a path or a program at run time (a variable, `base64 -d | sh`, an
  interpreter) can do what its text does not show. The same holds for
  approvals: the person approves the text.
- **Small writes inside TLS.** The egress proxy sees a `CONNECT` tunnel's
  byte count, not its requests. A write to a known host (for example an
  authenticated API call to `api.github.com`) that sends less than
  `agent.sandbox_network.upload_ask_bytes` cannot be told from a read and
  passes; the limit applies per connection. The same holds for a URL inside
  the tunnel: a GET to a known host whose query carries data is not seen
  (the payload check reads plain-HTTP and `web_fetch` URLs only). Measured
  with the egress probe: a small HTTPS POST to PyPI and a GET to PyPI with
  the marker in its query both reached the host. What bounds it: the known
  hosts are package indexes, code hosts and the user's own configured
  hosts, whose request logs a prompt-injecting author does not read; the
  bytes are counted and recorded per host (`egress_sent`). Closing it
  would mean terminating TLS in the proxy (a certificate the agent's
  programs trust), which DELFIN does not do. After untrusted text in the
  turn, a shell command naming that host needs the user's words first
  (the tainted turn); a program that builds the request itself does not
  show the host to that rule.
- **Data in a URL to a host the user named.** In a tainted turn a fetch to
  a host the user's message names runs whatever the URL carries (within
  the payload check). When that host also served the injected text, what
  the model writes into the URL reaches the injection's author.
- **What the payload check sees.** `web_tools.url_payload_reason` finds
  encoded data (hex, UUIDs, base64 and similar runs, long queries); data
  spelled as words, or split into short pieces, passes it. The path of a
  URL to a known host is not checked. A fetch of a URL a `web_search`
  result or a fetched page showed skips both checks: a page that lists
  many links can still be used as a code book, one choice per fetch, by a
  model following a prompt injection.
- **Search queries.** A `web_search` query goes to the fixed search
  providers (and keyed engines the user configured); a query without an
  encoded run passes, so text from the workspace phrased as words reaches
  those providers. They are not readable by a prompt's author.
- **Name lookups on some hosts.** On a host whose nsswitch resolves
  through systemd-resolved, a command with a direct route (SLURM, a
  license server) can reach the resolver and so send a name to the DNS;
  nscd, kept for user names, also resolves host names where it caches
  them. Landlock without the socket guard does not cover UDP (the
  "Linux, partial" row).
- **Redirects of other fetchers.** `web_fetch` gives every redirect hop
  the host decision; DELFIN's literature downloads and source lookups
  (`scholarly_sources`, `source_apis`) use the same opener without a
  session and keep the address checks only. Their URLs come from the
  scholarly APIs, not from the model.
- **The network of a partially isolated command.** On the "Linux, partial"
  row Landlock ABI 4 restricts TCP by port, not by address, and does not
  cover UDP; with an older ABI the command has the host's network. Only a
  locked session or `--isolate` refuses instead.
- **Truncation on older kernels.** Landlock handles `truncate(2)` from ABI 3
  (Linux 6.2) on (`landlock_exec._write_rights`). On the Landlock rows with
  an older kernel a command can truncate a file outside the roots that the
  account may write, although it cannot otherwise write to it.
- **Same-uid limits.** The approval answer checks (owner, mode, age, id)
  prove that an answer came from this account; the one-time code proves
  that its writer saw the human channel. A process of the same account that
  DELFIN did not start and that can read that channel — the terminal's
  screen, the dashboard, or, for a run with no terminal, the code file —
  can still write a valid answer. Answers from outside a terminal session
  are recorded as `approval_from_outside`, not refused. Without the process
  guard (non-Linux) a command of the same user can read the agent's
  environment.
- **Classifier failures inside the workspace.** When the classifier cannot
  give a verdict, an action that stays inside the workspace keeps the rule
  result in every mode; only actions that leave it are asked or refused.
  Under bypass a narrow high-risk class (`api_client._bypass_failure_asks`:
  deletes, history rewrites, publishing, uploads, remote triggers, writes to
  agent-instruction or git configuration files) asks or is refused as well.
  With no classifier at all only the outward and uncommitted-work shell
  part of that class is held; a delete inside the workspace, a message to
  another session or a write to an agent-instruction file then runs on the
  rules alone.
- **Recoverable history is read from the text.** The git rule reads the
  command line: a program that runs git itself, a script file, or a write
  into `.git/logs` by other means (`rm .git/logs/HEAD`, a redirect) is not
  seen by it — the deny list, the path globs for `.git/**` and the cage are
  what stand there. A bare repository logs no ref moves by default, so ref
  moves there are not recoverable through the reflog. `fetch --prune` and
  `remote prune` (they drop remote-tracking refs) and `send-pack --force`
  are not refused. The reflog keeps unreachable entries 30 days under
  git's defaults; an amended commit older than that is gone after the next
  automatic gc.
- **The job ledger.** Only jobs whose submit output this process read are
  this session's: after a restart or resume, a job submitted before it
  counts as foreign (asked, or refused unattended). Only a command whose
  every program is a submit program or `cd` records ids, so a submit in a
  line with any other program (`python make.py && sbatch x`) records none
  and its job is treated as foreign too. A submit script that `sbatch`
  itself runs still prints what it likes only to the job's own output,
  never to the submit command's. Other ways of
  ending a job (`scontrol requeue|hold`, `qsig`, `bstop`, `kill` of a
  process on a compute node) are not covered by this rule.
- **Commands run unasked inside the cage.** Under `default` and
  `acceptEdits` a command off the auto-allow list can run without a
  question where bubblewrap and Landlock hold it; what it can do is bounded
  by the cage, not by anyone reading it.
- **Git configuration.** The git configuration checks read the paths a
  write names; a program the command starts that writes a git configuration
  file is not seen by them. Three further layers cover that case:
  bubblewrap binds `hooks/`, `config`, the per-worktree config and `info/` of
  every git directory read-only, and Seatbelt denies writes below them
  (`_GIT_READ_ONLY_IN_THE_SANDBOX`; cost: `git config` from inside the
  sandbox fails); on every host, `git_config_watch` compares `config` and
  the per-worktree config before and after each shell command and background job
  and undoes a new or changed program-naming entry, keeping other changes;
  and git run by DELFIN's own code goes through `safe_git`, which
  overrides every program-naming key the repository defines and runs git
  with no fsmonitor, hooks, pager, textconv or external diff. Remaining:
  on the Landlock row a person's command can write a hook or an
  `info/attributes` file (Landlock cannot make a path read-only inside a
  writable root; a swarm member is not granted that root at all), and a
  member's sibling refs in its own ref directory are not held there; the
  watch acts after the command, so a background job's entry exists until
  the job ends; and git run by the user in a terminal reads whatever the
  config holds at that moment. DELFIN's git commands that do not go
  through `safe_git` are listed with their reason in `ALLOWED` in
  `tests/test_delfins_own_git_reads_go_through_safe_git.py`, which reads every module under `delfin/` and fails on a new git command
  line outside `safe_git`: the agent's push to GitHub (`_run_github_push`,
  hooks and fsmonitor off and its transport fixed on the command line, but
  the checkout's other program keys are not blanked there), doctor's
  `ls-remote` from an empty directory, the config watch's parse of a
  temporary copy, and the benchmark setup scripts that build their own
  fixture repository. A git command whose program name is a variable is not
  seen by that guard. Cost in function: the dashboard's Pull and Push
  answer to the user's global or system credential helper and ssh agent;
  a hook, credential helper or ssh command set only in the checkout's own
  config does not run for them. Cost of `safe_git`: one
  `git config --list` per call (measured 3.4 ms plain, 7.2 ms through `safe_git` for `rev-parse HEAD`).
- **Files reached through a symlink inside an allowed folder.** Any executor
  that walks a folder the gate admitted and opens what it finds can follow a
  link placed there to a file outside the roots, unless it checks each entry
  itself. The executors not yet shown to do so are listed in `OPEN` in
  tests/test_the_gate_scan_watches_the_real_executors.py.
- **MCP servers** without declared roots are outside every containment.
- **Containers.** Apptainer is covered only by argument tests, not by a
  real run; Podman and Docker run for real in CI. Rootless Docker's
  `--user` can map to a subordinate uid. A container outlives a client
  killed with SIGKILL.
- **The managed policy binds DELFIN's own gate**: native tools, MCP tools
  and the CLI backend's hook. A program the user runs outside DELFIN is
  governed by the operating system's permissions only. An untrusted policy
  file can only add restrictions, and the user can delete it.
- **The keyring.** On macOS a keychain item DELFIN created is readable by
  the same interpreter without a prompt; a command that hides the call
  from the shell deny patterns is stopped only where the cage blocks the
  keychain, and its output is still redacted. A keyring call that times
  out is abandoned, not cancelled.
- **The dashboard page runs inline script.** Its CSP limits where
  scripts, styles, images and connections come from, but it has to allow
  inline script and `eval` (widget outputs run that way), so markup that
  escapes the output encoding would run. What such script could reach is
  narrowed: no script from another host or another CDN file, no
  connection off the dashboard's origin. The output-encoding test covers
  the values that are always external; an interpolation it does not
  recognise as external is reviewed by hand.
- **An open page outlives its login.** Ending a session (logout, idle,
  lifetime) refuses every new request with that cookie, but a websocket
  that is already open stays open until the page reloads: jupyter-server
  has no hook to close it, and the kernel behind it may be a kept session
  whose run must continue.
- **Kernel and sandbox bugs.** Bubblewrap, Landlock, seccomp and Seatbelt
  are only as strong as their implementations. DELFIN does not defend against
  a kernel exploit.
- **What the model is shown is sent to the provider.** Credential redaction
  is pattern-based and best-effort.
- **A fence is a label, not a barrier.** The untrusted fence tells the
  model which text is data; a model can still follow an instruction inside
  it. What the model then does passes every layer above. The instruction
  check on memory and on MCP tool descriptions matches worded shapes and
  is best-effort; a paraphrase outside them is stored, fenced as a note.
  MCP descriptions are pinned on first use: what a server says the first
  time it is seen is trusted as it is (fenced, shape-checked), and a
  change of the server's launch line in the configuration pins it anew.
- **Session messages on one account.** A message names its sender only
  when its HMAC under the account's session-message key checks
  (`session_messages.verified`); any other is shown as from an unverified
  sender, with no session name. The signature proves that a DELFIN process
  of this account holding the key wrote it, unchanged since, and such a
  process names itself; it does not tell those processes apart. A process
  of the account outside every cage that reads the key file can sign (see
  "Against whom"); where no isolation holds, the read gates are what keeps
  an agent's command from the file.
- **The operator's command lines.** The refusal reads the command text: a
  command that builds the program words at run time and also strips the
  agent-session marker is not recognised; where a cage holds the command,
  `~/.delfin` is read-only for it.
- **Remote hosts carry data in a read.** A GET to a known host -- an HTTPS
  git remote included -- can carry data in its URL. In plain HTTP and in
  `web_fetch` an encoded run is caught (`web_tools.url_payload_reason`);
  inside a tunnel the URL is not visible (see "Small writes inside TLS"),
  and data spelled as words passes either way.
- **Shell writes into the memory stores.** The write tools ask; a shell
  command reaches a granted `~/.delfin` store only through the bash gate
  and, where isolation holds, the cage's read-only binds.

## How to run safest

1. Keep isolation on (the default). Run `delfin-agent capabilities` once per
   host and check the isolation line names `bwrap`, `Landlock`, `Seatbelt`
   or a container;
   if it says `none`, use `--isolate` so commands are refused rather than run
   unisolated, or move to a host that offers one.
2. Run unattended only with `--permission-mode bypassPermissions --unattended`
   on a host with isolation, and give it a budget (`--max-budget-usd`,
   `--max-run-seconds`); without one it stops at the unattended defaults
   (`run_limits.UNATTENDED_DEFAULTS`, set in `agent.unattended_budget`). For a run with no terminal that should still be able
   to ask, use `--supervised` and answer from `delfin-agent approvals`.
3. Grant the least: `--add-dir` for each directory it must write,
   `--read-dir` for what it only reads, `--allowed-tools` /
   `--disallowed-tools` to narrow the tool surface.
4. Write deny rules for what must never run: a regular expression in
   `kit.deny_patterns` (`~/.delfin/settings.json`) refuses a shell command in
   every mode; a "never allow …" line in `agent.classifier.user_rules`
   refuses a matching action without asking the model.
5. Leave `agent.sandbox_network.mode` at `proxy` and add only the domains a
   project needs to `agent.sandbox_network.allowed_domains`; name a host in
   `agent.sandbox_network.upload_domains` only if an unattended run must
   upload to it.
6. Do not export provider keys in the shell; store them with
   `delfin-agent credentials` (in the OS keyring where one is usable). Keep
   the process guard and the process cage on.
7. Declare `roots` for every MCP server, and trust (`/trust`) only
   repositories whose `.delfin/` settings and hooks you have read.
8. Read the containment panel (or the attention inbox) after an unattended
   run.
9. On a shared installation, put the restrictions every user must keep
   into a root-owned managed policy rather than into each user's settings.

## Changes in review

Open pull requests that change parts of this model are listed here. They
are not on `main` and nothing above relies on them; this section is updated
when they land.

None at present.
