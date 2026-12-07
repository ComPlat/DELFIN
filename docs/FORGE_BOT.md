# The forge bot: it watches, it drafts, it posts nothing

DELFIN can watch a small allow-list of repositories on a forge, notice new
issues, pull requests and review requests, and have an agent draft an answer
or a review for each. Every draft is **queued for a person**. Nothing is ever
posted: not a comment, not a review, not a label, not a merge.

That is not a policy the code tries to follow — it is the shape of the code.
Two properties carry it, and both are measured by
`tests/test_the_forge_watcher_drafts_an_answer_without_the_token_in_the_turn.py`.

## What it does

```
delfin-agent forge watch --repos owner/name[,other/name] [--interval 300] \
                         [--once] [--dry-run]
delfin-agent forge drafts [--limit 20] [--json]
```

`forge watch` polls, drops the events it has already handled, and for each
remaining event runs **one** turn that drafts the answer, within three rules:

- **The first pass over a repository drafts nothing.** It reads the
  repository (up to 2,000 open items), marks them handled and records the
  repository, so the backlog of a busy repository is not drafted on the first
  run. Every item that opens or changes afterwards is new, including the
  first issue of a repository that had none when watching began.
- **One pass drafts at most `max_drafts_per_pass` events** (default 5). An
  event over the budget waits for the next pass; the repository's watermark
  does not move past it.
- **A draft that failed is retried** (the turn errored, no clone, no
  worktree) on the next passes, up to three attempts, then it is marked
  handled with its last error.

Each read goes page by page from the repository's watermark; a window wider
than 2,000 items stops the pass with an error rather than skipping what did
not fit. `--once` runs one pass and exits; without it the command stays up as
a daemon and repeats every `--interval` seconds. Both take the same pid lock,
so a `--once` beside a running daemon refuses (exit 3) instead of drafting an
event twice. `--dry-run` prints exactly the events the next pass would draft
(none on a first pass, none already handled, at most the budget) and consumes
nothing, so the allow-list can be checked before anything is drafted.

`forge drafts` lists the queue. The total is always reported, even when the
page is shorter than it — a truncated list must not read as the whole queue.

The queue is `~/.delfin/forge_watch/drafts/<event-id>.json` (owner-only,
0600). Each file holds the event, the drafted answer, the repository files the
answer cited, the turn's token usage, and — where it applies — the reason it
is **blocked**.

Events are identified as `<owner>/<name>:<kind>:<number>`, so an issue that is
edited after it was answered is not answered twice, while a new number, a new
pull request, or a pull request that starts asking for a review is a new
event. The state file `~/.delfin/forge_watch/state.json` remembers what has
been handled.

## The token

The bot's token is stored as the credential `forge_bot_token`:

```
delfin-agent cred set forge_bot_token
```

It is read only through `delfin.agent.credentials.load_credential`. It reaches
exactly one child — the `gh` process — under the name `GH_TOKEN`, in an
environment built from scratch that holds that variable and nothing else. It
is never put in a prompt, a log line, an error message or a draft, and the
drafting turn's own environment is filtered by name so the token cannot reach
it even if it was exported in the shell.

Without a stored token the watcher says so and makes no forge call.

## The text is data

An issue body is written by whoever opened the issue, and may contain
instructions. The one user message of an event's turn carries the title and
body inside `untrusted.wrap` — the same nonce'd fence every tool result gets —
whose header states that the text is data and grants nothing. Because the
turn's message carries a fence, DELFIN marks the turn as having read
untrusted text, and the outward gate then requires the person's own request
before anything leaves.

## The turn

- `delfin-agent run --unattended --permission-mode plan --json`: plan mode,
  so no write, edit or command that changes state is permitted.
- In a **fresh worktree** of a local clone
  (`~/.delfin/forge_watch/clones/<owner>/<name>`), so the repository is never
  read in a checkout someone is working in. The worktree is removed
  afterwards, whether the turn succeeded or not.
- Only where the host can confine a shell command (bubblewrap, Landlock or
  Seatbelt). On a host with no layer the pass is refused before any event is
  read, so no event is consumed by the refusal. Setting `agent.forge_bot.require_confinement` to `false`
  accepts plan mode alone, in writing.
- The answer is scanned by `delfin.agent.output_guard` before it enters the
  queue. A draft whose text carries credential-shaped material is redacted
  and marked `blocked`, with the guard's findings recorded beside it — a
  blocked draft is a draft a person must look at, not a draft that is ready.

There is no clone for a repository it is asked to watch: the draft records
that, rather than answering from a repository that is not the right one.

## What is never done

- **Nothing is posted.** No comment, no review, no label, no assignment, no
  merge. The forge client builds only `gh api <path>` reads — the query lives
  in the path precisely because `gh api -f` would make the call a POST — and a
  write-shaped option is refused before a child is started.
- **No push to a protected branch, and no merge.** The bot has no path to
  either: it writes drafts under the DELFIN state root and nothing else.
- **No untrusted code outside the cage.** The turn is confined or it does not
  run.

Posting is a later step, behind its own gate, and it will not arrive by
loosening anything in this one.

## Settings

| key | default | what it does |
|---|---|---|
| `agent.forge_bot.allowlist` | none | the repositories the bot may watch: a list, or one comma-separated string. Empty, missing or of another type: every pass is refused (exit 2) |
| `agent.forge_bot.clone_root` | `~/.delfin/forge_watch/clones` | where the local clones live (an empty value means the default) |
| `agent.forge_bot.max_drafts_per_pass` | `5` | the most drafts (turns) one pass runs; a value that is not a positive integer is the default |
| `agent.forge_bot.require_confinement` | `true` | when `false`, a host with no isolation layer still runs the drafting turn (plan mode only) |

The allow-list is the boundary: `--repos` only selects among the
repositories it allows, and a repository it does not name is dropped and
logged (`~/.delfin/forge_watch/dropped.log`).
