# Die Wächter — kanonische Kopien

Hier liegen **alle** Wächter des Projekts, versioniert im privaten Repo. Grund: die Stellen,
an denen sie **laufen**, sind allesamt unversioniert.

```
ComPlat/DELFIN/.claude/hooks/*.sh    -> .claude/ steht in .gitignore:52
ComPlat/DELFIN/.git/hooks/*          -> .git/hooks wird nie mitversioniert
```

Am 06.08.2026 gemessen: die sechs Sitzungs-Hooks existierten **ausschließlich** auf der Platte
dieser einen Maschine. Kein Backup, keine Historie, kein Diff. Ein `rm -rf .claude` oder ein
frischer Klon hätte jeden Wächter des Projekts stillschweigend entfernt — und man hätte es
erst gemerkt, wenn etwas durchgerutscht wäre, das sie hätten fangen sollen.

Genau der Fehlermodus, den der `pre-push`-Hook in seinem eigenen Kopf benennt:
*„a guard that can silently vanish is not a guard."*

## Wer wo hängt

| Datei | Art | Installiert nach |
|---|---|---|
| `enforce_loop.sh` | Sitzung, PreToolUse(Bash) | `ComPlat/DELFIN/.claude/hooks/` |
| `check_shell_traps.sh` | Sitzung, PreToolUse(Bash) | dito |
| `check_exists_first.sh` | Sitzung, PreToolUse(Write\|Edit) | dito |
| `check_reachable.sh` | Sitzung, PreToolUse(Write\|Edit) | dito |
| `check_ab_chain.sh` | Sitzung, PreToolUse(Write\|Edit) | dito |
| `check_detector_wired.sh` | Sitzung, PreToolUse(Write\|Edit) | dito |
| `commit-msg` | git | `ComPlat/DELFIN/.git/hooks/` |
| `pre-push` | git | `ComPlat/DELFIN/.git/hooks/` |

`commit-msg` ist ein Zweizeiler, der die Arbeit an `harness/champion_guard.py` delegiert —
eine Änderung dort ändert den Wächter, ohne dass die Hook-Datei sich anfasst. Er bewacht
seit dem 09.08. **beide** Richtungen:

| Richtung | Verlangt | Überstimmen mit |
|---|---|---|
| Flag **entfernt** | `AB:<label>` mit vorhandenem Archiv | `CHAMPION-SUBTRACT-ACK: <Grund>` |
| Flag **hinzugefügt** | `AB:<label>` mit `landing_gate.sample.n_compared ≥ 5000` | `LANDING-UNDER-5000-ACK: <Grund>` |

Die Additionsseite kam dazu, weil sie **fehlte**: der Hook nennt in seinem eigenen Kopf die
Asymmetrie von `f8141ce3` (*„Addition war gemessen, Subtraktion war frei"*) — richtig, aber
Addition war gemessen *worauf auch immer*. Am 08.08. ging `TPR6` auf **n=17** still durch.
Ein Urteil ohne `sample`-Block (Archive von vor dem 09.08.) gilt als **unbekannt**, nicht
als bestanden — dieselbe Regel, die `loop.py:1626` für stille Achsen formuliert.

Die Sitzungs-Hooks werden über `.claude/settings.json` referenziert — **mit absolutem Pfad**,
sie sind also cwd-unabhängig und laufen aus jedem Verzeichnis identisch. Deshalb kann
`agent_workspace/.claude/settings.json` auf dieselben Dateien zeigen: **eine** lebende Kopie,
kein Drift zwischen zwei Sätzen.

## Der zweite Befund vom 06.08.

`agent_workspace` hatte **kein** `.claude`, und `~/.claude/settings.json` hat keinen
`hooks`-Schlüssel. Alles, was die Wächter schützen — `harness/`, `queue/`, `EYE/`, `weddell/` —
liegt in `agent_workspace`. **Eine Sitzung, die dort startet, lief ohne jeden Wächter.**
Behoben: `agent_workspace/.claude/settings.json` spiegelt dieselben sechs Einträge.

## Prüfen und wiederherstellen

```bash
bash harness/hooks/check_installed.sh          # diff kanonisch <-> lebend, beide Repos
bash harness/hooks/check_installed.sh --install # fehlende/abweichende zurueckschreiben
```

⚠️ Nach **jeder** Änderung an einem lebenden Hook: hierher zurückkopieren und committen.
Sonst ist die kanonische Kopie eine Lüge, und das ist schlimmer als gar keine.
