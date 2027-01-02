<p align="center">
  <img src="delfin/logo/DELFIN_readme_demo.gif" alt="DELFIN logo animation" width="820">
</p>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-LGPL--3.0--or--later-blue.svg?style=for-the-badge" alt="License"></a>
  <a href="https://github.com/ComPlat/DELFIN/graphs/commit-activity"><img src="https://img.shields.io/badge/Maintained%3F-yes-green.svg?style=for-the-badge" alt="Maintenance"></a>
  <a href="https://github.com/ComPlat/DELFIN/issues"><img src="https://img.shields.io/github/issues/ComPlat/DELFIN.svg?style=for-the-badge" alt="GitHub issues"></a>
  <a href="https://github.com/ComPlat/DELFIN/graphs/contributors"><img src="https://img.shields.io/github/contributors/ComPlat/DELFIN.svg?style=for-the-badge" alt="GitHub contributors"></a>
  <a href="https://doi.org/10.5281/zenodo.17208144"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.17208144-blue.svg?style=for-the-badge" alt="DOI"></a>
  <a href="https://pypi.org/project/delfin-complat/"><img src="https://img.shields.io/pypi/v/delfin-complat.svg?style=for-the-badge" alt="PyPI version"></a>
</p>

**DELFIN** is an open-source, AI-orchestrated computational chemistry platform for automated molecular property prediction and inverse molecular design, with a focus on enabling small, open-weight AI models to produce scientifically meaningful data. Behind a single **SMILES-in / property-out** interface, it connects structure generation, quantum-chemistry workflows, machine-learning potentials, interactive dashboards, automated reports, and AI agents into one practical research platform.

**DELFIN is operated by AI agents.** They configure and submit calculations, monitor them, interpret the outputs, and modify DELFIN's own code where a workflow has to be extended. Work that stands on its own is delegated to subagents running in parallel, each with its own tools and permissions.

Hosted models (Claude, OpenAI, KIT Toolbox) and local open-source models (Ollama, vLLM, LM Studio) are supported alike. With a local model server the model calls stay on your own hardware; what else reaches the network, and how to run without outside access, is listed under [Network access and offline use](#network-access-and-offline-use). <!-- claim:agent.shell-isolation-by-host -->The agents' shell commands run under bubblewrap or Landlock on Linux, or Seatbelt on macOS, where the host supports one of them; on a host where none works they are not confined; the interactive start banner and `/status` say so, and a one-shot run (`delfin-agent -p`) says so when it runs in `acceptEdits` or `bypassPermissions` ([Tools, MCP and safety](#tools-mcp-and-safety)).<!-- /claim --> Their permissions are explicit, and what they may do is described under [AI agents](#-ai-agents). <!-- claim:agent.principles-first -->Every agent prompt opens with the same [operating principles](#operating-principles), which put the protection of people and the environment ahead of any single instruction.<!-- /claim -->

> 🧬 organic chemistry · 🧲 transition-metal complexes · 💡 photoactive materials · 🔋 redox systems · 🔬 spectroscopy · ⚛ excited-state dynamics

Three ways to use it:
- **CLI** — `delfin` runs workflows from a `CONTROL.txt` configuration file
- **Dashboard** — browser UI for job setup, result analysis, and configuration
- **Agent** — an autonomous AI coding agent (model-agnostic: Claude, OpenAI, or local via Ollama) that operates the dashboard, runs and interprets workflows, and implements code itself — extending DELFIN and carrying multi-step projects through to completion (shell commands isolated where the host supports it, subagents, persistent memory)

### Design principles

1. **One interface across the QM stack.** Each stage is routed to an established engine — RDKit / Architector for structure, xTB / CREST / GOAT for conformer pre-screening, and ORCA for the DFT workflow — and the outputs are reconciled into a single workflow. Turbomole and the ML potentials (MACE / ANI and others) are reachable as individual pipeline steps; the periodic codes only through the Python calculator factory.
2. **Reproducible, documented runs.** Every prediction ships with its provenance: input SMILES, method choices, solver logs, spectra, and a generated DOCX report — ready for direct inclusion in supplementary information.
3. **Geometry sanity checks.** Generated structures pass a default-on gate against severe covalent distortion; bad angles lower a conformer's rank rather than rejecting it. A stricter topology gate (`DELFIN_TOPOLOGY_HARD_GATE=2`) additionally rejects detached metal–donor bonds, extra fragments and atomic collisions. The MANTA builder enforces π-system planarity and hapticity constructively; the RDKit conformer path also rejects non-planar π rings after embedding.
4. **From prediction to inverse design.** `delfin chemdarwin run` evolves a population of molecules: mutation operators vary them, an oracle scores each candidate, and the score selects the parents of the next generation. The oracles are QED, penalised logP and an xTB HOMO–LUMO gap, and a run starts from a fixed set of small seed molecules; the DFT pipelines are not yet an oracle, so carrying a candidate into a full DELFIN workflow is a deliberate step by the chemist.

**DELFIN is research infrastructure: it does not replace chemical judgement — it makes rigorous computational chemistry (structure generation, DFT, semi-empirical methods, ML potentials, and spectroscopy) routine enough to inform it.**

### What DELFIN can do

Domain legend: 🧪 organic · 🧲 metal complex · 🔬 both / general · 🧱 solid state

| Capability | Domain | Description |
|------------|--------|-------------|
| **Redox Potentials** | 🔬 both | Automated spin-state prediction and redox potential calculation via OCCUPIER/classic workflows — works for organic radicals AND transition-metal complexes |
| **Thermodynamics Simulations** | 🔬 both | Automated log K prediction and free-energy analysis via Born-Haber thermodynamic cycles with OCCUPIER-aware metal, ligand, and solvent sub-workflows |
| **Excited-State Dynamics** | 🔬 both | Automated orchestration of ISC / RISC / IC rates, fluorescence and phosphorescence lifetimes (incl. per-sublevel), SOC coupling, E₀₀ adiabatic energies, and ΔE(S-T) singlet-triplet gaps — from the states and transitions you list in `CONTROL.txt` |
| **TADF Screening** | 🧪 organic | xTB-based singlet-triplet gap estimation for OLED material discovery |
| **Spectroscopy** | 🔬 both | UV-Vis absorption, IR vibrational spectra, AFP (absorption/fluorescence/phosphorescence) plots |
| **Ensemble NMR** | 🧪 organic | CREST → CENSO → c2anmr → ANMR Boltzmann-weighted ensemble shieldings/couplings |
| **Hyperpolarizability** | 🔬 both | Static and frequency-dependent β tensors for NLO materials (organic and organometallic) |
| **Structure Generation** | 🔬 both | SMILES→3D for organics (RDKit/Open Babel) AND metal complexes (MANTA, DELFIN's own deterministic coordination constructor; Architector; stepwise ORCA/xTB `%DOCKER` assembly) |
| **Conformer Sampling** | 🔬 both | MANTA multi-start sampling with energy ranking, CREST conformer search, XTB-GOAT global optimization |
| **ML Potentials** | 🔬 both | <!-- claim:readme.ml-potentials-table -->8 backends (ANI-2x, AIMNet2, MACE, CHGNet, M3GNet, SchNetPack, NequIP, ALIGNN) for fast energy/force evaluation<!-- /claim --> |
| **Crystal Structure Generation** | 🧱 solid state | Genarris integration for random organic crystal generation with configurable space groups (generation, not lattice-energy ranking) |
| **Fukui Indices** | 🔬 both | Atomic Fukui indices from three ORCA single points (N, N±1) at fixed geometry, with density and Fukui difference cubes |
| **Imaginary-Mode Elimination** | 🔬 both | Iterative saddle escape: displaced single points on both sides of the imaginary mode, re-optimisation and frequency per round. ESD rates are refused on a structure still at a saddle |
| **CO₂ Coordination** | 🧲 metal | Automated CO₂ placement around metal centers, distance/rotation scans |
| **Reporting** | 🔬 both | Auto-generated DOCX combining all visualized output — spectra plots (UV-Vis, IR, AFP), ESD rate tables (ISC / RISC / IC, ΔE(S-T), E₀₀), redox-potential summaries, electronic and zero-point-corrected energies, and full method provenance; JSON export and text summaries also available |
| **AI Agent** | 🔬 both | Conversational coding agent on any tool-capable model (Claude / OpenAI / KIT / local Ollama) — bash isolated where the host supports it, subagents, MCP, persistent memory, dashboard control, literature research, result analysis |
| **Structure Enumeration** | 🔬 both | ChemDarwin morphs a seed molecule with user-supplied reaction SMARTS over N iterations — forbidden/protected substructure filters, ligand-wise mutation for metal complexes, results drawn and mapped in chemical space. Candidates are submitted to a DELFIN workflow by hand; there is no automated fitness loop |

### Use cases

**Catalysis & energy** 🧲
- Multi-step redox tuning of transition-metal complexes (up to 3 sequential oxidation/reduction steps per pipeline)
- Spin-state-resolved energetics with adaptive broken-symmetry configuration evolution
- Topology-aware structure generation across σ-donors, π-haptic modes (η²–η⁶), and mono- to multi-metallic complexes
- Born-Haber stability-constant (log K) cycles for individual complexes, for ligand-variant comparison
- Structural variants enumerated with ChemDarwin, then ranked by computed redox potentials or log K

**Photophysics & emissive materials** 🧪 / 🧱
- End-to-end TADF screening: ΔE(S-T) from xTB pre-screen → ISC / RISC rates from DFT
- Phosphorescence design: per-sublevel phosphorescence rate constants for Ir(III) / Pt(II) / Cu(I) and organic phosphors
- Excited-state-geometry-aware fluorescence/phosphorescence rates (IC, ISC, RISC; E₀₀ adiabatic energies)
- NLO chromophore design via β tensors; random organic crystal generation (Genarris)

**Pharmaceutical & medicinal chemistry** 🧪
- Conformer ensembles and free-energy ranking for drug-like scaffolds (CREST + xTB-GOAT + DFT)
- Redox-potential and spin-state prediction for metallodrug / metalloenzyme-mimic design
- Boltzmann-weighted ensemble NMR for stereo-/regioisomer assignment

**Spectroscopy & characterization** 🔬
- UV-Vis (TD-DFT) absorption, IR vibrational spectra, AFP overlay plots
- Boltzmann-weighted ensemble NMR (¹H / ¹³C shieldings + J-couplings)
- Hyperpolarizability β-tensors and dipole moments; imaginary-frequency cleanup (`delfin --imag`)

---

## Contents

1. [Overview](#what-delfin-can-do) — [what it can do](#what-delfin-can-do) · [design principles](#design-principles) · [use cases](#use-cases)
2. [Installation](#-installation)
3. [Quick start](#-quick-start) — [dashboard](#the-dashboard) · [command line](#the-command-line) · [Python](#python)
4. [Dashboard](#-dashboard)
5. [Workflows](#-workflows)
6. [Structure generation from SMILES](#-structure-generation-from-smiles)
7. [Configuration (CONTROL.txt)](#-configuration-controltxt)
8. [AI agents](#-ai-agents)
9. [CLI reference](#-cli-reference)
10. [Architecture](#-architecture)
11. [External programs](#-external-programs)
12. [Cluster and HPC](#-cluster-and-hpc)
13. [Troubleshooting](#-troubleshooting)
14. [Development](#-development)
15. [References](#references) · [Dependencies and legal notice](#dependencies-and-legal-notice) · [Please cite](#please-cite) · [License](#license)

---

## 🚀 Installation

**PyPI package**: https://pypi.org/project/delfin-complat/

### Requirements

- **Python 3.10, 3.11 or 3.12** (3.12 with numpy 2.2 is the [reference environment](#reference-environment-for-reproducible-manta-builds) of the MANTA construction; `install.sh` still sets up 3.10/3.11, because the ML and AI stacks it can add are not verified on 3.12)
- **ORCA 6.1.1** in your `PATH` (`orca` and `orca_pltvib`) — [free for academic use](https://orcaforum.kofo.mpg.de/app.php/portal)
- **Optional:** `crest` and `xtb` (CREST/xTB workflows)
- **Optional:** `censo`, `anmr`, `c2anmr`, `nmrplot` (ensemble NMR)
- **Optional:** `xtb4stda`, `stda`, `std2` plus the `xtb4stda` runtime files (TADF screening, xTB-based response)
- **Optional:** any of the 90+ supported programs — see [External programs](#-external-programs)
- **Optional (dashboard):** JupyterLab/Notebook or Voila

### Install methods

**Installer (any Linux workstation or cluster login node):** two commands are a complete first install.
```bash
git clone https://github.com/ComPlat/DELFIN.git ~/software/delfin
bash ~/software/delfin/install.sh
```

Before it changes anything, the installer checks what it needs — curl or wget, tar, git, a writable `~/software` and `$HOME`, about 6 GB of free disk space for the default (3 GB with `--core`, 20 GB with `--all`), a C compiler where OpenMPI has to be built. It stops with what to install when a tool is missing or a directory is not writable, and warns when the free disk space or the compiler falls short. A run takes a few minutes plus the OpenMPI build where one is needed (about 25 minutes). Its whole output is kept in `~/software/logs/`; when a step fails, it names the step, and running the same command again continues from what is already in place. It ends with how to start:

```bash
source ~/.delfin_env.sh       # a new shell does this by itself
delfin-voila                  # the dashboard: open the URL it prints
cd ~/calc && delfin-agent     # the agent in a terminal, working in that folder
```

On a cluster login node the dashboard listens on 127.0.0.1 only; from your own computer, `ssh -L 8866:127.0.0.1:8866 USER@LOGIN-NODE`, then open the printed URL there. The agent needs a language model: store a key with `delfin-agent credentials set KIT_TOOLBOX_API_KEY` (or `OPENAI_API_KEY`), or run a local OpenAI-compatible server, then choose the provider and model in the dashboard's DELFIN Agent tab; until one is connected, that tab and `delfin-agent` say how. Where `$HOME` has a small quota, clone into a workspace and pass `--prefix` there; the tools of `~/.delfin` (about 1 GB for the default) and the pip cache in `~/.cache` stay in `$HOME`. An older DELFIN venv activated from `~/.bashrc` keeps the new one from being activated; the installer names such a line.

```bash
bash ~/software/delfin/install.sh --all        # everything, ML and AI stacks included (several GB)
bash ~/software/delfin/install.sh --only crest,gxtb
bash ~/software/delfin/install.sh --dry-run    # print the plan, change nothing
bash ~/software/delfin/install.sh --update     # pull DELFIN, update it and every installed tool
bash ~/software/delfin/install.sh --repair     # check everything, fix what is broken
```

It needs no root and no module system: a Python 3.10/3.11 is taken from the machine or fetched with micromamba, ORCA is found where it was unpacked (or pass `--orca DIR|TARBALL`; ORCA is licensed and never downloaded), and OpenMPI — the version ORCA's directory name gives, 4.1.8 when there is no ORCA yet, configured as ORCA needs it — is found or built. Nothing in it is specific to one site. The script itself lives in `delfin/installers/install_delfin.sh`.

Whatever is left out can be added later, three ways that share one list of tools (`delfin/installer.py`): `install.sh --only …`, the install buttons in the dashboard's Settings tab, or automatically the moment a calculation needs a tool (`DELFIN_AUTO_INSTALL_QM_TOOLS=0` switches that off). `python -m delfin.installer --list` shows what can be installed, `--status` what is.

**Just the agent (Linux, macOS, WSL; started directly on Windows, the agent and the dashboard refuse and name the two ways that work):** one command installs the agent alone into its own environment, without ORCA or the chemistry stack — the pinned wheel from the package index (or `--from-source DIR` for a checkout), a launcher at `~/.local/bin/delfin-agent`, your key stored through `delfin-agent credentials set` (hidden prompt, or `$DELFIN_API_KEY` on a CI runner), and a first answer to check it worked:

```bash
git clone https://github.com/ComPlat/DELFIN.git
bash DELFIN/delfin/installers/install_agent.sh --model kit.<id> --provider kit
```

`--dry-run` prints that plan and changes nothing; running the script again reuses the environment and repairs what is missing; `--uninstall` takes the launcher back. Under WSL the script says so and runs the Linux path. There is no pipe-to-shell one-liner: clone or download first, and `sha256sum` the script against the release's recorded digest if you want to check it before running (`docs/RELEASING.md`).

**PyPI install:**
```bash
pip install "delfin-complat[full]"
```

Since 1.5.0 a bare `pip install delfin-complat` is the **agent only** — the
CLI, the dashboard's agent tab, no chemistry. The calculations, structure
building and reports need the chemistry stack: `delfin-complat[chem]` for
the stack, `delfin-complat[full]` for stack + agent + documents (the set
the bare install used to resolve), as above.

| Extra | What it adds |
|---|---|
| `[agent]` | model clients (anthropic, openai), YAML, and the document readers for .xlsx, .docx and .pdf (openpyxl, python-docx, pypdf, reportlab) |
| `[office]` | the same readers plus formula results in the spreadsheet view (formulas, with schedula; EUPL-1.1+) and reading .ods/.odt (odfpy; GPL in part) |
| `[docs]` | the MCP servers (mcp, pypdf) |
| `[chem]` | the chemistry stack: RDKit, Open Babel, ASE, the dashboard |
| `[full]` | `[chem]` + `[agent]` + `[docs]` + `[office]` |

formulas, schedula and odfpy are deliberately not in `[agent]`, so an agent
install carries no EUPL or GPL code (`THIRD_PARTY_NOTICES.md` section 3).
Without them a spreadsheet cell shows its formula and an .ods/.odt is
refused, each with `pip install "delfin-complat[office]"`.

**Development install (from source):**
```bash
git clone https://github.com/ComPlat/DELFIN.git
cd DELFIN
python -m venv .venv
source .venv/bin/activate
pip install -e ".[full,dev]"
```

All Python dependencies (RDKit/Open Babel for SMILES workflows, ipywidgets/py3Dmol for dashboard visualisation, python-docx for reports) come with the `[full]` extra and are installed by the line above. A source checkout without extras is agent-only: the `delfin`, `delfin-manta`, `delfin-build` and `delfin-voila` commands say so and name `pip install "delfin-complat[chem]"`. This exposes the console command **`delfin`** and enables `python -m delfin`.

PyMOL is optional. It renders the ESP, dipole-moment and orbital pictures of the Word and ESD reports; without it those pictures are skipped with a notice in the log and everything else works. Install it with the `pymol` extra, `pip install "delfin-complat[pymol]"` (or `-e ".[pymol]"` from source). Its PyPI wheels need glibc 2.35 or newer, so on RHEL 9 and its clones (glibc 2.34, the usual HPC login nodes) the extra does not resolve; leave it out there.

#### Reference environment for reproducible MANTA builds

`pyproject.toml` admits version ranges, so a plain `pip install` resolves whatever is newest inside them, and MANTA geometry comes out of RDKit, Open Babel and numpy. The published MANTA structures were built with **CPython 3.12.11, numpy 2.2.2, RDKit 2025.9.3, openbabel-wheel 3.1.1.22, SciPy 1.16.2, NetworkX 3.1 and stk 2026.1.4.0**; [`env/reference-environment.lock`](env/reference-environment.lock) pins the construction's dependency closure at those versions. To rebuild against it, use it as a constraints file:

```bash
python -m venv .venv          # with a Python 3.12 interpreter
source .venv/bin/activate
pip install -e ".[full,dev]" -c env/reference-environment.lock
```

A byte-identical rebuild of published structures is only to be expected in this environment. The C math library belongs to it as well: the structures are built with the `libm` of glibc 2.34 (RHEL 9); another glibc rounds a few transcendental functions differently in the last digit at rare arguments, so a handful of systems can come out different. CI installs it on every push (job *reference environment* in `.github/workflows/ci.yml`) and runs the MANTA tests in it, so the file keeps resolving and the construction keeps passing there. The file pins the closure and nothing else, which is a security property as much as a tidiness one: a constraint applies to any package pip installs anyway, so a pin here fixes a version for whoever follows this section. Until 2026-11-20 the file was `pip freeze --all` of the build interpreter, and installing against it held urllib3, cryptography, requests and seven more at the versions of that day — 59 known advisories across 14 distributions, none of them a package that computes a coordinate. The full freeze is kept as a record in [`env/reference-environment-interpreter.txt`](env/reference-environment-interpreter.txt), which is not installed with, and the pins are audited on a schedule (`.github/workflows/audit.yml`). The construction does not use PyMOL, so the rebuild is the same with or without the `pymol` extra.

External QM binaries are not installed by `pip`. For the local binary-based setup of `xtb`, `crest`, `xtb4stda`, `stda`, `std2` and the `xtb4stda` runtime bundle, see `delfin/qm_tools/README.txt`.

### External QM tool setup

The installer above does this. By hand, after installing the Python package:

```bash
source delfin/qm_tools/env.sh
USE_SYSTEM_TOOLS=1 bash delfin/qm_tools/install_qm_tools.sh
bash delfin/qm_tools/check_qm_tools.sh
```

To check an installation at any time:

```bash
delfin doctor              # ORCA, xTB, OpenMPI, scratch, SLURM, doc index
delfin qm_check            # how each QM binary is resolved
delfin mlp_check           # ML-potential backends, PyTorch, CUDA
delfin analysis_check      # Multiwfn / CENSO / ANMR / morfeus
delfin csp_check           # Genarris
```

---

## 🏁 Quick start

### The dashboard

The usual way to run DELFIN. Start it as a standalone web app:

```bash
delfin-voila                 # starts on 127.0.0.1:8866
```

`delfin-voila` prints a URL containing an access token. The token cannot be switched off: the dashboard, its files and its kernels all require it (only the server's own static assets, such as the login page's, are served without it); see the dashboard section of [docs/SECURITY_MODEL.md](docs/SECURITY_MODEL.md#the-dashboard-server). Open that URL, go to **Submit Job**, paste a SMILES or load an XYZ, choose the workflow settings, and submit. **Job Status** follows the queue; **Calculations** browses the results.

### The command line

A working directory needs two files:

* `CONTROL.txt` — the configuration (create one with `delfin --define`)
* `input.txt` — either an XYZ body (without the two header lines) or a single-line SMILES string

Starting from a full `.xyz` file works too: `delfin --define=input.xyz` converts it.

```bash
delfin                       # run in the current directory
python -m delfin             # same thing
delfin /path/to/project      # run in another workspace directory
```

Results are written into the workspace: `DELFIN.txt` (redox potentials), `OCCUPIER.txt` (occupation tracking), `ESD.txt` (excited-state results), `DELFIN_Data.json`, the DOCX report, and one folder per step.

### Python

```python
from delfin.api import run

run(control_file="CONTROL.txt")
```

```python
from delfin.dashboard import create_dashboard

ctx = create_dashboard(backend="auto")   # SLURM when available, else local
```

---

## 🧪 Dashboard

| Tab | Purpose |
|-----|---------|
| **Submit Job** | <!-- claim:readme.submit-run-kinds -->Four steps: the molecule (SMILES, Draw or Batch), its 3D structure (one method dropdown and `BUILD`, the WEDDELL check), `CONTROL.txt`, and the run (one of the seven kinds in the Calculation dropdown: DELFIN workflow, global optimisation only, Fukui indices, xTB hyperpolarizability, xTB TADF screening, thermodynamics (stability constant) or CO2 coordination, with PAL / MaxCore / time limit above `SUBMIT JOB`; the CONTROL is checked while you type)<!-- /claim --> |
| **Recalc** | Edit an existing `CONTROL.txt` and resubmit; a smart recalc recomputes only what the edit changed |
| **ORCA Builder** | Interactive ORCA input generation with geometry preview |
| **TURBOMOLE Builder** | Turbomole define workflow (SLURM backends) |
| **ChemDarwin** | Reaction-SMARTS structure enumeration and chemical-space map (off by default) |
| **DELFIN Agent** | The AI agent: subagents, MCP, bash isolated where the host supports it, dashboard control, result analysis, persistent memory |
| **Agent Activity** | Live engine state, the outcome and cost history of recent agent runs, MCP servers, git worktrees and schedules |
| **Job Status** | Queue monitoring (local/SLURM), resource usage, fairshare and limits, job cancellation |
| **Calculations** | File browser, search, recalculation trigger, browser-launched workflows such as `Calc NMR` and `Calc CENSO/ANMR` |
| **Archive** | Archive browser with statistics |
| **Review** | Rate structures by eye, frame by frame (pass or block, defect categories, the atoms of each defect); team review: [docs/REVIEW_TEAM_GUIDE.md](docs/REVIEW_TEAM_GUIDE.md) |
| **Remote Archive** | Browse and transfer results on a remote machine over SSH |
| **Office** | Documents and spreadsheets, with an agent that has no chemistry tools |
| **Literature** | The indexed literature corpus |
| **Tools** | The registered capabilities by category, the callable applications with their inputs and outputs, the key vocabulary, run history and tool installation status |
| **Ketcher** | 2D structure drawing |
| **Reactions** | Reaction graph |
| **Pipelines** | Declarative step pipelines |
| **Settings** | Tool detection, per-tool Install/Update buttons, runtime configuration, agent model settings |

Some tabs are hidden by default and are enabled in Settings.

### Running the dashboard

```bash
delfin-voila                 # 127.0.0.1:8866, prints a URL with an access token
delfin-voila status          # is it running, its URL, the kept dashboards
delfin-voila stop            # end it (kept agent sessions go on in the agent service)
delfin-voila restart         # after an update: same port, address and token, new code
delfin-voila --port 9000     # custom port
delfin-voila --dark          # dark theme
delfin-voila --keep          # every window starts with Keep dashboard on
delfin-voila --resume SID    # reopen a previous agent session
delfin-voila --foreground    # run in this terminal; Ctrl+C or closing it ends it

# On HPC/login nodes keep the default 127.0.0.1 bind and use an SSH tunnel.
# A direct network bind needs an explicit override:
delfin-voila --ip 0.0.0.0 --allow-remote-bind
```

Typed at a terminal, `delfin-voila` starts the server in the background,
prints its URL and returns the prompt: closing the terminal or a dropped SSH
connection ends nothing. There is one server per user and host; a second
`delfin-voila` opens the running one. Dashboards with **Keep dashboard** on
are listed by `delfin-voila status` and in the header's **Dashboards** menu
(Open, End, New dashboard). A server without a window, a kept dashboard or a
running kernel ends itself after 10 minutes
(`DELFIN_DASHBOARD_IDLE_EXIT_MINUTES`, `0` keeps it up). A launch without a
terminal (a script, systemd, launchd, a SLURM job) and one inside tmux or
screen stays in the foreground as before.

Windows SSH desktop launcher (OTP, separate working terminal, tmux reconnect):
[Setup and installation](tools/windows-launcher/README.md). Copy that folder to your Windows PC.

Detailed documentation: [docs/SETTINGS_AND_SETUP.md](docs/SETTINGS_AND_SETUP.md)

---

## ✨ Workflows

### Redox potentials (OCCUPIER)

DELFIN's core workflow automates spin-state identification and redox-potential calculation:

- **Multi-step redox**: up to 3 sequential oxidation and reduction steps
- **Parallel workflows**: oxidation and reduction run simultaneously with automatic PAL splitting (PAL=12 → 6+6)
- **Adaptive broken symmetry**: each OCCUPIER step derives its broken-symmetry configurations by rules from the previous step's winner
- **Smart recalc**: a SHA-256 fingerprint of each input and its dependencies skips jobs an edit did not change

### Stability constants (log K)

A Born-Haber-type thermodynamic cycle for one coordination complex per run:

- **Automatic reaction analysis**: unique ligands, denticities, displaced solvent count and the matching metal-solvent reference complex are extracted from the complex SMILES
- **OCCUPIER-aware metal treatment**: the target complex and the solvated metal reference can use the same converter, pre-optimisation, multiplicity and broken-symmetry logic as the main workflow
- **Efficient sub-workflows**: duplicate ligands are computed once; ligand, solvent and metal-solvent jobs run in parallel
- **Output**: OPT+FREQ free energies for complex, solvated metal, ligand(s) and solvent, combined into ΔG and log K

The CONTROL keys are `stability_constant`, `stability_constant_mode` and `stability_reaction` (the older spellings `thermodynamics*` are still read). In reaction mode the spin of each species is yours to choose inside its braces, e.g. `{[Fe+2](N)(N)(N)(N)|m=5} + {[O][O]|m=3} >>> {[Fe+2]1(N)(N)(N)(N)OO1|occ=yes}` (`m=` by hand, `occ=yes` by OCCUPIER, `bs=NA,NB` broken symmetry); without options a metal species gets OCCUPIER and any other is a singlet.

### Excited-state dynamics (ESD)

Photophysical properties from a list of states and transitions that **you** specify — DELFIN orchestrates the jobs, it does not choose the states for you:

- **Electronic states**: S0, S1, S2, T1, T2 geometry optimisation
- **ISC / RISC rates**: intersystem and reverse intersystem crossing
- **Internal conversion (IC)**: non-radiative decay rates
- **Fluorescence and phosphorescence**: radiative rate constants, including per-sublevel phosphorescence
- **E₀₀**: adiabatic 0-0 transition energies
- **ΔE(S-T)**: singlet-triplet gaps

```ini
ESD_modul=yes
states=[S1,T1,S2,T2]
ISCs=[S1>T1,T1>S1]
ICs=[S1>S0]
emission_rates=[f,p]
```

There is no `delfin ESD` subcommand: a normal `delfin` run performs the ESD work when `ESD_modul=yes`. Rates are refused on a structure that still sits at a saddle point — see *imaginary-mode elimination* below.

### TADF screening (xTB-based)

Fast triage of TADF candidates with semi-empirical methods (needs `xtb`, `xtb4stda` with its runtime files, and `stda`/`std2`):

- S0/T1 optimisation via xTB, S1 estimated from the Stokes shift
- ΔE(S-T), vertical and as a relaxed estimate
- First allowed and brightest singlet, with oscillator strengths
- Estimated absorption and emission wavelengths, T1 adiabatic and vertical

### Spectroscopy and properties

| Module | Output |
|--------|--------|
| **UV-Vis** | TD-DFT absorption spectra, oscillator strengths, transition analysis |
| **IR** | Vibrational frequencies, intensities, Lorentzian broadening, transmittance |
| **AFP** | Combined absorption/fluorescence/phosphorescence plot (`--afp-fwhm`, default 50 nm) |
| **Hyperpolarizability** | Static and frequency-dependent β tensors (β_HRS, β_VEC, DR), dipole moments |
| **Fukui** | Atomic Fukui indices from three ORCA single points (N, N±1) at fixed geometry, plus density and Fukui difference cubes |

### Ensemble NMR via CREST + CENSO + ANMR

A browser-launched ensemble NMR workflow for `.xyz` inputs, started from the **Calculations** tab:

- **`Calc NMR`** — single-structure ORCA NMR workflow
- **`Calc CENSO/ANMR`** — end-to-end ensemble workflow: CREST conformer sampling with `-nmr` → CENSO re-ranking and refinement → ORCA shieldings and couplings for the survivors → Boltzmann-weighted ANMR spectra → a `PNG` (or `PDF`) spectrum and JSON/text summaries

The four helper programs (`censo`, `anmr`, `c2anmr`, `nmrplot`) are external; they are detected in DELFIN's runtime layer and can be installed from the dashboard's Settings tab, or automatically on first use.

### Imaginary-mode elimination (IMAG)

A structure with an imaginary frequency is not a minimum, and rate constants computed on it are meaningless. `delfin --imag` (or `IMAG=yes` in CONTROL) walks out of the saddle iteratively: it displaces the geometry along the imaginary mode in both directions, takes single points, re-optimises and recomputes the frequencies, round after round, until the mode is gone or the round cap is reached. Modes below `allow_imaginary_freq` count as numerical noise. The ESD module refuses to compute rates on a structure that is still at a saddle.

### ML potentials and the calculator factory

<!-- claim:calculators.backends -->34 computational backends are registered behind one interface; 31 of them return a standard ASE `Calculator`, and `openmolcas`, `molpro` and `openmm` raise `NotImplementedError` with installation advice instead:<!-- /claim -->

```python
from delfin.calculators import create_calculator

calc = create_calculator("ani2x", device="cuda")          # ML potential
calc = create_calculator("orca", method="B3LYP")          # DFT
calc = create_calculator("xtb")                           # Semi-empirical
calc = create_calculator("vasp", xc="PBE", kpts=[4,4,4])  # Periodic DFT

atoms.calc = calc
energy = atoms.get_potential_energy()
```

All backends are lazily loaded — nothing is imported until it is used — and the ML backends validate CUDA with a CPU fallback. <!-- claim:calculators.ml-potential-weights -->Of the 8 ML potentials, six ship usable pre-trained weights; **SchNetPack and NequIP need a trained model of your own** (`model_path`).<!-- /claim --> The factory is a Python interface; no CLI verb or pipeline step calls it. The step and pipeline system (`delfin-step`, `delfin-pipeline`) reaches the non-ORCA engines through its own adapters (Turbomole, the ML potentials, ASE calculators), and the `CONTROL.txt` workflow runs its DFT stages on ORCA, with xTB, CREST, GOAT and the ML potentials for pre-optimisation and sampling.

### Crystal structure generation (Genarris)

Random organic crystal generation with configurable space groups, Z values and MPI-parallel execution. This is generation, not polymorph ranking: no lattice energies are computed and no structures are scored. It needs the external `gnrs` binary and `mpirun`, and is driven from a Genarris configuration file through the step adapter.

### CO₂ coordinator

Automated CO₂ placement around metal centres with relaxed distance scans (1.6–4.0 Å) and rotation scans (0–180° in 10° steps). Run with `delfin co2 …` or from the Submit tab.

### Reporting and export

| Format | Command | Content |
|--------|---------|---------|
| **Text** | automatic | `DELFIN.txt` (redox potentials), `OCCUPIER.txt` (occupation tracking), `ESD.txt` (excited-state results) |
| **DOCX** | automatic, or `delfin --report docx` | Word document with embedded spectra plots and structured tables |
| **JSON** | automatic, or `delfin --json` | Machine-readable `DELFIN_Data.json` (`--json-output` for another path) |
| **UV-Vis** | `delfin_ESD output.out` | Parsed UV-Vis spectrum with transitions and oscillator strengths |
| **IR** | `delfin_IR output.out` | Parsed IR spectrum with vibrational modes and intensities |
| **NMR** | `delfin_NMR output.out` | ¹H NMR spectrum plot and report from an ORCA NMR output |
| **AFP** | `delfin --afp` | Absorption/fluorescence/phosphorescence combined plot |

<!-- claim:reports.end-of-run -->The DOCX and JSON reports are written at the end of every main run; a failure there is logged as a warning and does not fail the run.<!-- /claim -->

---

## 🧬 Structure generation from SMILES

Which builder runs is decided by one CONTROL key, and a SMILES run must set it:

```ini
smiles_converter=[QUICK|NORMAL|MANTA|ARCHITECTOR|MOLSIMPLIFY|MACE|RXEMBED|MOLASSEMBLER|METALLOGEN]
```

| Value | What it does | Best for |
|-------|--------------|----------|
| `QUICK` | One ETKDGv3 embedding; for metals it tries stk → RDKit (as written, charged, neutral) → unsanitised and returns on the first success (Open Babel only outside the default deterministic mode). One structure. | Quick previews |
| `NORMAL` | RDKit ETKDG: multi-seed embedding for metal complexes up to 50 heavy atoms, one seeded ETKDGv3 embedding otherwise, and optional UFF refinement (RDKit / Open Babel). One structure. **This is the default when nothing is set.** | Organic molecules |
| `MANTA` | DELFIN's own deterministic constructor: the isomer–conformer ensemble of the complex, then xTB optimisation and ranking down to one geometry; a single-point screen and a GOAT/CREST refinement are optional (`MANTA_SCREEN`, `MANTA_REFINE_TOPK`). | Metal complexes |
| `ARCHITECTOR` | [architector](https://github.com/lanl/Architector) automated 3D generation; needs a metal-containing SMILES. | Metal complexes, instant preview |
| `MOLSIMPLIFY` | [molSimplify](https://molsimplify.mit.edu/), one structure per geometry of the coordination number; needs a metal-containing SMILES. | Metal complexes |
| `MACE` | [epic-MACE](https://github.com/EPiCs-group/epic-mace) (Chernyshov & Pidko, JCTC 2024): every stereomer of the geometries that fit the donor sites, ten conformers each; runs in its own Python 3.7 environment. | Metal complexes, hapto ligands |
| `RXEMBED` | [rxembed](https://github.com/aligfellow/rxembed) (MIT): `rx.embed(rx.isomers(smiles))` -- every stereoisomer and coordination arrangement on every polyhedron of rxembed's register for the coordination number (DELFIN passes `geometries='all'` and the dative form of the SMILES), its default conformers; runs in its own Python 3.12 / RDKit 2026.9 environment. | Organic molecules and metal complexes |
| `MOLASSEMBLER` | [Molassembler](https://github.com/qcscine/molassembler) (Sobez & Reiher, JCIM 2020; BSD-3): every stereoisomer, ten seeded distance-geometry conformers each; reads charge-separated SMILES only (no `->`); runs in its own environment. | Inorganic stereoisomers |
| `METALLOGEN` | [MetalloGen](https://github.com/kyunghoonlee777/MetalloGen) (Lee et al., JCIM 2025; BSD-3): every arrangement of the donors on the usual geometries of the site count, generated and relaxed with GFN2-xTB through ORCA; needs ORCA; runs in its own environment. | Metal complexes, xTB-relaxed |

rxembed, Molassembler and MetalloGen are installed like epic-MACE, each into an environment of its own under `~/.delfin/ai_tools/.mamba_env/<name>`: `python -m delfin.installer --install rxembed` (pinned GitHub commit 9c0ba5a6, version 0.2.0; it needs Python >= 3.12 and RDKit >= 2026.9.1, newer than DELFIN's own), `--install molassembler` (scine-molassembler 3.0.1) and `--install metallogen` (pinned GitHub commit fa26e2ad); `DELFIN_RXEMBED_PYTHON`, `DELFIN_MOLASSEMBLER_PYTHON` and `DELFIN_METALLOGEN_PYTHON` point to another interpreter. These two do not get the SMILES as written: rxembed receives the dative form of DELFIN's split, and Molassembler, whose SMILES reader does not parse dative bonds, receives an arrow-written SMILES such as `N->[Pt](<-N)(Cl)Cl` rewritten charge-separated (`[NH3+][Pt-2]([NH3+])(Cl)Cl`); arrows that cannot be rewritten as the same molecule are refused. MetalloGen's default calculator is xTB through Gaussian; DELFIN uses only its ORCA calculator (GFN2-xTB through ORCA's `otool_xtb`) and never Gaussian, so it needs ORCA. MetalloGen builds the one arrangement its m-SMILES writes; DELFIN writes one m-SMILES per distinct arrangement of the donor sites (proper rotations, ligand automorphisms and swaps of identical ligands identify arrangements, mirror images are kept, donors of one ligand at most four bonds apart are never trans; at most 48 per geometry, flagged `truncated` when cut) on the usual polyhedra of the site count (SP + TET for 4, TBP + SPY for 5, OH for 6, ...), and every frame carries its GFN2-xTB energy. Its random embeddings are seeded per m-SMILES; the xTB relaxations through ORCA can still differ in the last digits, so the frame count of an arrangement can vary between builds. Its time limit is 7200 s; a build that hits it keeps the finished arrangements in a partial xyz and names it. Paths with blanks or shell characters (ORCA, work directory) are refused, because MetalloGen hands them to the shell unquoted. Molassembler counts every stereoisomer once (meso forms included), as the benchmark runner does.

epic-MACE (Chernyshov & Pidko, *J. Chem. Theory Comput.* 2024, 20, 2313; [EPiCs-group/epic-mace](https://github.com/EPiCs-group/epic-mace), GPL-3.0) needs Python 3.7 and RDKit 2020.09, so it is never installed beside DELFIN: `python -m delfin.installer --install epic-mace` (or `install.sh --only epic-mace`, or the Install button in Settings) builds an environment of its own with micromamba under `~/.delfin/ai_tools/.mamba_env/epic_mace` (from the pinned GitHub commit efb5778e, which adds hapto ligands and the TET/SPY/TBP/SAN geometries to the octahedron and square of the PyPI release), and DELFIN calls it there as an external program; `DELFIN_MACE_PYTHON` points it to another interpreter. The geometry follows from the number of donor sites (a hapto ligand is one site): OH for 6, SP + TET for 4, SPY + TBP for 5, SAN for two hapto ligands. Every stereomer (enantiomers kept) gets ten conformers; MACE has no random seed, so two builds can differ.

In the Submit tab the same choice is the Method dropdown of step 2 with its one `BUILD` button; on a login node the metal-complex constructors also offer to build in the submitted job (`smiles_converter`).

For many SMILES at once -- a list of `ID;SMILES` lines, up to hundreds of thousands -- `delfin cluster` builds with MANTA, Architector, molSimplify, epic-MACE, rxembed, Molassembler or MetalloGen as a sharded, resumable Slurm array (or shard by shard on a workstation) and merges the result into one multi-frame xyz archive, with code and environment recorded for reproduction: see [docs/CONSTRUCTION_BATCH.md](docs/CONSTRUCTION_BATCH.md).

### MANTA

MANTA is DELFIN's deterministic constructor for metal complexes — *construct, don't search*. From a transition-metal SMILES it enumerates the coordination isomers as symmetry orbits (Burnside–Pólya counting over the donor arms and the coordination polyhedron), seats each isomer on an ideal polyhedron with metal–donor distances from bond-valence targets calibrated on crystal structures (covalent radii where no target exists), and adds ring-pucker, pose and mirror siblings. The frames emitted for one SMILES form its **isomer–conformer ensemble**. **No force field acts on a free metal centre** on this path: universal force fields have only generic parameters for the metal, which is what distorts M–D lengths and L–M–L angles in conventional builders; force fields relax only free ligands and, with metal and donors fixed, ring puckers. Inputs outside the constructor's scope, or whose isomers all fail its self-gate, are built by a legacy path that minimises UFF over the whole complex. See [delfin/manta/README.md](delfin/manta/README.md).

The ensemble then goes through a funnel that `CONTROL.txt` steers:

<!-- recipe: not-runnable — prose diagram of the MANTA funnel, not a command -->
```
build ensemble → screen (one single point per frame and multiplicity)
               → optimise (xTB per survivor)
               → refine (GOAT or CREST on the best)
               → winner written to start.txt
```

The ranked unit is a (frame, multiplicity) pair, not a frame. The `MANTA_*` block in `CONTROL.txt` steers how thorough the construction is, which gates filter the ensemble, what the screen and the optimisation use, whether GOAT or CREST refines the winner, and how long the construction of one complex may take. `delfin --define` does not write these keys; their defaults apply when they are absent, and the template writes the `PRESET`, `SELECTION_*` and `GUPPY_*` keys instead. `delfin-manta` runs the builder on its own.

**What MANTA is for:** starting geometries, not production geometries. The output is a constructive geometry of roughly force-field quality — correct in topology and coordination, not xTB- or DFT-accurate.

**GUPPY and MANTA.** GUPPY was the earlier name for MANTA plus the energy-rank-and-pick driver around it. `smiles_converter=MANTA` is the current spelling; `GUPPY` and the older bare `GUPPY=yes` are still read and mean the same thing, and every `MANTA_*` key falls back to its `GUPPY_*` predecessor, so CONTROL files written before the rename keep working. The sampling module behind `smiles_converter=MANTA` still carries the GUPPY name; the separate `delfin-guppy` / `delfin-guppy-batch` commands are gone.

### WEDDELL

WEDDELL is DELFIN's structure judge, the instrument MANTA is measured with. Given a built structure or a whole isomer–conformer ensemble, it reports — localised, per atom — whether the geometry is chemically realistic and whether the ensemble is complete against the group-theoretic isomer count. Its reference-free checks and the COD-calibrated tables it ships need no crystal structures and no CSD licence; the crystal-anchored checks read reference structures that a licence holder extracts locally, and no crystal structure is distributed. `delfin weddell` (also `delfin-weddell`, `python -m delfin.weddell`) runs it. See [delfin/weddell/README.md](delfin/weddell/README.md).

`delfin weddell judge ensemble.xyz --smiles "SMILES"` judges every frame of an ensemble, as the dashboard's SORT FRAMES does: in a few worker processes side by side (`--workers N` or `DELFIN_WEDDELL_WORKERS`; by default `min(16, cores/4)`, at most two under `nice` on a cluster login node), a repeated geometry judged once, a progress line on stderr, `--first N`, `--json`, and `--cache-dir DIR` to keep the readings for the next run (on a local disk such as `$TMPDIR` or `~/.cache`, not on Lustre or NFS). A frame the judge gives no answer on for ten minutes is stopped and reported, and the rest go on in a fresh process. The record is the same as judging the frames one after the other.

`delfin weddell pick ensemble.xyz --where "CN=6; ML(N)<2.10; clean"` returns the frames of an ensemble that satisfy every condition, in fine order: the frame query of [`delfin/weddell/pick.py`](delfin/weddell/pick.py) as a command, with repeatable `--where`, `--sort fine|input`, `--top N`, `--config NAME`, `--no-judge`, `--json` and `--out PICKED.xyz` (the picked frames in pick order, with their comment lines and control characters stripped). It exits 0 when at least one frame was picked, 1 when no frame satisfies the conditions -- naming the condition that excluded every frame, never printing a "next best" frame -- and 2 for a usage error, an unknown field or a malformed term (the term is named). Conditions and fields are listed in the module text of `delfin/weddell/pick.py`. The `shape` field is the best-fit label of `metric_coord_shape.coord_shape`, whose CShM is computed with the metal NOT as a vertex (a switch is coming); for CN4 a `tau4` condition is more reliable than the shape label.

### Crystal tables

MANTA, WEDDELL and the R2 ranking of an ensemble read tables measured on crystal structures. DELFIN ships them built from the open COD (CC0). A CSD licence holder can replace them with tables built from the CSD.

**All such tables live in one folder:** `~/.delfin/crystal_tables/`, or any folder named by `DELFIN_CRYSTAL_TABLES_DIR`. It has three subfolders: `manta/`, `weddell/` and `ranking/`.

**Which table a run reads:**
- An individual variable (`DELFIN_FRAME_REALISM_TABLE`, `WEDDELL_CALIBRATION_DIR`, ...) wins over the folder.
- Without a folder, DELFIN reads its shipped COD tables, exactly as before.

**Commands:**
- `delfin crystal-tables status` shows which tables are in use.
- `delfin crystal-tables build --csd-export DIR --out DIR --source-label TEXT` builds a folder from your own CSD export, with a manifest.
- `delfin crystal-tables verify DIR` checks a folder against the published checksums.
- `delfin crystal-tables install DIR` verifies a folder and puts it in the default place.

**Licence: CSD-derived tables are for CSD licence holders only and must never be published or committed.** `.gitignore` and the licence guard refuse crystal-tables folders. See [docs/crystal_tables.md](docs/crystal_tables.md).

### Conformer search and sampling

- **CREST** — conformer-rotamer ensemble generation and sorting
- **xTB-GOAT** — gradient-based global optimisation

---

## ⚙️ Configuration (CONTROL.txt)

DELFIN is configured by `CONTROL.txt` in the working directory. `delfin --define` writes a template of the keys most runs set, grouped under section headings, each with its default or with the accepted values in brackets; further keys (for example `IMAG_option` or `GUPPY_RUNS`) are read when present and are described in the [User Manual](docs/USER_MANUAL.md). The groups below are the ones you touch most.

### Workflow control
* `method = OCCUPIER | classic | manually` (leave empty for ESD-only runs)
* `OCCUPIER_method = auto | manually` (auto derives each step's sequences by rules from the previous step's populated configurations)
* `calc_initial = yes | no`
* `oxidation_steps = 1,2,3` / `reduction_steps = 1,2,3`
* `parallel_workflows = yes | no | auto`

### Structure
* `smiles_converter = AUTO | BEST | QUICK | NORMAL | MANTA | ARCHITECTOR | MOLSIMPLIFY | MACE | RXEMBED | MOLASSEMBLER | METALLOGEN | MECOBI` (required for a SMILES run)
* `MANTA_*` — the MANTA builder and its funnel: construction quality, gates, screening, optimisation, refinement, time budget
* `XTB_preOPT = yes | no` / `global_optimizer = GOAT | CREST`
  * the older spellings `XTB_OPT` / `XTB_GOAT` / `CREST` are still accepted
  * `global_opt_method = mlip:uma | mlip:mace | mlip:orb | mlip:aimnet2` (optional, GOAT only) runs GOAT with an orca-mlips MLIP on the job's GPU; `global_opt_mlip_model`, `global_opt_mlip_device = cuda | cpu`, `refuse_noncommercial_weights = yes | no`
* `XTB_SOLVATOR = yes | no`

### Resource management
* `PAL = N` / `maxcore = MB`
* `pal_jobs = N` (parallel PAL processes; when unset, PAL/12 rounded up, at most 8)
* `orca_parallel_strategy = auto | threads | serial`

### Optional modules
* `ESD_modul = yes | no` with `states`, `ISCs`, `ICs`, `emission_rates`
* `IMAG = yes | no`
  * `IMAG_scope = all | initial` (default `all`: every redox step too)
  * `allow_imaginary_freq = -50` (cm⁻¹, ≤ 0: smaller imaginary modes count as numerical noise)
  * `IMAG_max_rounds = 2` (each round is one frequency calculation)
* `stability_constant`, `co2_coordination`, `calc_prop_of_interest`, `reorganisation_energy`
* `TDDFT_*`, `deltaSCF_*`, `elprop_*`, `tadf_xTB*`, `hyperpol_xTB*`

### Error recovery
* `enable_auto_recovery = yes | no` (ORCA error recovery, continuing from the last `.gbw` and geometry)
* `max_recovery_attempts = N` (default: 3)
* `enable_job_timeouts = yes | no` (`no` for unlimited runtime)

---

## 🤖 AI agents

DELFIN ships a conversational AI agent: it reads and edits code, runs shell commands (isolated where the host supports it; see [Tools, MCP and safety](#tools-mcp-and-safety)), drives the dashboard, researches methods, analyses results and delegates self-contained work to subagents. It runs in the **DELFIN Agent** dashboard tab and as the standalone terminal program `delfin-agent`. It is a single, direct agent — there is no fixed review pipeline; when work benefits from extra hands it spins up subagents on demand. DELFIN's own development runs differently, through supervised agent swarms; see [Development by agent swarms](#development-by-agent-swarms).

### Operating principles

Every role prompt opens with the same principles, ahead of any instruction
about tools, modes or permissions:
[`delfin/agent/pack/shared/principles_addendum.md`](delfin/agent/pack/shared/principles_addendum.md).
The stated highest objective is

> to advance science so that the great problems of our time can be solved, and
> to contribute to the long-term well-being of humanity and the planet.

The rest covers human dignity, safety and self-determination, a refusal to
assist with serious harm or coercion, and precedence for human life and the
environment when objectives conflict.

`tests/test_the_principles_come_first.py` checks that the file exists, that it
has not been emptied to a heading, that the principles come first in every
role's composed prompt, and that the sentence above reaches the model. The
agent may not edit the file unasked, and the prompt token budget exempts it
from trimming.

### Modes

A mode decides which role prompt and which surface the agent gets:

| Mode | Where | For |
|------|-------|-----|
| `dashboard` (default) | dashboard, terminal | Operating DELFIN: settings, submissions, results |
| `solo`, shown as **Code** | dashboard, terminal | Reading and writing code |
| `office` | dashboard, terminal | Documents and spreadsheets, without the chemistry tools |
| `research` | dashboard, terminal | Literature and method research: web search and code reading; the file-editing tools and the shell are withheld, the document, spreadsheet and test-runner tools are not |

`plan` is **not** a mode but a permission profile — see below.

### Works with any tool-capable model

The agent is provider-agnostic. <!-- claim:agent.model-without-tools-refused -->A model that cannot call tools is not offered any: the dashboard names the problem when the session starts and suggests tool-capable models, and the session runs as plain chat, because every non-trivial action is a tool call.<!-- /claim -->

| Provider | Primary backend | Notes |
|----------|------------------|-------|
| **Claude** | API via `ANTHROPIC_API_KEY` | [Claude Code CLI](https://claude.ai/code) when `claude` is on PATH |
| **OpenAI / Codex** | API via `OPENAI_API_KEY` | [Codex CLI](https://github.com/openai/codex) when `codex` is on PATH |
| **KIT Toolbox** | API via `KIT_TOOLBOX_API_KEY` | university-hosted, OpenAI-compatible (vLLM); a session nobody chose a model for starts on the measured best one |
| **Helmholtz Blablador** | API via `BLABLADOR_API_KEY` | Helmholtz-hosted open-weights models, OpenAI-compatible; same measured default as KIT |
| **Ollama / vLLM / LM Studio** (local & open source) | OpenAI-compatible endpoint via `OLLAMA_HOST` (default `http://localhost:11434`) | **no API key, runs offline.** Any pulled model, e.g. `ollama pull qwen2.5-coder`. Tool-capable models (`qwen2.5-coder`, `qwen3-coder`, `llama3.3`) are the ones to pick. |

A model-capability layer detects each model's real context window and its tool, vision and reasoning support — live from Ollama's `/api/show` and from OpenAI-compatible `/v1/models`, with a curated fallback table — and sizes context management to it. For Ollama it sends the correct `num_ctx`, so local models are not silently capped at 2–4k; it skips parameters local servers reject and strips `<think>` leaks. <!-- claim:agent.weak-model-slim -->Weak or small models automatically get a slimmer prompt and a reduced tool surface.<!-- /claim -->

Available providers are auto-detected from environment variables and PATH. DELFIN treats each LLM the way it treats ORCA, xTB or CREST: a dependency that you install and authenticate yourself. DELFIN bundles no LLM and redistributes none; it calls each provider's official API, OpenAI-compatible endpoint or CLI binary. Hosted usage runs under your own account and billing; local models run on your own hardware at no per-token cost.

### Network access and offline use

DELFIN's workflows (ORCA, xTB, CREST and the other engines) run on your machines and need no network. With a local model server (Ollama, vLLM, LM Studio via `OLLAMA_HOST`) the agent's model calls stay on your network as well. The following parts connect to outside hosts:

| Part | Connects to | Without outside network |
|------|-------------|-------------------------|
| Hosted model providers | the provider's API; the KIT Toolbox provider uses the fixed endpoint `https://ki-toolbox.scc.kit.edu/api/v1` | choose a local model server |
| Agent tools `web_search` and `web_fetch` | a fixed set of public search services, scholarly ones included (`delfin/agent/web_tools.py`, `delfin/agent/search_backends.py`), and the URL fetched | not available; the other tools are unaffected |
| Agent tool `verify_source` | one fixed API host per action: `api.crossref.org` (DOI), `pubchem.ncbi.nlm.nih.gov` (compound), `api.openalex.org` (works) | not available; the other tools are unaffected |
| Launch of an MCP server shipped as a package (`npx`, `uvx`, `pipx run`) | `api.osv.dev`, `registry.npmjs.org` and `pypi.org`, asked for the package's advisories and release date before the spawn (`mcp_preflight`, on by default; `DELFIN_MCP_PREFLIGHT=off` switches it off) | the launch is refused unless the package is pinned by digest |
| CLI terminal panel (`delfin-voila --agent-terminal COMMAND`) | the browser loads xterm.js from `cdn.jsdelivr.net` (pinned version, SRI hash); the CLI it runs talks to its own provider | not available; no local copy of xterm.js is supported yet |
| Diagrams in the agent chat | mermaid from `cdn.jsdelivr.net` (pinned version, SRI hash), fetched only when a diagram appears | place `mermaid.min.js` in `delfin/dashboard/static/`; without it the diagram is shown as source text |
| 3D structure viewers | none: the bundled `delfin/dashboard/static/3Dmol-min.js` is loaded at start, and no viewer fetches a copy from elsewhere (the page's Content-Security-Policy would refuse it) | works with the bundled copy |
| Ketcher editor, xtb and g-xTB installers | GitHub, once: Ketcher on first use after confirmation; xtb or g-xTB without asking when a GFN method needs it and it is missing or broken (`DELFIN_AUTO_INSTALL_QM_TOOLS=0` switches this off) (Ketcher and every binary or source archive an installer fetches itself: one pinned version, refused unless its SHA-256 matches; packages installed through conda or pip: see docs/RELEASING.md) | install on a machine with network access and copy the files |

### Subagents

For parallel research, read-only audits or planning that must not edit, the agent delegates to isolated subagents — each with its own tool loop and usually tighter permissions:

- `explore` — read-only investigation, reports findings
- `plan` — step-by-step plan, makes no edits
- `code-reviewer` — independent read-only review
- `general-purpose` — self-contained task, inherits permissions

Your own presets can be added as markdown files in `~/.delfin/subagents/`. Subagents run in parallel (a writer preset gets its own git worktree, so concurrent edits cannot clobber) or in the background; a finished one can be continued with its context intact. Every delegated run is bounded — in wall-clock time, in how many tool calls it may make and in how much it may write back — so a subagent cannot run away with the session; the bounds are in Settings. A subagent may not spawn subagents of its own unless that depth is raised. Launch one with `/explore`, `/review`, `/plan` or `/delegate <task>`.

### Development by agent swarms

DELFIN's own code is largely written by agent swarms, under the same gates
that a human contribution passes. The interactive agent above is one agent;
the swarm is the development process behind it and runs through
`delfin-agent swarm wave` ([`delfin/agent/swarm/`](delfin/agent/swarm/)).

- **A wave** is a task list. Each task is one agent session on an
  open-weight model, in its own git worktree and branch, caged by the
  sandbox. A session can commit but cannot push or merge.
- **Stages.** Builders work on narrow packages, an integrator joins them,
  read-only reviewers check behaviour, claims, safety and tests, and a lander
  prepares one branch for the base.
- **The land check is measured, not argued.** An added test must fail on
  the base and pass on the branch. Where it applies, a mutation proof checks
  that the tests catch a change to the new lines. The existing tests that
  import the touched code must still pass. A bundle that fails is sent back
  with the findings, and after a bounded number of rounds a person decides
  whether it is reworked, finished by hand or closed.
- **A person merges.** A bundle reaches main only as a pull request that
  passed the full CI and a review, and a person merges it. Review
  findings are fixed before the merge, sometimes by hand, or the pull
  request is closed. They are also recorded per pull request
  (`swarm wave review-record`).
- **Scale (2026-12-22).** In the 30 days before this date, 415 pull requests
  were merged into main. 189 of them came from swarm waves (single waves and
  bundles of waves), and they carried about 60 % of the added lines,
  counting tests and data. The others were written by people or by an
  interactive agent session. The CI suite collects about 69,000 tests.

How the operators run waves well is described in
[`docs/SWARM_PRACTICE.md`](docs/SWARM_PRACTICE.md), and what the tick does
when a member fails is described in
[`docs/SWARM_FAULT_MATRIX.md`](docs/SWARM_FAULT_MATRIX.md).

### Tools, MCP and safety

- **Built-in tools**: read/edit/write files, grep, bash with long-running background jobs (isolation as below), code navigation, test runner, notebooks, documents and spreadsheets, web search and fetch, task tracking, scheduling, git worktrees, delegation, plus DELFIN-specific calculation and manual search.
- **MCP (Model Context Protocol)**: connect external MCP servers over stdio or Streamable HTTP — their tools, resources and prompts join the agent's surface (configured in `~/.delfin/mcp_servers.json`). A tool reached through MCP runs in a process DELFIN did not launch a command line for, so the shell sandbox is not around it: give a stdio server `"roots": [...]` (read-write) or `"read_roots": [...]` (read-only) and it starts inside a namespace holding only those paths. Stdio servers that declare neither run uncontained, and the startup banner, `/mcp` and `delfin-agent doctor` all say so. DELFIN's own servers can take their roots from your settings instead — `agent.mcp_isolation: "builtin"` binds the calculations, office, workspace and state folders read-write and the archive and runtime trees read-only; it is off by default because the roots are inferred.
- **Shell isolation**: every shell command passes the permission gate first, then runs under the first layer that works on the host — bubblewrap, else Landlock (both Linux), else Seatbelt (macOS). Under these layers writes are confined to the workspace roots, credential directories (`~/.ssh`, `~/.aws`, `~/.gnupg`, …) are unreadable, and terminal and SSH-agent sockets are not reachable. The network goes only through an egress proxy with a domain allow-list under bubblewrap, Seatbelt, and Landlock with seccomp user notification, apart from direct TCP to the hosts a non-HTTP protocol needs (the SLURM controller, SSH git remotes on allowed hosts, licence servers); Landlock without seccomp user notification restricts TCP by port only (ABI 4) or not at all (older ABI). Where no layer works (for example on Linux with neither bubblewrap nor Landlock) a command is **not confined**: the gate's reading of its text is the only check, and the start banner and `/status` say `NOT isolated`. An attended session then still runs commands (those off the auto-allow list are asked), `bypassPermissions` starts in `default` instead, with a notice, attended or not, and a locked session or `--isolate` refuses each command unless you approve that one command unconfined. `delfin-agent capabilities` prints which layer holds on the current host; the guarantees per host are in [docs/SECURITY_MODEL.md](docs/SECURITY_MODEL.md#what-each-layer-guarantees-on-which-host). `--no-isolate` turns isolation off.
- **Dashboard CLI-backend runner**: the dashboard's approval of a CLI-backend `Bash` call goes through a separate runner (`delfin/agent/sandbox.py`, `DELFIN_AGENT_SANDBOX={auto,bwrap,firejail,allowlist,off}`). `auto` uses bubblewrap or firejail where available, else `allowlist`. `allowlist` is a command allow-list, not a sandbox: it admits `python`, `awk`, `sed`, `find` and `tee`, which can run any program; `git` and `pip` pass only with a read-only sub-command, in every spelling (`pip3`, `python -m pip`), and `env`, `nohup` and `xargs` are judged by the command they run. In that mode the command runs under Landlock (writes only in the repository) where the kernel has it, with the network denied unless `DELFIN_AGENT_SANDBOX_NETWORK=1`: fully where seccomp user notification exists (`net=off`), TCP only on Landlock ABI 4 (`net=off-tcp`), and not at all on older kernels (`net=open`). Where the kernel has no Landlock the command runs unconfined. The line printed for each approved command names what was applied (`mode=…, fs=…, net=…`) and what is missing.
- **Security model**: what the containment protects, against whom, what each layer guarantees on which host and the residual risks are in [docs/SECURITY_MODEL.md](docs/SECURITY_MODEL.md); vulnerabilities are reported privately as described in [SECURITY.md](SECURITY.md).
- **Permission modes**: `plan` (read-only) · `default` (destructive actions ask) · `diff_approval` (writes stage a diff for `/approve`) · `acceptEdits` (writes allowed, bash still asks) · `bypassPermissions` (no prompts; the deny lists and, where the host has one, the isolation layer still apply). Per-pattern allow-list rules can be remembered across sessions. Files that define the agent's own permissions always require confirmation, in every mode.
- **Workspace trust**: hook commands, MCP servers, skills and slash commands that come from a checked-out repository are ignored until you trust that directory (`/trust`). Its settings file is read without trust but can only tighten: a stricter default mode, deny patterns and write restrictions apply, while settings that widen access come from your own settings only.

### Slash commands

Built-in commands cover the session (`/help`, `/status`, `/cost`, `/context`, `/compact`, `/export`, `/undo`), the setup (`/model`, `/mode`, `/permissions`, `/effort`, `/doctor`, `/mcp`, `/trust`, `/tools`, `/agents`, `/skills`), the history (`/session`, `/rewind`, `/tasks`, `/memories`, `/plans`), pending changes (`/pending`, `/approve`, `/reject`) and the workspace (`/git`, `/bash`, `/jobs`). The dashboard adds direct control of DELFIN:

<!-- recipe: not-runnable — dashboard slash commands, not shell -->
```
/control key <key> <value>   — change a single CONTROL key
/orca set <param> <value>    — configure the ORCA Builder
/calc ls, /calc read, /calc info, /calc tree — browse calculations
/analyze energy, /analyze convergence, /analyze errors — analyse ORCA outputs
/recalc check-all, /recalc auto — smart recalculation
/submit, /cancel — job management (with confirmation)
```

Beyond those, a markdown file in `~/.delfin/commands/` or, once the directory is trusted, `<workspace>/.delfin/commands/` becomes a slash command of its own, and a skill (`~/.delfin/skills/<name>/SKILL.md`) can be invoked either by you or by the model. <!-- claim:readme.skills-shipped -->72 skills ship with DELFIN (`delfin/agent/pack/skills/`), among them `diagnose-failed-run`, `recalc-failed`, `tddft-excited-states`, `freq-thermochemistry`, `solvation-setup` and `tune-control`.<!-- /claim -->

### Memory and sessions

- **Persistent memory**: facts and preferences survive across sessions and are recalled by relevance (`/remember`, `/memories`, `/forget`). Memory is scoped by domain, so a preference recorded while coding does not surface in an office session.
- **Project instructions**: <!-- claim:agent.project-instructions -->a `DELFIN.md` or `AGENTS.md` in the project is loaded automatically.<!-- /claim -->
- **Long sessions**: token-aware compaction keeps long conversations coherent; `/compact` and `/context` expose the state.
- **Agent workspace**: `~/agent_workspace/` for uploaded reference files.
- **Cost tracking**: per-session token usage and cost in real time (local models are free).
- **Session persistence**: conversations are saved, restored, forked and exported as Markdown.

---

## 📋 CLI reference

### Running a workflow

- `delfin` — run the workflow in the current directory (needs `CONTROL.txt` and `input.txt`)
- `delfin /path/to/project` — run it in another directory
- `python -m delfin` — the same entry point

### Setup and configuration

- `delfin --define[=input.xyz] [--overwrite]` (short: `-D`) — create or update `CONTROL.txt`, optionally converting an XYZ to `input.txt`
- `delfin /path/to/project --define[=input.xyz]` — the same, in another workspace
- `delfin --control /path/to/CONTROL.txt` — run with a CONTROL file from elsewhere; it sets the workspace root
- `delfin --version` (short: `-V`)

### Diagnostics

- `delfin doctor [--json] [--scratch DIR]` — installation self-check: ORCA, xTB, OpenMPI, scratch directory, SLURM, API keys, documentation index. Runs no calculation and needs no network.
- `delfin qm_check [TOOLS…]` — how DELFIN resolves each QM binary
- `delfin qm_run TOOL [--cwd DIR] [--capture] -- ARGS` — run one QM tool through DELFIN's resolver
- `delfin mlp_check` — ML-potential backends, PyTorch and CUDA
- `delfin analysis_check` — Multiwfn, CENSO, ANMR, morfeus
- `delfin csp_check` — Genarris availability

### Installing and updating tools

`delfin tools` is a short front end to `delfin/installer.py` — the list of
what DELFIN can install and the place most installs go through (`python -m
delfin.installer` does the same). The analysis-package buttons of the
dashboard's Settings tab (CENSO, cclib, morfeus, nglview, Packmol, xtb-python)
and the structure editor's xtb download still call pip, conda or the QM-tools
script directly. Output and exit codes are the installer's.
ORCA is licensed: `delfin tools list` reports whether it was found, and it is
never installed.

- `delfin tools list` — every installable tool, by group, and whether ORCA was found
- `delfin tools update [TOOL…]` — update the named tools, or every installed one
- `delfin tools install TOOL…` — install these tools
- `delfin tools repair [TOOL…]` — check the named tools, or every installed one, and fix what is broken
- `delfin tools profile NAME` — the tools a profile (core, standard, all) installs

### Execution control

- `delfin --recalc` — re-parse existing results and restart only what is missing, incomplete or has a changed input
- `delfin WORKSPACE --recalc --occupier-override STAGE=INDEX` — force an OCCUPIER index for a stage during a recalc
- `delfin --report` — recompute redox potentials from existing outputs (bare: text; `--report docx` for Word)
- `delfin --imag` — eliminate imaginary modes from existing ORCA results and regenerate the summary
- `delfin run_orca [file.inp] [-i FILE] [-o FILE]` — run a single ORCA input through DELFIN's runner
- `delfin stop --workspace PATH [--signal INT|TERM|KILL] [--dry-run] [--cleanup] [--wait-seconds S]` — stop running DELFIN processes for a workspace

### Cleanup and maintenance

- `delfin --no-cleanup` — keep temporary files and scratch folders after the run
- `delfin --cleanup` (short: `-C`) — remove intermediates and exit
- `delfin cleanup [--dry-run] [--workspace PATH] [--scratch PATH]` — fine control over workspace and scratch cleanup
- `delfin cleanup --orca` — stop running ORCA jobs and purge ORCA scratch; the OCCUPIER stage folders are kept as resume state
- `delfin --purge` — remove everything in the workspace except `CONTROL.txt` and the input file, after confirmation

### Export and reporting

- `delfin --json [--json-output FILE]` — collect results into `DELFIN_Data.json`
- `delfin --report docx` — Word report with embedded plots
- `delfin --afp [--afp-fwhm NM]` — AFP spectrum plot from existing ESD results (default FWHM 50 nm)

### Specialised workflows

- `delfin co2 [--define] [--recalc] [--charge N] [--multiplicity M] [--solvent S] [--metal M] [--broken_sym B]` — CO₂ coordinator
- `delfin tadf_xtb …` — xTB/sTDA TADF screening batch runner (`--smiles`, `--xyz-file`, `--crest`, `--goat`, `--t1-opt`, `--pal`, `--parallel-jobs`)
- `delfin hyperpol` / `delfin hyperpol_xtb …` — xTB-based hyperpolarizability batch runner

Excited-state dynamics has no subcommand of its own: set `ESD_modul=yes` in `CONTROL.txt` and run `delfin`.

### Companion commands

| Command | What it does |
|---------|--------------|
| `delfin-voila` | Launch the dashboard as a standalone web app |
| `delfin-agent` | The AI agent in the terminal (`chat`, `run`, `init`, `doctor`, `session`, `approvals`, `scheduler`, …) |
| `delfin-manta` | MANTA: the isomer–conformer ensemble of a metal SMILES |
| `delfin-build [input.txt]` | Build metal complexes stepwise from SMILES using ORCA's `%DOCKER` (`--goat`, `--no-ligand-goat`, `--dry-run`, …) |
| `delfin-fukui` | Atomic Fukui indices from three ORCA single points |
| `delfin-step` | Run one registered tool step (`--list`, `--describe`, `--slurm`) |
| `delfin-pipeline` | Run a declarative YAML pipeline (`--param`, `--scheduled`, `--dry-run`) |
| `delfin-app` | Application registry: `list`, `template`, `run <keyfile>`, `describe` |
| `delfin-json <project_dir>` | Collect project outputs into JSON (`-o FILE`) |
| `delfin_ESD output.out` | UV-Vis spectrum report from an ORCA output |
| `delfin_IR output.out` | IR spectrum report from an ORCA frequency output |
| `delfin_NMR output.out` | ¹H NMR spectrum report from an ORCA NMR output |
| `delfin-docs-index` | Build the documentation search index from `literature/` |
| `delfin-docs-server` · `delfin-ops-server` · `delfin-tools-server` | The three MCP servers |

---

## 🏗️ Architecture

### Package layout

<!-- recipe: not-runnable — directory tree, not code -->
```
delfin/
  cli.py                   # command-line entry point and subcommand dispatch
  cli_helpers.py           # the top-level argument parser
  api.py                   # programmatic API for notebooks and workflow engines
  config.py                # CONTROL.txt parsing, aliases and defaults
  define.py                # the CONTROL.txt template (every key and its default)
  calculators.py           # unified ASE calculator factory (34 backends)

  # ── Orchestration ──
  workflows/               # where the workflow logic lives
    pipeline.py            # high-level orchestration (classic / manually / OCCUPIER)
    engine/                # classic.py, occupier.py, scheduler.py
    scheduling/            # manager.py (global job manager), pool.py, priority.py
    contrib/               # co2, esd, hyperpol, imag, occupier, tadf_xtb workflows
    registry.py, types.py

  # ── Core workflows ──
  occupier.py              # OCCUPIER sequence execution and summary
  occupier_auto.py         # adaptive sequence rules and populated-state branching
  bs_evolution.py          # broken-symmetry evolution along the OCCUPIER tree
  esd_module.py            # excited-state dynamics (ISC / IC / fluorescence / phosphorescence)
  esd_input_generator.py   # ORCA input builders for ESD states
  stability_constant.py    # Born-Haber cycle, log K
  tadf_xtb.py              # TADF screening via xTB/sTDA
  hyperpol.py              # hyperpolarizability (NLO)
  fukui.py, cli_fukui.py   # atomic Fukui indices
  xtb_crest.py             # xTB / GOAT / CREST / ALPB solvation workflows
  imag.py, cli_imag.py     # imaginary-frequency elimination
  co2/                     # CO2 coordinator
  analysis/                # results overview: per-stage tables, SMILES and exports
  gibbs_profile/           # Gibbs free-energy profile from finished outputs (dG, span, selectivity)

  # ── Structure generation ──
  manta/                   # the coordination-structure engine (~140 modules)
  weddell/                 # the structure judge (WEDDELL): realism, completeness, crystal-anchored checks
  crystaltables/           # the crystal-tables folder (MANTA, WEDDELL, ranking) and the COD ranking table
  cluster_bench/           # batch construction runs on a Slurm cluster
  cli_manta.py             # the delfin-manta CLI
  smiles_converter.py      # SMILES→3D entry points, orchestrates delfin.manta
  guppy_sampling.py        # multi-start sampling, ranking and refinement funnel
  build_up_complex.py      # stepwise metal-complex assembly (ORCA %DOCKER)
  class_modules/           # chemistry-domain SMILES→XYZ specialists
  fffree/                  # force-field-free aromatic bond targets (vendored data)
  topology_hard_gate.py    # optional SMILES-vs-XYZ topology gate
  ml_train/                # build, train and evaluate chemistry models
  ontology/                # typed, domain-neutral core (units, PROV, rules) + domain packs

  # ── ORCA and recovery ──
  orca.py                  # running ORCA, retries
  orca_recovery.py         # error detection and input repair
  orca_knowledge/          # ORCA knowledge cards, checked before they are used
  common/orca_input.py     # reading and writing ORCA inputs

  # ── Recalculation ──
  smart_recalc.py          # fingerprints: what may be skipped
  recalc_control.py        # what a CONTROL edit invalidates

  # ── Resource management and clusters ──
  cluster_utils.py         # SLURM / PBS / LSF resource detection
  remote/                  # DELFIN on HPC clusters driven from a PC (ctun)
  slurm_submit.py, scheduler_profiles.py, submit_templates/
  ssh_transfer_jobs.py, remote_archive.py, quota.py
  runtime_setup.py         # auto-detection of external programs

  # ── Tool integrations ──
  tools/                   # step and pipeline system, 72 step adapters, mcp_server.py
  mlp_tools/               # ML potentials (ANI-2x, MACE, CHGNet, M3GNet, …)
  ai_tools/                # AI/ML tool registry (25 tools across 9 categories)
  analysis_tools/          # cclib, Packmol, Multiwfn, CENSO, morfeus wrappers
  csp_tools/               # crystal structure generation (Genarris)
  qm_tools/                # external QM binary management

  # ── Interfaces ──
  dashboard/               # the browser dashboard (Voila / JupyterLab)
  agent/                   # the AI agent (engine, clients, tools, sandbox, memory)
  doc_server/              # MCP documentation server
  ops_server/              # MCP operations server
  lab/                     # lab device control behind a deterministic safety kernel
  messenger/               # SimpleX rooms, one per session, plus a shared forum
  watchpost/               # read-only look-out over the user's own account
  chemdarwin/              # the molecule-GA foundations
  installers/              # install_delfin.sh
  logo/                    # the README logo/gif, and the script that builds them
  reporting/               # DOCX, JSON and text reports
  common/                  # logging, paths, ORCA block assembly
```

`delfin/pipeline.py`, `global_manager.py`, `global_scheduler.py`, `dynamic_pool.py`, `job_priority.py` and `parallel_*.py` still exist as backward-compatible shims that re-export from `delfin/workflows/`.

### Global resource management

DELFIN coordinates all computational work through a global job-manager singleton:

* **Single source of truth** — PAL is read once from `CONTROL.txt` and managed centrally
* **Automatic PAL splitting** — parallel oxidation and reduction workflows share cores (PAL=12 → 6+6)
* **Thread-safe execution** — a shared resource pool prevents race conditions
* **OCCUPIER stages** — run inside the main process under the same manager, so they draw on the same core pool

### Tool integration pattern

1. **Lazy loading** — availability is checked with `importlib.util.find_spec()`; nothing is imported until used
2. **Per-tool install** — individual Install/Update buttons in the dashboard's Settings tab
3. **Auto-detection** — `shutil.which()` for binaries, compatible with cluster module systems
4. **Unified interface** — the calculator backends all return standard ASE `Calculator` objects

### Automatic error recovery

ORCA failures are detected and repaired automatically, continuing from the last `.gbw` and geometry:

<!-- recipe: not-runnable — prose diagram of the recovery loop, not a command -->
```
ORCA fails → detect the error type → modify the input → continue from the last .gbw and xyz → retry
```

| Error | Automatic fix |
|-------|---------------|
| **SCF not converged** | SlowConv → VerySlowConv + KDIIS |
| **TRAH segfault** | NoAutoTRAH |
| **Geometry not converged** | Smaller trust radius → looser criteria |
| **MPI crashes** | Fewer cores |
| **Memory errors** | Lower maxcore and PAL |
| **Transient system errors** | Exponential backoff |

Enable it with `enable_auto_recovery=yes`; `max_recovery_attempts` (default 3) bounds the attempts per error type. See **[docs/RETRY_LOGIC.md](docs/RETRY_LOGIC.md)** for the complete guide.

---

## 🔌 External programs

DELFIN finds the 90+ supported programs by itself, in two ways: external binaries are looked for on `PATH`, through the module system and in the usual HPC directories — so `module load gaussian/16` is all it takes — and Python packages are recognised by probing whether they import. Programs that cannot be pip-installed — ORCA, Gaussian, VASP, TURBOMOLE, Multiwfn and other licensed or externally managed software — are detected and reported, never installed.

Install and update buttons for the pip-installable integrations are in the dashboard under `Settings → Tool Installation`.

Of the AI/ML tools listed below, DELFIN detects and installs all of them, and **architector**, **molSimplify** and **epic-MACE** are additionally wired into structure generation (epic-MACE in an environment of its own); the others are made available for you to use, not called by a DELFIN workflow.

<details>
<summary><b>Linked overview of supported tools</b></summary>

**ML Potentials (8):**
[ANI-2x](https://github.com/aiqm/torchani),
[AIMNet2](https://github.com/isayevlab/AIMNet2),
[MACE-OFF](https://github.com/ACEsuit/mace),
[CHGNet](https://github.com/CederGroupHub/chgnet),
[M3GNet/MatGL](https://github.com/materialyzeai/matgl),
[SchNetPack](https://github.com/atomistic-machine-learning/schnetpack),
[NequIP/Allegro](https://github.com/mir-group/nequip),
[ALIGNN](https://github.com/usnistgov/alignn)

**QM Programs — Ab initio / DFT (11):**
[ORCA](https://orcaforum.kofo.mpg.de/app.php/portal),
[Gaussian (g16/g09)](https://gaussian.com/),
[TURBOMOLE](https://www.turbomole.org/),
[NWChem](https://www.nwchem-sw.org/),
[Q-Chem](https://www.q-chem.com/),
[GAMESS](https://www.msg.chem.iastate.edu/GAMESS/),
[Molpro](https://www.molpro.net/),
[Dalton](https://daltonprogram.org/),
[Psi4](https://psicode.org/),
[CFOUR](https://cfour.uni-mainz.de/),
[MRCC](https://www.mrcc.hu/)

**QM Programs — Periodic / Solid State (11):**
[VASP](https://www.vasp.at/),
[Quantum ESPRESSO](https://www.quantum-espresso.org/),
[CP2K](https://www.cp2k.org/),
[FHI-aims](https://fhi-aims.org/),
[CRYSTAL](https://www.crystal.unito.it/),
[SIESTA](https://siesta-project.org/),
[GPAW](https://gpaw.readthedocs.io/),
[FLEUR](https://www.flapw.de/),
[WIEN2k](https://www.tuwien.at/en/tch/tc/home-of-wien2k),
[Elk](https://elk.sourceforge.io/),
[ABINIT](https://www.abinit.org/)

**QM Programs — Multireference (3):**
[OpenMolcas](https://openmolcas.org/),
[BAGEL](https://nubakery.org/),
[Columbus](https://www.univie.ac.at/columbus/)

**Semi-empirical & Workflow Helpers (8):**
[xTB](https://github.com/grimme-lab/xtb),
[CREST](https://github.com/crest-lab/crest),
[MOPAC](https://openmopac.net/),
[Sparrow](https://scine.ethz.ch/download/sparrow),
[DFTB+](https://dftbplus.org/),
[xTB4STDA](https://github.com/grimme-lab/xtb4stda),
[sTDA](https://github.com/grimme-lab/std2),
[sTD2](https://github.com/grimme-lab/std2)

**MD Engines (5):**
[GROMACS](https://www.gromacs.org/),
[LAMMPS](https://www.lammps.org/),
[AMBER](https://ambermd.org/),
[NAMD](https://www.ks.uiuc.edu/Research/namd/),
[OpenMM](https://openmm.org/)

**AI/ML — Foundation Models (3):**
[MoLFormer](https://github.com/IBM/molformer),
[Uni-Mol](https://github.com/deepmodeling/Uni-Mol),
[ChemBERTa](https://huggingface.co/seyonec/ChemBERTa-zinc-base-v1)

**AI/ML — Generative (2):**
[REINVENT4](https://github.com/MolecularAI/REINVENT4),
[SyntheMol](https://github.com/swansonk14/SyntheMol)

**AI/ML — Conformers (2):**
[GeoMol](https://github.com/PattanaikL/GeoMol),
[torsional-diffusion](https://github.com/gcorso/torsional-diffusion)

**AI/ML — Crystal Generation (2):**
[MatterGen](https://github.com/microsoft/mattergen),
[CDVAE](https://github.com/txie-93/cdvae)

**AI/ML — Retrosynthesis (3):**
[AiZynthFinder](https://github.com/MolecularAI/aizynthfinder),
[RXNMapper](https://github.com/rxn4chemistry/rxnmapper),
[LocalRetro](https://github.com/kaist-amsg/LocalRetro)

**AI/ML — Screening / ADMET (2):**
[DeepChem](https://deepchem.io/),
[ADMETlab](https://admetlab3.scbdd.com/)

**AI/ML — Metal Complex ML (6):**
[molSimplify](https://molsimplify.mit.edu/),
[architector](https://github.com/lanl/Architector),
[epic-MACE](https://github.com/EPiCs-group/epic-mace),
[rxembed](https://github.com/aligfellow/rxembed),
[Molassembler](https://github.com/qcscine/molassembler),
[MetalloGen](https://github.com/kyunghoonlee777/MetalloGen)

**Analysis / Post-Processing (15):**
[cclib](https://cclib.github.io/),
[Multiwfn](http://sobereva.com/multiwfn/),
[CENSO](https://github.com/grimme-lab/CENSO),
[ANMR](https://xtb-docs.readthedocs.io/en/latest/CENSO_docs/censo_nmr.html),
[c2anmr](https://xtb-docs.readthedocs.io/en/latest/CENSO_docs/censo_nmr.html),
[nmrplot](https://xtb-docs.readthedocs.io/en/latest/CENSO_docs/censo_nmr.html),
[morfeus](https://github.com/digital-chemistry-laboratory/morfeus),
[nglview](https://github.com/nglviewer/nglview),
[Packmol](https://m3g.github.io/packmol/userguide.shtml),
[NBO](https://nbo6.chem.wisc.edu/),
[AIMAll](https://aim.tkgristmill.com/),
[critic2](https://aoterodelaroza.github.io/),
[Chargemol](https://sourceforge.net/projects/ddec/),
[LOBSTER](http://www.cohp.de/),
[phonopy](https://phonopy.github.io/phonopy/)

**Wrapper Libraries (5):**
[ASE](https://ase-lib.org/),
[pymatgen](https://pymatgen.org/),
[QCEngine](https://github.com/MolSSI/QCEngine),
[MDAnalysis](https://www.mdanalysis.org/),
[pymolpro](https://github.com/molpro/pymolpro)

**Visualization (6):**
[plotly](https://plotly.com/python/),
[VMD](https://www.ks.uiuc.edu/Research/vmd/),
[Avogadro](https://avogadro.cc/),
[Jmol](https://jmol.sourceforge.net/),
[ChimeraX](https://www.cgl.ucsf.edu/chimerax/),
[IQmol](https://www.iqmol.org/index.html)

**Python-Only Backends (2):**
[PySCF](https://pyscf.org/),
[PLAMS](https://www.scm.com/doc/plams/)

**Crystal Structure Prediction (1):**
[Genarris](https://github.com/Yi5817/Genarris)

</details>

---

## 🖥️ Cluster and HPC

* **Backends:** local execution, SLURM, SSH-based remote transfer
* **Automatic resource detection:** CPUs and memory on SLURM/PBS/LSF
* **Site profiles:** module names, node sizes and partitions per site, with automatic detection of the login node
* **Node-local staging:** the virtual environment is staged onto node-local disk by default so Python does not start off a network home; ORCA and OpenMPI are staged as well where `DELFIN_STAGE_ORCA=1` (set by the `bwunicluster3` site profile)
* **Scratch directory:** `DELFIN_SCRATCH=/path/to/scratch`
* **Queue insight:** partitions, pending reasons, fairshare and account limits in the Job Status tab
* **Logging:** `delfin_run.log` per workspace, `occupier.log` per subprocess

**Cluster templates:** see `examples/` for SLURM, PBS and LSF submit scripts.

---

## 🩺 Troubleshooting

* **`CONTROL.txt` not found** — create it with `delfin --define` (or copy your own).
* **Input file not found** — run `delfin --define=your.xyz` to convert an XYZ.
* **ORCA not found** — check that `orca` is on your PATH (`which orca`), then `delfin doctor`.
* **CREST/xTB tools missing** — install them and add them to PATH, or disable the corresponding flags in `CONTROL.txt`.
* **Optional tool not detected** — check the dashboard's Settings tab, or run `delfin doctor` (and `delfin qm_check`, `delfin mlp_check`, `delfin analysis_check` for the specific families).
* **A SMILES run stops immediately** — `smiles_converter` must be set to `AUTO`, `BEST`, `QUICK`, `NORMAL`, `MANTA`, `ARCHITECTOR`, `MOLSIMPLIFY`, `MACE`, `RXEMBED`, `MOLASSEMBLER`, `METALLOGEN` or `MECOBI`.

---

## 🛠️ Development

* CLI entry points are defined in `pyproject.toml`
* Development install: `pip install -e ".[full,dev]"` (chemistry + agent + docs; the suite runs the construction)
* Run the fast test suite: `pytest -m "not slow"`
* Lint as CI does: `ruff check delfin/ tests/ --select F821,F811,F601,F402,F823` (part of `delfin-dev precheck`); `black` is configured in `pyproject.toml` but not enforced
* Build a wheel: `pip wheel .`

Contributions are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md). Security problems are reported privately, not as issues — see [SECURITY.md](SECURITY.md).

---

## References

The generic references for ORCA, xTB and CREST are:

- Frank Neese. The ORCA program system. *Wiley Interdiscip. Rev. Comput. Mol. Sci.*, 2(1):73–78, 2012. doi:<https://doi.wiley.com/10.1002/wcms.81>.
- Frank Neese. Software update: the ORCA program system, version 4.0. *Wiley Interdiscip. Rev. Comput. Mol. Sci.*, 8(1):e1327, 2018. doi:<https://doi.wiley.com/10.1002/wcms.1327>.
- Frank Neese, Frank Wennmohs, Ute Becker, and Christoph Riplinger. The ORCA quantum chemistry program package. *J. Chem. Phys.*, 152(22):224108, 2020. doi:<https://aip.scitation.org/doi/10.1063/5.0004608>.
- Christoph Bannwarth, Erik Caldeweyher, Sebastian Ehlert, Andreas Hansen, Philipp Pracht, Jan Seibert, Sebastian Spicher, and Stefan Grimme. Extended tight-binding quantum chemistry methods. *WIREs Comput. Mol. Sci.*, 11:e1493, 2021. doi:<https://doi.org/10.1002/wcms.1493>. *(xTB & GFN methods)*
- Philipp Pracht, Stefan Grimme, Christoph Bannwarth, Florian Bohle, Sebastian Ehlert, Gunnar Feldmann, Jan Gorges, Max Müller, Timo Neudecker, Christoph Plett, Sebastian Spicher, Pascal Steinbach, Piotr A. Wesołowski, and Fabian Zeller. CREST — A program for the exploration of low-energy molecular chemical space. *J. Chem. Phys.*, 160:114110, 2024. doi:<https://doi.org/10.1063/5.0197592>. *(CREST)*

Please always check the output files — at the end you will find a list of relevant papers for the calculations. Kindly cite them. Please do not only cite the generic references above, but also the
[original papers](https://www.faccts.de/docs/orca/6.0/manual/contents/public.html) that report the development and ORCA implementation of the methods DELFIN has used. The publications that describe the functionality implemented in ORCA are given in the manual.

---

# Dependencies and Legal Notice

**DISCLAIMER: DELFIN is an agentic workflow framework that interfaces with external quantum chemistry software. Users are responsible for obtaining proper licenses for all required software.**

## ORCA Requirements
To use DELFIN, you must be authorized to use ORCA 6.1.1. You can download the latest version of ORCA here:
https://orcaforum.kofo.mpg.de/app.php/portal

***IMPORTANT: ORCA 6.1.1 requires a valid license and registration. Academic users can obtain free access, but commercial use requires a commercial license. Please carefully review and comply with ORCA's license terms before use.***
https://www.faccts.de/

**ORCA License Requirements:**
- Academic use: Free after registration and license agreement
- Commercial use: Requires commercial license
- Users must register and agree to license terms before downloading
- Redistribution of ORCA is prohibited
- Each user must obtain their own license
- DELFIN does not include or distribute ORCA
- ORCA is proprietary software, developed at the Max-Planck-Institut für Kohlenforschung (Max Planck Institute for Coal Research) together with FACCTs GmbH (ORCA 6.1 manual, title page); its terms are those of the ORCA End User License Agreement
- End users must comply with ORCA's terms of service and usage restrictions
- DELFIN authors are not affiliated with or endorsed by the ORCA development team

## xTB Requirements
***xTB is free software under the GNU Lesser General Public License, version 3 or later (LGPL-3.0-or-later).***
The code and license are available here: https://github.com/grimme-lab/xtb (files `COPYING` and `COPYING.LESSER`)
- The LGPL places no restriction on academic or commercial use; its conditions apply to modifying and redistributing xTB
- DELFIN does not include or distribute xTB: it uses an xtb found on `PATH`, or `delfin/qm_tools/install_qm_tools.sh` installs one from conda-forge

## CREST Requirements
***CREST is free software under the GNU Lesser General Public License, version 3 or later (LGPL-3.0-or-later).***
The code and license are available here: https://github.com/crest-lab/crest (files `COPYING` and `COPYING.LESSER`)
- The LGPL places no restriction on academic or commercial use; its conditions apply to modifying and redistributing CREST
- DELFIN does not include or distribute CREST: it uses a crest found on `PATH`, or `install_qm_tools.sh` installs one from conda-forge

## Other programs the installers download
`install_qm_tools.sh` and the terminal-window setup can also fetch xtb4stda and stda, std2, DFTB+ (LGPL-3.0-or-later), g-xTB (GPL-3.0), MOPAC (Apache-2.0) and Bun (MIT, with JavaScriptCore under LGPL-2.0) from their upstream. None of them is part of a DELFIN wheel or sdist. Their licences, and the notices of the code DELFIN does ship from other authors (3Dmol.js, the OpenTUI patches), are listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Whoever redistributes a prepared installation that contains these programs (a container image, an environment archive, a cluster module) conveys them under their own licences.

## Python dependencies with copyleft licences
- **Open Babel** (`openbabel-wheel`, part of the `[chem]` and `[full]` extras) is licensed GPL-2.0-only. That does not restrict your own installation. It does mean that a bundle shipping DELFIN together with Open Babel (a container image, an environment archive, a cluster module) cannot meet both licences at once, so such a bundle should not be redistributed; let the target environment install Open Babel itself.
- **PyMuPDF** is licensed AGPL-3.0 (or commercially by Artifex) and is therefore not installed by default. The file browser's PDF viewer, OCR page images and PDF previews in the chat need it: `pip install "delfin-complat[pdf]"`. Without it the viewer and the OCR check say that PyMuPDF is missing and a chat card shows the file without a preview; PDF text, forms and merging keep working through pypdf.
- The full list, with the reasoning, is in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) section 3.

**Legal Notice:** DELFIN itself is licensed under LGPL-3.0-or-later, but this does not grant any rights to use ORCA, xTB, CREST or any other external program. Users must comply with the individual license terms of each external software package.

## Warranty and Liability
DELFIN is provided "AS IS" without warranty of any kind. The authors disclaim all warranties, express or implied, including but not limited to implied warranties of merchantability and fitness for a particular purpose. In no event shall the authors be liable for any damages arising from the use of this software.

---

## Please cite

If you use DELFIN in a scientific publication, please cite the article and the software version you used. The same metadata are in [CITATION.cff](CITATION.cff).

- Hartmann, M.; Schoenle, F.; Wagner, J.; Herrmann, D.; Hodapp, P.; Jung, N.; Bräse, S. (2025). *DELFIN: Automated DFT-based prediction of preferred spin states and corresponding redox potentials*. ChemRxiv (preprint). https://doi.org/10.26434/chemrxiv-2025-4c256 · [article page](https://www.cambridge.org/engage/chemrxiv/article-details/68fa0e233e6156d3be78797a)
- Hartmann, M. (2026). *DELFIN: Automated prediction of preferred spin states and associated redox potentials* (v1.4.0). Zenodo. https://doi.org/10.5281/zenodo.17208144

The concept DOI [10.5281/zenodo.17208144](https://doi.org/10.5281/zenodo.17208144) stands for all versions and resolves to the latest; each release has its own version DOI on Zenodo.

### BibTeX
```bibtex
@article{hartmann2025chemrxiv,
  author  = {Hartmann, Maximilian and Schoenle, Fabian and Wagner, Jérome and Herrmann, David and Hodapp, Patrick and Jung, Nicole and Bräse, Stefan},
  title   = {DELFIN: Automated DFT-based prediction of preferred spin states and corresponding redox potentials},
  journal = {ChemRxiv},
  year    = {2025},
  doi     = {10.26434/chemrxiv-2025-4c256},
  url     = {https://www.cambridge.org/engage/chemrxiv/article-details/68fa0e233e6156d3be78797a}
}

@software{hartmann2026delfin,
  author    = {Hartmann, Maximilian},
  title     = {DELFIN: Automated prediction of preferred spin states and associated redox potentials},
  version   = {1.4.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.17208144},
  url       = {https://doi.org/10.5281/zenodo.17208144}
}
```

---

## License

This project is licensed under the GNU Lesser General Public License v3.0 or later (LGPL-3.0-or-later).

The licence notice is in [LICENSE](LICENSE). The full text of the GNU Lesser General Public License version 3 is in [COPYING.LESSER](COPYING.LESSER); it supplements the GNU General Public License version 3, whose full text is in [COPYING](COPYING). <!-- claim:licence.texts-in-every-wheel -->Both files are also inside every wheel (`*.dist-info/licenses/`) and sdist.<!-- /claim --> The texts are also published at <https://www.gnu.org/licenses/>.

Non-binding citation request:
If you use this software in research, please cite the associated paper (see [CITATION.cff](./CITATION.cff)).
