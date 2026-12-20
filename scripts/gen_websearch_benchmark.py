#!/usr/bin/env python3
"""Generate tests/fixtures/websearch_passage_benchmark.json (committed output).

The benchmark the package's acceptance (c) asks for: >= 20 research questions
with known answer passages, offline, no network in CI. Each item is one
question, the page that answers it, the four distractor pages a search would
also return (same topic words, no answer), and the short snippet the engine
would have returned on the base.

Answer sentences are DELFIN-domain facts phrased once; the answer_key is a
string that occurs in EXACTLY one page of the corpus, so "the answer passage
is in the returned text" is a mechanical check, not a judgement. Distractor
pages come from the same domain -- overlapping method vocabulary, no answer,
engine snippets that paraphrase without ever quoting the key.

Regeneration: python scripts/gen_websearch_benchmark.py  (deterministic)
"""
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / \
    "websearch_passage_benchmark.json"

#: (id, question, url slug, answer sentence, [distractor sentences for THIS
#: page], engine snippet). The distractor PAGES come from other items.
ITEMS = [
    ("b01", "What IPEA shift default causes error in transition-metal spin-state splittings?",
     "ipea", "The default IPEA shift of 0.25 hartree over-stabilises high-spin states by about two kcal per mole.",
     ["State averaging keeps the orbitals balanced between the roots.",
      "The active space should cover the metal d shell and the ligand orbitals."],
     "Spin-state splittings are hard for DFT."),
    ("b02", "How many cores should an ORCA DLPNO-CCSD(T) job of 40 atoms get?",
     "dlpno-cores", "A DLPNO-CCSD(T) run of a 40-atom system is content with 16 cores; more cores leave the pair lists idle.",
     ["The local correlation approximation makes coupled cluster tractable for large molecules.",
      "The default thresholds can be tightened to TightPNO for reaction barriers."],
     "DLPNO-CCSD(T) scales near-linearly with system size."),
    ("b03", "Which CREST convergence criterion signals the conformer ensemble is finished?",
     "crest-conv", "CREST declares the ensemble converged when the confidence of the free-energy ranking passes 0.9.",
     ["The metadynamics bias fills the explored regions of the surface.",
      "Conformers are clustered by RMSD before the final reweighting."],
     "CREST samples conformers with metadynamics."),
    ("b04", "What is the recommended way to converge a two-state SCF that oscillates?",
     "scf-osc", "For an oscillating two-state SCF the SMEQ4 damping in ORCA usually settles it where level shifting alone fails.",
     ["DIIS accelerates the early iterations but can oscillate near convergence.",
      "A tighter damping constant slows the cycle down without fixing the cause."],
     "SCF convergence problems are common in open shells."),
    ("b05", "Which frequency-scaling factor fixes the imaginary-frequency problem for dispersion in small basis sets?",
     "freq-scale", "Harmonic frequencies computed with D3 in small basis sets are commonly scaled by 0.96 to 0.98.",
     ["The zero-point correction changes relative energies by a few kcal per mole.",
      "Low modes below 100 per cm are treated with the quasi-RRHO model."],
     "Vibrational frequencies are systematically too high."),
    ("b06", "When should one switch from PBE0 to a range-separated functional for excitation energies?",
     "range-sep", "Charge-transfer excitations demand a range-separated functional such as wB97X-D because semilocal hybrids put them far too low.",
     ["The first singlet of a polyaromatic is usually well described by TD-DFT with PBE0.",
      "Rydberg states need diffuse functions in the basis more than a new functional."],
     "TD-DFT struggles with some excited states."),
    ("b07", "What does the T1 diagnostic threshold of DLPNO-CCSD(T) indicate?",
     "t1", "A T1 diagnostic above 0.02 flags multireference character that makes single-reference CCSD(T) energies untrustworthy.",
     ["The DLPNO thresholds control which pairs are treated explicitly.",
      "The extrapolation to the CBS limit uses two adjacent basis sets."],
     "CCSD(T) is the gold standard of quantum chemistry."),
    ("b08", "How does one correct basis-set superposition error in a binding-energy calculation?",
     "bsse", "The counterpoise correction removes basis-set superposition error by recomputing each monomer in the full dimer basis.",
     ["The binding energy is the complex minus the isolated monomers at the same geometry.",
      "Diffuse functions increase BSSE in anion complexes noticeably."],
     "Binding energies depend on the basis set."),
    ("b09", "Which xTB parameterisation should one use for a metal-organic framework with titanium?",
     "xtb-param", "GFN2-xTB covers the whole periodic table down to Z 86, including titanium in a framework.",
     ["GFN1 is faster but noticeably less reliable for geometries.",
      "The extended semiempirical exchange-correlation model fixes the old halogen problem."],
     "xTB methods are semiempirical and fast."),
    ("b10", "What wall time and memory can an NEVPT2(12,12) calculation of a nickel complex be given?",
     "nevpt2-cost", "An NEVPT2 with twelve active orbitals on nickel finishes in a few hours on 32 cores and stays under 64 GB.",
     ["The reference CASSCF drives the cost of the whole pipeline.",
      "IPEA-NEVPT2 and DO-NEVPT2 differ only slightly when the reference is balanced."],
     "NEVPT2 is a size-consistent multireference perturbation method."),
    ("b11", "How are transition states located when a scan leaves a shallow plateau?",
     "ts-plateau", "A relaxed scan plateau is best crossed with a transition-state optimisation constrained on the flat mode, then released.",
     ["Berny optimisers find first-order saddle points from a reasonable guess.",
      "The imaginary frequency of the located structure should be inspected visually."],
     "Finding a transition state needs a good starting guess."),
    ("b12", "What does an SCF that converges to a higher energy after a restart mean?",
     "scf-restart", "A restart that lands higher than the previous run has fallen into a different orbital occupation, not a numerically worse cycle.",
     ["Restart files store the density matrix and the Fock guess.",
      "Small energy shifts between restarts are numerical noise."],
     "SCF restarts should reproduce the previous energy."),
    ("b13", "Which basis set recovers core correlation economically for second-row elements?",
     "core-corr", "The def2-TZVPP-CV series adds the few tight functions needed for core correlation without the full cost of a quadruple zeta.",
     ["Core-valence separation splits the correlation energy cleanly by shell.",
      "cc-pV(Q+d)Z treats third-row d functions with care."],
     "Basis sets differ in how many shells they correlate."),
    ("b14", "Why must a periodic gamma-point calculation be checked against a supercell?",
     "gamma-check", "A gamma-point-only periodic result must be checked with a supercell because spurious self-interaction of the image charges survives at gamma.",
     ["Band structures need a k-path, not a single point.",
      "Hybrid functionals in periodic codes are dominated by the exact-exchange summation."],
     "Periodic DFT uses plane waves and k points."),
    ("b15", "What sign that a CASSCF active space is too small appears in the natural orbital occupations?",
     "no-occ", "Natural orbital occupations pinned at exactly 2.00 and 0.00 with no intermediate values mean the static correlation the space should hold sits elsewhere.",
     ["The active orbitals are usually localised before the state averaging.",
      "A balanced reference makes the following perturbation theory stable."],
     "CASSCF treats static correlation within the active space."),
    ("b16", "How is the solvation free energy separated from the cavitation term in CPCM?",
     "cpcm-split", "CPCM reports the electrostatic and cavitation contributions separately, so the cavity term can be inspected on its own.",
     ["The conductor-like screening model shields the solute with apparent surface charges.",
      "Nonequilibrium solvation splits fast and slow response for excited states."],
     "Continuum solvation models replace the solvent by a dielectric."),
    ("b17", "Which convergence tightening is needed for accurate NMR shieldings with PBE0?",
     "nmr-tight", "Gauge-including NMR shieldings need TightSCF and the Grid5 grid; the default grid shifts shieldings by tenths of an ppm.",
     ["TMS computed at the same level serves as the reference shift.",
      "Relativistic corrections matter for heavy-atom shieldings."],
     "NMR calculations are sensitive to the computational setup."),
    ("b18", "What does CREST do with conformers that differ only by a methyl rotation?",
     "crest-methyl", "Conformers separated only by a methyl rotation are pruned by rotational-symmetry detection before the ensemble is reweighted.",
     ["The conformer energies are reweighted by their degeneracy in the final table.",
      "Torsional angles define the sampling space of the metadynamics run."],
     "Rotamers multiply conformer counts quickly."),
    ("b19", "How should one treat the zero-point energy when comparing two minima with different frequencies?",
     "zpe-compare", "Comparing minima requires the ZPE-corrected free energy at the same temperature, not the bare electronic energies.",
     ["An imaginary frequency in the table invalidates the thermochemistry of that structure.",
      "Entropy dominates the free energy of association in solution."],
     "Free energies decide which minimum is preferred."),
    ("b20", "Which ORCA setting keeps a large parallel job from over-subscribing OpenMP threads?",
     "omp-pal", "The PAL and OMP settings must name the same core count, because an unset OMP_NUM_THREADS lets every MPI rank spawn full threads.",
     ["Shared-memory parallelism is used for the integral-direct steps.",
      "The DLPNO parallel implementation scales to a few hundred cores."],
     "Parallel ORCA jobs need core counts set correctly."),
]


def page(item, distractor_sentences, answer=None):
    _id, _q, slug, own_answer, _own, _snip = item
    answer = own_answer if answer is None else answer
    paras = "\n".join(
        f"<p>{s}</p>" for s in distractor_sentences)
    return f"""<html><head><title>Notes {slug}</title>
<script>var leak = "SCRIPT-LEAK";</script></head><body>
<nav><a href="/">Home</a> <a href="/login">Sign in</a> <a href="/sub">Subscribe</a>
<span>Cookies accepted</span></nav>
<article><h1>Notes: {slug}</h1>
{paras}
<p>{answer}</p>
<p>These notes are part of a longer methods collection and may omit context.</p>
</article>
<footer>Copyright. Terms. Advertise with us.</footer>
</body></html>"""


def main():
    corpus = []
    for i, item in enumerate(ITEMS):
        _id, q, slug, answer, own_distractors, snippet = item
        # Distractor pages: material from OTHER items (same shape, no answer).
        # Their own answer sentence is swapped out -- otherwise item A's
        # distractor would carry item B's answer, and "in exactly one page"
        # would not hold across the corpus.
        others = [ITEMS[j] for j in range(len(ITEMS)) if j != i][:4]
        distractor_pages = [
            {"url": f"https://notes.example/{o[2]}",
             "html": page(o, o[4], answer=(
                 "A note on the same topic, kept short and free of the "
                 "number the question asks about.")),
             "snippet": o[5],
             "answers": o[0]}
            for o in others]
        corpus.append({
            "id": _id,
            "question": q,
            "answer_key": answer,
            "url": f"https://notes.example/{slug}",
            "page_html": page(item, own_distractors),
            "snippet": snippet,
            "distractor_pages": distractor_pages,
        })
    OUT.write_text(json.dumps({"items": corpus}, indent=1) + "\n",
                   encoding="utf-8")
    print(f"{OUT}: {len(corpus)} items")
    # Self-check: each answer_key occurs in exactly one page of the corpus.
    for item in corpus:
        hits = [other["id"] for other in corpus
                if item["answer_key"] in other["page_html"]]
        hits += [other["id"] for other in corpus
                 for dp in other["distractor_pages"]
                 if item["answer_key"] in dp["html"]]
        assert hits == [item["id"]], (item["id"], hits)
    print("answer keys are unique across the corpus")


if __name__ == "__main__":
    main()
