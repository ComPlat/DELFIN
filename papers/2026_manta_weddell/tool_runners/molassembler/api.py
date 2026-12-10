"""api.py -- list Molassembler's public names relevant to stereoisomer enumeration and conformer generation."""
import scine_molassembler as masm

for name in sorted(dir(masm)):
    if not name.startswith("_"):
        print(name)
print("--- dg:", [n for n in dir(masm.dg) if not n.startswith("_")])
print("--- Molecule:", [n for n in dir(masm.Molecule) if not n.startswith("_")])
print("--- AtomStereopermutator:", [n for n in dir(masm.AtomStereopermutator) if not n.startswith("_")])
print("--- dg.generate_random_ensemble doc:", masm.dg.generate_random_ensemble.__doc__[:900])
