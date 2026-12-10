"""sig.py -- print signatures."""
import scine_molassembler as masm
print(masm.dg.generate_ensemble.__doc__[:700])
print([n for n in dir(masm.Molecule) if "copy" in n])
print(masm.Molecule.assign_stereopermutator.__doc__[:500])
