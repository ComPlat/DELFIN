"""The public-issue benchmark's two arms live here.

``plain_loop`` is the control arm: the same model on the same endpoint,
driven by a bare four-tool chat loop instead of DELFIN's engine. It exists
because the scaffold cannot be "switched off" piecewise -- a comparison
that needs the engine without its behaviour needs a separate, minimal
loop, and calling that loop the control is only honest if it differs from
DELFIN in the scaffold and in nothing else.
"""
