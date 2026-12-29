"""From research/R, astra Python -B verification/rna/replay_62_draws.py.
Both review modules expose their complete draw matrices on import.
No historical entry point or writer is run.
"""
import os,sys
from pathlib import Path
import numpy as np
research=Path("..").resolve()
review=research/"reviews/mixture_critique"
os.environ.update(RESEARCH=str(research),REVIEW=str(review),
                  REPOS=os.environ.get("BAP1_REPOS","/data2/codex/repos"),
                  WORK=os.environ.get("BAP1_WORK","/data2/codex/work"))
sys.dont_write_bytecode=True
sys.path[0:0]=[str(research/"code/core"),str(review),str(research/"reviews/integrated")]
import heldout
import matched_mixtures
np.savez_compressed("verification/rna/62_draws.npz",critique=heldout.BOOT,integrated=matched_mixtures.BOOT)
print(heldout.RANDOM,heldout.BOOT.shape,matched_mixtures.SEED,matched_mixtures.BOOT.shape)
