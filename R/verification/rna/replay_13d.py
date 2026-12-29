"""Capture the original NumPy assignment stream independent of the R compartment.
Run in the astra Python from research/R. No study result enters the R calculation.
"""
from pathlib import Path
import os
import subprocess
import sys

study = Path("../investigations/rna").resolve()
original = (study / "developmental_alignment.py").read_text()
scratch = Path(os.environ["TMPDIR"]) / "observe_13d"
scratch.mkdir(exist_ok=False)
traces = Path("verification/rna/reference_13d").resolve()
traces.mkdir(exist_ok=False)
# Stop prior to the original table writes. The reference data remain read only.
assert original.count(".to_csv(") == 3
program = original.split('suffix="_updated_symbols"')[0]
assert ".to_csv(" not in program
prefix = 'from pathlib import Path\ndest = Path(' + repr(str(traces)) + ')\n'
program = program.replace("            for replicate in range(1000):",
'''            version = "_updated_symbols" if a.updated_symbols else ""
            weights = []
            for replicate in range(1000):''').replace('                total=np.dot(n,w)',
'''                weights.append(w)
                total=np.dot(n,w)''').replace("            all_genes.append(gene_df)",
'''            all_genes.append(gene_df)
            stem = source + version
            print(stem, len(bnames), len(weights), flush=True)
            assignment = pd.DataFrame({"gene": eann.index, "block":block_labels.to_numpy(),
                                       "index":codes})
            assignment.to_csv(dest / (stem+"_units.tsv.gz"),sep="\\t",index=False)
            np.savetxt(dest/(stem+"_weights.tsv.gz"),np.array(weights),delimiter="\\t",fmt="%d")''')
path = scratch / "observed.py"
path.write_text(prefix + program)
for extra in [[],["--updated-symbols"]]:
    subprocess.run([sys.executable, "-B", str(path), str(study / "tables"), *extra], cwd=scratch,check=True)
