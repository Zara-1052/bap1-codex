"""From research/R, use Astra Python -B. Replay normalized expression separately."""
from pathlib import Path
import pandas as pd
from scipy.stats import binomtest
audit=Path("../reviews/opus_audit/snp_blocks")
out=Path("verification/rna/iterations/67_ase_controls")
out.mkdir(exist_ok=False)
end=69000000
# Independent conditional test from each *log* fraction, avoiding
# the 4-digit released inputs used in 67k7. Expression controls use
# the original normalized-count and metadata tables.
for lo,suffix in [(49,""),(44,"_44_69")]:
    log=(audit/f"logs/ase_check{suffix}.log").read_text().splitlines()
    n=int(log[3].split()[-1])
    tests=[]
    for line in log[5:]:
        fields=line.split()
        if len(fields)!=13:
            break
        reads=int(fields[8])
        alt=round(float(fields[9])*reads)
        span=round(float(fields[12])*n)
        tests.append((fields[1],reads,alt,span,n,binomtest(alt,reads,span/n).pvalue))
    pd.DataFrame(tests,columns=["gene","reads","alt","span_alt","span_reads","p"]).to_csv(
        out/f"test{suffix}.tsv",sep="\t",index=False,float_format="%.17g")
    script=(audit/"code/ase_check.py").read_text()
    # Scope replay to the carrier dosage calculation and control expression.
    prefix=script[:script.index('def main(')]
    read=script[script.index('    W = pd.read_csv'):script.index('    print("span",')]
    expression=script[script.index('    M = pd.read_csv'):script.index('if __name__')]
    expression=expression.replace('float_format="%.4g"','float_format="%.17g"').replace('O.to_csv(R /','O.to_csv(location /')
    capture='    carrier.to_csv(location / f"dosage{suf}.tsv",sep="\\t",float_format="%.17g")\n'
    run=prefix+'def replay(R,chrom,lo,hi,suf):\n'+read+capture+expression
    env=dict(location=out)
    exec(compile(run,"ase_check.py","exec"),env)
    env["replay"](audit/"results","chr8",lo*1000000,end,suffix)
