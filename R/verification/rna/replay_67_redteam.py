"""From research/R in Astra Python -B.
Replay the six map programs using their original frozen inputs and
private copies of the map outputs. Instrument full-precision objects.
"""
from pathlib import Path
import hashlib
source=Path("../reviews/opus_redteam/code")
target=Path("verification/rna/iterations/67_redteam")
target.mkdir(exist_ok=False)
for key in ("claim3_maps","claim3_followup","claim3_length_maps","claim3_ac_tail",
            "haplotype_scan","haplotype_vs_map"):
    path=source/(key+".py")
    code=path.read_text().replace("/data2/codex/research/reviews/opus_redteam/results",str(target))
    print(key,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    if key=="claim3_maps":
        code=code.replace("    log.close()",'''    for label, frame in [("quiet_masked",We),("unexcluded",W),("other_maps",MM),("background",CN),("all_depth",DP),("band_support",Q)]:
        frame.to_csv(OUT/(label+".tsv.gz"),sep="\\t",float_format="%.17g")
    log.close()''')
        code=code.replace("            fr.append(","""            with open(OUT/"design_rows.tsv","a") as stream:
                print("+".join(a),name,len(ya),X.shape[1],np.linalg.matrix_rank(X),file=stream,sep="\\\\t")
            np.savez_compressed(OUT/("design_"+str(len(fr))+".npz"),X=X,ya=ya,yb=yb,ra=ra,rb=rb)
            fr.append(""")
    if key=="claim3_followup":
        code=code.replace("log.close()",'''R.to_csv(OUT/"amplitude_residuals.tsv.gz",sep="\\t",float_format="%.17g")
pd.DataFrame(dict(whole_readable=hi,whole_any=anyq,mean_ub=mean_ub,decile=T.lowq_dec)).to_csv(OUT/"whole.tsv.gz",sep="\\t",float_format="%.17g")
log.close()''')
    if key=="claim3_length_maps":
        code+='\nM.to_csv('+repr(str(target/"length_unrounded.tsv.gz"))+',sep="\\t",float_format="%.17g")\n'
    if key=="haplotype_scan":
        code+='\nW.to_csv(OUT/"mismatch_unrounded.tsv.gz",sep="\\t",float_format="%.17g")\n'
    if key=="haplotype_vs_map":
        code=code.replace('    big = j[','    j.to_csv(OUT/("lag_"+d+".tsv.gz"),sep="\\t",float_format="%.17g")\n    big = j[')
    exec(compile(code,str(path),"exec"),{"__name__":"__main__"})
