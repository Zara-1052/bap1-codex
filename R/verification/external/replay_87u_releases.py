# From research/R under astra. Inspect the original failure logs, then
# run both historical wrappers with temporary destinations redirected.
import os, sys, hashlib, shutil, subprocess
from pathlib import Path
root=Path("..").resolve()
src=root/"reviews/synthesis_activity"
work=Path(os.environ.get("BAP1_SCRATCH","/data2/bap1-r/work/core"))/"limits_replay2"
work.mkdir(parents=True,exist_ok=False)
out=Path("verification/external/iterations/87u/releases2").resolve()
out.mkdir(parents=True,exist_ok=False)
env=dict(os.environ,RESEARCH=str(root),WORK=os.environ.get("BAP1_WORK","/data2/codex/work"),
         PRIVATE_ACTIVITY=str(work),PY=sys.executable,PYTHONDONTWRITEBYTECODE="1",OMP_NUM_THREADS="1")
logs=src/"logs"
subprocess.run(["sha256sum","-c","logs/review_digests.sha256"],env=env,cwd=src,check=True)
subprocess.run([sys.executable,"-B","code/integrity.py"],env=env,cwd=src,check=True)

# The original EXIT footer said 0 on the failed fit. Preserve both
# the actual shell status and the diagnostic footer.
trial=work/"failed"
trial.mkdir()
shutil.copytree(src/"code",trial/"code")
(trial/"results").mkdir()
for name in ["matrix.parquet","libraries.tsv"]:
    shutil.copyfile(src/"results"/name,trial/"results"/name)
launcher=(logs/"run_stage_original.sh.source").read_text()
launcher=launcher.replace('d="$RESEARCH/reviews/synthesis_activity"','d="$PRIVATE_ACTIVITY/failed"')
launcher=launcher.replace('$WORK/scratch/synthesis_activity','$PRIVATE_ACTIVITY')
(trial/"code/run_stage.sh").write_text(launcher)
shutil.copyfile(logs/"curves_first.py.source",trial/"code/curves.py")
r=subprocess.run(["bash","code/run_stage.sh","curves"],env=env,cwd=trial)
log=trial/"logs/curves.log"
shutil.copyfile(log,out/"curves_first.log")
print(r.returncode,log.read_text().splitlines()[-2:])
assert r.returncode==1 and "multiple values for keyword argument 'lo'" in log.read_text()
assert log.read_text().strip().endswith("exit 0")
for p in (trial/"results").glob("*.tsv"):
    assert p.read_bytes()==(src/"results"/p.name).read_bytes()
assert not (trial/"results/rank_library_intervals.tsv").exists()

# The original replay command checks its root and copies its code.
# Only the permitted destination prefix and the wrapper's cache root
# are redirected. Inputs, tools and output comparisons are unchanged.
def replay(name,script):
    target=work/name
    body=script.read_text().replace('$WORK/scratch/synthesis_activity','$PRIVATE_ACTIVITY')
    body=body.replace('"$WORK"/scratch/synthesis_activity','"$PRIVATE_ACTIVITY"')
    marker='cp -r "$original/code" "$ACTIVITY_DIR"'
    assert marker in body
    body=body.replace(marker,marker+'\nsed -i \'s@[$]WORK/scratch/synthesis_activity@[$]PRIVATE_ACTIVITY@g\' "$ACTIVITY_DIR/code/run_stage.sh"')
    run=work/(name+".sh")
    run.write_text(body)
    result=subprocess.run(["bash",str(run),str(target)],env=env,cwd=work)
    shutil.copytree(target/"logs",out/name)
    return result.returncode
old=replay("initial",logs/"replay_first.sh.source")
print("First replay status",old)
if not Path("/usr/bin/false").exists():
    assert old==1 and "exit 127" in (out/"initial/check_failure_check.log").read_text()
assert replay("verified",src/"code/replay.sh")==0
# Earlier read-only checks assume the original research directory.
# They do not write any tables. Resolve that earlier relative path.
exec(compile((logs/"check_first.py.source").read_text(),str(logs/"check_first.py.source"),"exec"),
     {"__file__":str(src/"code/check.py"),"__name__":"__main__"})
for stage in ["first","second","final"]:
    path=logs/("figures_"+stage+".py.source") if stage!="final" else src/"code/figures.py"
    dest=out/stage
    dest.mkdir()
    (dest/"figures").mkdir()
    # Reuse the isolated numerical replay. Keep each version's
    # displayed panel coordinates before any axis clipping.
    program=path.read_text()
    prefix='from common import D,O,write'
    assert prefix in program
    program=program.replace(prefix,prefix+"\nD=destination")
    program=program.replace("def put(fig,stem):",'''def put(fig,stem):
    items=[]
    for ax in fig.axes:
        for line in ax.lines:
            for xx,yy in line.get_xydata():
                items.append((ax.get_title(loc='left'),"line",xx,yy,*ax.get_ylim()))
        for artist in ax.collections:
            if isinstance(artist,mpl.collections.PathCollection):
                for xx,yy in artist.get_offsets():
                    items.append((ax.get_title(loc='left'),"marker",xx,yy,*ax.get_ylim()))
    pd.DataFrame(items,columns=['panel','kind','x','y','bottom','top']).to_csv(D/(stem+'.tsv'),sep='\\t',index=False)''')
    sys.path.insert(0,str(work/"verified/code"))
    # Keep each draft's data export in a different destination as well.
    def write(d,name):
        d.to_csv(dest/name,sep="\t",index=False,float_format="%.11g")
        return d
    program=program.replace(prefix,"from common import D,O")
    exec(compile(program,str(path),"exec"),dict(__file__=str(path),__name__="__main__",destination=dest,write=write))
    print(stage,hashlib.sha256(path.read_bytes()).hexdigest())
    assert (dest/"figure_deciles.tsv").read_bytes()==(src/"results/figure_deciles.tsv").read_bytes()
    if stage=="final":
        for p in (dest/"figures").glob("*.png"):
            assert p.read_bytes()==(src/"figures"/p.name).read_bytes()
print("Both checks, three renderings and complete replay verified")
