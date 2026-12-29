# Verification only. Redirect the source programs to private copies.
# The earlier F2A, C and F tables can be recovered byte for byte using
# the original serializer and Fisher function on the R-derived counts.
from pathlib import Path
import os, sys, subprocess, shutil, hashlib
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact

private = Path(sys.argv[1]).resolve()
lab = Path(os.environ.get("LAB_RS","/data2/rs_256"))
paper = lab/'hic/cool/paper'
original = Path('../paper')
source = original/'sources'
current = original/'revision'
f1 = 'Figure1_domain_remodeling'
f2 = 'Figure2_active_cis_loops'
s1 = 'Supplementary/S1_data_quality_compartments'
reference = pd.read_table(original/'evidence/restaged.tsv').set_index('name')
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Only the historical unannotated inputs and 30i class counts enter
# this independent serialized comparison. No old CSV is read here.
profiles = private/'lab'
profiles.mkdir()
loops = Path("29_contacts/tables/loop_sources/diffhic_3x3_loops_adult.tsv").resolve()
source_loops = pd.read_table(loops)
arm = pd.read_table('30_loops/tables/panelC.tsv').query('rule=="historical"')
order = ['Active_Promoter','Bivalent_Promoter','Repressed_Promoter','Polycomb',
         'Active_Enhancer','Poised_Enhancer','CTCF_Site','Other']
composition = {}
for name in ['invariant','down','up']:
    rows = arm[arm.direction==name].set_index("class").loc[order]
    composition[name] = rows.arm_count.to_numpy()/rows.occurrences.to_numpy()*100
pd.DataFrame(composition,index=order).to_csv(profiles/'anchor_type_composition_adult.csv')
lost = int((source_loops.direction=='down_in_mutant').sum())
fates = []
for row in pd.read_table('30_loops/tables/panelF.tsv').query('rule=="historical"').itertuples():
    absent = row.loops - row.lost
    rest = lost-row.lost
    odds,p = fisher_exact([[row.lost,absent],[rest,len(source_loops)-row.loops-rest]])
    fates.append(dict(loop_class=row[2],n=row.loops,pct_lost=100*row.lost/row.loops,
                pct_invariant=100*row.below_cutoff/row.loops,pct_gained=100*row.gained/row.loops,OR_lost=odds,fisher_p=p))
pd.DataFrame(fates).to_csv(profiles/'F2F_fate_by_class_adult.csv',index=False)

# The November spatial folders are absent. Supply their full-peak
# CSV from the December 19 manifest. The auxiliary summit file is
# copied only and is not consumed by stage_fig2_data.py. Supply the
# freshly reconstructed summit calculations in its original layout.
frozen = private/'spatial_fullpeak.csv'
shutil.copyfile(source/'HM_in_loops_fullpeak_combined.csv',frozen)
summit = private/'spatial_summit.csv'
null = pd.read_table("31_panels/historical/spatial_tests.tsv").query("study=='loops' and mode=='summit'")
base = pd.read_table("31_panels/tables/spatial_geometry.tsv").query("study=='loops' and mode=='summit'")
aux = null.merge(base[['query','target','log2FE','log2OR','jaccard','overlap_bp','expected_bp']],
                 on=['query','target'],validate='one_to_one')
assert len(aux)==24
aux = aux.rename(columns={'query':'QuerySet','target':'TargetSet','n':'n_query'})
aux[pd.read_csv(frozen,nrows=0).columns].to_csv(summit,index=False)

def run_copy(folder,file,code):
    folder.mkdir(parents=True,exist_ok=True)
    executable = folder/file
    assert private in executable.parents
    executable.write_text(code)
    print('Executing',executable.relative_to(private),flush=True)
    subprocess.run([sys.executable,'-I','-B',executable.name],cwd=folder,check=True)

# All writable destinations are inferred from the copied __file__.
# The later change to the PC1 helper added one import-path line. Its
# removal recovers the helper pinned by the December 19 replay.
scripts = private/f1/'scripts'
scripts.mkdir(parents=True)
(private/f1/'results').mkdir()
(private/f2/'results').mkdir(parents=True)
pc = (paper/f1/'scripts/pc1_diff_loader.py').read_text()
pc = ''.join(line for line in pc.splitlines(True) if not line.startswith("import os as _o"))
helper = scripts/'pc1_diff_loader.py'
helper.write_text(pc)
mask = scripts/'artifact_mask.py'
shutil.copyfile(paper/'shared/artifact_mask.py',mask)
assert digest(helper)=='85cb538babfd73cafd22a97d691633e737087731bf06a6eb790fe053ce82cb13'
assert digest(mask)=='0c26beea6de85363cf5c298ee41f5f52f153201356b8167912d778a1a7a767dc'
for stage in ['adult','P13']:
    name = f'compartment_switch_differential_{stage}_25kb.csv'
    shutil.copyfile(paper/f1/'results'/name,private/f1/'results'/name)
run_copy(scripts,'build_panelC_table.py',(source/'build_panelC_table.py.txt').read_text())
run_copy(private/s1,'stage_s1_data.py',(current/'stage_s1_data.py.txt').read_text())

def old_stage(path):
    lines = path.read_text().splitlines(True)
    for i,line in enumerate(lines):
        if line.startswith("DH = "):lines[i]=f'DH = Path({str(profiles)!r})\n'
        if line.startswith('L = pd.read_csv('):
            lines[i]=f'L = pd.read_csv({str(loops)!r},sep="\\t",low_memory=False)\n'
        if 'RUNS / "261101_HM_in_loops/spatial_fullpeak/' in line:
            lines[i]=f'    "HM_in_loops_fullpeak_combined.csv": Path({str(frozen)!r}),\n'
        if 'RUNS / "261101_HM_in_loops/spatial_summit/' in line:
            lines[i]=f'    "HM_in_loops_summit_combined.csv": Path({str(summit)!r}),\n'
    return ''.join(lines)
for release,origin in [('earlier',source),('revision',current)]:
    path = private/release/f2
    (path/'results').mkdir(parents=True)
    run_copy(path/'scripts','stage_fig2_data.py',old_stage(origin/'stage_fig2_data.py.txt'))
    for file in (path/'results').glob('*.csv'):
        assert digest(file)==reference.loc[file.name,'sha256'],file.name
        if release=='revision':shutil.copyfile(file,private/f2/'results'/file.name)
# New 2E uses the finest loops and the archived tested annotation
# windows. Keep all newer shared files read-only, replacing only the
# subsequently revised marker test in the supplied frozen source.
new = Path('../synthesis/hic')
latest = private/'dec20'/f2
(latest/'results').mkdir(parents=True)
code = (new/'generator.py.txt').read_text()
old = 'RUN / "HM_in_loops_labelshuffle/HM_in_loops_labelshuffle_combined_results.csv"'
assert code.count(old)==1
code = code.replace(old,f'Path({str((new/"marks.csv").resolve())!r})')
run_copy(latest/'scripts','stage_fig2_data.py',code)
assert digest(latest/'results/F2E_overlap_enrichment.csv')==digest(new/'F2E.csv')

records = []
for name in [f1,f2,s1]:
    for file in sorted((private/name/'results').glob('*.csv')):
        if file.name.startswith("compartment_switch"): continue
        expected = reference.loc[file.name]
        count = len(pd.read_csv(file))
        assert count==expected.n
        same = digest(file)==expected.sha256
        if expected.byte_identical: assert same,file.name
        records.append(dict(name=file.name,n=count,sha256=digest(file),same=same,expected=expected.sha256))
        print(file.name,count,same,flush=True)
assert len(records)==11
pd.DataFrame(records).to_csv(private/'restaged.tsv',sep='\t',index=False)
