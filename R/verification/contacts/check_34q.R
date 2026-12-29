# Rscript verification/contacts/check_34q.R
# Exact IDs, positions, distances, overlaps, per-gene responses and
# assignment indicators. The tree model stores digests of its input
# bytes so verify every feature to full stored precision too.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
path <- "../investigations/contacts/code/rna_map.py"
code <- readLines(path)
cat(path,digest::digest(path,file = TRUE,algo = "sha256"),"\n")
# Isolate the two read-only functions. Retain the original locus and
# base-count assignments before they are collapsed. Do not run main.
selected <- code[grep("^def annotations[(]",code):(grep("^def main[(]",code) - 1L)]
selected <- append(selected, c("    captured[label]={'genes':v.copy(),",
    "        'overlap':ov[['idx','ensembl_','bp']].copy(), 'best':best['ensembl_'].copy(),",
    "        'nearest':np.empty(len(d),dtype=object),'distance':np.zeros(len(d),dtype=np.int64)}"),
    after = grep("^    best=ov",selected))
selected <- append(selected,c("        captured[label]['nearest'][idx]=m.ensembl.to_numpy()[ix]",
                              "        captured[label]['distance'][idx]=dist"),
                   after = grep("^        dist=",selected))
stopifnot(!any(grepl("open[(]|save[(]|to_csv|to_parquet|tsv[(]|subprocess",selected)))
script <- c("from pathlib import Path", "import pandas as pd, numpy as np, bioframe as bf",
       "RDIR=Path('../investigations/rna/tables')", "CACHE=Path('/data2/codex/work/retained/contacts')",
       "AUTOS=[f'chr{i}' for i in range(1,20)]", "COORD=['chrom','start','end']", "captured={}", selected,
       "prior=pd.read_parquet(CACHE/'axis25.parquet',use_threads=False)",
       "rows=prior[prior.ncg>=10].reset_index(drop=True)",
       "for label,gene in annotations().items():",
       "    gene_scores(rows,gene,label)",
       "    c=captured[label]",
       "    o=c['overlap']",
       "    o['most_abundant']=o.ensembl_==c['best'].loc[o.idx].to_numpy()",
       "    o.columns=['bin','gene','bases','most_abundant']",
       "    o['bin']=o['bin']+1")
reticulate::py_run_string(paste(script,collapse = "\n"))
py <- reticulate::import_main(convert = FALSE)
maps <- readRDS(file.path(axis_tables,"rna_gene_map.rds"))
new <- readRDS(file.path(axis_tables,"rna25.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"rna25.parquet")))
if (is.list(old$single)) {
    old[, single := vapply(single, function(id) if (length(id)) as.character(id) else NA_character_,"")]
}
checks <- list(merged = check_columns(new,old,"all RNA features",c("chrom","start","end")),
    rho = check_axis_table("rna_gene_agreement.tsv",c("annotation","count_threshold"),tolerance = 1e-12))
for (panel in names(maps$panels)) {
    historical <- py$captured[[panel]]
    derived <- maps$panels[[panel]]
    a <- derived$genes
    b <- as.data.table(reticulate::py_to_r(historical[["genes"]]))
    checks[[paste(panel,"genes")]] <- check_columns(a,b,paste(panel,"loci"))
    first <- copy(derived$overlaps)
    first[, gene := a$ensembl[gene]]
    second <- as.data.table(reticulate::py_to_r(historical[["overlap"]]))
    checks[[paste(panel,"overlap")]] <- check_columns(first,second,paste(panel,"overlap"),c("bin","gene"))
    closest <- data.table(id = a$ensembl[derived$nearest$gene],distance = derived$nearest$distance_bp)
    prior <- data.table(id = as.character(array_from_file(historical[["nearest"]])),
                        distance = array_from_file(historical[["distance"]]))
    checks[[paste(panel,"nearest")]] <- check_columns(closest,prior,paste(panel,"nearest"))
}
# The first release called coding gaps 'all genes'. Both console logs
# survived, including all eight counts and every per-gene agreement row.
archive <- readRDS(file.path(axis_tables,"historical_rna_flags.rds"))
for (stage in c("initial","allgenes")) {
    lines <- readLines(file.path("../investigations/contacts/logs",paste0("rna_map-",stage,".log")))
    original <- grep("^Intergenic",lines,value = TRUE)
    result <- if (stage == "initial") archive else new
    for (field in grep("^clear_",names(result),value = TRUE)) {
        n <- sum(result[[field]])
        stopifnot(grepl(sprintf("'%s': %s",field,n),original,fixed = TRUE))
    }
    if (stage == "initial") for (field in grep("^clear_all",names(archive),value = TRUE)) {
        stopifnot(identical(result[[field]],old[[sub("clear_all","clear_coding",field)]]))
    }
}
files <- fread(file.path(axis_prior,"rna_annotation_files.tsv"))
inputs <- data.table(path = files$path,bytes = file.size(files$path),
                     sha256 = vapply(files$path,digest::digest,"",file = TRUE,algo = "sha256"))
checks$files <- check_columns(inputs,files,"released RNA inputs","path")
write_comparisons(checks,"34q.tsv")
