source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29gt.R")
samples <- old("timing_gene_rna_samples.tsv")[contrast=="expressed" & measure=="log_counts_plus_1"]
meta <- record("../investigations/rna/tables","public_rnaseq_biology.tsv")
j <- match(samples$sample,meta$accession)
samples[,c("age_days","sex"):=list(meta$age_days[j],meta$sex[j])]
setorder(samples,stage,condition,age_days,sex,sample)
samples[,center:=c(0,1,2.45,3.45)[match(paste(stage,condition),c("p12 ctrl","p12 mut","adult ctrl","adult mut"))]]
samples[,x:=center-.18+.36*(seq_len(.N)-1L)/(.N-1L),by=.(stage,condition)]
compare_tables("29gt14_animals",new("gene_figure_libraries.tsv"),samples,"sample",
               c("upper","lower","difference","x"),atol=2e-10)
means <- samples[,.(n=.N,mean=mean(difference)),by=.(stage,condition,center)]
compare_tables("29gt14_groups",new("gene_figure_means.tsv"),means,c("stage","condition"),"mean",atol=2e-10)
m <- old("timing_gene_rna_models.tsv")[contrast=="expressed" & measure=="log_counts_plus_1" &
     age %in% c("P11_P12","adult")]
m[,x:=ifelse(age=="adult",2.95,.5)]
m[,stage:=ifelse(age=="adult","adult","p12")]
m[,label:=sprintf("Adjusted Δ %+.2f",estimate)]
compare_tables("29gt14_adjusted",new("gene_figure_adjusted.tsv"),m,"stage",c("estimate","low","high"),atol=2e-10)
b <- old("gene_illustration.tsv.gz")[quarter!="middle"]
for (field in c("local_K27","local_ub","local_ac")) set(b,j=field,value=float32(b[[field]]))
compare_tables("29gt14_genes",new("gene_figure_scatter.tsv"),b,"landmark",
    setdiff(names(b)[vapply(b,is.numeric,TRUE)],"center"),atol=1e-12,rtol=1e-12)
position <- old("gene_cross_location.tsv")[scheme=="projection" & assay!="k36me2"]
position[,y:=match(assay,c("z","atac","ub","ac","me3"))-1L+
                c(.218,0,-.218)[match(area,c("local","tss","interior"))]]
fields <- setdiff(names(position)[vapply(position,is.numeric,TRUE)],c("n_per_group","local_minus_n_per_group"))
compare_tables("29gt14_regions",new("gene_figure_positions.tsv"),position,c("area","assay"),
               fields,atol=2e-10)
adj <- old("gene_rematch.tsv")[measure=="log2_adult_genotype" & contrast!="early_RNA_and_local"]
adj[,y:=match(contrast,c("both","body","promoter","promoter_ac","promoter_H3K27","early_RNA","same_genes"))-1L]
adj[,label:=sprintf("%+.3f",estimate)]
adj[,first_label:=sprintf("%+.2f",estimate)]
compare_tables("29gt14_models",new("gene_figure_matching.tsv",chars=c("label","first_label")),adj,
     "contrast",c("upper","lower","estimate","chr_low","chr_high"),atol=2e-10)
# Both saved releases have the same numerical values and positions
# of estimates. Only label precision, position, title and legend move.
before <- readLines("../investigations/polycomb/logs/plot_gene_first.py.txt")
after <- readLines("../investigations/polycomb/code/plot_gene_effects.py")
stopifnot(length(before)==length(after),identical(which(before!=after),c(44L,72L,82L)))
cat("All six figure tables match. Changed source lines\n")
print(after[before!=after])

