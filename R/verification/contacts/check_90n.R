# Rscript verification/contacts/check_90n.R
source("verification/contacts/compare.R")
source("90_genotype/pool_scenarios.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
a <- fread(file.path(out,"label_release.tsv"))
b <- fread(file.path(study,"genotype_dna_hic_rna.tsv"),na.strings="NA",sep="\t")
b[,flag:=nzchar(flag)]
keys <- c("assay","stage","library")
for (v in names(b)[vapply(b,is.numeric,TRUE)]) set(a,j=v,value=reported(a[[v]]))
# Every quantitative column, identity, scenario, call and flag. The
# narrative notes and input descriptions are documented in the chapter.
checks <- list(check_columns(a,b,"final assembly",keys=keys,fields=setdiff(names(b),c("method","source","note"))))
history <- readLines(file.path(study,"logs/assemble_provisional.log"))
ref <- data.table(assay=c("HiC","deep_EMseq_CH_features","evoC_CG","nuclear_RNA",
                         "pilot_EM_CH_sites","pilot_WGBS_CG"),
                  control_consistent=c(6,4,8,12,2,0),mutant_consistent=c(6,4,8,8,0,0),
                  control_sparse=c(0,0,0,0,0,2),mutant_sparse=c(0,0,0,0,2,2),
                  mutant_consistent_low_precision=c(0,0,0,3,0,0))
stopifnot(any(grepl("without EarlyMut2",history)))
versions <- fread(file.path(out,"label_versions.tsv"))
old <- dcast(versions[version=="provisional"],assay~label+call,value.var="library",fun.aggregate=length)
checks$initial <- check_columns(old,ref,"first width criterion",keys="assay")
cross <- versions[version=="minimum20",.(assay,stage,library,call)][versions[version=="unrounded"],
    on=.(assay,stage,library),.(assay,stage,library,call,continuous=i.call)]
checks$unrounded <- check_columns(cross[,.(assay,stage,library,call=continuous)],b,
                      "unrounded final classification",keys=keys,fields="call")
write_comparisons(checks,"90n.tsv")
