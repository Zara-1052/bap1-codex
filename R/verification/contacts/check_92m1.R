# Rscript verification/contacts/check_92m1.R
source("verification/contacts/compare.R")
root <- "92_provenance/tables/consensus"
ref <- "../reviews/opus_audit/upstream/results"
a <- fread(file.path(root,"summary.tsv"))
b <- fread(file.path(ref,"consensus_provenance_summary.tsv"))
# Exact integer coverage decisions, 1e-14 for proportions and unrounded
# Jaccards. Restore four-digit presentation only on the historical grid.
checks <- list(check_columns(a,b,"candidate files and totals",keys="mark",fields=names(a),tolerance=1e-14,
                     exact=c("n_intervals","bp","n_ctrl_libs","n_mut_libs","support_ctrl_min","support_ctrl_median")))
rules <- fread(file.path(root,"rules.tsv"))
for (k in a$mark) {
    filename <- paste0("support_",k,".tsv.gz")
    checks[[k]] <- check_columns(fread(file.path(root,filename)),fread(file.path(ref,paste0("consensus_",filename))),
                         paste(k,"all interval supports"),keys=c("chrom","start","end"))
}
old <- grep("^(merge|multi)_k",names(b),value=TRUE)
b[,(old):=lapply(.SD,as.numeric),.SDcols=old]
expected <- melt(b,id.vars="mark",measure.vars=old,variable.factor=FALSE)
expected[,rule:=sub("^((merge|multi)_k[0-9]+)_.*","\\1",variable)]
expected[,metric:=sub("^(merge|multi)_k[0-9]+_","",variable)]
expected <- dcast(expected[!is.na(value)],mark+rule~metric,value.var="value")
rules[,jaccard:=round(jaccard,4)]
checks$rules <- check_columns(rules,expected,"overlap grid",keys=c("mark","rule"))
write_comparisons(checks,"92m1.tsv")
