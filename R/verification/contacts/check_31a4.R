# Rscript verification/contacts/check_31a4.R
# Every cell with the original population must recover the verified 31d/e/f/g
# comparisons. The saved historical TSVs use 15 significant figures, allow
# 1e-11 absolute and 5e-15 relative for float serialization. Discrete keys,
# calls and memberships must match exactly. Check the alternative effect
# and exact doubled-tail probabilities by a separate fixed-margin calculation.
source("verification/contacts/compare.R")
out <- "31_panels/tables"
homer <- file.path(out,"homer")
old <- fread("31_panels/historical/archive_labels.tsv")[panel=="1C"]
present <- fread(file.path(out,"label_tests.tsv"))[panel=="1C"]
labels <- fread(file.path(homer,"domain_labels_full.tsv"))
effects <- fread(file.path(homer,"domain_effects.tsv"))
checks <- list()
fields <- setdiff(names(old),"panel")
fields <- setdiff(fields,c("QuerySet","TargetSet"))
for (version in c("archived","annotation","full","live","fixed")) {
    initial <- if (version=="archived") old else present[geometry==version]
    keys <- c("QuerySet","TargetSet")
    observed <- labels[population=="figure" & geometry==version]
    checks[[version]] <- check_columns(observed,initial,paste("baseline",version),keys,
        fields=fields,tolerance=1e-11,relative=5e-15,exact=c("n_query","n_universe","n_target_in_universe","observed"))
}
earlier <- fread(file.path(out,"domain_effects.tsv"))[unit=="TAD"]
setnames(earlier,c("others","n_other","low","high"),c("comparison_hits","comparison_n","lo","hi"))
checks$f <- check_columns(effects[population=="figure" & spec=="all_tested"],earlier,
     "31f chromosome intervals",c("method","query","target"),fields=names(earlier)[6:14],
     tolerance=1e-11,relative=5e-15,exact=c("hits","n","comparison_hits","comparison_n"))
main <- fread(file.path(out,"adult_alternatives.tsv"))[startsWith(query,"TAD_")]
checks$g <- check_columns(effects[population=="figure" & method=="bin_mask"],main,
     "31g width and chromosome intervals",c("spec","query","target"),fields=names(main)[8:22],
     tolerance=1e-11,relative=5e-15,exact=c("hits","n","comparison_hits","comparison_n","matched_n","matched_hits"))
all_tests <- copy(labels[population=="all_autosomal"])
alt <- copy(all_tests[,.(geometry,mark,QuerySet,TargetSet,n_query,n_universe,n_target_in_universe,observed)])
alt[,log2OR := log2((observed+.5)/(n_query-observed+.5))-
                    log2((n_target_in_universe-observed+.5)/(n_universe-n_query-n_target_in_universe+observed+.5))]
probability <- function(q,N,K,h) {
    support <- seq.int(max(0L,q-N+K),min(K,q))
    probabilities <- dhyper(support,K,N-K,q)
    min(1,2*sum(probabilities[support<=h]),2*sum(probabilities[support>=h]))
}
alt[,exact_p := mapply(probability,n_query,n_universe,n_target_in_universe,observed)]
alt[,exact_adj := p.adjust(exact_p,"BH"),by=.(geometry,mark)]
checks$tail <- check_columns(all_tests,alt,"complete universe, direct probability sum",
                  c("geometry","mark","QuerySet","TargetSet"),fields=c("log2OR","exact_p","exact_adj"),tolerance=1e-11)
stopifnot(all((all_tests$exact_adj<.05)==(alt$exact_adj<.05)))
changes <- fread(file.path(homer,"domain_label_changes.tsv"))
summary <- changes[,.(n=.N,max_change=max(abs(gap)),signs=sum(sign_changed),
                    decided=sum(call_changed),exact=sum(exact_changed)),by=visible]
print(summary)
print(changes[sign_changed==TRUE,.(geometry,QuerySet,TargetSet,log2OR_figure,log2OR_all,padj_figure,padj_all)])
stopifnot(!any(changes[visible==TRUE]$sign_changed),!any(changes$call_changed),!any(changes$exact_changed))
write_comparisons(checks,"31a4.tsv")
