# The bias-file and direct Cooler versions have different handling at
# rejected bins. Each comparison uses its own expected keys and counts.
# A 1e-10 relative bound allows summation order in the mean inverse and
# propagation through several hundred powers. Keep all calls exact.
source("verification/contacts/trans_checks.R")
folder <- file.path(out,"normalized")
tests <- list()
for (name in chosen_maps()) {
    get_table <- function(suffix) fread(file.path(folder,paste0(name,"_",suffix,".tsv.gz")))
    pairs <- get_table("candidates")
    original <- file.path(outside,"results/fithic")
    prior <- fread(file.path(original,paste0("anchor_pairs_",name,".tsv.gz")),na.strings=c("","NA"))
    tests[[name]] <- check_columns(pairs,prior,paste(name,"normalized pairs"),
          c("chr1","mid1","chr2","mid2"),fields = c("count","p_corr","bnorm1","bnorm2","q_corr_all","q_corr_inter"),
          exact = "count",relative=1e-10)
    decisions <- pairs[,.(chr1,mid1,chr2,mid2,observed=anchor_call,
                          including_cis=q_corr_all<.001,inter_only=q_corr_inter<.001)]
    earlier <- prior[,.(chr1,mid1,chr2,mid2,observed=is.finite(q_file) & q_file<.001,
                        including_cis=q_corr_all<.001,inter_only=q_corr_inter<.001)]
    tests[[paste(name,"assignments")]] <- check_columns(decisions,earlier,paste(name,"calls"),
                                                 c("chr1","mid1","chr2","mid2"))
    results <- get_table("summary")
    expected <- fread(file.path(original,paste0("summary_",name,".tsv")))
    tests[[paste(name,"summary")]] <- check_columns(results,expected,paste(name,"review summary"),
                             fields = intersect(names(expected),names(results)))
    previous <- file.path(outside,"verify/results")
    variants <- get_table("variants")
    probe <- fread(file.path(previous,paste0("v2_",name,"_counts.tsv")))[model!="as_run"]
    tests[[paste(name,"rank")]] <- check_columns(variants,probe,paste(name,"rank perturbations"),
                                      c("model","bounds","K"),fields=names(variants))
    calls <- get_table("finite_calls")
    stored <- fread(file.path(previous,paste0("v2_",name,"_asrun_anchor_calls.tsv.gz")))
    tests[[paste(name,"retained")]] <- check_columns(calls,stored,paste(name,"previous finite calls"),
                                    c("b1","b2"),exact="count",relative=1e-10)
    eligibility <- get_table("eligibility")
    stopifnot(sum(eligibility$mixed)==variants[model=="normalized_bias" & bounds=="[0.5,2.0]" & K==0,mixed_sign_pairs_set_p1])
    write_comparisons(tests,paste0("39q2_",name,".tsv"))
    tests <- list()
}
