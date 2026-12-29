# Rscript verification/contacts/check_31o45.R
# The original percentages and effect fields in the July CSVs were
# rounded before export. Require exact displayed values and all integer
# counts. Only the two CSV tails allow 1e-12 absolute serialization error.
source("verification/contacts/compare.R")
base <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
july <- file.path(base,"260720_Fig1_HM_in_structure")
december <- file.path(base,"261206_TAD_chr1chr2_fix")
output <- "31_panels/historical/reconstructed"
table <- function(name) fread(file.path(output,paste0(name,".tsv")),na.strings="NA")
keys <- c("QuerySet","TargetSet")
checks <- list()
inputs <- table("july_inputs")
prior <- fread(file.path(july,"MANIFEST_beds.tsv"))[set %in% inputs$set]
checks$inputs <- check_columns(inputs,prior,"all named July BED inputs","set",c("n","bp"))
display <- table("july_display")
before <- table("july_tests")
repairs <- table("arithmetic")
stopifnot(nrow(display)==161L,nrow(inputs)==44L)
family_file <- function(folder,name) file.path(folder,name,paste0(name,"_combined_results.csv"))
compare_report <- function(current,prior,stage) {
    check_columns(current,prior,stage,keys,tolerance=1e-12,
                  exact=setdiff(names(prior),c("p_perm","padj")))
}

# 1. Ten original tables remain. Test their published counts, effects,
# null means, missing fields, significance and family corrections.
groups <- setdiff(unique(display$group),"Fig1_TAD_in_cmpt")
rows <- list()
for(name in groups) {
    archived <- fread(family_file(july,name),na.strings="NA")
    x <- display[group==name]
    checks[[name]] <- compare_report(x,archived,name)
    rows[[name]] <- data.table(group=name,cells=nrow(x),
        domain_targets=sum(startsWith(x$TargetSet,"TAD_")),calls=sum(x$padj<.05))
}
summary <- rbindlist(rows)
print(summary)
stopifnot(sum(summary$cells)==149L,sum(summary$domain_targets)==51L)
write_precise(summary,"verification/contacts/31o4_groups.tsv")

# 2. The July TAD-query CSV was replaced by the December version. The
# surviving July console gives only its total calls and the warnings.
lines <- readLines(file.path(july,"run_fig1.log"),warn=FALSE)
survived <- before[group=="Fig1_TAD_in_cmpt"]
stopifnot(sum(grepl("NAs produced by integer overflow",lines))==sum(is.na(before$expected)),
          sum(grepl("NaNs produced",lines))==sum(is.na(before$log2OR)),
          sum(grepl("query 'TAD_invariant' (2861) is larger than the universe (2846)",lines,fixed=TRUE))==1L,
          any(grepl("Fig1_TAD_in_cmpt/  (12 pairs, 12 significant",lines,fixed=TRUE)),
          all(survived$padj<.05),sum(survived$capped)==4L,
          all(survived[capped==TRUE,impossible & z==0]))
source <- family_file(july,"Fig1_TAD_in_cmpt")
replacement <- family_file(december,"TAD_in_cmpt")
stopifnot(identical(unname(tools::md5sum(source)),unname(tools::md5sum(replacement))))
for(label in c("A_cmpt","B_cmpt","PC1_up","PC1_down")) {
    files <- file.path(c(july,december),"beds",paste0(label,".bed"))
    stopifnot(length(unique(unname(tools::md5sum(files))))==1L)
}

# 3. Validate the arithmetic correction by a separate order of division.
# The exact hypergeometric expected count equals the population success
# fraction times the number sampled. Stored P and q remain identical.
missing <- repairs[overflow==TRUE]
independent <- missing$n_target_in_universe/missing$n_universe*missing$n_query
stopifnot(nrow(missing)==2L,all(missing$QuerySet=="ATAC_invariant"),
          all(is.na(missing$direction)),all(missing$correct_direction=="enriched"),
          all(abs(independent-missing$correct_expected)<1e-10),
          all(abs(log2(missing$observed)-log2(independent)-missing$correct_log2FE)<1e-13))
checks$tails <- check_columns(repairs,before,"unchanged null after widening the product",
          c("group",keys),c("n_query","observed","n_target_in_universe","null_mean","z","p_perm","padj"))

# 4. The 12 fully corrected cells must agree with the December replacement.
# Check closure of the inferred unmerged population by partitioning on
# direction. Every interval belongs to exactly one set.
backgrounds <- table("domain_backgrounds")
current <- backgrounds[version=="whole"]
current[, `:=`(expected=round(expected,2),null_mean=round(null_mean,2),
              log2OR=round(log2OR,4),log2FE=round(log2FE,4),z=round(z,3))]
checks$whole <- compare_report(current,fread(replacement),"December replacement")
closed <- backgrounds[version=="unmerged",.(membership=sum(n_query),total=unique(n_universe),
                      observed=sum(observed),possible=unique(n_target_in_universe)),by=TargetSet]
stopifnot(all(closed$membership==closed$total),all(closed$observed==closed$possible),
          all(closed$total==3713L),all(is.finite(backgrounds[version!="merged",log2OR])))
write_precise(closed,"verification/contacts/31o5_support.tsv")
write_comparisons(checks,"31o45.tsv")
