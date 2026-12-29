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
# The complete d matrix carries a 'k36' tertile column. An initial
# loop variable with the same name masked the selected library IDs.
# Prove that changing the variable name did not affect any of the
# smaller design objects used by 29l2.
source("29_polycomb/four_groups.R")
previous <- new.env(parent=.GlobalEnv)
sys.source("verification/chromatin/iterations/29e_support/four_groups_previous.R",previous)
f <- "29_polycomb/tables/four_groups"
records <- list()
for (folder in c("retained","connected")) {
  plan <- fread(file.path(f,folder,"plan.tsv"),dec=".",colClasses=list(character=c("choose_m","choose_k","baseline_k_ids","verify_k")))
  for (label in c("main","control_A","control_B","genes")) {
    q <- readRDS(file.path(f,folder,paste0(label,".rds")))
    stopifnot(!any(c("k36","selected_k_columns") %in% names(q$d)))
    saved <- readRDS(file.path(f,folder,paste0("methyl_disjoint_",label,"_groups.rds")))
    # The only edited numerical expression uses the two selected K36
    # columns. The other expressions are identical for both definitions.
    for (fold_id in unique(plan$fold)) {
      one <- plan[fold==fold_id][1L]
      a <- group_features(q$d,q$m,q$k,one)
      b <- previous$group_features(q$d,q$m,q$k,one)
      stopifnot(identical(a$data$selected_k,b$data$selected_k))
      predicted <- as.integer(a$data$selected_k>a$keys$threshold_k)
      for (idx in which(plan$fold==fold_id)) stopifnot(all(saved[,idx]%%2L==predicted))
    }
    records[[paste(folder,label)]] <- data.table(folder,label,sites=nrow(q$d),folds=uniqueN(plan$fold),
                            assignments=nrow(plan),changed=0L)
  }
}
result <- rbindlist(records)
print(result)
fwrite(result,"verification/chromatin/fields/29l3_compatibility.tsv",sep="\t")
