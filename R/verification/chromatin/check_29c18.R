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
out <- "29_coding/tables"
# Same split IDs, paired samples, masks and count scale. The estimates
# and quantiles combine independent IRLS solutions and chromosome
# sums. Require 2e-9 absolute, 1e-10 relative (especially df), exact
# finite and missing classifications. Keep any sign changes separate.
terms <- c("mode","area","nomination","match","baseline","measure","readout")
near_zero <- list()
for (family in c("within_orientation","me1_within")) {
  term <- if (family=="within_orientation") c(terms,"driver") else terms
  samples <- paste0(family,"_initial_samples.tsv.gz")
  measured <- new(samples,chars="collection")
  reference_samples <- old(samples,chars="collection")
  compare_tables(paste0("29c18_",family,"_libraries"),measured,reference_samples,c(term,"key"),
                c("high_signal","low_signal","log_contrast"),atol=2e-9,rtol=1e-10)
  file <- paste0(family,"_initial_effects.tsv")
  m <- new(file)
  old_values <- old(file)
  quantities <- setdiff(names(m),c(term,"n_per_condition"))
  compare_tables(paste0("29c18_",family,"_effects"),m,old_values,term,quantities,atol=2e-9,rtol=1e-10)
  merged <- merge(m,old_values,by=term)
  for (stat in c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")) {
    a <- merged[[paste0(stat,".x")]]
    b <- merged[[paste0(stat,".y")]]
    i <- which(sign(a)!=sign(b))
    if (length(i)) near_zero[[paste(family,stat)]] <- cbind(merged[i,..term],series=family,
                                                    field=stat,new=a[i],old=b[i])
  }
  # Keep the extension separate. Confirm its pre-existing settings
  # reproduce every original readout and identify new specifications.
  if (Sys.getenv("BAP1_VERIFY_EXTENSION")=="1") {
    extension <- record(out,"extension",sub("_initial_","_all_",file))
    key <- m[,..term]
    indices <- extension[key,on=term,which=TRUE]
    stopifnot(length(indices)==nrow(m),!anyNA(indices))
    compare_tables(paste0("29c18_",family,"_shared"),extension[indices],m,term,quantities,
                   atol=2e-9,rtol=1e-10)
    cat(family,"extension has",nrow(extension)-nrow(m),"extra estimates outside the prior release.\n")
  }
}
if (length(near_zero)) {
  delta <- rbindlist(near_zero,fill=TRUE)
  fwrite(delta,"verification/chromatin/29c18_signs.tsv",sep="\t")
  print(delta[,.(n=.N,largest=max(abs(new-old))),by=.(field,series)])
} else cat("No effect or confidence limit changed sign.\n")
draws <- readRDS(file.path(out,"block_chromosomes_initial.rds"))
stopifnot(nrow(draws)==3000L,ncol(draws)==19L,all(rowSums(draws)==19))
cat("All supplied effect, sample and confidence records checked.\n")
