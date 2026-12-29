source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/four_marks.R")
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
z <- as.matrix(record(file.path(replay,"draws"),"draws.tsv"))
stopifnot(identical(dimnames(draws),dimnames(z)),all(draws==z))
cat("Confirmed all",nrow(draws),"chromosome draws in order\n")
# Group means are derived from either densities or individual
# transformed values. Keep both scales and every sample identity.
bounds <- mr_zero(c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"))
labels <- c("outcome","mode","scale","contrast")
for (rule in c("median","zero")) {
  prefix <- paste0("methyl_groups_",rule,"_")
  id <- c("method","nomination",labels)
  tag <- paste0("29mr03_",rule,"_")
  mr_check(paste0(tag,"effects"),paste0(prefix,"effects.tsv"),id,thresholds=bounds)
  mr_check(paste0(tag,"samples"),paste0(prefix,"samples.tsv.gz"),c(id,"sample"),"log_level",tol=1e-9,rel=0)
  mr_check(paste0(tag,"events"),paste0(prefix,"events.tsv"),c("assignment","method","group","event"),
          c("weighted_rate","chr_lo","chr_hi"),tol=1e-9,rel=0)
}
for (population in c("main","control_A","control_B","genes","direct")) {
  prefix <- paste0("methyl_disjoint_",population,"_")
  tag <- paste0("29mr04_",population,"_")
  id <- c("split","assignments",labels)
  mr_check(paste0(tag,"effects"),paste0(prefix,"effects.tsv"),id,thresholds=bounds)
  mr_check(paste0(tag,"samples"),paste0(prefix,"samples.tsv.gz"),c(id,"sample"),"log_level",tol=1e-9,rel=0)
  mr_check(paste0(tag,"rotation"),paste0(prefix,"rotation.tsv.gz"),
           c("split","n_folds","outcome","scale","contrast"),"estimate",thresholds=list(estimate=0),tol=1e-9,rel=0)
  if (population %in% c("main","direct")) {
    mr_check(paste0(tag,"spatial"),paste0(prefix,"spatial.tsv"),
           c("mode","outcome","area","contrast"),thresholds=bounds)
    mr_check(paste0(tag,"areas"),paste0(prefix,"spatial_samples.tsv.gz"),
           c("mode","outcome","area","arm","sample"),c("log_signal","retained"),tol=1e-9,rel=0)
  }
}
mr_check("29mr06_age","methyl_gene_age.tsv",c("subset","age","contrast"),exact="df",
     thresholds=c(bounds,mr_zero(c("individual_low","individual_high","full_adjusted","full_adjusted_low","full_adjusted_high"))))
mr_check("29mr06_samples","methyl_gene_age_libraries.tsv.gz",c("comparison","contrast","public_name"),
        "observed",tol=1e-9,rel=0,chars=c("birth_date","collection_date"))
# Isolated execution of the earlier code must stop at the
# original reader call, after the three pooled tables are written.
history <- file.path(replay,"history")
failure <- "too many values to unpack (expected 3)"
logged <- readLines("../investigations/polycomb/logs/methyl_held_main.log")
run <- readLines("logs/chromatin/replay_29mr.history.1.log")
stopifnot(any(grepl(failure,logged,fixed=TRUE)),any(grepl(failure,run,fixed=TRUE)),
          !file.exists(file.path(history,"methyl_disjoint_main_spatial.tsv")))
for (suffix in c("effects.tsv","samples.tsv.gz","rotation.tsv.gz")) {
  name <- paste0("methyl_disjoint_main_",suffix)
  keys <- if (suffix=="rotation.tsv.gz") c("split","n_folds","outcome","scale","contrast") else
     c("split","assignments",labels,if (suffix=="samples.tsv.gz") "sample")
  previous <- record(history,name)
  compare_tables(paste0("29mr05_before_",suffix),previous,old(name),keys,
            mr_fields(previous,keys),1e-9,1e-10)
}
cat("Confirmed earlier spatial failure and unchanged pooled products.\n")
