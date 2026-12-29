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
source("verification/chromatin/compare_29ms.R")
folder <- file.path(marker_replay,"forecast")
design <- record(folder,"fits.tsv")[family=="balance"]
assignments <- list()
for (label in c("me1","normal")) {
  out <- if (label=="me1") marker_compare_root else file.path(marker_compare_root,"extension")
  reference <- if (label=="me1") archive else folder
  stem <- paste0("me1_",label,"_")
  id <- paste0("29ms_",label,"_")
  memberships <- readRDS(file.path(out,paste0(stem,"membership.rds")))
  selected <- design[source==label]
  stopifnot(length(memberships)==nrow(selected))
  for (j in seq_len(nrow(selected))) {
    z <- selected[j]
    pick <- memberships[[paste(z$mode,z$split,z$score,z$match)]]
    assignments[[length(assignments)+1L]] <- verify_marker_pick(pick,z,folder)
  }
  side_check(paste0(id,"quality"),paste0(stem,"quality.tsv"),c("mode","key"),c("rep","zero","median_pairs"),
             "rho_to_bap_proxy",atol=1e-12,rtol=0)
  key <- c("source","mode","split","score")
  side_check(paste0(id,"agreement"),paste0(stem,"agreement.tsv"),key,
             signs=c("rho","early","adult","K36","RNA"),atol=1e-12,rtol=0)
  key <- c(key,"match")
  compare_tables(paste0(id,"failures"),new(paste0(stem,"failures.tsv")),old(paste0(stem,"failures.tsv")),key)
  side_check(paste0(id,"splits"),paste0(stem,"splits.tsv"),key,
        c("n_upper","n_lower","natural_nupper","natural_nlower"),c("chosen","validation","held_RNA","adult_K27"))
  side_signs(paste0(id,"splits"),paste0(stem,"splits.tsv"),key,
      c("early_K27","K36_change","ac_change","ub_change"),function(d,q) {
        if (q %in% c("ac_change","ub_change")) d$match!="raw" else d$match %in% c("joint","adult_A","adult_B")
      })
  side_check(paste0(id,"events"),paste0(stem,"events.tsv"),c(key,"subset","endpoint"),
       c("events_case","n_case","events_other","n_other","nchrom","eligible_boot","nonzero_boot",
       "n_case_chr","n_other_chr"),signs=c("diff","diff_lo","diff_hi"),atol=1e-12,rtol=0)
  key <- setdiff(key,"split")
  side_check(paste0(id,"weights"),paste0(stem,"weights.tsv.gz"),c(key,"landmark"),
       signs=c("high","low"),rtol=0)
  key <- c(key,"statistic")
  side_check(paste0(id,"samples"),paste0(stem,"libs.tsv.gz"),c(key,"key"),"rep","contrast")
  side_check(paste0(id,"effects"),paste0(stem,"effects.tsv"),key,c("p12_n","adult_n"),
        c(effect_limits,chromosome_limits,"RNA_held"))
  side_signs(paste0(id,"effects"),paste0(stem,"effects.tsv"),key,
     c("K36_change","H3K27ac","H2Aub"),function(d,q) {
       if (q %in% c("H3K27ac","H2Aub")) d$match!="raw" else d$match %in% c("joint","adult_A","adult_B")
     })
}
verify_marker_series(assignments,"29ms08")
