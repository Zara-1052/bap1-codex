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
out <- "29_raw/tables/precision"
# Membership, integer decisions, missingness and rates of a given
# sign must match. Allow 2e-12 absolute, 1e-13 relative for empirical
# limits, decimal input and rank calculations, and 2e-14 relative
# on small p-values. No change to signs or BH thresholds.
for (age in c("early","adult")) {
  prefix <- paste0("raw_",age,"_")
  tag <- paste0("29r16_",age,"_")
  name <- paste0(prefix,"change_summary.tsv")
  compare_tables(paste0(tag,"summary"),new(name),old(name),c("mode","scale","model","filter","group"),
        c("lfc_p10","lfc_med","lfc_p90","rho"),atol=2e-12,rtol=1e-13)
  name <- paste0(prefix,"robust_sites.tsv.gz")
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$landmark,y$landmark))
  compare_tables(paste0(tag,"sites"),x,y,"landmark",c("min","max","me3_d","e_me3_d"),atol=2e-12,
            thresholds=list(min=0,max=0))
  name <- paste0(prefix,"robust_summary.tsv")
  compare_tables(paste0(tag,"robust"),new(name),old(name),"group")

  # Independently derive all-eight validity by counting rows in the
  # archived model output before the historical groupby min/max.
  fits <- old(paste0(prefix,"change.tsv.gz"))[population=="active" & model=="date" & filter=="pooled"]
  stopifnot(!anyDuplicated(fits,by=c("landmark","mode","scale")))
  valid <- fits[is.finite(logFC),.(n=.N,always_pos=.N==8L && all(logFC>0),
                                 always_neg=.N==8L && all(logFC<0)),by=landmark]
  revised <- new(file.path("complete",paste0(prefix,"robust_sites.tsv.gz")))
  stopifnot(identical(revised$landmark,y$landmark))
  i <- match(y$landmark,valid$landmark)
  stopifnot(all(revised$always_pos==(!is.na(i) & valid$always_pos[i])),
            all(revised$always_neg==(!is.na(i) & valid$always_neg[i])))
  original_other <- setdiff(names(x),c("always_pos","always_neg"))
  stopifnot(identical(revised[,..original_other],x[,..original_other]))
  changed <- y$always_pos!=revised$always_pos | y$always_neg!=revised$always_neg
  details <- new(file.path("complete",paste0(prefix,"direction_changes.tsv")))
  stopifnot(nrow(details)==sum(changed),setequal(details$landmark,y$landmark[changed]),
            !any(y$new_site & changed))
  cat(age,"sign-only corrections",sum(changed),"primary",sum(y$primary & changed),"acquired",sum(y$new_site & changed),"\n")
  print(head(details))
  name <- paste0(prefix,"level_summary.tsv")
  compare_tables(paste0("29r18_",age,"_summary"),new(name),old(name),c("mode","reference","q","group"),
      c("lfc_p10","lfc_med","lfc_p90","rho","cutoff","median_ref_ctrl","median_ref_mut","median_ref_diff",
        "median_level"),atol=2e-12,rtol=1e-13)
  name <- paste0(prefix,"rates.tsv")
  compare_tables(paste0("29r18_",age,"_rates"),new(name),old(name),c("mode","scale","subset","endpoint"),
    c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured"),
    atol=2e-12,rtol=1e-13,thresholds=list(rr=1,rr_lo=1,rr_hi=1))
  for (mode in c("map30","unique")) {
    name <- paste0(prefix,"site_",mode,".tsv.gz")
    a <- new(name)
    b <- old(name)
    stopifnot(identical(a$landmark,b$landmark))
    compare_tables(paste0("29r18_",age,"_",mode),a,b,"landmark")
  }
}
name <- "raw_adult_historic_summary.tsv"
compare_tables("29r19_historic",new(name),old(name),c("mode","scale","model","filter","group"),
               "rho_original",atol=2e-12)
name <- "raw_age_sites.tsv.gz"
# The initial R reader rounded 21 shortest-decimal entries one bit
# away from the 17-digit export. A round-trip decoder reads the same
# binary number from either representation. Require exact agreement
# in every column, including both age-specific records.
read_double <- function(path) {
  pd <- reticulate::import("pandas",convert=FALSE)
  as.data.table(reticulate::py_to_r(pd$read_csv(path,sep="\t",float_precision="round_trip")))
}
compare_tables("29r19_sites",read_double(file.path(out,name)),read_double(file.path(reference,name)),"landmark")
name <- "raw_interaction_summary.tsv"
compare_tables("29r19_models",new(name),old(name),c("mode","scale","group"),
               c("p10","median","p90"),atol=2e-12,rtol=1e-13)
print(new(name)[group %in% c("primary","primary_new_peak") & scale=="depth"])
