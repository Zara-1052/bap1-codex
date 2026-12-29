# From research/R in mariner_env   Rscript verification/rna/check_61_release.R
# Reproduce the study verification and map the 194 original products.
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
study <- dirname(archived61)
sha <- function(path) digest::digest(file=path,serialize=FALSE,algo="sha256")
inputs <- read.delim("verification/rna/61_inputs.tsv")
stopifnot(nrow(inputs)==41L+5L,all(inputs$matched[inputs$available]))
print(inputs[!inputs$available,c("source","role")])
full <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
index <- read.delim("../investigations/masking/results/reference_checks.tsv")
stopifnot(file.exists(paste0(full,".fai")),sha(full) %in% index$sha256)

# Check every insertion matrix against its two length strata, recount
# totals, and the independent chromosome and sample keys.
x <- read61("elements.rds")
raw <- bulk_counts()
counts <- read61("endpoint_recount.tsv")
stopifnot(all(raw==bulk_counts("end_short")+bulk_counts("end_long")),all(bulk_counts("end_dup")>=raw),
          identical(counts$library,bulk_names),all(counts$counts==colSums(raw)),all(counts$identical==nrow(x)),
          sum(counts$identical)==3096624L,sum(x$clear & x$away)==50091L,sum(x$clear)==129861L,
          sum(read61("states.tsv")$n)==28579L)
p <- read61("panels.rds")
selected <- subset(p,mode=="main" & split=="11")
sets <- setNames(lapply(selected$ordered_ids,function(ids) ids+1L),selected$name)
stopifnot(!length(intersect(sets$R_gain,sets$L_both)),length(intersect(sets$R_gain,sets$G_both))==28L)
for (sex in c("F","M")) {
  use <- subset(p,mode=="main" & arm==sex & kind %in% c("specific","bright","pair","similar"))
  ids <- unique(unlist(use$ordered_ids,use.names=FALSE))+1L
  stopifnot(nrow(use)==58L,all(use$number==500L),all(x$nearest_target[ids]>5000L))
  cat(sex,length(ids),"distinct marker sites\n")
}
pairs <- list(c("G_both","G_neither"),c("L_acloss","L_rest"),c("R_gain","R_below"),c("L_both","G_acloss"))
for (i in seq_along(pairs)) {
  names <- pairs[[i]]
  y <- log2(colMeans(raw[sets[[names[1]]],])/colMeans(raw[sets[[names[2]]],]))
  fit <- library_effect(y)
  stopifnot(fit$permutations==2L,abs(fit$effect-c(.3903,-.4650,.7864,.7318)[i])<=.00006)
  cat(names,fit$effect,fit$lo,fit$hi,"\n")
}
summary <- read61("opposite_reference.tsv")
profiles <- read61("opposite_profiles.tsv.gz")
for (k in seq_len(nrow(summary))) {
  d <- summary[k,]
  ref <- subset(profiles,mode==d$mode & split==d$split & distal==d$distal & disjoint==d$disjoint &
                  ref==d$ref & state %in% early_states)
  hits <- sum(ref$a_vs_adult<1 & ref$b_vs_adult>1)
  stopifnot(nrow(ref)==8L,all(ref$positive_totals),hits==d$n_earlier_opposed,d$disjoint || hits==8L)
}
empirical <- subset(read61("recovery_calibrated.tsv"),donor!="P63mat")
stopifnot(all(empirical$a_vs_adult<1 & empirical$b_vs_adult>1))
ages <- subset(read61("figure_age_libraries.tsv"),group=="P04P07diff")
for (d in split(ages,ages$train)) {
  stopifnot(identical(d$sample,bulk_names),min(d$ratio[mutant])>max(d$ratio[!mutant]),
            abs(mean(d$ratio[mutant])-mean(d$ratio[!mutant])-.149)<.0001)
}

# Confirm every certificate, paired bound, reassignment test and projected
# covariance used for the central interpretation.
tests <- read61("paired_primary.tsv")
proofs <- read61("proof_checks.tsv")
central <- subset(tests,rule=="simultaneous" & origin=="free" & scope=="all")
stopifnot(nrow(tests)==168L,nrow(proofs)==nrow(tests),sum(!is.na(proofs$minimum))==107L,
          min(proofs$minimum,na.rm=TRUE)>1e-9,nrow(central)==4L,!any(central$compatible_outer),
          min(central$extra_lo)>.05)
n <- 0L
for (arm in c("F","M","both")) for (part in c("main","sensitivity")) {
  limits <- read61(paste0("prediction_pairs_",part,"_",arm,".tsv.gz"))
  tol <- if (part=="main") .004 else .012
  stopifnot(max(limits$attained_min-limits$pred_min,limits$pred_max-limits$attained_max)<tol+2e-6,
            all(limits$attained_min<=limits$attained_max+1e-6))
  n <- n+nrow(limits)
}
calibration <- read61("ratio_calibration_counts.tsv")
fit <- subset(read61("projection.tsv"),mode=="main" & assay=="end" & scale=="anchor" &
                group=="whole" & basis=="states")
stopifnot(n==405L,all(calibration$free_reject==ifelse(calibration$condition=="actual",2L,0L)),
          nrow(fit)==1L,abs(fit$control_fraction-.78319663)<1e-7,abs(fit$fraction-.08928553)<1e-7,
          fit$leave_library_residual_min>0)

# Use the historical producer and complete file identity to resolve
# every R product and comparison. Assignments inside lists have their own
# row-level tests. Figure checks cover data and the saved render paths.
catalog <- read61("catalog.tsv",archived61)
available <- c(file.path("results",setdiff(list.files(archived61),"catalog.tsv")),
               file.path("figures",list.files(file.path(study,"figures"))))
stopifnot(!anyDuplicated(catalog$file),setequal(available,catalog$file))
chapters <- c(audit="a",count="b",fine="c",panels="d",source="f",scope="g",recurrence="g",
  audit_response="h",exchanges="i",diagnose="k",bounds="l",joint="m",empirical="n",
  marker_caps="o",match="p",heldout="q",projection="r",paired_lp="t",calibration="u",
  certify="v",age="w",age_direct="y",refit="z",distant="aa",witness="ab",
  cell_design="ac",cell_profiles="ad",cell_recheck="ae",precision="ag2",opposite="ah",
  crossed="ai",recovery="aj",figures="ak",counterfigure="am",verify="release")
arrow <- reticulate::import("pyarrow.parquet",convert=FALSE)
record <- function(i) {
  item <- catalog[i,]
  file <- basename(item$file)
  original <- file.path(study,item$file)
  writer <- sub("[.](py|R)$","",basename(item$producer))
  figure <- startsWith(item$file,"figures/")
  stopifnot(file.info(original)$size==item$bytes,sha(original)==item$sha256)
  if (endsWith(file,".parquet")) {
    meta <- arrow$read_metadata(original)
    dims <- c(reticulate::py_to_r(meta$num_rows),reticulate::py_to_r(meta$num_columns))
  } else if (!figure) {
    stream <- if (endsWith(file,".gz")) gzfile(original,"rt") else file(original,"rt")
    values <- readLines(stream)
    close(stream)
    dims <- c(length(values)-1L,length(strsplit(values[1],"\t",fixed=TRUE)[[1]]))
  } else dims <- c(1L,1L)
  stopifnot(all(dims==c(item$rows,item$fields)))
  log <- if (writer=="verify") "verify_1.log" else item$log
  lines <- readLines(file.path(study,"logs",log),warn=FALSE)
  stopifnot(startsWith(tail(lines,1),"exit 0"),
            any(grepl(paste(sha(file.path(study,item$producer)),item$producer,sep="  "),lines,fixed=TRUE)))
  stage <- unname(chapters[writer])
  if (file=="endpoint_recount.tsv") stage <- "b"
  if (file %in% c("contrasts.tsv.gz","effects.tsv.gz","libraries.tsv.gz")) stage <- "e"
  if (file=="source_ratios.tsv.gz") stage <- "f"
  if (grepl("^projection_(calibrated|transfer)",file)) stage <- "s"
  if (grepl("^age_(overlap|disjoint)",file)) stage <- "x"
  if (startsWith(file,"cell_model")) stage <- "af"
  if (file=="reassigned_cells.tsv.gz") stage <- "ag"
  if (grepl("^ages[.]|^figure_age_",file)) stage <- "al"
  evidence <- if (stage %in% c("ak","al","am")) "figures" else if (stage %in% c("r","s")) "rs" else stage
  if (stage=="l") evidence <- paste0("l_",sub("^.*_(main|sensitivity)_([FM]|both)[.].*$","\\1_\\2",file))
  if (stage=="p") evidence <- paste0("p_",sub("^match_([a-z]+).*$","\\1",file))
  if (stage=="t") evidence <- paste0("t_",sub("^paired_([a-z]+).*$","\\1",file))
  report <- paste0("verification/rna/61",evidence,".tsv")
  section <- if (writer=="verify") "verification/rna/check_61_release.R" else
    Sys.glob(paste0("61_state_mixture/section_61",stage,"_*.R"))
  product <- if (figure) file.path("61_state_mixture/figures",file) else
    file.path(observed61,sub("[.]parquet$",".rds",file))
  if (writer=="count" && endsWith(file,".parquet")) product <- file.path(observed61,"insertions",basename(product))
  if (file %in% c("retained.tsv","inputs.tsv")) {
    report <- product <- "verification/rna/61_inputs.tsv"
    section <- "verification/rna/check_61a.R"
  }
  if (length(section)!=1L || !file.exists(section) || !file.exists(product) || !file.exists(report)) {
    stop(file," ",section," ",product," ",report)
  }
  if (figure) {
    if (endsWith(file,".pdf")) stopifnot(rawToChar(readBin(product,"raw",5L))=="%PDF-",file.size(product)>20000)
    if (endsWith(file,".png")) stopifnot(file.size(product)>60000)
  }
  data.frame(original=item$file,producer=item$producer,source_log=log,source_sha256=item$sha256,
             rows=item$rows,fields=item$fields,section=section,product=product,r_sha256=sha(product),
             comparison=report)
}
release <- do.call(rbind,lapply(seq_len(nrow(catalog)),record))
for (report in setdiff(unique(release$comparison),"verification/rna/61_inputs.tsv")) {
  checks <- read.delim(report)
  if (!"pass" %in% names(checks) || !all(checks$pass)) stop("Inspect ",report)
}
write.table(release,"verification/rna/61_release.tsv",sep="\t",quote=FALSE,row.names=FALSE)
cat(nrow(release),"original tables and figures, all source hashes, logs and R comparisons mapped.\n")
