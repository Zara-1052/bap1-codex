# 45_acquisition/section_45ae_full_history.R
# Which observations can be compared at similar normal DNA and chromatin states?
# Unit: one unique 500 bp tile retained in any large normal change group.
# Inputs: 45h/l, 45v and 45aa–ac. Chromosome, start and width define the join.
# Outputs: 45_acquisition/tables/{full_panel.rds,history_eligibility.tsv.gz}
# Working directory: research/R
# Rscript 45_acquisition/section_45ae_full_history.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/outside_dna.R")
source("45_acquisition/history_variables.R")
tables <- "45_acquisition/tables"
read_input <- function(name) readRDS(file.path(tables,paste0(name,".rds")))
x <- read_input("panel")
windows <- read_input("windows")
atlas <- read_input("panel_cre")
manifest <- read.delim(file.path(tables,"independent_grid.tsv"))
key <- c("chrom","start","end","center")
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(x[c("chrom","start")]),all(windows$cre_order==atlas$cre_order),
          all(windows$cre_distance==atlas$cre_distance))

# 1. All sources follow the ordered site panel. Check the full key
# before combining. The absence of an overlapping atlas element leaves
# the stage-specific comparison unobserved.
for (name in c("regional","lab","frank","zhao")) {
  v <- read_input(paste0(name,"_covariates"))
  for (field in key) stopifnot(all(x[[field]]==v[[field]]))
  extra <- setdiff(names(v),key)
  stopifnot(!any(extra %in% names(x)))
  x[extra] <- v[extra]
}
x <- bind_cols(x,atlas)
he <- list()
me1 <- list()
for (chr in autosomes) {
  i <- which(x$chrom==chr)
  signal <- readRDS(file.path("45_acquisition/profiles/me1",paste0(chr,".rds")))
  public <- outside_table(chr,"tiles","he3",manifest)
  a <- match(x$start[i],signal$start)
  b <- match(x$start[i],public$start)
  stopifnot(!anyNA(a),!anyNA(b),!anyDuplicated(a),!anyDuplicated(b),
            all(signal$chrom[a]==chr),all(public$chrom[b]==chr))
  me1[[chr]] <- data.frame(index=i,signal[a,setdiff(names(signal),c("chrom","start"))])
  values <- data.frame(index=i,external_n=public$n[b])
  for (tag in c("W7","T7","W79","T79"))
    values[[tag]] <- float32(rowMeans(public[b,paste0(tag,"_",1:2)]))
  he[[chr]] <- values
}
recover_order <- function(parts) {
  values <- arrange(bind_rows(parts),index)
  stopifnot(identical(values$index,seq_len(nrow(x))))
  select(values,-index)
}
x <- bind_cols(x,recover_order(he),recover_order(me1))
print(x[1:4,c("chrom","start","external_n","W7","T7","W79","T79","me1_c")])

# 2. Match the recorded precision at each source. The normal IVEd
# covariates used a float32 offset and log before model fitting. The
# Frank measurements are unrounded double CPMs in the same 1 kb interval.
np <- reticulate::import("numpy",convert=FALSE)
log_base2 <- function(y) array_from_file(np$log2(np$array(as.numeric(y))))
normal_log <- function(y) {
  source <- np$array(y,dtype="float32")
  array_from_file(np$log2(np$add(source,np$float32(.05))))
}
data <- list(log_n=log_base2(x$n),log_nref=log_base2(x$nref),log_tss=log_base2(1+x$any_tss),
             log_cgi=log_base2(1+x$island_unmasked),atlas_member=x$cre_distance<=500)
for (tag in c("d4","d8","d14")) data[[tag]] <- normal_log(x[[paste0("normal_",tag,"_near")]])
for (age in c("P7","P60")) {
  first <- x[[paste0("Frank_",age,"_1_near")]]
  second <- x[[paste0("Frank_",age,"_2_near")]]
  data[[age]] <- log_base2(.1+(first+second)/2)
}
for (mark in c("ub","k36me2","z","zac","zub","gst")) {
  data[[paste0(mark,"_c")]] <- x[[paste0("lab_adult_",mark,"_near_ctrl")]]
  data[[paste0(mark,"_d")]] <- x[[paste0("lab_adult_",mark,"_near_d")]]
}
data$ub12_c <- x$lab_P12_ub_near_ctrl
data$ub12_d <- x$lab_P12_ub_near_d
data$k4_12_ref <- x$lab_P12_k4_near_ctrl
for (tag in cell_stages)
  x[[tag]] <- ifelse(data$atlas_member,log_base2(x[[tag]]+.25),NA_real_)
stopifnot(!any(names(data) %in% names(x)))
full <- bind_cols(x,as.data.frame(data))
stopifnot(!anyDuplicated(names(full)))
saveRDS(full,file.path(tables,"full_panel.rds"),compress=FALSE)

# 3. The common, atlas and regional comparisons each hold support
# fixed. Inspect a missing row before restriction to a matched stratum.
eligible <- full[c("chrom","start","external_n","atlas_member")]
for (study in c("common","atlas","region")) {
  selection <- history_support(full,study)
  eligible[[paste0(study,"_complete")]] <- selection$known
  eligible[[study]] <- selection$valid
}
print(table(eligible$common,eligible$atlas,eligible$region))
print(head(eligible[eligible$common & !eligible$region, ]))
data.table::fwrite(eligible,file.path(tables,"history_eligibility.tsv.gz"),sep="\t",na="NA")
cat(nrow(full),"windows in",ncol(full),"fields saved in",tables,"\n")
