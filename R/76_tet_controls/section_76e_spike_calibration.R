# 76_tet_controls/section_76e_spike_calibration.R
# What if the control molecules' conversion efficiencies held for genomic CpGs?
# Unit: a known control position or a region mean in a TKO and WT comparison.
# Inputs: 69e R1 control summaries, supplied WT2 control records, 76b counts and 72a draws.
# Outputs: 76_tet_controls/tables/spike_rates.tsv, control_sites.tsv.gz,
# response_matrices.rds and spike_sensitivity.tsv.gz
# Working directory: research/R
# Rscript 76_tet_controls/section_76e_spike_calibration.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/technical_effects.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
prefix <- "69_strand_index/controls"
supplied <- "../investigations/tet_reference/results"
runs <- data.frame(sample=rep(c("TK","WT1","WT2"),each=2L),
            assay=rep(c("Ox","BS"),3L),run=pc_runs)
rules <- c("all","quality","quality_cg","quality_per_site","quality_plus","quality_minus")
minimum <- 20L
draws <- rbind(observed=rep(1,19L),pc_draws())

# 1. Each molecule can report several known bases. Count physical
# read starts separately from summed control positions. WT2 keeps
# only the recorded summaries because its sequence is unavailable.
positions <- list()
for (i in seq_len(nrow(runs))) {
  run <- runs$run[i]
  directory <- if (runs$sample[i]=="WT2") supplied else prefix
  x <- data.table::fread(file.path(directory,paste0(run,"_spikes.tsv")),data.table=FALSE)
  offsets <- data.table::fread(file.path(directory,paste0(run,"_offsets.tsv")),data.table=FALSE)
  stopifnot(all(x$run==run),all(offsets$run==run),!anyDuplicated(x[c("sequence","strand","offset")]))
  positions[[run]] <- data.frame(sample=runs$sample[i],assay=runs$assay[i],reads=sum(offsets$reads),x)
}
sites <- bind_rows(positions)
print(head(sites))
write_precise(sites,file.path(control_tables,"control_sites.tsv.gz"))

# 2. Control rates are either pooled across bases or averaged over
# the positions with at least 20 high-quality observations apiece.
# The plus/minus sensitivities refer to the template orientation.
measure_controls <- function(rule) {
  y <- sites
  y$bases <- if (rule=="all") y$n else y$n_high
  y$kept_C <- if (rule=="all") y$C else y$C_high
  y <- filter(y,bases>0)
  if (rule=="quality_cg") y <- filter(y,cg)
  if (rule=="quality_per_site") y <- filter(y,bases>=minimum)
  if (rule=="quality_plus") y <- filter(y,strand=="+")
  if (rule=="quality_minus") y <- filter(y,strand=="-")
  y %>% group_by(sample,run,assay,state) %>% summarise(key=rule,n_positions=n(),reads=first(reads),
         rate=if (rule=="quality_per_site") mean(kept_C/bases) else sum(kept_C)/sum(bases),
         bases=sum(bases),kept_C=sum(kept_C),.groups="drop")
}
rates <- bind_rows(lapply(rules,measure_controls))
print(filter(rates,key=="quality"))
write_precise(rates,file.path(control_tables,"spike_rates.tsv"))

# 3. BS and OxBS retention are mixtures of unmodified C, M and H.
# Subtract C retention from the two observed proportions and from
# both modified-state columns, then solve the two equations for M
# and H. A small negative H is allowed in the sensitivity test.
response <- function(sample,rule) {
  x <- rates[rates$sample==sample & rates$key==rule, ]
  mat <- matrix(NA_real_,2L,3L,dimnames=list(c("BS","Ox"),c("C","5mC","5hmC")))
  mat[cbind(x$assay,x$state)] <- x$rate
  stopifnot(nrow(x)==6L,!anyNA(mat))
  coefficients <- mat[,2:3]-mat[,1]
  condition <- kappa(coefficients,exact=TRUE)
  if (condition>=10) stop("Poorly determined correction in ",sample," ",rule)
  list(rates=mat,intercept=mat[,1],coefficients=coefficients,inverse=solve(coefficients),condition=condition)
}
calibration <- list()
for (sample in unique(runs$sample)) for (rule in rules) {
  calibration[[paste(sample,rule)]] <- response(sample,rule)
}
print(calibration[["TK quality"]])
saveRDS(calibration,file.path(control_tables,"response_matrices.rds"))
correct_h <- function(scores,label,sample,rule) {
  observed <- scores[,paste0(label,c("_s","_m")),drop=FALSE]
  if (rule=="none") return(observed[,1]-observed[,2])
  model <- calibration[[paste(sample,rule)]]
  centered <- sweep(observed,2,100*model$intercept,"-")
  drop(centered %*% model$inverse[2, ])
}

# 4. Use the corresponding assay pair for each WT first. Then
# average corrected WT changes. These are fixed control response
# matrices. The intervals do not include calibration error. R2 and
# the combined analysis borrow the measured R1 control rates.
calibrate_window <- function(rows) {
  tag <- rows$control[1]
  base <- technical_rates(rows,draws)
  scores <- base$values
  estimate <- function(rule) {
    tk <- correct_h(scores,"tk","TK",rule)
    if (tag=="both") {
      a <- correct_h(scores,"wt1","WT1",rule)
      b <- correct_h(scores,"wt2","WT2",rule)
      wt <- (a+b)/2
    } else wt <- correct_h(scores,"wt",tag,rule)
    tk-wt
  }
  corrected <- vapply(c("none",rules),estimate,numeric(nrow(draws)))
  standard <- if (tag=="both") "delta_h_mean" else "delta_h"
  stopifnot(isTRUE(all.equal(unname(scores[,standard]),corrected[,"none"],tolerance=1e-10,
                             check.attributes=FALSE)))
  base$values <- corrected
  base
}
technical <- technical_input() %>% filter(support %in% c("six","single"))
out <- list()
for (part in split_technical(technical)) {
  labels <- as.list(part[1,setdiff(technical_keys,"support")])
  windows <- add_spatial(lapply(split(part,part$window),calibrate_window))
  for (name in names(windows)) {
    w <- windows[[name]]
    if (w$regions<15L) next
    limits <- matrix(NA_real_,ncol(w$values),2L)
    if (w$blocks>=10L) limits <- chromosome_limits(w$values[-1, ])
    key <- paste(c(unlist(labels),name),collapse=" ")
    out[[key]] <- data.frame(labels,window=name,correction=colnames(w$values),
          n=unname(w$n),regions=unname(w$regions),delta_h=w$values[1, ],
          lo=limits[,1],hi=limits[,2],row.names=NULL)
  }
}
effects <- bind_rows(out)
print(filter(effects,control=="both",mode=="r1_or_r2",layer=="dyad",weight=="region",
             group=="pc_late",window=="spatial"))
write_precise(effects,file.path(control_tables,"spike_sensitivity.tsv.gz"))
cat(nrow(effects),"calibration sensitivities saved under",control_tables,"\n")
