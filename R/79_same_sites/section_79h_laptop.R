# 79_same_sites/section_79h_laptop.R
# Can the mean and strand estimates be recovered on a laptop from the saved data?
# Unit: a held-out pool contrast, on whole windows or the common CpG subset.
# Inputs: see local_inputs in laptop_data.R, including the two original DNA ZIPs,
# 45a and l, 55a and b2 weights, 56a order, 58a specification and 79a compact tables.
# Outputs: 79_same_sites/tables/local_{sources,sites,estimates,support}.tsv,
# local_profiles.rds and local_inputs.tsv
# Working directory: research/R
# Rscript 79_same_sites/section_79h_laptop.R

source("79_same_sites/laptop_data.R")
source("79_same_sites/laptop_estimates.R")
modes <- c(core="calibrated",common="full")
arms <- c("KR","Ac")
pairs <- c("F2","M2","F1","M1")
stages <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
data <- read_paired_dna()
panel <- data$panel
dna <- readRDS(local_inputs[["dna"]])
windows <- readRDS(local_inputs[["windows"]])
weights <- readRDS(local_inputs[["weights"]])
jobs <- portable_pairs(data$pools,read.delim(local_inputs[["calibration"]]))
scores <- read_scores(panel)
dir.create(local_tables,recursive=TRUE,showWarnings=FALSE)
cat(nrow(panel),"positions,",sum(data$ev_complete),"complete in evoC,",
    sum(data$common),"also complete in adult EM-seq\n")
input_log <- data.frame(role=names(local_inputs),file=unname(local_inputs),bytes=file.size(local_inputs),
      sha256=vapply(local_inputs,function(f) digest::digest(file=f,algo="sha256"),""))
write_precise(input_log,file.path(local_tables,"local_inputs.tsv"))

# 1. Infer membership again from the measured H3K4me3, RING1B and
# H3K27ac counts and changes. Keep windows with both flags out of both
# comparisons. A missing location cannot contribute to a positive screen.
kr <- with(windows,k4_pool>=10 & ring_pool>=10 & k4_d>.5 & ring_d>.5)
ac <- with(windows,ac_pool>=10 & ac_d< -.5)
key <- function(x) paste(x$chrom,x$start)
at <- match(key(panel),key(windows))
stopifnot(!anyDuplicated(key(windows)),!anyNA(at[panel$tail]),
          all(kr==windows$flag_both),all(ac==windows$flag_ac_loss),
          all(dna$chrom==windows$chrom),all(dna$start==windows$start),all(dna$n==windows$n))
print(table(kr,ac))
normal_gain <- function(job) {
  c <- as.matrix(dna[paste0("total",job$screen-1L)])
  gain <- rowMeans(c[,3:4])-rowMeans(c[,1:2])>=20
  column <- paste0("gain",job$early,job$adult)
  selected <- !is.na(at) & gain[at] & panel$tail
  stopifnot(all(gain==windows[[column]]),all(selected==(panel$tail & panel[[column]])))
  selected
}

# 2. Re-estimate the original strand slope in one sample at a time.
# A direct gap instead uses strongly oriented sites covered in all 16
# evoC pools. Each source uses its own coverage requirement.
source_estimates <- function(job) {
  selected <- normal_gain(job)
  strong <- selected & data$ev_complete & abs(scores[,"A"])>=2
  records <- lapply(seq_along(job$test),function(k) {
    j <- job$test[k]
    response <- simplify2array(lapply(data$ev,function(y) y[, ,j]))
    fit <- source_slope(scores,response,selected)
    em <- if (k<=2L) NA_real_ else source_slope(scores,data$em[, ,j-8L,drop=FALSE],selected)
    signed <- (response[strong,1,1]-response[strong,2,1])*sign(scores[strong,"A"])
    data.frame(early=job$early,adult=job$adult,sex=job$sex,stage=stages[k],
               sample=data$pools$sample_id[j],T=fit[1],M=fit[2],H=fit[3],EM=em,gap=mean(signed))
  })
  do.call(rbind,records)
}
sources <- do.call(rbind,lapply(jobs,source_estimates))
print(head(sources,4))
# Subtract only after averaging the repeated screen estimates.
changes <- function(x) {
  average <- vapply(stages,function(s) mean(x[sources$stage==s]),0.0)
  p12 <- average[2]-average[1]
  adult <- average[4]-average[3]
  setNames(c(average,p12,adult,adult-p12),c(stages,"P12","adult","interaction"))
}
contrast <- data.frame(effect=c(stages,"P12","adult","interaction"),
           lapply(sources[c("T","M","H","EM","gap")],changes),row.names=NULL)
print(contrast)
write_precise(sources,file.path(local_tables,"local_sources.tsv"))
write_precise(contrast,file.path(local_tables,"local_sites.tsv"))

# 3. Reassign the original window weights to the sampled common sites.
# Whole-window effects use the complete original support. Strand effects
# re-normalize after removing unrepresented windows and each chromosome.
profiles <- support <- list()
for (name in names(jobs)) {
  job <- jobs[[name]]
  selected <- normal_gain(job)
  paired <- adult_difference(data,job$test)
  for (mode in names(modes)) {
    match_fit <- weights[weights$mode==mode & weights$model==modes[[mode]] &
      weights$early==job$early & weights$adult==job$adult & weights$test_sex==job$sex, ]
    stopifnot(!anyDuplicated(match_fit$site),all(match_fit$weight>0))
    for (arm in arms) {
      w <- match_fit[match_fit$case==(arm=="KR"), ]
      rows <- w$site+1L
      stopifnot(all(kr[rows]==(arm=="KR")),all(ac[rows]!=(arm=="KR")),
        all(windows[[paste0("gain",job$early,job$adult)]][rows]),abs(sum(w$weight)-1)<1e-9)
      whole <- whole_window(dna,job$test,rows,w$weight)
      mass <- numeric(nrow(dna))
      mass[rows] <- w$weight
      i <- which(selected & data$common & mass[at]>0)
      used <- at[i]
      n <- tabulate(used,nbins=length(mass))
      v <- mass[used]/n[used]
      stopifnot(abs(sum(v)-sum(mass[n>0]))<1e-9)
      restricted <- partial_slope(scores[i, ],paired[i, , ],data$chrom[i],v)
      profiles[[name]][[paste(mode,arm)]] <- cbind(whole,restricted)
      support[[paste(name,mode,arm)]] <- data.frame(mode,arm,early=job$early,adult=job$adult,
                          sex=job$sex,sites=length(i),windows=sum(n>0),mass=sum(v))
    }
    profiles[[name]][[paste(mode,"KR_minus_Ac")]] <-
       profiles[[name]][[paste(mode,"KR")]]-profiles[[name]][[paste(mode,"Ac")]]
  }
  cat(name,"window and site effects complete\n")
}

# 4. Average over eight assignments using the same omission in every
# assignment. Four physical adult pairs give the four sample estimates.
results <- list()
for (mode in names(modes)) for (arm in c(arms,"KR_minus_Ac"))
  results[[paste(mode,arm)]] <- summarize_local(profiles,arm,mode,jobs)
estimates <- do.call(rbind,results)
print(subset(estimates,mode=="core" & item %in% c("total_adult","T_d_mean","T_d_slope","EM_d_slope")))
stopifnot(nrow(estimates)==174L)
write_precise(do.call(rbind,support),file.path(local_tables,"local_support.tsv"))
write_precise(estimates,file.path(local_tables,"local_estimates.tsv"))
saveRDS(profiles,file.path(local_tables,"local_profiles.rds"))
cat(nrow(estimates),"estimates with genomic intervals in",local_tables,"\n")
