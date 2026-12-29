# From research/R after replay_62_integrated.py and the 62v–w ordered rerun.
# Rscript verification/rna/check_62vw.R
source("verification/rna/integrated_checks.R")
source("62_mixture_critique/strand_arithmetic.R")
ordered <- "verification/rna/iterations/62_sampling_order"
d <- paired_strands()
positions <- read62("sampling_sites.tsv.gz")
design <- ordered_design(d$panel)
stopifnot(identical(positions$site,seq_len(nrow(d$panel))),
          identical(positions$chrom,d$panel$chrom),all(positions$pos0==d$panel$pos0),
          all(positions$code==d$panel$code),all(positions$shift==d$panel$shift))
em <- match(c(paste0("ctrl_",pair_labels),paste0("mut_",pair_labels)),d$samples$em)
fields <- list(chrom=d$chrom,pos=positions$pos0,tail=positions$tail,background=positions$background,
               partition=positions$partition,gain=as.matrix(d$panel[paste0("gain",screens)]),
               evo_depth=d$depth,em_depth=d$em_depth[,em,])
observed <- lapply(names(fields),function(name) digest_record("strand_panel",name,fields[[name]]))
comparison <- list(check_matrix("design",design,tol=0))
members <- read62("sampling_membership.rds")
fits <- read62("sampling_fits.rds")
historical <- read62("sampling_fits.rds",ordered)
support <- read62("sampling_support.tsv")
stopifnot(identical(members,read62("sampling_membership.rds",ordered)),nrow(support)==272L,
          identical(positions,read62("sampling_sites.tsv.gz",ordered)))
for (i in seq_len(nrow(support))) {
  job <- support[i,]
  label <- paste(job$sample,job$pair,job$screen,sep="_")
  use <- members[[label]]
  stopifnot(length(use)==job$n)
  y <- paired_response(d,job$pair,use,"pool")
  response <- cbind(y,y[,"M"]-y[,"H"],y[,"M"]-.5*y[,"T"])
  observed <- c(observed,list(digest_record(label,"sites",use-1L),
    digest_record(label,"response",response,integer=FALSE),
    digest_record(label,"evo",match(job$pair,pair_keys)+7L),
    digest_record(label,"em",match(job$pair,pair_labels)-1L)))
  ordinary <- fits[[label]][,"A",]
  ordered_fit <- historical[[label]][,"A",]
  stopifnot(identical(dimnames(ordinary),list(c("full",autosomes),sampling_fields)))
  comparison[[paste(label,"ordinary")]] <- check_matrix(label,ordinary)
  comparison[[paste(label,"ordered")]] <- check_matrix(label,ordered_fit)
  comparison[[paste(label,"effect")]] <- check_matrix(paste(label,"two orders"),ordinary,ordered_fit)
}
expected <- subset(digests,!comparison %in% c("background","windows") & !grepl("^rescreen",comparison))
check_digests(do.call(rbind,observed),expected,"62v_digests.tsv")
check_matrices(comparison,"62v_matrices.tsv")
checks <- list()
for (name in c("sampling.tsv","sampling_support.tsv")) {
  key <- if (name=="sampling.tsv") c("sample","term") else c("sample","pair","screen")
  for (directory in c(out,ordered)) for (raw in c(TRUE,FALSE)) {
    report <- integrated_table(name,key,read62(name,directory),fitted=TRUE,raw=raw,exact="n")
    report$table <- paste(if(directory==out) "R" else "historical",report$table)
    checks[[length(checks)+1L]] <- report
  }
}
# Independent verification of every paired averaged omission from
# the captured unrounded Python models, including both subtractions.
blocks <- read62("sampling_omissions.rds")
estimated <- list()
for (sample in unique(support$sample)) {
  take <- support[support$sample==sample,]
  ids <- with(take,paste(sample,pair,screen,sep="_"))
  estimated[[sample]] <- Reduce("+",model_reference[ids])/length(ids)
}
estimated$uniform_minus_target <- estimated$uniform-estimated$target
estimated$disjoint_difference <- estimated$uniform_only-estimated$target_only
rows <- lapply(names(estimated),function(sample)
  check_matrix(sample,blocks[[sample]],estimated[[sample]]))
check_matrices(rows,"62w_omissions.tsv")
summaries <- read62("sampling_partitions.tsv")
check <- read62("raw_sampling.tsv",replay)
ref <- subset(check,startsWith(sample,"partition") & term=="M_minus_H")
stopifnot(sum(summaries$H_decrease_at_least_M)==sum(ref$value>=0),all(summaries$both_fall))
stats <- function(z) c(count=length(z),mean=mean(z),sd=sd(z),quantile(z),nonnegative=sum(z>=0))
checks[[9]] <- compare_sheet(as.data.frame(t(stats(summaries$value))),as.data.frame(t(stats(ref$value))),
                             "partition summaries",atol=1e-9,rtol=1e-9)
write_checks(do.call(rbind,checks),file.path(products,"62vw.tsv"))
