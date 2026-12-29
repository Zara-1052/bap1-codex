source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Exact 250 bp count windows, flags and depth, double log ratios
# within 2e-14 for arithmetic order. Archived group means were
# printed with four decimal places. Test ties and all assignments.
source("shared/formats.R")
dir <- file.path(out,"windows")
x <- readRDS(file.path(dir,"panel.rds"))
r <- readRDS(file.path(dir,"window_effects.rds"))
w <- as.data.table(read_parquet("../investigations/acquisition/results/windows.parquet"))
counts <- cbind(x$sites,as.data.table(x$counts))
setnames(counts,colnames(x$counts),x$samples$sample)
old <- as.data.table(read_parquet(file.path(reference,"kr_window_ring_counts.parquet")))
effect <- as.data.table(read_parquet(file.path(reference,"kr_window_ring_d.parquet")))
compare_tables("25ab_counts",counts,old,c("chrom","start"))
compare_tables("25ab_effects",r$effects,effect,c("chrom","start"),grep("^d_",names(effect),value=TRUE),
               atol=2e-14,thresholds=list(d_orig=.5,d_p3=.5,d_p4=0))
stopifnot(all(counts$chrom==w$chrom),all(counts$start==w$start),
          all(w$flag_ring==r$flags$orig_p1p2p3),all(w$ring_pool==effect$pool_orig),
          all(x$depth==take("../investigations/acquisition/results","counts_base.tsv")[match(x$samples$sample,sample),unique]))
print(c(primary=max(abs(w$ring_d-r$effects$d_orig)),p4=max(abs(w$ring_extra_d-r$effects$d_p4))))
n0 <- sum(w$flag_ring)
select_top <- function(d,raw) {
  threshold <- sort(d[raw>=10L],decreasing=TRUE)[n0]
  list(keep=raw>=10L & d>=threshold,cut=threshold,ties=sum(raw>=10L & d==threshold))
}
a <- select_top(effect$d_del,effect$pool_del)
b <- select_top(effect$d_undel,effect$pool_undel)
print(c(threshold=a$cut,ties=a$ties,n_selected=sum(a$keep),requested=n0))
stopifnot(all(a$keep==r$flags$deleted_p3p4_rankmatched),all(b$keep==r$flags$undeleted_p1p2_rankmatched))
membership <- readRDS(file.path(dir,"arm_membership.rds"))
for (s in c("11","12","21","22")) {
  gain <- w[[paste0("gain",s)]]
  for (name in names(r$flags)) {
    keep <- r$flags[[name]]
    m <- membership$arms[[paste(s,name,sep="_")]]
    stopifnot(identical(m$KR,which(gain & w$flag_k4 & keep & !w$flag_ac_loss)),
      identical(m$Ac,which(gain & w$flag_ac_loss & !(w$flag_k4 & keep))))
  }
}
compare_printed("25ac_by_screen",take(dir,"by_screen.tsv"),take(reference,"kr_membership_effects.tsv"),
                c("screen","definition"),"%.4f",
                exact=c("n_gain","n_KR","n_Ac","KR_retained_from_orig","KR_dropped_from_orig","KR_added"))
compare_printed("25ac_across_screens",take(dir,"mean_across_screens.tsv"),
               take(reference,"kr_membership_effects_screen_mean.tsv"),"definition","%.4f")
f <- take(dir,"first_screen.tsv")
quoted <- readLines(file.path(logs,"windows_ring.log"))
lines <- sprintf("screen 11 gain & k4 & ring[%s]: %d/%d below -5 points",f$definition,f$below,f$n)
stopifnot(sum(lines %in% quoted)==4L)
# Reconstruct every random draw using the archived NumPy environment
# and original count tables. This is a replay, not stored original draws.
sim <- readRDS(file.path(dir,"poisson_counts.rds"))
d <- take(dir,"depth.tsv")
stopifnot(all(sim$rows==which(w$ring_pool>=10L)),sum(w$flag_ring)==21670L,length(sim$rows)==101235L,
          all(d$depth==c(7,3,4,3,3,3,2,2,6,4,2,3,1,4,2,2)),
          all(d$pooled==rep(c(22,20),each=8L)),
          max(abs(d$fraction_any_zero-rep(c(.3384205067417395,.3952468850946008),each=8L)))<2e-15)
connection <- gzfile("verification/chromatin/25ad_draws.gz","rb")
for (trial in sim$draws) {
  original <- readBin(connection,integer(),n=length(trial),endian="little")
  if (!identical(original,as.integer(trial))) {
    print(which(original!=as.integer(trial))[1])
    stop("Seeded draw differs")
  }
}
stopifnot(length(readBin(connection,integer(),n=1L))==0L)
close(connection)
correlation <- take(dir,"correlations.tsv")
stopifnot(all(round(correlation[iteration==0L,r],3)==c(.113,.041,.058,.036,.042,.048)))
value <- correlation[iteration>0L,.(lo=min(r),med=median(r),hi=max(r))]
stopifnot(all(round(as.numeric(value),3)==c(.139,.179,.222)))
print(value)
cat("All",length(sim$rows)*40L,"seeded Poisson draws match the independent original-language replay.\n")
