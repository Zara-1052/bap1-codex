# From research/R after replay_67_regional.py   Rscript verification/rna/check_67p.R
source("verification/rna/snp_checks.R")
root <- "67_snp_blocks/regional"
replayed <- "verification/rna/iterations/67_regional"
checks <- direct <- list()
keys <- c("lib","chrom","mb")
joint <- read67("joint_calls.tsv.gz",root)
data.table::setDTthreads(1L)
tally <- read67("agreement.tsv",root)
for (branch in c("first","s11","k6")) {
  current <- file.path(root,branch)
  source <- file.path(replayed,branch)
  release <- if (branch=="first") review67 else file.path(review67,branch)
  calls <- read67("window_calls.tsv.gz",current)
  old <- read67("window_calls.tsv.gz",release)
  replay <- read67("window_calls.tsv.gz",source)
  checks[[paste(branch,"computed")]] <- compare_sheet(calls,replay,paste(branch,"from totals"),key=keys)
  raw <- setdiff(names(old),c("alt_frac","r","het_expect"))
  checks[[paste(branch,"stored")]] <- compare_sheet(calls[raw],old[raw],
    paste(branch,"stored sums and decisions"),key=keys,atol=0,rtol=0)
  direct[[branch]] <- compare_sheet(display67(calls[names(old)]),old,
      paste(branch,"four digit input versus original"),key=keys,atol=0,rtol=0)
  animal <- read67("chr8_carrier_tables.tsv",current)
  checks[[paste(branch,"tables")]] <- compare_sheet(animal,read67("chr8_carrier_tables.tsv",source),
    paste(branch,"animal tests"),key="mb",atol=1e-10,rtol=1e-10,
    hits=c("fisher_p_ambig_as_noncarrier","fisher_p_ambig_dropped"))
  checks[[paste(branch,"archive")]] <- release67("chr8_carrier_tables.tsv",animal,release,digits=3L)
  selected <- subset(read67("animal_choices.tsv",current),chosen)
  old_selection <- read67("deepest.tsv",source)
  checks[[paste(branch,"selected")]] <- compare_sheet(selected[names(old_selection)],old_selection,
    paste(branch,"selected samples and order"))
  agree <- subset(joint,version==branch & both)
  expected <- read67("agreement.tsv",source)
  checks[[paste(branch,"agreement")]] <- compare_sheet(agree[names(expected)],expected,
    paste(branch,"paired library calls"),key=keys)
  profiles <- read67("atacmut1_core.tsv",current)
  checks[[paste(branch,"profiles")]] <- compare_sheet(profiles,read67("atacmut1_core.tsv",source),
                                                       paste(branch,"ATAC pooled"))
  if (branch!="first") {
    if (branch=="s11") profiles$ATACmut1_reads <- as.numeric(profiles$ATACmut1_reads)
    direct[[paste(branch,"ATAC")]] <- release67("atacmut1_core.tsv",profiles,release)
    log <- readLines(file.path(audit,"verify/logs",paste0("analyze_regional_",branch,".log")))
    z <- subset(tally,version==branch)
    line <- sprintf("ambiguous): %.4f of %d; discordant:",z$fraction,z$jointly_scored)
    stopifnot(any(grepl(line,log,fixed=TRUE)))
    detail <- subset(read67("window49_detail.tsv",release),segment=="50-51")
    w <- read67("window50.tsv",current)
    direct[[paste(branch,"50")]] <- compare_sheet(display67(w),detail,paste(branch,"window 50 direct"),key="lib",atol=0,rtol=0)
    checks[[paste(branch,"50")]] <- compare_sheet(w[1:5],detail[1:5],
                                                  paste(branch,"window 50 raw"),key="lib",atol=0,rtol=0)
  }
}
first <- read67("window_calls.tsv.gz",review67)
final <- read67("window_calls.tsv.gz",file.path(review67,"s11"))
checks$first <- compare_sheet(final[names(first)],first,"superseded and final s11",key=keys,atol=0,rtol=0)

# Minority branch retains only the capped proportions and denominators.
gap <- read67("gap_44_49_per_library.tsv",root)
checks$gap <- release67("gap_44_49_per_library.tsv",gap,review67,digits=NULL)
selection <- subset(read67("gap_choices.tsv",root),chosen)
ref <- read67("gap_deepest.tsv",replayed)
checks$chosen <- compare_sheet(selection[names(ref)],ref,"minority representative and order")
tests <- read67("gap_tests.tsv",root)
lines <- readLines(file.path(audit,"verify/logs/gap_per_library.log"))
p <- as.numeric(sub(".*= ","",grep("Fisher carrier",lines,value=TRUE)))
checks$gap_p <- compare_sheet(data.frame(p=as.numeric(sprintf("%.3g",tests$fisher_p_ambig_as_noncarrier))),
                              data.frame(p),"minority Fisher",atol=0,rtol=0)
for (branch in c("k6","s11")) {
  release <- file.path(review67,branch)
  checks[[paste(branch,"pool")]] <- compare_sheet(read67("gap_pooled.tsv",root),read67("gap_44_49.tsv",release),
                      paste(branch,"pooled class fractions"),key=c("cls","genotype"))
  a <- read67("gap_44_49_private.tsv",release)
  b <- read67("gap_private.tsv",root)
  checks[[paste(branch,"private")]] <- compare_sheet(b[names(a)],a,paste(branch,"private site counts"))
}
# The coarser segments independently constrain half-Mb denominators.
# The last column is the sum of the two independent rounding bounds.
x <- read67("gap_binned_depth.tsv",root)
y <- read67("gap_library_depth.tsv",root)
z <- merge(x,y,by=c("cls","segment","grp"),all=TRUE,suffixes=c("_bins","_library"))
stopifnot(!anyNA(z$nn_bins),!anyNA(z$nn_library))
z$delta <- z$a_bins-z$a_library
z$max_rounding <- z$uncertainty_bins+z$uncertainty_library
z$pass <- with(z,nn_bins==nn_library & abs(delta)<=max_rounding+1e-12)
write_precise(z,"verification/rna/67p_half_mb.tsv")
print(subset(z,!pass))
groups <- read67("gap_groups.tsv",root)
stopifnot(setequal(subset(groups,grp=="flank_ctrl")$lib,
 c("ATACctrl2","ATACctrl3","RNAseqLateCtrl1","RNAseqLateCtrl7","H3K27me3LateCtrl1","H3K27me1LateCtrl2","H3K27me1LateCtrl4")))
stopifnot(setequal(subset(groups,grp=="crepos_ctrl")$lib,c("RNAseqLateCtrl6","H2AK119ubLateCtrl3")))
precision <- do.call(rbind,direct)
write_precise(precision,"verification/rna/67p_rounding.tsv")
print(subset(precision,!pass,select=c(table,field,outside,max_abs)))
write_checks(do.call(rbind,checks),"verification/rna/67p.tsv")
stopifnot(all(z$pass))
