# From research/R in mariner_env after the 63_null, 63_tails and
# 63_profiles source replays   Rscript verification/rna/check_63opq.R
source("verification/rna/retention_checks.R")
source("shared/formats.R")
source("shared/precision.R")
v <- file.path(study,"verify")
null <- file.path(chapter,"null")
profiles <- file.path(chapter,"profiles")
captured <- "verification/rna/iterations/63_profiles"
trials <- "verification/rna/iterations/63_null"
checks <- list()
summary <- read_tsv(null,"atac_summary")
checks$summary <- compare_sheet(summary,read_tsv(trials,"atac_summary"),"unrounded ATAC dispersion")
checks$release <- compare_sheet(printed(summary),read_tsv(v,"v_atac_null_summary"),"ATAC dispersion",atol=0,rtol=0)
cutoffs <- read_tsv(null,"atac_thresholds")
threshold <- with(cutoffs,sprintf(paste0("min ctrl core %d, flankB %d: n=%d; mut1 vs mut2-6: median OR %.3f, ",
  "frac>=3.08 %.4f (%d); mut1 vs ctrl: median %.3f, frac<=0.587 %.4f (%d)"),
  core,flank,n,mutant_median,mutant_fraction,mutant_extreme,control_median,control_fraction,control_extreme))
stopifnot(identical(threshold,tail(readLines(file.path(v,"v_atac_null_strict.log")),3)))
draws <- read.delim(file.path(null,"thinned_draws.tsv.gz"))
old <- read.delim(file.path(trials,"thinned.tsv.gz"))
old$set <- ifelse(startsWith(old$set,"flank"),"flank_matched","min_20")
decisions <- function(x) {
  x$above_308 <- x$odds>=3.08
  x$p_below <- x$p_greater<=3.5e-4
  x
}
checks$draws <- compare_sheet(decisions(draws),decisions(old[names(draws)]),"ATAC draws")
thinned <- read_tsv(null,"thinned_totals")
cases <- c("flank-matched (mut1 fB 150-300, ref fB 300-560)","all loci with ref core>=20 before thinning")
txt <- with(thinned,rbind(
  sprintf("%s: loci %d, simulated tables %d; frac OR>=3.08 %.4f; frac one-sided Fisher p<=3.5e-4 (first 20 reps) %.4f",
          cases,loci,n,odds_fraction,p_fraction),
  sprintf("   median thinned mut1 core %.0f, ref core %.0f, mut1 fB %.0f, ref fB %.0f",
          median_test_core,median_ref_core,median_test_flank,median_ref_flank)))
stopifnot(identical(as.vector(txt),tail(readLines(file.path(v,"v_atac_null_thinned.log")),4)))
x <- read.delim(file.path(null,"ring1b_by_locus.tsv.gz"))
tests <- read_tsv(null,"ring1b_tests")
for (ref in c("i6","i6_i10")) {
  y <- read_tsv(trials,ref)
  measured <- x[x$reference==ref,names(y)]
  bound <- tests[tests$reference==ref,][1,]
  for (d in c("measured","y")) {
    a <- get(d)
    a$high <- a$odds>=bound$observed
    a$low <- a$p<=bound$observed_p
    a$p05 <- a$p<=.05
    assign(d,a)
  }
  checks[[ref]] <- compare_sheet(measured,y,paste(ref,"null loci"))
}
source_lines <- tail(readLines(file.path(v,"v_ring1b_null_analyze.log")),4)
suffix <- with(tests,sprintf(paste0("n=%d; Bap1 sample OR %.2f, one-sided p %.4f; ",
           "null frac OR>=%.2f: %.3f; null frac p<=%.4f: %.3f; null frac p<=0.05: %.3f; median null OR %.2f"),
           n,observed,observed_p,observed,frac_or,observed_p,frac_p,frac_05,median_or))
stopifnot(all(endsWith(source_lines,suffix)))

# All binned counts before profile scaling.
profiles_data <- read_tsv(profiles,"promoter_counts")
bins <- list()
for (chr in c("chr19","chr11")) {
  counts <- readRDS(file.path(profiles,paste0(chr,"_bins.rds")))
  for (id in colnames(counts)) {
    old <- read_npy(file.path(captured,paste0(id,"_",chr,".npy")))
    stopifnot(length(old)==nrow(counts))
    bins[[paste(chr,id)]] <- data.frame(chrom=chr,library=id,n_bins=length(old),
      n_fragments=sum(counts[,id]),different=sum(old!=counts[,id]))
  }
}
bins <- do.call(rbind,bins)
print(aggregate(cbind(n_bins,n_fragments,different)~chrom,bins,sum))
write_precise(bins,"verification/rna/63p_bins.tsv")
stopifnot(!any(bins$different))
primary <- subset(profiles_data,source=="primary" & chrom=="chr19")
info <- subset(read_tsv(tables,"libraries"),source=="bam" & startsWith(mark,"H2AZ"))
stopifnot(identical(primary$library,info$library))
first <- data.frame(info[c("library","mark","stage")],n=primary$n,tss_frac=primary$fraction,median_tlen_proxy=NA)
for (name in c("identity_check","identity_corr","identity_tracks","v_h2az_identity","swap_retention")) {
  current <- if (name=="identity_check") first else if (name=="v_h2az_identity")
    read_tsv(profiles,"transcript_profiles") else read_tsv(profiles,name)
  precise <- read_tsv(if (name=="swap_retention") original else captured,name)
  source <- read_tsv(if (name=="v_h2az_identity") v else study,name)
  eps <- if (name=="swap_retention") 1e-9 else if (name %in% c("identity_corr","v_h2az_identity")) 1e-10 else 1e-12
  checks[[name]] <- compare_sheet(current,precise,paste(name,"unrounded"),atol=eps,rtol=eps)
  if (name %in% c("identity_check","swap_retention")) {
    rounded <- printed(current)
  } else {
    rounded <- current
    for (field in names(current)[vapply(current,is.double,TRUE)]) {
      rounded[[field]] <- as.numeric(sprintf("%.4f",current[[field]]))
    }
  }
  checks[[paste0(name,"4d")]] <- compare_sheet(rounded,source,paste(name,"released"),atol=0,rtol=0)
}
lanes <- read_tsv(profiles,"early_lanes")
expected <- trimws(readLines(file.path(v,"v_h2az_early_lanes.tsv"))[-1L])
stopifnot(identical(with(lanes,paste0(library,"\t",lane,"(",reads,")")),expected))
bw <- subset(read_tsv(profiles,"bigwig_fractions"),chrom=="chr11")
old <- read.table(file.path(v,"v_bw_tss.log"),skip=2L,col.names=c("sample","fraction"))
mapped <- bw[match(old$sample,bw$sample),]
checks$tracks <- compare_sheet(data.frame(sample=mapped$sample,fraction=round(mapped$tss_frac,4)),old,
                               "transcript TSS tracks",atol=0,rtol=0)
for (name in c("loxp_probe","loxp_reads")) {
  checks[[name]] <- compare_sheet(read_tsv(tables,name),read_tsv(study,name),name,atol=0,rtol=0)
}
motifs <- read_tsv(tables,"loxp_sequences")
stopifnot(sum(motifs$recombined)==1L,motifs$library[motifs$recombined]=="ATAC_mut1",
          sum(motifs$intact5 & motifs$library=="ATAC_mut1")==1L)
print(table(motifs$config,motifs$recombined))
write_checks(do.call(rbind,checks),"verification/rna/63opq.tsv")
