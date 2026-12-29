# 69_granule_dna/section_69gd12_neighboring_sites.R
# Does the TET score association with H separate gain and loss windows with age?
# Unit    Neighboring CpGs within a 500 bp window, one total vote per window.
# Inputs  69gd05 merged counts, 69gd06 sites and the primary scores from 53d.
# Outputs 69_granule_dna/tables/{first_three,first_six,all}/neighbors*.tsv*
#         and neighbors_deletions.rds with all fitted terms and omissions.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd12_neighboring_sites.R

source("69_granule_dna/neighbor_models.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
out <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
sites <- readRDS(file.path(out,"sites.rds"))
scores <- read_preferences()
phases <- c("first_three","first_six","all")
groups <- c("gain","loss","gain_KR","gain_Aclow")
minimum_windows <- 75L
data.table::setDTthreads(1L)

# 1. Unlike the two sides of a CpG in 69gd07, these are different
# positions. Use the biochemical score averaged across orientations
# before logging, and the signed estimate H on the merged dyad.
x <- scores$profiles["primary",sites$id$code+1L,]
rownames(x) <- NULL
chr <- sites$id$chrom
region <- chr*1e9+sites$id$window
stopifnot(!is.unsorted(region),all(sites$id$code>=0L))
for (phase in phases) {
  measure <- granule_rates(read_granule_counts(panels,phase,"main"))
  y <- neighbor_outcomes(measure$merged)
  tests <- list(dyad1=measure$minimum$any>=1L,paired1=measure$minimum$both>=1L)
  if (phase=="all") tests$dyad3 <- measure$minimum$any>=3L

  # 2. Inspect one window residual by hand. Within-window centering
  # removes its shared mean. Weight each surviving CpG by 1 / window size.
  ids <- neighbor_ids(tests$dyad1,region)
  example <- ids[region[ids]==region[ids[1]]]
  print(data.frame(sites$id[example,c("chrom","pos","window")],weight=1/length(example),
        TM=x[example,"TM"],TM_centered=x[example,"TM"]-mean(x[example,"TM"]),
        H=y[example,"P21_H"],H_centered=y[example,"P21_H"]-mean(y[example,"P21_H"])))

  # 3. Require at least 75 windows and all autosomes before estimating
  # conditional and single-score associations. Record unsupported groups.
  eligibility <- coefficients <- summaries <- list()
  for (rule in names(tests)) {
    available <- neighbor_ids(tests[[rule]],region)
    results <- setNames(lapply(groups,function(g) list()),groups)
    for (screen in granule_screens) {
      sets <- granule_populations(sites$masks,screen)
      for (group in groups) {
        ids <- available[sets[[group]][available]]
        windows <- length(unique(region[ids]))
        supported <- length(unique(chr[ids]))==19L && windows>=minimum_windows
        eligibility[[length(eligibility)+1L]] <- data.frame(rule,group,split=screen,n=length(ids),
                                           tiles=windows,support=supported,ordered_sha=rows_sha(ids))
        if (!supported) next
        results[[group]][[screen]] <- neighbor_fits(x[ids,],y[ids,],chr[ids],region[ids],
                                                     check=screen=="11" && group=="gain")
      }
    }

    # 4. Contrast the two groups before averaging the four assignments.
    # In particular, compare the TET slope for change in H between groups.
    shared <- intersect(names(results$gain),names(results$loss))
    results$gain_minus_loss <- setNames(lapply(shared,function(s)
      results$gain[[s]]-results$loss[[s]]),shared)
    for (group in names(results)) {
      summary <- neighbor_intervals(results[[group]],rule,group)
      if (!is.null(summary)) summaries[[length(summaries)+1L]] <- summary
    }
    coefficients[[rule]] <- results
  }
  estimates <- do.call(rbind,summaries)
  coverage <- do.call(rbind,eligibility)
  folder <- file.path(out,phase)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  write_precise(estimates,file.path(folder,"neighbors.tsv.gz"))
  write_precise(coverage,file.path(folder,"neighbors_support.tsv"))
  saveRDS(coefficients,file.path(folder,"neighbors_deletions.rds"))
  cat(phase,sum(coverage$support),"supported combinations. Saved in",folder,"\n")
  print(subset(estimates,group=="gain_minus_loss" & method=="common" & term=="TM" &
                 endpoint %in% c("P7_H","P21_H","development_H")))
}
