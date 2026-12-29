# 68_orientation/section_68no02_trajectory_match.R
# Does the preferred strand carry more modified DNA in gain than in loss windows?
# Unit: one weighted strand gap or slope for each mouse, screen, method and omission.
# Inputs: 68no01 paired rates, 68ns02 screens and 53d sequence preferences.
# Outputs: tables/balance_omissions.tsv.gz, including the 15 reserved and 19 full omissions.
# Working directory: research/R
# Rscript 68_orientation/section_68no02_trajectory_match.R

source("68_orientation/match_words.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
d <- tail_sites()
profile <- read_preferences()
x <- sequence_matrix(profile,0:4095,"strand")[,orientation_terms]
classes <- preference_classes(x)
assignments <- expand.grid(split=age_screens,panel=names(panel_chromosomes),sample=mouse_ids,
                          stringsAsFactors=FALSE)

# 1. Screen on lab controls only. The reserved panel uses chromosomes
# 5–19, leaving the pilot out. The separate all-autosome comparison
# deliberately includes that earlier information.
compare_screen <- function(j) {
  panel <- assignments$panel[j]
  mouse <- assignments$sample[j]
  key <- assignments$split[j]
  chromosomes <- panel_chromosomes[[panel]]
  gain <- d$masks[,paste0("gain_",key)]
  loss <- d$masks[,paste0("loss_",key)]
  keep <- which((gain | loss) & d$chrom %in% chromosomes)
  stopifnot(!any(gain & loss))
  obs <- readRDS(response_file(mouse))[keep,]
  code <- d$words[keep]

  # 2. The primary method, other10, matches exact written words and
  # two ten-point bands from the other mouse. Sequence matching alone,
  # no matching, narrower bins and self-matching ask different questions.
  results <- list()
  for (method in orientation_methods) {
    stratum <- chemistry_key(code,obs,method)
    free <- method=="unmatched"
    cells <- matching_cells(stratum,loss[keep],d$chrom[keep],obs,free)
    if (panel=="reserved" && key=="11" && mouse=="CBM2" && method=="other10") {
      example <- data.table::fread(file.path(orientation_tables,"example_assignment.tsv.gz"))
      stopifnot(all(stratum==example$cell),all(keep[cells$sites]==keep[example$weight>0]))
    }

    # 3. Recalculate shared weights for each chromosome omission.
    # Effective sample size uses squared weights of individual sites.
    rows <- list()
    for (omit in c(0L,chromosomes)) {
      matched <- weight_cells(cells,obs,omit,free)
      for (i in 1:2) {
        arm <- orientation_arms[i]
        effects <- word_contrasts(matched[[arm]],x,classes)
        rows[[length(rows)+1L]] <- c(base_n=matched$base[i],overlap_n=unname(matched$support[i]),
            effective=unname(matched$effective[i]),strata=unname(matched$cells[i]),effects)
      }
    }
    values <- do.call(rbind,rows)
    stopifnot(!anyDuplicated(colnames(values)),all(is.finite(values)))
    results[[method]] <- data.frame(panel,sample=mouse,split=key,method,arm=orientation_arms,
               omit=rep(c(0L,chromosomes),each=2L),values,check.names=FALSE,row.names=NULL)
  }
  cat(panel,mouse,key,length(keep),"eligible sites\n")
  dplyr::bind_rows(results)
}
parts <- parallel::mclapply(seq_len(nrow(assignments)),compare_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(bad[1]," ",parts[[bad[1]]])
estimates <- dplyr::bind_rows(parts)
print(subset(estimates,panel=="reserved" & method=="other10" & omit==0,
    select=c(sample,split,arm,base_n,overlap_n,matched,effective,both_T,opposed_T)))
write_precise(estimates,file.path(orientation_tables,"balance_omissions.tsv.gz"))
cat("Saved",nrow(estimates),"rematched estimates in",orientation_tables,"\n")
