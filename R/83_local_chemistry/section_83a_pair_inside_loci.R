# 83_local_chemistry/section_83a_pair_inside_loci.R
# Could the control modification level explain why the center differs from its flanks?
# Unit: a pair of measured bands of the same elementary interval or matched window.
# Inputs: 01b–c integer grids, 81d selected anchors and 38 common-site definition.
# Outputs: 83_local_chemistry/pairs/chr*.rds, membership.tsv and example.tsv
# Working directory: research/R
# Rscript 83_local_chemistry/section_83a_pair_inside_loci.R

source("83_local_chemistry/paired_bands.R")
panel <- read_panel_map()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
out <- Sys.getenv("BAP1_BAND_MATCH",paired_chromosomes)
targets <- strsplit(Sys.getenv("BAP1_BAND_CHROMS",paste(autosomes,collapse=",")),",",fixed=TRUE)[[1]]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(targets %in% autosomes),!anyDuplicated(targets))
data.table::setDTthreads(1L)

# 1. Assemble the same chromosome's ordered dyads and match sites
# within each locus. T and H denote the held mutant-control effects.
# C and CH retain the held control levels, not non-CG methylation.
compare_chromosome <- function(chr) {
  r <- panel[panel$chrom==chr, ]
  calls <- common_calls(chr)
  positions <- setNames(lapply(within_bands,function(zone) band_sites(r,calls$pos,zone)),within_bands)
  records <- decisions <- list()
  for (fold in 0:1) {
    chemistry <- match_quantities(calls,fold)
    for (pair in names(band_pairs)) {
      first <- positions[[band_pairs[[pair]][1]]]
      second <- positions[[band_pairs[[pair]][2]]]
      for (rule in names(chemistry$strata)) {
        selection <- shared_bins(nrow(r),first,second,chemistry$strata[[rule]])
        key <- paste(fold,pair,rule)
        tab <- data.frame(row=r$row,fold,pair,strata=rule,mass=as.integer(round(selection$mass)))
        for (side in c("x","y")) {
          selected <- selection[[side]]
          y <- weighted_band(selected,chemistry$measurements,selection$mass)
          tab[paste0(colnames(y),side)] <- as.data.frame(y)
          decisions[[paste(key,side)]] <- data.frame(chrom=chr,fold,pair,strata=rule,side,pair_signature(selected))
        }
        # Trace the paired dyads for a single anchor, including unequal
        # numbers of sites within a shared bin on the two sides.
        if (chr==targets[1] && key=="0 core_mid adult") {
          index <- which(tab$mass>=2L)[1L]
          example <- do.call(rbind,lapply(c("x","y"),function(side) {
            x <- selection[[side]]
            z <- x[x$row==index, ]
            data.frame(chrom=chr,row=r$row[index],side,pos0=calls$pos[z$site],bin=z$cell,
                       weight=z$weight,chemistry$measurements[z$site, ,drop=FALSE])
          }))
          print(head(example))
          print(tab[index, ])
          write_precise(example,file.path(out,"example.tsv"))
        }
        records[[key]] <- tab
      }
    }
  }
  d <- dplyr::bind_rows(records)
  saveRDS(d,file.path(out,paste0(chr,".rds")))
  cat(chr,nrow(d),"band comparisons,",sum(d$mass>0),"with shared support\n")
  dplyr::bind_rows(decisions)
}

# 2. Each nonempty stratum contributes as many units as its smaller
# count. The assignments can reuse a dyad in distinct anchored peaks.
parts <- parallel::mclapply(targets,compare_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(targets[bad[1]]," ",parts[[bad[1]]])
membership <- dplyr::bind_rows(parts)
write_precise(membership,file.path(out,"membership.tsv"))
print(aggregate(n~pair+strata+side,membership,sum))
cat("Saved",nrow(membership),"ordered membership signatures in",out,"\n")
