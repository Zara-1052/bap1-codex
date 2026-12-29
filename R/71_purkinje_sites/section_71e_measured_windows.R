# 71_purkinje_sites/section_71e_measured_windows.R
# Do the peak center, nearby sequence and gene body have comparable DNA support?
# Unit: a measured dyad within a region, averaged to one value per region and assay.
# Inputs: 71b gene and valley spans, 71c anchors, 71d flags, 01b and 70b measurements.
# Outputs: 71_purkinje_sites/tables/{common,libraries,strict,pconly,split}.rds,
# windows.tsv.gz, example_dyads.tsv and region_coverage.tsv
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71e_measured_windows.R

suppressPackageStartupMessages(library(dplyr))
source("71_purkinje_sites/region_means.R")
source("shared/precision.R")
tables <- pc_tables
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- pc_libraries()
genes <- pc_genes()
elements <- pc_elements()
core_radius <- 200L
gap_radius <- 500L
flank_radius <- 2000L

# 1. An anchor defines a 401-base center, a 1,001-base interval
# to leave out of the flank, and a 4,001-base outer interval. The
# original study retained each overlapping window as a separate question.
windows <- region_windows(genes,elements,core_radius,gap_radius,flank_radius)
write_precise(windows,file.path(tables,"windows.tsv.gz"))
example <- which(elements$source=="pc" & elements$chrom=="chr1" & elements$pc_hist=="late")[1]
example_id <- example-1L
print(elements[example, ])
print(filter(windows,id==example_id,window!="gene"))

# 2. Compare Purkinje tissue with the lab on one set of matched
# dyads. The reference plus C establishes membership in a window
# even when only the negative strand supplies the Purkinje value.
measure_chr <- function(chr) {
  s <- pc_support(chr)
  track <- pc_dna(chr)
  lab <- read_sites(chr)
  stopifnot(identical(s$pos,track$pos),identical(s$pos,lab$pos))
  query <- windows[windows$chrom==chr, ]
  i <- which(s$common)
  pos <- s$pos[i]
  pc <- pc_dyad_means(track$raw,as.matrix(s[c("plus","minus")]),i)
  assay <- lab_dyad_means(lab,i)
  values <- cbind(pc,assay)
  library_means <- window_means(pos,values,query)
  common <- lab_groups(library_means,pools)

  if (chr=="chr1") {
    offset <- pos-elements$center[example]
    keep <- which(abs(offset)<=flank_radius)
    trace <- data.frame(id=example_id,pos=pos[keep],offset=offset[keep],
             part=ifelse(abs(offset[keep])<=core_radius,"core",
                    ifelse(abs(offset[keep])<=gap_radius,"gap","flank")),
             s[i[keep],c("plus","minus","fold")],values[keep, ,drop=FALSE])
    print(head(trace[,1:15]))
    print(filter(common,id==example_id,window!="gene"))
    write_precise(trace,file.path(tables,"example_dyads.tsv"))
  }
  # 3. Demand both strands, or remove the P0 and laboratory
  # restrictions. Neither alternative carries a lab measurement.
  strict <- s$strict[i]
  two <- window_means(pos[strict],pc[strict, ,drop=FALSE],query)
  j <- which(s$pc_only)
  late <- pc_dyad_means(track$raw,as.matrix(s[c("later_plus","later_minus")]),j,c("p7","wt","tk"))
  pc_only <- window_means(s$pos[j],late,query)

  # 4. Split genes by preassigned dyads. A dyad shared by two
  # overlapping bodies must have the same fold in both.
  bodies <- query[query$window=="gene", ]
  halves <- lapply(0:1,function(k) {
    use <- s$fold[i]==k
    h <- window_means(pos[use],values[use, ,drop=FALSE],bodies)
    h$fold <- k
    h
  })
  stopifnot(all(halves[[1]]$n+halves[[2]]$n==common$n[common$window=="gene"]))
  cat(chr,nrow(common),"regional profiles and",nrow(bodies),"gene splits\n")
  list(common=common,libraries=library_means,strict=two,pconly=pc_only,split=bind_rows(halves))
}
parts <- parallel::mclapply(auto,measure_chr,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])

# 5. Keep row IDs separate from chromosome order. The two matrices
# of split genes have the same coordinate keys but different dyads.
coverage <- list()
for (panel in names(parts[[1]])) {
  x <- bind_rows(lapply(parts,"[[",panel))
  key <- c("id","window",if (panel=="split") "fold")
  stopifnot(!anyDuplicated(x[key]))
  saveRDS(x,file.path(tables,paste0(panel,".rds")))
  if (panel!="split") x$fold <- NA_integer_
  coverage[[panel]] <- x %>% group_by(window,fold) %>%
     summarise(regions=n(),observed=sum(n>0L),dyads=sum(n),median=median(n),.groups="drop")
}
support <- bind_rows(coverage,.id="panel")
print(support)
write_precise(support,file.path(tables,"region_coverage.tsv"))
cat("Saved per-region percentages in",tables,"\n")
