# 54_tissue/section_54j_control_recovery.R
# Do the two materials differ in methylated and unmethylated controls?
# Unit: one library, retaining fragment and cytosine denominators separately.
# Inputs: 54e–f calls in four disjoint blocks for each of 16 libraries.
# Outputs: 54_tissue/tables/gu_{counts,blocks,fragments,spike,positions}_*
# for prefix, quarter, late and final. Positions are the pUC19 CG counts.
# Working directory: research/R
# Rscript 54_tissue/section_54j_control_recovery.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("54_tissue/control_filters.R")
tables <- "54_tissue/tables"
folder <- "54_tissue/calls"
roster <- read.delim(file.path(tables,"gu_roster.tsv"))
screen <- read.delim(file.path(tables,"control_screen.tsv"))
labels <- c("material","genotype","run","rep","reported")
slots <- c("prefix","quarter","half","last_quarter")
panels <- list(prefix=slots[1],quarter=slots[1:2],late=slots[-1],final=slots)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Duplicate identity includes reference, orientation, fragment
# start and length. Recompute it within each set of blocks, before
# discarding overlaps. The late estimate excludes the first 2M pairs.
load_reads <- function(run,slots) {
  parts <- lapply(slots,function(block) {
    x <- readRDS(file.path(folder,paste0(run,"_",block,".rds")))$calls
    x$block <- block
    x
  })
  x <- data.table::rbindlist(parts)
  stopifnot(all(x$errors<=4),all(x$cg %in% 0:1),all(x$retained %in% 0:1))
  mark_control_duplicates(x)
}
example <- load_reads(roster$run[1],slots[1])
kept <- keep_control_calls(example)
print(control_counts(kept))
print(head(kept[name=="plasmid_puc19c" & cg==1]))

# 2. Compare ten filters. The main analysis requires Q20, a ten-base
# cycle and fragment margin and the first copy of each fragment. The
# drop_high alternative screens the non-CG calls on the same molecule.
analyze_library <- function(i,slots) {
  meta <- roster[i,labels]
  run <- meta$run
  x <- load_reads(run,slots)
  original <- screen[screen$run==run & screen$block %in% slots, ]
  counts <- data.frame(original,meta[setdiff(labels,"run")],row.names=NULL)
  stopifnot(sum(counts$paired)==data.table::uniqueN(x$spot))
  spike <- bind_rows(lapply(control_rules,function(rule) {
    v <- keep_control_calls(x,rule)
    data.frame(control_counts(v),meta,method=rule,row.names=NULL)
  }))

  # 3. A fragment can cover several cytosines. Keep one summary per
  # molecule as well as the counts used for the pooled fraction.
  eligible <- keep_control_calls(x)
  fragments <- data.frame(control_fragments(eligible),meta,row.names=NULL)
  blocks <- data.frame(control_counts(eligible,TRUE),meta,method="main",row.names=NULL)
  plasmid <- eligible[name=="plasmid_puc19c" & cg==1L]
  stopifnot(!anyDuplicated(plasmid,by=c("spot","pos0")))
  positions <- plasmid[,.(kept=sum(retained),opportunities=.N),by=.(pos0,reverse,dyad)]
  if (nrow(positions)) positions <- data.frame(positions,meta[labels[1:4]],row.names=NULL) else positions <- NULL
  cat(run,length(slots),"blocks,",nrow(x),"starting observations,",nrow(plasmid),"retained pUC19 CG calls\n")
  list(counts=counts,blocks=blocks,spike=spike,fragments=fragments,positions=positions)
}

# 4. Preserve the prefix and successive extensions. Pool fragments
# only to describe denominators. The mean and range use libraries,
# including only libraries with a measured denominator for that control.
for (panel in names(panels)) {
  results <- parallel::mclapply(seq_len(nrow(roster)),analyze_library,slots=panels[[panel]],
                          mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(results,is.list,TRUE))
  if (length(bad)) stop(panel," ",roster$run[bad[1]]," ",results[[bad[1]]])
  for (name in names(results[[1]])) {
    out <- bind_rows(lapply(results,"[[",name))
    if (name=="spike") {
      summary <- out %>% filter(cg==1,method=="main") %>% group_by(name,material) %>%
        summarise(libraries=n(),fragments=sum(fragments),calls=sum(opportunities),retained=sum(kept),
             mean_pct=100*mean(fraction),low=100*min(fraction),high=100*max(fraction),.groups="drop")
      print(summary)
    }
    file <- file.path(tables,paste0("gu_",name,"_",panel,".tsv"))
    write_precise(out,file)
    cat(nrow(out),"rows in",file,"\n")
  }
}
