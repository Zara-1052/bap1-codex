# 69_strand_index/section_69j2_rebuild_counts.R
# Can we recover the storage layout and the event selection for later comparisons?
# Unit: counts of T and C at a dyad strand, separately for each mate.
# Inputs: 69j streams if available and the surviving TKO BS packing example.
# Outputs: 69_strand_index/recovery/fixture/chr1.npz and, only if a
# full archive was processed, full/ and unfiltered/ count files by run.
# Working directory: research/R
# Rscript 69_strand_index/section_69j2_rebuild_counts.R

suppressPackageStartupMessages(library(dplyr))
source("69_strand_index/count_archives.R")
root <- "69_strand_index"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- Sys.getenv("BAP1_PC_RECOVERY",file.path(root,"recovery"))
archives <- read.delim(file.path(out,"archives.tsv"))
example <- file.path(work,"scratch/tet_reference/packing_test/SRR13665300.calls/chr1.ev")
auto <- paste0("chr",1:19)
data.table::setDTthreads(1L)

# 1. First use only the partial test file. This is a demonstration
# of both stored columns at each position, excluded from whole-run totals.
if (file.exists(example)) {
  partial <- decode_events(example)
  p <- read_sites("chr1")$pos
  test <- count_endpoints(partial,p)
  check_site_counts(partial,p,test)
  print(head(partial))
  save_chromosome_counts(test,file.path(out,"fixture/chr1.npz"))
  cat(nrow(partial),"events in the chr1 packing example\n")
}

# 2. Preserve support, length and read-block counts on the full pass.
# When first-mate FASTQ exists, its strict placements must start the
# corresponding chromosome's list. Read names are absent from .ev.
rebuild_run <- function(row) {
  run <- row$run
  path <- file.path(out,paste0(run,".calls"))
  if (row$mouse!="WT2") {
    prefix <- readRDS(file.path(root,"prefix",paste0(run,".rds")))
    strict <- filter(prefix,q20,strict)
  }
  sizes <- integer(1001L)
  summary <- blocks <- quality <- list()
  for (number in seq_along(auto)) {
    chr <- auto[number]
    pos <- read_sites(chr)$pos
    events <- decode_events(file.path(path,paste0(chr,".ev")))
    counts <- count_endpoints(events,pos)
    if (number %in% c(1L,19L)) check_site_counts(events,pos,counts)
    if (row$mouse!="WT2") {
      x <- strict[strict$chr==number, ]
      a <- head(events[events$mate==1L, ],nrow(x))
      stopifnot(nrow(a)==nrow(x),all(a$position==x$pos),all(a$strand==x$strand),
                all(a$offset==x$offset-25L),all(a$retained==x$y))
    }
    summary[[chr]] <- bind_rows(lapply(names(counts),function(mode)
        data.frame(run,chrom=chr,mode,hits=nrow(events),support_counts(counts[[mode]]))))
    tab <- summarize_events(events)
    blocks[[chr]] <- data.frame(tab$blocks,chrom=chr,run)
    sizes <- sizes+tab$lengths$n
    save_chromosome_counts(counts,file.path(out,"full",run,paste0(chr,".npz")))

    # 3. Only the two TKO runs had an unrestricted rescan. Require
    # exact Q20 agreement before accepting any alternative matrix.
    if (row$rescan) {
      source <- file.path(out,paste0(run,".quality"),paste0(chr,".ev"))
      all <- decode_events(source,quality=TRUE)
      qc <- count_quality(all,pos,counts)
      quality[[chr]] <- data.frame(qc$blocks,chrom=chr,run)
      save_chromosome_counts(qc$counts,file.path(out,"unfiltered",run,paste0(chr,".npz")))
    }
    cat(run,chr,nrow(events),"events and",sum(tab$lengths$n),"distinct paired observations\n")
  }
  total <- bind_rows(summary)
  recorded <- bind_rows(blocks)
  stopifnot(sum(sizes)==sum(recorded$kept),sum(sizes)==sum(total$events[total$mode %in% c("r1","r2")]))
  write_precise(total,file.path(out,paste0(run,"_counts.tsv")))
  write_precise(recorded,file.path(out,paste0(run,"_blocks.tsv.gz")))
  write_precise(data.frame(length=0:1000,n=sizes),file.path(out,paste0(run,"_lengths.tsv")))
  if (row$rescan) write_precise(bind_rows(quality),file.path(out,paste0(run,"_q20.tsv.gz")))
}
available <- filter(archives,present)
for (i in seq_len(nrow(available))) rebuild_run(available[i, ])
cat(nrow(available),"whole runs rebuilt in",out,"\n")
