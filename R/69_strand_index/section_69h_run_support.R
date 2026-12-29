# 69_strand_index/section_69h_run_support.R
# What evidence supports assignment of both mates to the correct strand?
# Unit: a strand within a run and chromosome, with both WT and TKO references.
# Inputs: six retained paired count sets, 69d ENA subset, 70b deposited profiles,
# original alignment logs and block summaries. No complete SRA archives remain.
# Outputs: 69_strand_index/whole/{counts,grid,check,full_support,storage,
# input_blocks,length_quantiles}.tsv and pileups.tsv.gz
# Working directory: research/R
# Rscript 69_strand_index/section_69h_run_support.R

suppressPackageStartupMessages(library(dplyr))
source("69_strand_index/whole_library.R")
source("shared/precision.R")
source("shared/geo_records.R")
source("shared/external_sites.R")
root <- "69_strand_index"
out <- file.path(root,"whole")
dir.create(out,showWarnings=FALSE)
original <- "../investigations/tet_reference"
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
meta <- read.delim(file.path(root,"tables/run_identities.tsv"))
stopifnot(identical(meta$run,pc_runs))
marks <- external_landmarks(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c"))
threshold <- 100L

# 1. Count independent strict R1 events by chromosome for the four
# surviving FASTQ prefixes. Read the alignment-level block receipts
# separately because they include the rejected duplicates too.
inputs <- matches <- records <- list()
for (i in seq_along(pc_runs)) {
  run <- pc_runs[i]
  inputs[[run]] <- alignment_totals(file.path(original,"logs"),run)
  stopifnot(all(inputs[[run]]$spots==meta$spots[i]))
  if (meta$prefix[i]) {
    hits <- readRDS(file.path(root,"prefix",paste0(run,".rds")))
    matches[[run]] <- tabulate(hits$chr[hits$q20 & hits$strict],nbins=19L)
  } else matches[[run]] <- integer(19)
  path <- file.path(original,"results",paste0(run,"_blocks.tsv.gz"))
  records[[run]] <- data.table::fread(path,data.table=FALSE)
  totals <- records[[run]] %>% group_by(mate) %>% summarise(events=sum(hits),pairs=sum(paired))
  stopifnot(all(totals$events==inputs[[run]]$exact),all(totals$pairs==inputs[[run]]$paired))
}
alignment <- bind_rows(inputs)
blocks <- bind_rows(records)
write_precise(blocks,file.path(out,"input_blocks.tsv"))
print(alignment)

# 2. Recompute support in the count matrices, not the earlier number
# of alignments. R1 before deduplication can exceed the old 16-bit
# storage guard. The input matrices preserve those counts in 32 bits.
read_chromosome <- function(number) {
  chr <- auto[number]
  reference <- pc_grid(chr)
  pos <- reference$pos
  stopifnot(identical(pos,read_sites(chr)$pos))
  summaries <- grids <- checks <- pileups <- size <- list()
  for (i in seq_along(pc_runs)) {
    run <- pc_runs[i]
    label <- pc_channels[i]
    signal <- if (endsWith(label,"Ox")) "m" else "s"
    path <- pc_file(chr,run)
    counts <- read_npz(path,pc_policies)
    earlier <- records[[run]]
    block <- earlier[earlier$chrom==chr, ]
    n <- sum(block$hits)
    for (name in pc_policies) {
      values <- counts[[name]]
      stopifnot(all(dim(values)==c(2L*length(pos),2L)),min(values)>=0L)
      key <- paste(run,name)
      summaries[[key]] <- data.frame(run,chrom=chr,mode=name,hits=n,support_counts(values))
      size[[key]] <- data.frame(run,chrom=chr,mode=name,count_storage(values))
      if (name %in% c("r1_allpaired","r1","r2")) {
        coverage <- rowSums(values)
        idx <- which(coverage>=threshold)
        if (length(idx)) {
          start <- pos[(idx+1L)%/%2L]
          pileups[[key]] <- data.frame(run,label,chrom=chr,start,end=start+2L,strand=(idx-1L)%%2L,
                                         n=coverage[idx],C=values[idx,2],mode=name)
        }
      }
    }
    stopifnot(all(counts$r1==counts$r1_first+counts$r1_last))
    for (mate in 1:2) {
      a <- counts[[paste0("r",mate)]]
      stopifnot(sum(a)==sum(block$kept[block$mate==mate]),sum(a[,2])==sum(block$kept_C[block$mate==mate]))
      for (stage in c("wt","tk")) {
        row <- strand_check(a,reference$raw,stage,signal,mate)
        checks[[paste(run,mate,stage)]] <- data.frame(run,chrom=chr,row)
      }
    }
    grids[[run]] <- data.frame(run,chrom=chr,matched_prefix=matches[[run]][number],
            paired_r1=sum(counts$r1),paired_r2=sum(counts$r2),bytes=8*n,grid_sha256=file_sha(path))
    rm(counts)
    invisible(gc())
  }
  cat(chr,length(pos),"reference dyads and",length(checks),"orientation tests\n")
  list(summaries=bind_rows(summaries),grid=bind_rows(grids),check=bind_rows(checks),
       pileups=bind_rows(pileups),size=bind_rows(size))
}
parts <- parallel::mclapply(seq_along(auto),read_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
get_rows <- function(name) bind_rows(lapply(parts,"[[",name))
counts <- get_rows("summaries")
size <- get_rows("size")
checks <- get_rows("check")
grid <- get_rows("grid")
own <- ifelse(checks$run %in% pc_runs[1:2],"tk","wt")
same_source <- checks[checks$reference==own, ]
stopifnot(all(same_source$same_r>same_source$opp_r))
print(filter(size,!initial_ok))
write_precise(counts,file.path(out,"counts.tsv"))
write_precise(grid,file.path(out,"grid.tsv"))
write_precise(checks,file.path(out,"check.tsv"))
write_precise(size,file.path(out,"storage.tsv"))

# 3. Find every unusually deep strand and intersect its two bases
# with both masks. Include repeated raw read endpoints in a separate
# column of the count comparison. These are different denominators.
hot <- get_rows("pileups")
hot$cre <- overlaps_bed(hot,marks$cre)
hot$artifact <- overlaps_bed(hot,marks$artifact)
print(hot %>% group_by(mode,artifact) %>% summarise(sites=n(),reads=sum(n),largest=max(n),.groups="drop"))
print(head(arrange(hot,desc(n)),10))
write_precise(hot,file.path(out,"pileups.tsv.gz"))
support <- counts %>% filter(mode %in% c("r1","r2")) %>%
   mutate(mate=as.integer(sub("r","",mode))) %>% group_by(run,mate) %>%
   summarise(retained=sum(events),C=sum(n_C),strands=sum(strands),dyads=sum(dyads),.groups="drop")
qc <- left_join(alignment,support,by=c("run","mate"),relationship="one-to-one") %>%
    mutate(label=pc_channels[match(run,pc_runs)],redundancy=1-retained/paired)
print(qc)
write_precise(qc,file.path(out,"full_support.tsv"))

# 4. The original insert-length histograms survive even where the
# events do not. Check their mass, then find empirical percentiles.
percent <- c(1,10,25,50,75,90,99)
lengths <- bind_rows(lapply(pc_runs,function(run) {
  h <- read.delim(file.path(original,"results",paste0(run,"_lengths.tsv")))
  stopifnot(sum(h$n)==sum(qc$retained[qc$run==run]),all(h$length==0:1000))
  target <- sum(h$n)*percent/100
  idx <- vapply(target,function(value) which(cumsum(h$n)>=value)[1],0L)
  data.frame(run,percent,length=h$length[idx])
}))
write_precise(lengths,file.path(out,"length_quantiles.tsv"))
cat(nrow(checks),"correlations and",nrow(hot),"pileups in",out,"\n")
