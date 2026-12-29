# 69_strand_index/section_69k_quality_selection.R
# Does Q20 preferentially remove C in the early Tet knockout reads?
# Unit: one genomic event before deduplication, or one known control C.
# Inputs: 69c and e raw prefixes, 69h blocks, full TKO rescan counts by
# block and annotated control. The complete paired sequences were removed.
# Outputs: 69_strand_index/quality/{prefix_controls,modal_reads,q20_blocks,
# block_controls,first_pass}.tsv
# Working directory: research/R
# Rscript 69_strand_index/section_69k_quality_selection.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("69_strand_index/quality_controls.R")
source("69_strand_index/read_placements.R")
root <- "69_strand_index"
out <- file.path(root,"quality")
dir.create(out,showWarnings=FALSE)
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/tet_reference")
summaries <- Sys.getenv("BAP1_PC_BLOCKS","../investigations/tet_reference/results")
meta <- read.delim(file.path(root,"tables/run_identities.tsv")) %>% filter(mouse=="TKO")
templates <- read.delim(file.path(root,"controls/templates.tsv"))
labels <- read.delim(file.path(root,"controls/labels.tsv"))
chunk <- 100000L
size <- 7000000L
data.table::setDTthreads(1L)

# 1. The full-run control check used only a reduced 30-base word
# at position 15. Reread both available knockout prefixes without
# conditioning control identity on quality or on genomic alignment.
modal_reads <- function(run,total) {
  stream <- gzfile(file.path(input,paste0(run,".prefix")),"rt")
  on.exit(close(stream))
  hits <- list()
  for (i in seq.int(1L,size,by=chunk)) {
    x <- read_prefix_pairs(stream,run,i,chunk)
    hits[[as.character(i)]] <- modal_control(x$spot,x$sequence,x$quality,templates,total)
  }
  z <- bind_rows(hits)
  stopifnot(all(z$prefix),all(z$block==0L))
  z
}
found <- parallel::mclapply(1:2,function(i) modal_reads(meta$run[i],meta$spots[i]),mc.cores=2L)
stopifnot(all(vapply(found,is.data.frame,TRUE)))
control_sites <- bind_rows(lapply(1:2,function(i)
                 control_blocks(found[[i]],labels,meta$run[i],blocks=0L)))
modal <- bind_rows(lapply(1:2,function(i) data.frame(run=meta$run[i],found[[i]][1:5])))
print(modal %>% count(run,sequence,strand))
write_precise(control_sites,file.path(out,"prefix_controls.tsv"))
write_precise(modal,file.path(out,"modal_reads.tsv"))

# 2. Compare the complete rescan's accepted counts to earlier
# alignments within chromosome, block and mate. 'paired' requires
# exactly one supported partner, independent of the Q20 decision.
read_all <- function(suffix) bind_rows(lapply(meta$run,function(run) {
  path <- file.path(summaries,paste0(run,"_",suffix,".tsv.gz"))
  data.table::fread(path,data.table=FALSE)
}))
quality <- read_all("q20")
controls <- read_all("spike_blocks")
initial <- read.delim(file.path(root,"whole/input_blocks.tsv")) %>% filter(run %in% meta$run)
stopifnot(all(quality$sum<=quality$size),all(controls$n_high<=controls$n))
same <- quality %>% group_by(run,chrom,block,mate) %>%
    summarise(exact=base::sum(.data$sum),Cs=base::sum(.data$sum[allele==1L]),
              located=base::sum(.data$sum[paired]),.groups="drop") %>%
    full_join(initial,by=c("run","chrom","block","mate"),relationship="one-to-one")
bad <- filter(same,is.na(hits) | is.na(exact) | exact!=hits | Cs!=n_C | located!=paired)
if (nrow(bad)) {print(head(bad));stop("Earlier Q20 count disagrees")}
write_precise(same,file.path(out,"first_pass.tsv"))

# 3. Every event contributes to the allelic retention curves.
# In the control table a base outside cycles 6 to 69 (zero-based)
# never passes, even with a sufficiently high quality score.
changes <- retention_blocks(quality)
block_states <- controls %>% group_by(run,block,state) %>%
     summarise(across(c(n,C,n_high,C_high),sum),.groups="drop") %>%
     mutate(p=C/n,p20=C_high/n_high)
print(changes %>% filter(mate==1L,block %in% c(0,1,4,15)))
print(block_states %>% filter(block %in% c(0,15)))
write_precise(changes,file.path(out,"q20_blocks.tsv"))
write_precise(block_states,file.path(out,"block_controls.tsv"))
cat(nrow(same),"genomic checks and",nrow(block_states),"control groups in",out,"\n")
