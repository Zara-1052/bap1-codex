# 84_spatial_recount/section_84c_direct_queries.R
# Do direct reads from the source files recover the spatial averages?
# Unit: one cytosine at a sampled peak or developmental window in mm10.
# Inputs: 81d sites, 82d weights, 45a libraries, 16 Tabix exports,
#         32 CG tracks, the two adult EM-seq tracks and mm10 FASTA.
# Outputs: 84_spatial_recount/tables/{sources,direct_loci}.tsv, direct.tsv.gz,
#          direct_positions.rds and direct_example.rds
# Working directory: research/R
# Rscript 84_spatial_recount/section_84c_direct_queries.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/direct_cytosines.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(work,"reference_data/mm10.fa")
pools <- read.delim("45_acquisition/tables/libraries.tsv")
draws <- 38L
seed <- 1486L
data.table::setDTthreads(1L)

# 1. Include the highest weight in each group and chromosome, resolving
# ties by input order. Draw the remaining sites from the unused rows
# without replacement, using the original MT19937 implementation.
first <- four_groups() %>% filter(rot==0,fold==0) %>% select(row,group,w)
earlier <- raw_windows() %>% filter(assignment=="w11F") %>% select(row,group,w=weight)
frame <- bind_rows(first,earlier) %>% left_join(read_panel_map(),by="row",relationship="one-to-one")
stopifnot(!anyNA(frame$center))
highest <- frame %>% group_by(chrom,group) %>% slice_max(w,n=1L,with_ties=FALSE) %>% ungroup()
unused <- anti_join(frame,highest,by="row")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$RandomState(seed)
selected <- array_from_file(rng$choice(nrow(unused),draws,replace=FALSE))+1L
sites <- bind_rows(mutate(highest,reason="highest"),mutate(unused[selected, ],reason="random")) %>%
  select(row,chrom,start,end,center,group,reason,w) %>% arrange(chrom,start,.locale="C")
stopifnot(!anyDuplicated(sites$row))
print(count(sites,reason,group))
write_precise(sites,file.path(audit_tables,"direct_loci.tsv"))

# 2. Record both generations of inputs separately. The early and adult
# libraries live in different directories. Retain nanosecond stamps as text.
early <- pools$stage=="P12"
tabs <- file.path(repos,ifelse(early,"bigwig/quant_CG","quant_CG_adult"),
                  paste0(pools$sample_id,".genome.modc_quant.tsv.gz"))
cg_files <- lapply(seq_len(nrow(pools)),function(i) {
  marks <- c("mc","hmc")
  file.path(repos,if (early[i]) "bigwig" else "bigwig/bigwig",marks,
            paste0(pools$sample_id[i],".genome.",marks,"_bedgraph.bw"))
})
ch_files <- setNames(file.path(repos,"new/noncg-combined",c("nonCG_ctrl.bw","nonCG_mut.bw")),c("ctrl","mut"))
inputs <- unlist(lapply(seq_along(tabs),function(i) c(tabs[i],paste0(tabs[i],".tbi"),cg_files[[i]])))
paths <- c(inputs,unname(ch_files),fasta,paste0(fasta,".fai"))
os <- reticulate::import("os",convert=FALSE)
mtime <- vapply(paths,function(p) reticulate::py_str(os$stat(p)$st_mtime_ns),"")
sources <- data.frame(path=paths,bytes=file.size(paths),mtime,row.names=NULL)
print(head(sources))
write_precise(sources,file.path(audit_tables,"sources.tsv"))

# 3. Include both full peaks and 25 kb neighborhoods. A two-base pad
# on each side allows both strands to be read at either extreme.
# GRanges uses one-based inclusive coordinates and the counts omit chr.
sites$a <- pmin(sites$start,sites$center-12500L)
sites$b <- pmax(sites$end,sites$center+12500L)
ranges <- IRanges::IRanges(sites$a-1L,sites$b+2L)
genome <- GenomicRanges::GRanges(sites$chrom,ranges)
queries <- GenomicRanges::GRanges(sub("^chr","",sites$chrom),ranges)
sequences <- toupper(as.character(Rsamtools::scanFa(fasta,param=genome)))
counts <- setNames(lapply(tabs,read_count_export,ranges=queries),pools$sample_id)
bw <- reticulate::import("pyBigWig",convert=FALSE)
bigwigs <- list(cg=lapply(unlist(cg_files),bw$open),ch=lapply(ch_files,bw$open))

# 4. Follow the first CG with shared support through the 16 libraries.
# Missing coverage differs from zero modification. A CC or CAC call
# must be present on both EM-seq tracks, independent of CG coverage.
example <- read_locus(1,sites,sequences,counts,bigwigs)
k <- which(example$common)[1]
print(example$id)
cat("First retained CG at",example$ref[k],"\n")
print(data.frame(sample=pools$sample_id,example$raw[k,, ]))
print(table(example$motif))
saveRDS(example,file.path(audit_tables,"direct_example.rds"))

# 5. Each flank includes two disjoint arms. Use the same zero-based
# half-open convention for full regions and centered neighborhoods.
sample_locus <- function(i) {
  s <- read_locus(i,sites,sequences,counts,bigwigs)
  delta <- s$position-s$id$center
  bands <- list(core=delta>=-250 & delta<250,
                mid=(delta>=-2000 & delta< -1000) | (delta>=1000 & delta<2000),
                outer=(delta>=-12500 & delta< -3000) | (delta>=3000 & delta<12500),
                full=s$position>=s$id$start & s$position<s$id$end)
  if (i%%20L==1L) cat("Reading locus",i,"of",nrow(sites),"\n")
  Map(function(name,keep) read_band(s,name,keep),names(bands),bands)
}
all_bands_read <- tryCatch(lapply(seq_len(nrow(sites)),sample_locus),
             finally=invisible(lapply(c(bigwigs$cg,bigwigs$ch),function(stream) stream$close())))
records <- do.call(c,unname(all_bands_read))
averages <- bind_rows(lapply(records,"[[","averages"))
positions <- lapply(records,"[[","positions")
print(aggregate(cbind(nCG,nCG5,nCAC,nCC,extra_CGs_without_legacy)~zone,averages,sum))
write_precise(averages,file.path(audit_tables,"direct.tsv.gz"))
saveRDS(positions,file.path(audit_tables,"direct_positions.rds"))
cat(nrow(averages),"band summaries and ordered positions saved in",audit_tables,"\n")
