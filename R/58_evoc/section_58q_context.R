# 58_evoc/section_58q_context.R
# Does the sequence comparison depend on transcription direction or nearby CpGs?
# Unit: a submitted two-base CpG interval with zero, one or multiple gene overlaps.
# Inputs: 03a vM25 genes, 10 RNA vM10 genes and adult controls, 53d sequences,
# the four independent strand-biology tables and mm10 FASTA.
# Outputs: tables/context.rds, context_hits.rds, context_groups.tsv and alternative_profiles.tsv.
# Working directory: research/R
# Rscript 58_evoc/section_58q_context.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/chemical_models.R")
source("53_sequence/sequence_preferences.R")
source("shared/intervals.R")
panel <- evoc_panel()
rna <- "10_rna/tables"
reference <- Sys.getenv("BAP1_STRAND_PROFILES","54_enzyme_controls/tables")
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
genes <- read.delim("03_regions/tables/genes.tsv.gz")
transcripts <- read.delim(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv"))
counts <- read.delim(file.path(rna,"salmon_adult_adjusted_normalized_counts.tsv"))
libraries <- read.delim(file.path(rna,"public_rnaseq_samples.tsv"))

# 1. Determine expression in seven controls independently of the
# DNA change. Retain candidate assignments before filtering them.
controls <- libraries$accession[libraries$stage=="adult" & libraries$group=="ctrl"]
stopifnot(length(controls)==7,all(controls %in% names(counts)),!anyDuplicated(counts$gene_id))
transcripts$control <- rowMeans(counts[controls])[match(transcripts$gene_id,counts$gene_id)]
same <- transcripts %>% transmute(ensembl=gene_id_unversioned,chr10=chrom,s10=start,e10=end,
                                      strand10=strand,control)
record <- genes %>% select(chrom,start,end,strand,gene_type,ensembl) %>%
        left_join(same,by="ensembl",relationship="many-to-one")
mapped <- panel %>% transmute(chrom,start=pos0,end=pos0+2L,idx=row_number()-1L)
hits <- GenomicRanges::findOverlaps(as_bed_ranges(mapped),as_bed_ranges(record),ignore.strand=TRUE)
i <- S4Vectors::queryHits(hits)
j <- S4Vectors::subjectHits(hits)
links <- bind_cols(mapped[i,],record[j,] %>% rename(start_gene=start,end_gene=end) %>% select(-chrom))
links <- links %>% mutate(single=tabulate(i,nbins=nrow(mapped))[i]==1L,
              eligible=single & strand10==strand & chr10==chrom &
                    start>=s10+1000 & end<=e10-1000 & start>=start_gene+1000 & end<=end_gene-1000 &
                    gene_type=="protein_coding" & !is.na(control))
print(head(filter(links,!single)))
saveRDS(links,file.path(evoc_tables,"context_hits.rds"))
known <- links %>% filter(eligible) %>% select(idx,strand,ensembl,control)
stopifnot(!anyDuplicated(known$idx),all(known$strand %in% c("+","-")))

# 2. A site overlapping multiple vM25 genes remains unassigned.
# Intergenic requires no overlap within a 10 kb extension either way.
padded <- mapped %>% mutate(start=start-10000L,end=end+10000L)
intergenic <- !overlaps_bed(padded,genes)
context <- mapped %>% left_join(known,by="idx",relationship="one-to-one") %>%
   mutate(coding=case_when(strand=="+"~1L,strand=="-"~ -1L,TRUE~0L),intergenic=intergenic,
          group=case_when(control>=100~"expressed",control<10~"low_counts",intergenic~"intergenic",
                          !is.na(control)~"intermediate",TRUE~"other"))
stopifnot(!any(context$intergenic & !is.na(context$strand)))
summary <- context %>% group_by(group) %>%
   summarize(n=n(),genes=n_distinct(ensembl,na.rm=TRUE),.groups="drop")
print(summary)
write_precise(summary,file.path(evoc_tables,"context_groups.tsv"))

# 3. Measure distances between forward C positions. A signed
# distance of zero denotes an exact tie. Exclude the focal CG from
# the neighborhood count and the full central octamer from C−G skew.
words <- read_preferences()$words
index_file <- read.delim(paste0(fasta,".fai"),header=FALSE)
one_chromosome <- function(chr) {
  width <- index_file$V2[match(chr,index_file$V1)]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,width))
  ref <- Rsamtools::scanFa(fasta,param=region)[[1]]
  rows <- which(context$chrom==chr)
  pos <- context$start[rows]
  cg <- BiocGenerics::start(Biostrings::matchPattern("CG",ref))-1L
  index <- match(pos,cg)
  stopifnot(!anyNA(index),min(index)>1L,max(index)<length(cg))
  left <- pos-cg[index-1L]
  right <- cg[index+1L]-pos
  distance <- ifelse(left<right,-left,ifelse(right<left,right,0L))
  count <- findInterval(pos+100,cg)-findInterval(pos-100,cg,left.open=TRUE)-1L
  pieces <- Biostrings::Views(ref,start=c(pos-99L,pos+6L),width=97L)
  letters <- Biostrings::letterFrequency(pieces,c("C","G"))
  skew <- rowSums(matrix(letters[,1]-letters[,2],ncol=2L))
  word <- as.character(Biostrings::Views(ref,start=pos-2L,width=8L))
  stopifnot(all(word==words[panel$code[rows]+1L]),all((pos+distance) %in% cg))
  data.frame(idx=rows-1L,neighbor=distance,count200=count,skew,word)
}
parts <- parallel::mclapply(autosomes,one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
context <- left_join(context,bind_rows(parts),by="idx",relationship="one-to-one")
stopifnot(!anyNA(context$word))
saveRDS(context,file.path(evoc_tables,"context.rds"))

# 4. Independent experiments on 256 central six-mers supply three
# TET and three maintenance scores and a second DNMT3A profile.
# Use each score's single-orientation population SD before subtracting
# the reverse complement. Preserve the published and remeasured rates.
tet <- read.delim(file.path(reference,"tet_panel.tsv"))
align <- function(path,key) {
  d <- read.delim(file.path(reference,path))
  i <- match(tet$hexamer,d[[key]])
  stopifnot(!anyNA(i),!anyDuplicated(i),all(d$rc[i]==tet$rc))
  d[i,]
}
rates <- align("rates/expanded_nonCGI.tsv","hexamer")
# The original cellular remeasurement was handed on at 12 significant digits.
for (k in c("WGBS_pp_per_h","ACE_pp_per_h")) rates[[k]] <- as.numeric(sprintf("%.12g",rates[[k]]))
maintenance <- align("dnmt1.tsv","hexamer")
enzyme <- align("balanced/dnmt3a.tsv","word")
flag <- substr(tet$hexamer,2,2) %in% c("A","C") & substr(tet$hexamer,5,5) %in% c("A","T")
stopifnot(nrow(tet)==256L,all(reverse_word(tet$hexamer)==tet$rc),all(tet$mcgw==flag))
standardize <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
scores <- data.frame(T3_loss=standardize(rates$WGBS_pp_per_h),T3_ace=standardize(rates$ACE_pp_per_h),
             T3_listing=standardize(tet$loss_pp_per_h),D1_HM=maintenance$log_z_HM,
             D1_OH=maintenance$log_z_OH,D1_UM=maintenance$log_z_UM,A2=enzyme$z)
stopifnot(all(vapply(scores,function(x) abs(sd(x)*sqrt(255/256)-1)<1e-7,TRUE)))
k <- match(substr(words,2,7),tet$hexamer)
rc <- match(reverse_word(words),words)
profiles <- scores[k,]-scores[k[rc],]
profiles$word <- words
profiles$tet_core <- tet$mcgw_minus_rc[k]
profiles$code <- seq_along(words)-1L
stopifnot(max(abs(profiles$D1_HM-maintenance$d_log_z_HM[k]))<1e-7,
          max(abs(profiles$A2-enzyme$difference_z[k]))<1e-7)
write_precise(profiles,file.path(evoc_tables,"alternative_profiles.tsv"))
cat(nrow(context),"dyad assignments and",nrow(profiles),"alternate scores saved in",evoc_tables,"\n")
