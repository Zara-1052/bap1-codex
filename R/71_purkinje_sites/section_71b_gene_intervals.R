# 71_purkinje_sites/section_71b_gene_intervals.R
# Can a Purkinje gene be compared at the same locus in granule-lineage tissue?
# Unit: one unambiguous autosomal coding gene, or a separate published valley.
# Inputs: 03a vM25 genes, 71a expression, 15c granule expression,
# 10d adjusted RNA, 19e long genes, Stoyanova supplement 2 and both masks.
# Outputs: 71_purkinje_sites/tables/{gene_regions,gene_evidence,
# omitted_symbols,valley_regions}.tsv.gz
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71b_gene_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/external_sites.R")
tables <- "71_purkinje_sites/tables"
out <- Sys.getenv("BAP1_PC_REGIONS",tables)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
region_dir <- "03_regions/tables"
rna_dir <- Sys.getenv("BAP1_PC_RNA","10_rna/tables")
sepp_file <- "15_cell_identity/tables/sepp_gene_reference.tsv.gz"
long_file <- "19_long_genes/tables/lab100_genes.tsv.gz"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
supplement <- file.path(work,"downloads/tet_reference/supp2.xlsx")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
masks <- external_landmarks(mariner)
auto <- paste0("chr",1:19)
data.table::setDTthreads(1L)
read_fields <- function(path,fields=NULL) data.table::fread(path,select=fields,
      data.table=FALSE,na.strings=c("NA",""),check.names=FALSE)

# 1. Read each retained vM25 coding gene once. Do not remove the
# masked or overlapping genes yet. Later gene sets require clean
# intervals, but overlap with a second coding gene is allowed.
all <- read_fields(file.path(region_dir,"genes.tsv.gz"))
genes <- filter(all,gene_type=="protein_coding",!ambiguous_symbol)
stopifnot(!anyDuplicated(genes$name),all(genes$chrom %in% auto))
purkinje <- read_fields(file.path(tables,"pc_rna.tsv.gz"))
omitted <- anti_join(purkinje,genes,by="name")
write_precise(omitted,file.path(out,"omitted_symbols.tsv.gz"))
roster <- left_join(genes,purkinje,by="name",relationship="one-to-one")
stopifnot(nrow(roster)==nrow(genes))
print(table(overlapping=genes$overlapping_gene,clean=genes$clean))
print(anti_join(genes,purkinje,by="name") %>% select(name,ensembl) %>% head())

# 2. Granule expression and lab effects use stable IDs without a
# version suffix. Keep a lab effect only if the chromosome agrees.
# Record a missing model separately from an absent stable ID.
gc <- read_fields(sepp_file,c("gid",paste0(c("P7","P14","adult"),"_GC_defined_mean_gc_cpm")))
stopifnot(!anyDuplicated(gc$gid))
i <- match(genes$ensembl,gc$gid)
roster$gc7 <- gc$P7_GC_defined_mean_gc_cpm[i]
roster$gc14 <- gc$P14_GC_defined_mean_gc_cpm[i]
roster$gc56 <- gc$adult_GC_defined_mean_gc_cpm[i]
roster$gc_develop <- log2((roster$gc56+.5)/(roster$gc14+.5))
evidence <- genes %>% select(name,ensembl,chrom,start,end) %>%
      mutate(symbol_found=name %in% purkinje$name,granule_ID_found=!is.na(i))
for (age in c("adult","p12")) {
  file <- file.path(rna_dir,paste0("salmon_",age,"_adjusted_genes.tsv"))
  fit <- read_fields(file,c("gene_id_unversioned","chrom","log2FoldChange"))
  stopifnot(!anyDuplicated(fit$gene_id_unversioned))
  row <- match(genes$ensembl,fit$gene_id_unversioned)
  agree <- !is.na(row) & fit$chrom[row]==genes$chrom
  reason <- case_when(is.na(row)~"absent ID",!agree~"other chromosome",
     is.na(fit$log2FoldChange[row])~"no coefficient",TRUE~"used")
  cat(age,"RNA\n")
  print(table(reason))
  evidence[[age]] <- reason
  roster[[paste0(age,"_RNA")]] <- ifelse(agree,fit$log2FoldChange[row],NA_real_)
}

# 3. Brd4 and Etv1 labels refer to the vM10 panel selected in 19e.
# The original ID link retained genes even if their spans changed.
# Preserve that distinction explicitly for coordinate sensitivities.
panel <- read_fields(long_file,c("gid","panel","main","chrom","start","end"))
stopifnot(!anyDuplicated(panel$gid))
j <- match(genes$ensembl,panel$gid)
main <- !is.na(j) & panel$main[j]
roster$panel <- ifelse(main,panel$panel[j],NA_character_)
roster$same_span <- !is.na(j) & genes$chrom==panel$chrom[j] &
             genes$start==panel$start[j] & genes$end==panel$end[j]
roster$length <- genes$end-genes$start
roster$segment <- "body"
evidence <- data.frame(evidence,vM10_chr=panel$chrom[j],vM10_start=panel$start[j],
             vM10_end=panel$end[j],main,panel=roster$panel,same_span=roster$same_span)
print(table(roster$panel,roster$same_span))
print(head(filter(evidence,main,!same_span)))
write_precise(evidence,file.path(out,"gene_evidence.tsv.gz"))

# 4. A large DNA methylation valley is an interval in its own right.
# Retain repeated symbols such as Itpr1. Supplement 2 was interpreted
# as zero-based half-open BED. Its center convention rounds down (a+b)/2.
valleys <- as.data.frame(readxl::read_excel(supplement)) %>%
  rename(chrom=Chr,start=Start,end=End,name=`Gene Name`) %>%
  filter(chrom %in% auto) %>% mutate(start=as.integer(start),end=as.integer(end))
stopifnot(all(valleys$end>valleys$start))
valleys <- bind_cols(valleys,artifact_overlap(valleys,masks)) %>%
     mutate(segment="DMV",center=(start+end) %/% 2L)
print(filter(valleys,name=="Itpr1"))
write_precise(valleys,file.path(out,"valley_regions.tsv.gz"))
regions <- bind_rows(roster,valleys)
write_precise(regions,file.path(out,"gene_regions.tsv.gz"))
cat(nrow(genes),"genes and",nrow(valleys),"valleys in",out,"\n")
