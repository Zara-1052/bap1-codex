# 48_inside_genes/section_48a_gene_regions.R
# How far from an active H2AK119ub gain can its DNA association be tested?
# Unit: a selected 4,001 bp window or the parts of one matched gene.
# Inputs: 03a coding genes and adult ubiquitin peaks, 29m1 summit weights,
# mm10 exclusion intervals and earlier Polycomb timing and assignment records.
# Outputs: 48_inside_genes/tables/{four_coordinates.tsv.gz,coding_pieces.rds,
# four_genes.rds,region_eligibility.tsv}
# Working directory: research/R
# Rscript 48_inside_genes/section_48a_gene_regions.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/gene_pieces.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
labels <- Sys.getenv("BAP1_METHYL_KEYS","29_polycomb/tables/methyl")
poly <- Sys.getenv("BAP1_POLYCOMB_INPUTS","../investigations/polycomb/results")
read_table <- function(directory,file) data.table::fread(file.path(directory,file),na.strings="NA",
                                    check.names=FALSE,data.table=FALSE)
data.table::setDTthreads(1L)
whole <- read_table(labels,"methyl_keys_main.tsv")
genes <- read_table(labels,"methyl_keys_genes.tsv")
annotation <- read_table("03_regions/tables","genes.tsv.gz")
ub <- read_table("03_regions/tables","ub.tsv.gz")
timing <- read_table(poly,"timing_genes.tsv.gz")
fixed <- read_table(poly,"methyl_disjoint_genes.tsv")
masks <- blocked_intervals()
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)

# 1. The numeric suffix is a zero-based index in the unfiltered peak
# file. Confirm the summit coordinate even when several peaks share a gene.
i <- as.integer(sub("^ub_","",whole$landmark))+1L
stopifnot(!anyDuplicated(whole$landmark),!anyDuplicated(genes$ensembl),
   nrow(genes)==sum(whole$in_760),all(ub$center[i]==whole$center),all(ub$chrom[i]==whole$chrom),
   all(ub$clean[i] & ub$direction[i]=="gain"),
   all(whole$gene[match(genes$landmark,whole$landmark)]==genes$gene))
print(table(ub$peak_ctrl_ac[i]))
for (name in c("main","genes")) {
  group <- if (name=="main") whole else genes
  stopifnot(all(group$assignments==288),min(group[four_arms])>=0,
            max(abs(colSums(group[four_arms])-1))<1e-10,
            all(group$center-group$start==2000L),all(group$end-group$center==2001L))
  w <- read_table(poly,paste0("methyl_disjoint_",name,"_weights.tsv.gz"))
  stopifnot(setequal(w$split,-1:7),!anyDuplicated(w[c("landmark","split")]))
  averaged <- w %>% filter(split>=0) %>% group_by(landmark) %>%
    summarise(assignments=sum(used),across(all_of(four_arms),mean),.groups="drop")
  averaged <- averaged[match(group$landmark,averaged$landmark), ]
  stopifnot(all(averaged$assignments==288),max(abs(averaged[four_arms]-group[four_arms]))<1e-14)
}

# 2. A vM10 RNA identifier and a vM25 gene locus have separate roles.
# Use the stable ID to recover the full coding interval and verify all
# assignments by chromosome, strand, span, symbol and nominated landmark.
stopifnot(!anyDuplicated(annotation$ensembl),!anyDuplicated(timing$landmark),!anyDuplicated(fixed$landmark))
dna <- annotation[match(genes$ensembl,annotation$ensembl), ]
rna <- timing[match(genes$landmark,timing$landmark), ]
aux <- fixed[match(genes$landmark,fixed$landmark), ]
dna$landmark <- genes$landmark
stopifnot(all(dna$gene_id==rna$id25),all(dna$name==genes$gene),all(genes$chrom==dna$chrom),
  all(dna$ensembl==rna$ensembl),all(dna$strand==rna$strand),all(genes$start>=dna$start),
  all(genes$end<=dna$end),all(dna$end-dna$start==rna$length),all(aux$id10==genes$id10),
  max(abs(aux$log2_adult_genotype-rna$log2_adult_genotype))<1e-8)
saveRDS(list(main=whole,genes=genes,annotation=dna,timing=rna),file.path(tables,"four_genes.rds"))

# 3. Split all coding genes at every overlap or excluded interval, then
# retain one unambiguous parent. To isolate distant sequence, subtract
# 10 kb on each side of every primary summit, including other genes' sites.
all_pieces <- exclusive_parts(annotation,bind_rows(masks),"ensembl")
saveRDS(all_pieces,file.path(tables,"coding_pieces.rds"))
pieces <- inner_join(all_pieces,select(dna,ensembl,landmark),by="ensembl",relationship="many-to-one")
avoid <- around_center(whole,10000L)
distant <- exclusive_parts(pieces,avoid,"landmark")
stopifnot(!any(overlaps_bed(distant,avoid)))
missing <- anti_join(genes,distant,by="landmark")
cat(nrow(missing),"gene assignments have no unambiguous distant region\n")
print(head(select(missing,landmark,ensembl,gene)))

# 4. The 401 bp core and two shoulders partition the 4,001 bp
# primary window exactly. A flank covers the next 8 kb on either side.
side <- function(a,b) data.frame(whole[c("landmark","chrom")],start=whole$center+a,end=whole$center+b)
shoulders <- bind_rows(side(-2000L,-200L),side(201L,2001L))
flanks <- bind_rows(side(-10000L,-2000L),side(2001L,10001L))
windows <- list(window=side(-2000L,2001L),core=side(-200L,201L),shoulder=shoulders,flank=flanks,
   gene=select(dna,landmark,chrom,start,end),distant_body=distant,
   promoter=transmute(dna,landmark,chrom,start=tss-1000L,end=tss+1001L))
coordinates <- bind_rows(windows,.id="part") %>% mutate(bp=end-start)
stopifnot(all(coordinates$start>=0),all(coordinates$end<=sizes[coordinates$chrom]),all(coordinates$bp>0))
for (name in names(masks)) coordinates[[name]] <- overlaps_bed(coordinates,masks[[name]])
coordinates <- coordinates %>% select(landmark,chrom,start,end,cre,artifact,gap,bp,part) %>%
  arrange(chrom,start,end,.locale="C")
report <- coordinates %>% group_by(part) %>% summarise(landmarks=n_distinct(landmark),
  pieces=n(),bases=sum(bp),cre=sum(cre),artifact=sum(artifact),gap=sum(gap),.groups="drop")
print(report)
print(filter(coordinates,landmark==genes$landmark[1]))
data.table::fwrite(report,file.path(tables,"region_eligibility.tsv"),sep="\t")
data.table::fwrite(coordinates,file.path(tables,"four_coordinates.tsv.gz"),sep="\t")
cat("Saved the seven interval definitions in",tables,"\n")
