# 47_progression/section_47d_matched_intervals.R
# Where can the same CpGs tell us about both ages and both genotypes?
# Unit: one autosomal region with paired 5mCG and 5hmCG means in 16 pools.
# Inputs: 01 library order, 03 coding and peak panels, 19 long genes, 34 grid.
# Outputs: 47_progression/measurements/*.rds, tables/{pools.tsv,populations.tsv,
# long_selection.tsv.gz}. Working directory: research/R
# Rscript 47_progression/section_47d_matched_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/decimal_input.R")
folder <- "47_progression/measurements"
tables <- "47_progression/tables"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
long_path <- "19_long_genes/tables"
grid_path <- "34_regional/tables/multi25.rds"
pools <- read.delim("01_measurements/tables/evoc_samples.tsv") %>%
  dplyr::select(sample_id,stage,condition,sex,batch)
stopifnot(identical(pools$stage,rep(c("P12","adult"),each=8)),
          identical(pools$condition,rep(rep(c("control","mutant"),each=4),2)),
          identical(pools$sex,rep(c("female","female","male","male"),4)),
          all(pools$batch==c(rep(3,8),rep(1:2,4))),
          all(sub(".*-","",pools$sample_id[1:8])==rep(1:2,4)))
print(pools)
data.table::fwrite(pools,file.path(tables,"pools.tsv"),sep="\t")
mc_names <- paste0(pools$sample_id,"_mc")
hmc_names <- paste0(pools$sample_id,"_hmc")

# 1. The reference site count differs from the number jointly observed.
# Use the latter for the coverage filter. Keep the complete panel and
# all masks, including rows ineligible for the main comparison.
gene_panel <- read_panel("genes") %>%
  mutate(id=gene_id,length=end-start)
main <- with(gene_panel,clean & ncg>=20)
genes <- with(gene_panel,data.frame(
  genes=main,
  genes_all=!cre & ncg>=1,
  genes_single=main & !overlapping_gene,
  genes_10_50=main & length>=10000 & length<50000,
  genes_100=main & length>=100000,
  genes_short=main & length<10000))
print(gene_panel[gene_panel$name %in% c("Rims1","Auts2","Xkr4"),
                 c("id","name","ncg","nref","cre","clean","overlapping_gene")])
print(colSums(genes))

# 2. Keep each pool separate. Percent total here means assigned 5mCG
# plus assigned 5hmCG. A small denominator in even one pool removes the
# region from the share analysis only. A measured zero remains a zero.
paired_dna <- function(regions,populations) {
  stopifnot(!anyDuplicated(regions$id),all(regions$chrom %in% paste0("chr",1:19)),
            nrow(regions)==nrow(populations),!anyNA(populations))
  mc <- 100*as.matrix(regions[mc_names])
  hmc <- 100*as.matrix(regions[hmc_names])
  colnames(mc) <- colnames(hmc) <- pools$sample_id
  measured <- regions$ncg>0
  total <- mc+hmc
  stopifnot(all(is.finite(total[measured,])),all(is.na(mc[!measured,])),
            all(is.na(hmc[!measured,])),min(mc,hmc,na.rm=TRUE)>=0,
            max(total,na.rm=TRUE)<100.11,!any(as.matrix(populations)[!measured,]))
  share_ok <- measured & rowSums(total>=20)==16L
  key <- intersect(c("id","chrom","start","end","length","nref","ncg","clean","name","strand",
                     "in_evoC","overlapping_gene","cre","ensembl","source_row","direction",
                     "valid_bp","frac"),names(regions))
  list(regions=regions[key],populations=populations,mc=mc,hmc=hmc,share_ok=share_ok)
}
coding <- paired_dna(gene_panel,genes)
one <- match("Xkr4",coding$regions$name)
print(data.frame(pools,mc=coding$mc[one,],hmc=coding$hmc[one,],row.names=NULL))

# 3. The independent long-gene study supplied an eligibility list,
# expressed as stable IDs. Its means cover interior tiles. Retain the
# vM10 outer endpoints as identifiers even where valid_bp is smaller.
cohort <- function(file,columns) tsv_decimal(file.path(long_path,paste0(file,".tsv.gz")),columns)
forecast <- cohort("lab100_forecast_mean_ridge_prediction",c("gid","chrom"))
bodies <- cohort("genes",c("gid","name","chrom","start","end"))
# Recreate the original 10-digit exchange once from 19b. Parsing a
# second rendering of a parsed number can move the last binary digit.
tile_means <- as.data.frame(readRDS(file.path(long_path,"intervals_unrounded.rds")))
fields <- c("gid","nref","ncg","valid_bp","frac",mc_names,hmc_names)
for (key in c("frac",mc_names,hmc_names)) tile_means[[key]] <- sprintf("%.10g",tile_means[[key]])
tiles <- reparse_decimal(tile_means[fields])
long_selection <- bodies %>% mutate(forecast=gid %in% forecast$gid,measured=gid %in% tiles$gid)
lost <- anti_join(forecast,bodies,by=c("gid","chrom"))
print(lost)
print(count(long_selection,forecast,measured))
data.table::fwrite(long_selection,file.path(tables,"long_selection.tsv.gz"),sep="\t")
long_genes <- semi_join(bodies,forecast,by=c("gid","chrom")) %>%
  inner_join(tiles,by="gid",relationship="one-to-one") %>%
  mutate(id=gid,clean=TRUE,length=end-start)
stopifnot(nrow(lost)==0,nrow(long_genes)==nrow(forecast),!anyDuplicated(forecast$gid))
long <- paired_dna(long_genes,data.frame(long=rep(TRUE,nrow(long_genes))))

# 4. The fixed grid avoids gene boundary choices. The five sets of
# summit windows use the artifact flag of the full peak, then require
# four shared dyads in the 1,001 bp window and retain its original sign.
grid_panel <- as.data.frame(readRDS(grid_path)) %>%
  mutate(id=paste(chrom,start,sep="_"),length=end-start)
stopifnot(all(grid_panel$length==25000))
grid <- paired_dna(grid_panel,with(grid_panel,data.frame(
  grid=clean & ncg>=20,grid_100cg=clean & ncg>=100)))
peak_dna <- function(mark) {
  peak <- read_panel(mark,"near") %>%
    mutate(id=paste(mark,source_row,sep="_"),length=end-start)
  stopifnot(all(peak$length==1001))
  valid <- peak$clean & peak$ncg>=4
  sets <- data.frame(all=valid,gain=valid & peak$direction=="gain",
                     loss=valid & peak$direction=="loss",other=valid & peak$direction=="other")
  stopifnot(all(rowSums(sets[-1])==valid))
  names(sets) <- paste0(mark,c("","_gain","_loss","_other"))
  paired_dna(peak,sets)
}

# 5. Save every mask in source order. The sum and both components
# always share a denominator. Print the additional share exclusions.
save_panel <- function(data,name) {
  saveRDS(data,file.path(folder,paste0(name,".rds")))
  data.frame(source=name,panel=names(data$populations),available=nrow(data$regions),
             selected=colSums(data$populations),share=colSums(data$populations[data$share_ok,,drop=FALSE]),
             row.names=NULL)
}
members <- bind_rows(save_panel(coding,"genes"),save_panel(grid,"grid"),save_panel(long,"long"))
marks <- c("ac","atac","ub","me3","ring")
# Avoid forking the active file decoder. Read the remaining five panels in series.
for (mark in marks) members <- bind_rows(members,save_panel(peak_dna(mark),mark))
print(members)
data.table::fwrite(members,file.path(tables,"populations.tsv"),sep="\t")
cat("Per-pool percentages in",folder,"\n")
