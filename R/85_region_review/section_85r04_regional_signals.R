# 85_region_review/section_85r04_regional_signals.R
# Does direct reconstruction of compartment, RNA and chromatin signals
# select the same regions for comparison?
# Unit: a 25 kb bin with three Hi-C and seven RNA libraries per genotype.
# Inputs: P13 and adult compartment files, 34c RNA, 80b mask, 80d–f counts
#         and labels. Outputs: 85_region_review/tables/{activity.rds,
#         date_weights.tsv,signal_support.tsv.gz,release_correlations.tsv}
# Working directory: research/R
# Rscript 85_region_review/section_85r04_regional_signals.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
source("shared/decimal_input.R")
dir.create(region_tables,recursive=TRUE,showWarnings=FALSE)
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/Homer_ref")
counts <- readRDS(file.path(discord_tables,"grid_counts.rds"))
marks <- read.delim(file.path(discord_tables,"marks.tsv"))
qc <- read.delim(file.path(discord_tables,"marks_qc.tsv"))
rna <- read.delim("34_regional/tables/rna_bin_logcpm.tsv.gz")
panel <- regional_data()
support <- panel[regional_keys]
data.table::setDTthreads(1L)
key <- function(d) sprintf("%s:%d-%d",d$chrom,d$start,d$end)
link <- function(d) {
  id <- match(key(panel),key(d))
  if (anyNA(id)) stop("Unmatched interval ",key(panel)[which(is.na(id))[1]])
  stopifnot(!anyDuplicated(key(d)))
  d[id, ]
}

# 1. Rebuild the artifact mask. The independent reviewer used a
# minimum of 50 measured CACs as the coverage condition. Check which
# bins qualify even where the H2AK119ub megabase map is unavailable.
support$hits <- GenomicRanges::countOverlaps(as_bed_ranges(panel),as_bed_ranges(region_exclusions()),
                                             ignore.strand=TRUE)
support$enough_CG <- panel$exact_n>=10L
support$enough_CAC <- panel$all_CAC_n>=50L
support$eligible <- with(support,hits==0L & enough_CG & enough_CAC)
print(table(support$eligible,panel$valid))
print(table(panel$ncg-panel$exact_n))
write_precise(support,file.path(region_tables,"signal_support.tsv.gz"))

# 2. Recover all six PC1 columns directly, without using the supplied
# difference or rounding its endpoints. Match both boundaries.
signals <- panel[regional_keys]
for (age in c("P13","adult")) {
  file <- file.path(lab,paste0(age,"_compartments.txt"))
  hdr <- strsplit(readLines(file,n=1L),"\t",fixed=TRUE)[[1]]
  columns <- function(gt) hdr[grepl(paste0("/",gt,"_M[123]/"),hdr) & !grepl("PeakID",hdr)]
  ctl <- columns("ctrl")
  mut <- columns("mut")
  stopifnot(length(ctl)==3L,length(mut)==3L)
  pc <- tsv_decimal(file,c("seqnames","start","end",ctl,mut))
  pc <- link(rename(pc,chrom=seqnames))
  c_mean <- Reduce("+",pc[ctl])/3
  m_mean <- Reduce("+",pc[mut])/3
  signals[[paste0(age,"_change")]] <- m_mean-c_mean
  signals[[paste0(age,"_meanpc")]] <- (m_mean+c_mean)/2
}
print(head(signals))

# 3. Construct one vector of per-library weights for each genotype
# within each mark. Each date receives the same weight, regardless
# of how many samples were measured on that date.
info <- marks %>% filter(main,kind=="count") %>%
  left_join(select(qc,name,readable),by="name",relationship="one-to-one") %>%
  mutate(label=paste(stage,mark,sep="_")) %>%
  group_by(label) %>% mutate(dates=n_distinct(collection)) %>%
  group_by(label,collection,gt) %>% mutate(within_date=n(),weight=1/within_date/dates) %>% ungroup()
stopifnot(!any(info$name %in% c("ATACctrl1","ATACmut1")),all(info$readable>0))
positions <- match(paste(panel$chrom,panel$start),paste(counts$chrom,counts$start))
stopifnot(!anyNA(positions),!anyDuplicated(positions))
x <- as.matrix(counts[positions,info$name])
np <- reticulate::import("numpy",convert=FALSE)
log_signal <- array_from_file(np$log2(np$asfortranarray(x+.5)))
log_scale <- array_from_file(np$log2(np$array(1e6/info$readable)))
log_cpm <- sweep(log_signal,2L,log_scale,"+")
for (assay in unique(info$label)) {
  w <- cbind(ctrl=as.numeric(info$label==assay & info$gt=="ctrl"),
             mut=as.numeric(info$label==assay & info$gt=="mut"))*info$weight
  stopifnot(max(abs(colSums(w)-1))<1e-12)
  level <- log_cpm%*%w
  signals[[paste0(assay,"_raw")]] <- level[,2]-level[,1]
  signals[[paste0(assay,"_level")]] <- (level[,2]+level[,1])/2
}
print(filter(info,label=="adult_ub") %>% select(name,gt,collection,within_date,dates,weight))
write_precise(select(info,label,collection,gt,name,readable,dates,within_date,weight),
              file.path(region_tables,"date_weights.tsv"))

# 4. Nuclear RNA uses seven libraries of each genotype. Keep the
# average across both genotypes separate from the RNA response.
aligned <- link(rna)
ctr <- grep("^RNAseqLateCtrl",names(aligned),value=TRUE)
mut <- grep("^RNAseqLateMut",names(aligned),value=TRUE)
stopifnot(length(ctr)==7L,length(mut)==7L)
control <- Reduce("+",aligned[ctr])/7
mutant <- Reduce("+",aligned[mut])/7
signals$cov_change <- mutant-control
signals$cov_mean <- (mutant+control)/2
saveRDS(signals,file.path(region_tables,"activity.rds"))

# 5. The earlier track release and the count release have related
# but distinct coverage. Compare measured changes on the full grid.
names_old <- c(T="total",M="mc",H="hmc",share="fraction")
comparison <- list()
for (age in c("adult","P12")) for (label in names(names_old)) {
  term <- paste(age,label,sep="_")
  prior <- paste(age,names_old[label],"response",sep="_")
  comparison[[term]] <- data.frame(field=term,earlier=prior,r=cor(panel[[term]],panel[[prior]]))
}
table <- bind_rows(comparison)
print(table)
write_precise(table,file.path(region_tables,"release_correlations.tsv"))
cat(nrow(signals),"regional observations in",region_tables,"\n")
