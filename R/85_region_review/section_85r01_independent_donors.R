# 85_region_review/section_85r01_independent_donors.R
# Can two assays be compared without measuring the same DNA donors?
# Unit: one female or male adult evoC pool compared with its control
#       or one of four male pilot contrasts at a 25 kb bin.
# Inputs: 01 donor links, 45a library offsets, 66f4 sex and sample checks,
#         34n1 pilot comparisons, 80f full 25 kb grid.
# Outputs: 85_region_review/tables/{donors.tsv,adult_changes.rds,
#          pilot_omission.rds,pilot_contrasts.tsv.gz,region_support.tsv.gz}
# Working directory: research/R
# Rscript 85_region_review/section_85r01_independent_donors.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
dir.create(region_tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
x <- regional_data()
samples <- read.delim("45_acquisition/tables/libraries.tsv")
manifest <- read.delim("../manifests/evoc_samples.tsv")
link <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
checked <- read.delim("66_noncg/tables/sex_and_overlap.tsv")
stopifnot(!anyDuplicated(x[regional_keys]),all(x$start%%25000L==0L),all(x$end-x$start==25000L),
          all(x$chrom %in% autosomes),!anyDuplicated(samples$sample_id),all(samples$offset==0:15))

# 1. Check the actual donor tags. The pilot contains four males.
# Female DNA measurements avoid those four donors. The deep EM-seq
# measurement shares the full adult cohort with evoC.
j <- match(samples$sample_id,manifest$sample_id)
for (field in c("stage","condition","sex","batch")) stopifnot(all(samples[[field]]==manifest[[field]][j]))
adult <- filter(samples,stage=="adult")
donors <- link %>% left_join(adult,by=c("sample"="sample_id"),suffix=c("_donor","_pool"),
                           relationship="many-to-one")
stopifnot(!anyNA(donors$offset),!anyDuplicated(donors$tag),all(table(donors$sample)==3),
   setequal(donors$sample,adult$sample_id),all(donors$batch_donor==donors$batch_pool),
   all(donors$sex_donor==toupper(substr(donors$sex_pool,1,1))),
   all(donors$condition_donor==ifelse(donors$condition_pool=="control","ctrl","mut")))
pilot <- filter(donors,!is.na(pilot))
qc <- filter(checked,cohort=="pilot")
stopifnot(nrow(pilot)==4L,all(pilot$sex_donor=="M"),all(qc$Y_over_X>.5),
    setequal(qc$sample_id,pilot$pilot),all(pilot$pilot==paste(pilot$condition_donor,pilot$tag,sep="_")),
    !length(intersect(pilot$tag,donors$tag[donors$sex_donor=="F"])))
print(pilot[c("tag","pilot","sample","offset","both_K36")])
write_precise(donors,file.path(region_tables,"donors.tsv"))

# 2. For a given set of adult pools first compute 100 H / (H + M)
# within each pool. Then average within genotype. T retains the
# untyped molecules. The given sex and batch choose the pool offsets.
measure <- function(ids) {
  m <- as.matrix(x[paste0("M",ids)])
  h <- as.matrix(x[paste0("H",ids)])
  t <- as.matrix(x[paste0("T",ids)])
  share <- 100*h/(h+m)
  means <- lapply(list(M=m,H=h,T=t,share=share),function(a)
    Reduce("+",lapply(seq_len(ncol(a)),function(j) a[,j]))/ncol(a))
  as.data.frame(means)
}
example <- measure(c(8L,9L))
print(head(data.frame(x[regional_keys],female_control=example)))
outcomes <- x[c(regional_keys,"valid")]
for (sex in c("female","male","both")) for (batch_id in 0:2) {
  sub <- adult[(sex=="both" | adult$sex==sex) & (batch_id==0 | adult$batch==batch_id), ]
  id <- switch(sex,female="F",male="M",both="adult")
  if (batch_id>0L) id <- paste0(id,batch_id)
  ctrl <- measure(sub$offset[sub$condition=="control"])
  mut <- measure(sub$offset[sub$condition=="mutant"])
  for (k in names(ctrl)) {
    field <- paste(id,k,sep="_")
    outcomes[[field]] <- mut[[k]]-ctrl[[k]]
    outcomes[[paste0(field,"_ctrl")]] <- ctrl[[k]]
  }
}
stopifnot(max(abs(outcomes$adult_T-x$adult_T))<1e-10,max(abs(outcomes$adult_share-x$adult_share))<1e-10)
saveRDS(outcomes,file.path(region_tables,"adult_changes.rds"))

# 3. Recreate all four control-mutant pairs for EM-seq and WGBS
# from 34n1 site matches. The four comparisons reuse animals. Removing
# control 3139 leaves the two pairs involving the other control.
control <- sort(pilot$pilot[pilot$condition_donor=="ctrl"])
mutant <- sort(pilot$pilot[pilot$condition_donor=="mut"])
keys <- unlist(lapply(control,function(a) paste(a,mutant,sep="-")))
stopifnot(length(keys)==4L)
blocks <- lapply(autosomes,function(chr) readRDS(file.path("34_regional/tables/pilot25",paste0(chr,".rds"))))
pilot_bins <- as.data.frame(data.table::rbindlist(blocks))
lookup <- function(d) paste(d$chrom,d$start)
i <- match(lookup(x),lookup(pilot_bins))
stopifnot(!anyNA(i),!anyDuplicated(lookup(pilot_bins)))
omitted <- x[c("chrom","start")]
values <- x[c("chrom","start")]
for (k in pilot_fields) {
  columns <- paste0(k,"_delta_",keys)
  z <- pilot_bins[i,columns]
  values[columns] <- z
  all_four <- Reduce("+",z)/4
  value <- x[[k]]
  stopifnot(identical(is.na(all_four),is.na(value)),max(abs(all_four-value),na.rm=TRUE)<1e-9)
  retained <- !grepl("3139",columns)
  omitted[[paste0(k,"_without3139")]] <- Reduce("+",z[retained])/sum(retained)
}
saveRDS(omitted,file.path(region_tables,"pilot_omission.rds"))
write_precise(values,file.path(region_tables,"pilot_contrasts.tsv.gz"))

# 4. The joint comparison keeps both motifs and both assays present,
# even for a model using only one of the four measurements.
support <- x[c(regional_keys,"valid",pilot_fields)]
support$eligible <- x$valid & complete.cases(x[pilot_fields])
print(table(valid=support$valid,pilot=support$eligible))
print(head(filter(support,valid,!eligible)))
write_precise(support,file.path(region_tables,"region_support.tsv.gz"))
cat(nrow(x),"original bins,",sum(x$valid),"valid and",sum(support$eligible),"joint pilot bins in",region_tables,"\n")
