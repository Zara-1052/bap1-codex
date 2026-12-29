# 65_histones/06_development/section_65y_developmental_intervals.R
# What happens to a developmental loss that never became an adult peak?
# Unit    One tested developmental H2AK119ub interval or its unique summit.
# Inputs  65t reports, H3K27 context and exclusion mask, 04a lengths,
#         59e public fragment depths and 20a sample metadata.
# Outputs 65_histones/06_development/tables/{sites.tsv.gz,summit_decisions.tsv.gz,
#         libraries.tsv,excluded_full.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65y_developmental_intervals.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
folder <- "65_histones/04_overlap/tables"
out <- "65_histones/06_development/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- readRDS(file.path(folder,"reports.rds"))$Dev
marks <- readRDS(file.path(folder,"control_marks.rds"))
artifact <- read_autosomes("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
sizes <- read.delim("04_reference/tables/sequence.tsv")
depth <- read.delim("59_masking/tables/library_depth.tsv")
public <- read.delim("20_fragments/tables/public_metadata.tsv")

# 1. Start with normal developmental control peaks before asking
# whether a given region has an adult test. The signal direction
# is adult minus P12. Keep all below-threshold rows in the comparison.
d <- input[input$autosome,]
d$start <- d$Peak_Start-1L
d$end <- d$Peak_End
d$dev_id <- d$row
d$group <- d$label
d$masked <- hits(d,marks$mask)
write_precise(subset(d,masked),file.path(out,"excluded_full.tsv.gz"))
full <- d[!d$masked,]
stopifnot(!any(hits(full,artifact)),all(full$width==full$end-full$start),
          !anyDuplicated(full[bed_key]),all(full$group=="other" | full$dc*full$Fold>0))
ac <- hits(full,marks$ac)
me3 <- hits(full,marks$me3)
full$state <- ifelse(ac & me3,"both",ifelse(me3,"me3_only",ifelse(ac,"ac_only","neither")))
full$region <- "full"
print(with(full,table(group,state)))

# 2. Retain the context and original parent width in the sensitivity
# comparison. Unlike the broad overlap analysis, require that the parent
# passed the mask too. Remove both rows at every tied summit address.
summit <- full[full$valid,]
summit$region <- "summit"
summit$start <- summit$Summit_Start-1L
summit$end <- summit$Summit_End
summit$masked <- hits(summit,marks$mask)
summit$tied <- FALSE
addresses <- summit[!summit$masked,bed_key]
summit$tied[!summit$masked] <- duplicated(addresses) | duplicated(addresses,fromLast=TRUE)
print(table(summit$masked,summit$tied))
print(head(subset(summit,tied,c(dev_id,chrom,start,end,width))))
write_precise(summit,file.path(out,"summit_decisions.tsv.gz"))
fields <- c("dev_id","region",bed_key,"width","Conc_early","Conc_late","Fold","FDR","group","state")
sites <- rbind(full[fields],summit[!summit$masked & !summit$tied,fields])
stopifnot(!anyDuplicated(sites[c("region","dev_id")]),all(sites$start>=0),
          all(sites$end<=sizes$length[match(sites$chrom,sizes$chrom)]))
print(with(sites,table(region,group)))
write_precise(sites,file.path(out,"sites.tsv.gz"))

# 3. Same twelve adult libraries on the lab reference. Six also
# have alignments on the full reference. Verify each pairing by sex,
# age and collection date. No genotype enters any peak selection above.
libraries <- subset(depth,assay=="H2AK119ub_late" & included)
stopifnot(!anyDuplicated(public$run_accession))
m <- public[match(libraries$run,public$run_accession),]
stopifnot(identical(libraries$label,m$public_name),identical(libraries$age,m$age),
  identical(libraries$sex,m$sex),identical(libraries$day,m$collection_date),
  all(m$xml_title==paste(libraries$assay,libraries$condition,sep="_")))
libraries$public_name <- m$public_name
libraries$collection_date <- m$collection_date
libraries$xml_title <- m$xml_title
libraries$run_accession <- m$run_accession
libraries$reference <- libraries$index
libraries$pair <- as.integer(sub("^.*([[:digit:]])$","\\1",libraries$label))
libraries$sample <- paste(libraries$run,libraries$reference,sep="_")
duplicates <- duplicated(libraries[c("pair","reference","condition")])
stopifnot(nrow(libraries)==18L,!any(duplicates),length(unique(libraries$run))==12L)
for (x in split(libraries,libraries$pair)) {
  stopifnot(nrow(unique(x[c("age","sex","collection_date")]))==1L)
}
print(libraries[c("sample","pair","age","sex","condition","collection_date","unique")])
write_precise(libraries,file.path(out,"libraries.tsv"))
cat("Saved",nrow(sites),"intervals and",nrow(libraries),"alignment records in",out,"\n")
