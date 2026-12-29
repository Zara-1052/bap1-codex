# 78_cortical_tet/section_78b_map_CpGs.R
# Which cortical probes can be compared with every lab DNA pool?
# Unit: a probe ID and its full two-base mm10 CG target.
# Inputs: 78a betas and manifest, two lab exclusion masks and 01b CpGs and measurements.
# Outputs: 78_cortical_tet/tables/{probe_selection,changed_probes}.tsv.gz,
# selection_counts.tsv, reference_check.tsv, filtered_probes.rds and lab_probes.rds
# Working directory: research/R
# Rscript 78_cortical_tet/section_78b_map_CpGs.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/array_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
manifest <- probe_manifest()
betas <- readRDS(file.path(array_tables,"betas.rds"))
reference <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
cre <- file.path(reference,"tads/cre_artifact_blacklist.bed")
artifacts <- file.path(reference,"abc/reference/mm10_merged_blacklist.bed")
autosomes <- paste0("chr",1:19)
threshold <- 30L
versions <- c("historical","documented")
for (name in versions) dir.create(array_path(name),showWarnings=FALSE)

# 1. Require the full manifest identifier, including the suffix.
# Type I has two mapped addresses. Type II needs only A. Start by
# identifying all candidates without removing a repeated coordinate.
joined <- inner_join(manifest,betas["Probe_ID"],by="Probe_ID",relationship="one-to-one")
mapping <- joined %>% mutate(
       autosomal=target %in% "CG" & chrom %in% autosomes,
       quality=coalesce(mapQ_A>=threshold & (type=="II" | mapQ_B>=threshold),FALSE))
i <- match(mapping$Probe_ID,betas$Probe_ID)
mapping$complete <- complete.cases(betas)[i]
stopifnot(!anyNA(i),!anyDuplicated(i))
print(count(mapping,autosomal,quality,complete))

# 2. The original program constructed every filter on the initial
# join. Its duplicate flags therefore include targets that subsequently
# fail mapping quality. The written method checks uniqueness among
# surviving, high-quality autosomal CG probes. Preserve both decisions.
unique_coordinate <- function(data) {
  keys <- data[c("chrom","start")]
  !(duplicated(keys) | duplicated(keys,fromLast=TRUE))
}
mapping$unique_before <- unique_coordinate(mapping)
candidate <- mapping$autosomal & mapping$quality
mapping$unique_after <- FALSE
mapping$unique_after[candidate] <- unique_coordinate(mapping[candidate, ])
changed <- candidate & mapping$unique_before!=mapping$unique_after
print(head(mapping[changed,c("chrom","start","Probe_ID","mapQ_A","type","complete")]))
# Inspect both sides of a duplicate pair, including failed partners.
duplicates <- semi_join(mapping,mapping[changed, ],by=c("chrom","start"))
print(head(arrange(duplicates,chrom,start)))

# 3. Exclude overlapping artifacts on the full [C,G+1) target.
# No sequence-quality or expression decision uses the genotype contrast.
bed <- function(file) data.table::fread(file,header=FALSE,select=1:3,data.table=FALSE,
                              col.names=c("chrom","start","end"))
possible <- which(candidate & (mapping$unique_before | mapping$unique_after) & mapping$complete)
targets <- mapping[possible, ]
stopifnot(all(targets$end-targets$start==2L))
mapping$cre <- mapping$artifact <- NA
mapping$cre[possible] <- overlaps_bed(targets,bed(cre))
mapping$artifact[possible] <- overlaps_bed(targets,bed(artifacts))
keep <- function(unique) candidate & unique & mapping$complete & !mapping$cre & !mapping$artifact
mapping$historical <- keep(mapping$unique_before)
mapping$documented <- keep(mapping$unique_after)
stopifnot(!anyNA(mapping$historical),!anyNA(mapping$documented))
filtered <- mapping %>% filter(historical | documented) %>%
           select(chrom,start,end,target,Probe_ID,mapQ_A,mapQ_B,type,historical,documented) %>%
           inner_join(betas,by="Probe_ID",relationship="one-to-one")
saveRDS(filtered,file.path(array_tables,"filtered_probes.rds"))

# 4. Match a probe to the exact plus C in the lab genome. Missing
# probe positions and incomplete lab measurements have different
# exclusion reasons. Preserve all 32 measurements at stored precision.
mapping$mm10 <- mapping$lab <- NA
pages <- support <- list()
for (chr in autosomes) {
  sites <- read_sites(chr)
  probes <- filtered %>% filter(chrom==chr) %>% arrange(start)
  j <- match(probes$start,sites$pos)
  valid <- !is.na(j)
  if (mean(valid)<=.99) {print(head(probes[!valid,1:5]));stop("Too many unmatched targets on ",chr)}
  common <- valid & sites$common[j]
  k <- match(probes$Probe_ID,mapping$Probe_ID)
  mapping$mm10[k] <- valid
  mapping$lab[k] <- common
  values <- aperm(sites$milli[j[common], , ,drop=FALSE],c(1,3,2))
  dim(values) <- c(sum(common),32L)
  colnames(values) <- as.vector(rbind(paste0("lib",0:15,"_m"),paste0("lib",0:15,"_h")))
  pages[[chr]] <- data.frame(probes[common, ],float32(values/1000),row.names=NULL)
  for (v in versions) {
    select <- probes[[v]]
    support[[paste(v,chr)]] <- data.frame(version=v,chrom=chr,probes=sum(select),
               no_reference=sum(select & !valid),incomplete=sum(select & valid & !common),
               accepted=sum(select & common))
  }
}
lab <- bind_rows(pages)
stopifnot(!anyDuplicated(lab$Probe_ID),!anyNA(lab[grep("^lib",names(lab))]))
print(head(lab[lab$historical!=lab$documented,c("Probe_ID","chrom","start","type","lib0_m","lib0_h")]))
saveRDS(lab,file.path(array_tables,"lab_probes.rds"))
write_precise(bind_rows(support),file.path(array_tables,"reference_check.tsv"))

# 5. Preserve the first failing step for both choices. The verified
# history and the stated selection are compared again in every
# downstream analysis because quantile cut points may move.
stages <- list()
for (version in versions) {
  unique <- if (version=="documented") mapping$unique_after else mapping$unique_before
  retain <- candidate & unique & mapping$complete
  counts <- c(join=nrow(mapping),autosomal=sum(mapping$autosomal),quality=sum(candidate),
          unique=sum(candidate & unique),complete=sum(retain),cre=sum(retain & !mapping$cre),
          clean=sum(mapping[[version]]),reference=sum(mapping[[version]] & mapping$mm10),
          all_pools=sum(lab[[version]]))
  stages[[version]] <- data.frame(version,stage=names(counts),n=unname(counts))
  mapping[[paste0("reason_",version)]] <- with(mapping,case_when(
        !autosomal~"target",!quality~"mapping",!unique~"duplicate",!complete~"incomplete beta",
        cre~"Cre mask",artifact~"artifact mask",!mm10~"no reference",!lab~"missing lab",
        TRUE~"included"))
}
audit <- bind_rows(stages)
print(audit)
write_precise(audit,file.path(array_tables,"selection_counts.tsv"))
write_precise(mapping,file.path(array_tables,"probe_selection.tsv.gz"))
write_precise(semi_join(mapping,mapping[changed, ],by=c("chrom","start")),
              file.path(array_tables,"changed_probes.tsv.gz"))
cat(nrow(lab),"probes in either final panel under",array_tables,"\n")
