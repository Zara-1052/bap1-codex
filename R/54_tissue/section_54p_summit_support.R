# 54_tissue/section_54p_summit_support.R
# Does requiring both Gu materials change coverage of a RING1B or Ub summit?
# Unit: one peak center and all CpGs within 200 bp, including both edges.
# Inputs: 46 summit annotations, 44g region assignments, 53e lab coordinates,
# 46f/g sorted Gu and P39 Li, 54b whole cortex.
# Outputs: 54_tissue/review/{summits.tsv.gz,summit_membership.tsv.gz,
# support_counts.tsv,early_assignment.tsv} and historical/first_lookup.tsv.gz
# Working directory: research/R
# Rscript 54_tissue/section_54p_summit_support.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/word_grid.R")
source("54_tissue/tissue_dyads.R")
source("shared/precision.R")
root <- "54_tissue/review"
dir.create(file.path(root,"historical"),recursive=TRUE,showWarnings=FALSE)
anchors <- readRDS("46_ring_dna/tables/anchors.rds")
fate <- readRDS("44_valleys/tables/fate_assignments.rds")
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
radius <- 200L
validate_li_gu()

# 1. The underlying region IDs establish whether a summit lies in an
# early low region that is absent later. Two distinct fates qualify.
# A zero ID is a real region. The absence code is negative.
sites <- anchors %>% select(row,chrom,center,panel,ring_direction,ub_direction) %>%
    mutate(i=row_number()-1L)
key <- c("row","panel","chrom","center")
stopifnot(!anyDuplicated(sites[key]))
first <- sites
for (a in 1:2) for (b in 1:2) {
  f <- filter(fate,cut==30,early==a,late==b)
  stopifnot(nrow(f)==nrow(sites),all(vapply(key,function(k) all(f[[k]]==sites[[k]]),TRUE)))
  label <- paste0("early_only_",a,b)
  sites[[label]] <- f$young_region>=0 & f$old_region<0
  stopifnot(all(sites[[label]]==(f$state %in% c("no_remnant","retained_part"))))
  first[[label]] <- f$state=="early_only"
}
print(table(f$state,sites$early_only_22))

# 2. The earliest review used a literal state name and only
# considered RING1B. Preserve the resulting empty selection apart
# from the corrected ID lookup. Adding Ub gains is a separate extension.
ring <- sites$panel=="ring"
comparison <- sites$ring_direction %in% c("gain","other")
include <- (ring | sites$ub_direction=="gain") & comparison
old <- first[ring & comparison, ]
chosen <- sites[include, ]
omitted <- sites[!include, ]
summarize_lookup <- function(x,definition) {
  x %>% group_by(ring_direction) %>% summarise(n=n(),across(c(row,center,starts_with("early_only")),sum),
                                             .groups="drop") %>% mutate(definition=definition)
}
counts <- bind_rows(summarize_lookup(old,"literal_ring"),summarize_lookup(sites[ring & comparison, ],"id_ring"),
                    summarize_lookup(chosen,"id_ring_and_ub"))
print(counts)
write_precise(old,file.path(root,"historical/first_lookup.tsv.gz"))
write_precise(counts,file.path(root,"early_assignment.tsv"))
write_precise(mutate(sites,eligible=include),file.path(root,"summit_membership.tsv.gz"))

# 3. For each panel use the 53e lab grid before requiring coverage.
# The narrower Li rule involves only four P39 libraries. Recalculate
# Gu means on exactly the sites retained in that comparison.
measure_summits <- function(chr) {
  peaks <- chosen[chosen$chrom==chr, ]
  pos <- read_words(chr)$pos
  neurons <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  cortex <- readRDS(file.path("54_tissue/cortex",paste0(chr,".rds")))
  stopifnot(identical(neurons$pos,cortex$pos),identical(colnames(neurons$milli),gu_samples),
            identical(colnames(cortex$milli),whole_ids))
  common <- match(pos,neurons$pos)
  all <- match(pos,read_sites(chr)$pos)
  stopifnot(!anyNA(common),!anyNA(all))
  sorted <- neurons$milli[common, ]/10
  whole <- cortex$milli[common, ]/10
  depth <- vapply(li_samples[1:4],function(id)
    readRDS(file.path("46_ring_dna/li",id,paste0(chr,".rds")))[all,"coverage"],integer(length(pos)))
  p39 <- rowSums(depth<5)==0L
  ok <- complete.cases(sorted)
  both <- ok & complete.cases(whole)
  masks <- list(sorted=ok,sorted_Li=ok & p39,joint=both,joint_Li=both & p39)
  qc <- sets <- list()
  for (name in names(masks)) {
    keep <- masks[[name]]
    loci <- pos[keep]
    left <- findInterval(peaks$center-radius-1L,loci)
    right <- findInterval(peaks$center+radius,loci)
    n <- right-left
    measured <- n>0
    offsets <- sequence(n[measured],from=left[measured]+1L)
    row <- rep(which(measured),n[measured])
    at <- which(keep)[offsets]
    stopifnot(all(abs(pos[at]-peaks$center[row])<=radius))
    values <- sorted[at, ,drop=FALSE]
    if (startsWith(name,"joint")) values <- cbind(whole[at, ,drop=FALSE],values)
    stopifnot(all(is.finite(values)),min(values)>=0,max(values)<=100)
    average <- rowsum(values,row,reorder=FALSE)/n[measured]
    sets[[name]] <- data.frame(i=peaks$i[measured],support=name,sites=n[measured],average,row.names=NULL)
    qc[[name]] <- data.frame(chrom=chr,support=name,eligible=sum(keep),centers=sum(measured),
                    uncovered=sum(!measured),reused=sum(duplicated(at)))
  }
  cat(chr,"eligible centers",vapply(sets,nrow,0L),"\n")
  list(means=bind_rows(sets),qc=bind_rows(qc))
}
parts <- parallel::mclapply(auto,measure_summits,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",parts[[bad[1]]])
averages <- bind_rows(lapply(parts,"[[","means"))
data <- left_join(averages,chosen,by="i",relationship="many-to-one")
stopifnot(!anyNA(data$chrom),!anyDuplicated(data[c("support","i")]))
unmeasured <- anti_join(chosen,distinct(averages,i),by="i")
print(xtabs(~support+panel,data))
write_precise(bind_rows(lapply(parts,"[[","qc")),file.path(root,"support_counts.tsv"))
write_precise(data,file.path(root,"summits.tsv.gz"))
cat(nrow(unmeasured),"unmeasured centers across all definitions. Saved means in",root,"\n")
