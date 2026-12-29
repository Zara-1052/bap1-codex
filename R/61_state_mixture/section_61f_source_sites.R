# 61_state_mixture/section_61f_source_sites.R
# Do the effects extend to nominated sites absent from the normal atlas?
# Unit: an original 500 bp tile or 401 bp summit interval, or its wider counterpart.
# Inputs: 45l,u nominations, 61b ATAC counts, 61d assignments and support.
# Outputs: 61_state_mixture/tables/source_{libraries,effects,ratios}.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61f_source_sites.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
sites <- list(tiles=readRDS("45_acquisition/tables/windows.rds"),
              ring=readRDS("45_acquisition/tables/ring_early_only.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
mapping <- readRDS(file.path(out,"source_mapping.rds"))
comparisons <- target_pairs[c(1,3,5,2,4,6)]
data.table::setDTthreads(1L)

# 1. A failed atlas match can arise from distance, low visibility or a conflict.
# Restore every member at its own coordinate, including each competing source.
source_members <- function(kind,context,code) {
  d <- sites[[kind]]
  m <- mapping[mapping$source==kind & mapping$mode==context & mapping$split==code,]
  selected <- seq_len(nrow(d))-1L
  matched <- selected %in% m$row[m$kept]
  close <- selected %in% m$row[m$close]
  masks <- source_groups(d,kind,code)
  report <- panels[panels$mode==context & panels$split==code,]
  result <- list()
  for (name in names(masks)) {
    use <- masks[[name]]
    stopifnot(sum(use & matched)==report$number[report$name==name])
    sample <- list(all=use,matched=use & matched,unmatched=use & !matched,
                   no_near_cre=use & !close,near_excluded=use & close & !matched)
    for (group in names(sample)) {
      if (any(sample[[group]])) result[[paste(name,group,sep="/")]] <- which(sample[[group]])
    }
  }
  result
}
example <- source_members("tiles","main","11")
print(lengths(example[grep("^G_both/",names(example))]))
print(head(sites$tiles[example[["G_both/no_near_cre"]],c("chrom","center","cre_distance")]))

# 2. Compute all subset sums once per coordinate system. A source may enter
# multiple contrasts, but contributes at most once per subset.
record_source <- function(table,assay,context,code,members,counts) {
  n <- lengths(members)
  sums <- t(vapply(members,function(i) colSums(counts[i,,drop=FALSE]),numeric(12L)))
  name <- sub("/.*","",names(members))
  group <- sub(".*/","",names(members))
  j <- match(paste0(name,"/all"),names(members))
  ctrl <- rowSums(sums[,!mutant])
  data.frame(table=table,assay=assay,mode=context,split=code,name=name,subset=group,n=n,
             num_total=n[j],fraction=round(n/n[j],6),control_count_share=ctrl/ctrl[j],sums,
             row.names=NULL)
}
results <- list()
for (assay in c("end","mid")) {
  for (kind in names(sites)) {
    for (table in c(kind,paste0(kind,"_kb"))) {
      counts <- bulk_counts(assay,table)
      for (context in c("main","wide","partial")) for (code in screens) {
        members <- source_members(kind,context,code)
        results[[length(results)+1L]] <- record_source(table,assay,context,code,members,counts)
      }
    }
  }
}
libraries <- do.call(rbind,results)
write_precise(libraries,file.path(out,"source_libraries.tsv.gz"))

# 3. Use each assay's distant atlas mean as the common scale. If any library
# has no count, keep the subset and leave its log contrast undefined.
relative <- as.matrix(libraries[bulk_names])/libraries$n
for (assay in c("end","mid")) {
  d <- bulk_counts(assay)
  for (context in unique(libraries$mode)) {
    anchor <- eligible_sites(elements,context)$anchor
    i <- libraries$mode==context & libraries$assay==assay
    relative[i,] <- sweep(relative[i,],2,colMeans(d[anchor,]),"/")
  }
}
ok <- rowSums(relative>0L)==12L
fit <- library_effect(log2(relative[ok,]))
effects <- data.frame(libraries[1:10],all_nonzero=ok,fit[match(seq_len(nrow(libraries)),which(ok)),])
write_precise(effects,file.path(out,"source_effects.tsv.gz"))
cat(sum(!ok),"subsets with a zero count\n")

# 4. Comparing two groups cancels the distant-site scaling. Keep the original
# numbers of source sites, including sites without a usable atlas profile.
keys <- c("table","assay","mode","split","subset")
groups <- do.call(paste,c(libraries[keys],sep="|"))
summary <- lapply(split(libraries,groups),function(d) {
  stopifnot(!anyDuplicated(d$name))
  fits <- lapply(comparisons,function(pair) {
    if (!all(pair %in% d$name)) return(NULL)
    s <- d[match(pair,d$name),]
    rate <- as.matrix(s[bulk_names])/s$n
    stopifnot(all(rate>0))
    data.frame(s[1,keys],first=pair[1],comparison=pair[2],n1=s$n[1],n2=s$n[2],
               library_effect(log2(rate[1,]/rate[2,])))
  })
  do.call(rbind,fits)
})
ratios <- do.call(rbind,summary)
print(subset(ratios,mode=="main" & assay=="end" & split=="11" &
             table %in% c("tiles","ring") & subset %in% c("all","matched","unmatched"),
             select=c(first,subset,n1,n2,effect,lo,hi)))
write_precise(ratios,file.path(out,"source_ratios.tsv.gz"))
cat(nrow(ratios),"ratios saved to",out,"\n")
