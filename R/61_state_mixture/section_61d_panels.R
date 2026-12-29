# 61_state_mixture/section_61d_panels.R
# Which DNA and histone comparisons have clean sites in the normal atlas?
# Unit: one nominated source position, then one distinct atlas element per group.
# Inputs: 42a counts, 45l,u tiles and summits, 61a atlas labels and 61c quarters.
# Outputs: 61_state_mixture/tables/{source_mapping,panels,profiles_*}.rds, support.tsv, normal.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61d_panels.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
tiles <- readRDS("45_acquisition/tables/windows.rds")
ring <- readRDS("45_acquisition/tables/ring_early_only.rds")
states <- read.delim(file.path(out,"states.tsv"))
counts <- readRDS("42_lineage/tables/counts.rds")
quarters <- read.delim(file.path(out,"pseudotime.tsv"))
fine <- readRDS(file.path(out,"fine.rds"))
data.table::setDTthreads(1L)

# 1. Start with 500 bp windows selected on the first half of control DNA.
# A 250 bp center distance places a source center within a 501 bp atlas element.
# Count every exclusion, including competing sources for the same element.
main <- assign_elements(elements,tiles,"tiles","main","11")
print(main$support[main$support$name %in% c("G_all","G_both","G_neither","L_acloss","L_rest"),])
competing <- subset(main$mapping,visible & !kept)
print(head(competing))
print(head(tiles[competing$row+1L,c("chrom","center","screen11","cre_order","cre_distance")]))
print(head(elements[main$ids$G_both,c("peak","order","visible","nearest_target")]))

# 2. Prepare three normal profiles. Pooling nuclei gives more weight to deeper
# libraries. Reserving the other sex for evaluation keeps ranking counts separate.
reference <- setNames(lapply(series,reference_counts,elements=elements,states=states,counts=counts,
                             quarters=quarters,fine=fine),series)
for (sex in series) saveRDS(reference[[sex]],file.path(out,paste0("profiles_",sex,".rds")))

# 3. Apply the two control assignments independently. Each context has its
# own away denominator. Distant markers never use either bulk ATAC genotype.
sources <- list(tiles=tiles,ring=ring)
mappings <- support <- panels <- list()
for (mode in modes) {
  anchor <- eligible_sites(elements,mode)$anchor
  panels[[length(panels)+1L]] <- describe_panel(elements,mode,"denominator","anchor",which(anchor))
  cat(mode,sum(anchor),"distant elements\n")
  for (code in screens) for (source_name in names(sources)) {
    result <- assign_elements(elements,sources[[source_name]],source_name,mode,code)
    mappings[[length(mappings)+1L]] <- result$mapping
    support[[length(support)+1L]] <- result$support
    for (name in names(result$ids)) {
      panels[[length(panels)+1L]] <- describe_panel(elements,mode,"target",name,result$ids[[name]],split=code)
    }
  }
  for (sex in series) {
    markers <- rank_markers(elements,reference[[sex]],anchor)
    for (group in names(markers)) {
      fields <- strsplit(group,"/",fixed=TRUE)[[1]]
      panels[[length(panels)+1L]] <- describe_panel(elements,mode,fields[1],fields[2],markers[[group]],arm=sex)
    }
  }
  # The original published distal annotations provide a separate comparison.
  for (state in c("P07pro","P07diff","P07mat","P14diff","P14mat","P63mat")) {
    name <- unname(type_names[state])
    i <- which(anchor & elements$primary & elements$ref_type==name)
    panels[[length(panels)+1L]] <- describe_panel(elements,mode,"published",name,i)
  }
}
mapping <- do.call(rbind,mappings)
support <- do.call(rbind,support)
panels <- do.call(rbind,panels)
panels <- data.frame(panel_id=seq_len(nrow(panels))-1L,panels)
stopifnot(!anyDuplicated(panels[c("mode","kind","name","arm","split")]))
print(with(panels,table(mode,kind)))
saveRDS(mapping,file.path(out,"source_mapping.rds"))
saveRDS(panels,file.path(out,"panels.rds"))
write_precise(support,file.path(out,"support.tsv"))

# 4. Mean normal insertion signal relative to the distant mean, per state.
# A zero numerator documents absent support for a state and is retained.
selector <- panel_selector(panels,nrow(elements))
profiles <- lapply(series,function(sex) {
  totals <- as.matrix(selector%*%reference[[sex]])
  scaling <- panel_scaling(panels,totals)
  stopifnot(all(is.finite(scaling$relative)),all(totals>=0))
  cat(sex,sum(totals==0L),"zero panel × state sums\n")
  data.frame(panels[c("panel_id","mode","kind","name","arm","split","number")],ref=sex,
    min_by_state=apply(totals,1,min),median_by_state=apply(totals,1,median),scaling$relative)
})
normal <- do.call(rbind,profiles)
write_precise(normal,file.path(out,"normal.tsv.gz"))
cat(nrow(mapping),"source assignments and",nrow(normal),"aggregate profiles saved to",out,"\n")
