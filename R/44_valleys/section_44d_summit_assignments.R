# 44_valleys/section_44d_summit_assignments.R
# Does the summit fall inside a low region, and how close is the nearest edge?
# Unit: a RING1B or H2AK119ub summit in one control segmentation.
# Inputs: 44c eligible region table, 46a summit panels.
# Output: 44_valleys/tables/assignments.rds
# Working directory: research/R
# Rscript 44_valleys/section_44d_summit_assignments.R

suppressPackageStartupMessages(library(dplyr))
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/peaks.rds")
regions <- readRDS(file.path(tables,"regions.rds")) %>% filter(eligible)
types <- c("low_region","umr","valley","canyon","dense_valley","long")
sources <- sort(unique(regions$source),method="radix")
data.table::setDTthreads(1L)

# 1. Find the first eligible interval whose end is beyond the central
# base. Membership requires the start to lie at or before that base.
# A summit inside a long valley can be far from both edges.
membership <- function(loc,segments) {
  stopifnot(nrow(segments)>0L,all(head(segments$end,-1L)<=tail(segments$start,-1L)))
  j <- findInterval(loc,segments$end)+1L
  inside <- which(j <= nrow(segments) & segments$start[j] <= loc)
  id <- rep(-1L,length(loc))
  id[inside] <- segments$id[j[inside]]
  edges <- sort(c(segments$start,segments$end-1L))
  index <- findInterval(loc,edges)
  distance <- pmin(abs(edges[pmax(1,index)]-loc),abs(edges[pmin(length(edges),index+1L)]-loc))
  data.frame(id,distance)
}
example <- filter(regions,source=="P12_1",cut==30,chrom=="chr19",valley)
points <- sites$center[sites$chrom=="chr19"]
print(head(data.frame(center=points,membership(points,example))))

# 2. Keep the zero-based summit and segment keys. Minus one denotes
# absence from the named class. Nearest edge uses the final included base.
assignments <- list()
for (source in sources) for (cutoff in c(30,50)) {
  use <- regions[regions$source==source & regions$cut==cutoff, ]
  chromosomes <- split(use,use$chrom)
  assigned <- data.frame(source,cut=cutoff,i=seq_len(nrow(sites))-1L)
  for (type in types) {
    by_chr <- lapply(names(chromosomes),function(chr) {
      row <- which(sites$chrom==chr)
      v <- chromosomes[[chr]]
      data.frame(row,membership(sites$center[row],v[v[[type]], ]))
    })
    found <- bind_rows(by_chr) %>% arrange(row)
    stopifnot(identical(found$row,seq_len(nrow(sites))),all(found$distance>=0L))
    assigned[[type]] <- found$id
    assigned[[paste0("edge_",type)]] <- found$distance
  }
  in_valley <- assigned$valley>=0
  stopifnot(all(assigned$low_region[in_valley]==assigned$valley[in_valley]))
  cat(source,cutoff,sum(assigned$low_region>=0),"summits in low regions,",sum(in_valley),"in valleys\n")
  assignments[[paste(source,cutoff)]] <- assigned
}
map <- bind_rows(assignments)
saveRDS(map,file.path(tables,"assignments.rds"))
cat(nrow(map),"assignments including excluded memberships in",tables,"\n")
