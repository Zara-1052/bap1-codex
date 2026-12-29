# 56_direction/nuclear_pairs.R
# Read the sparse positive-depth strand list for a single nucleus.
# The dyad identifier is shared by slots 2i and 2i+1. An array with
# a strand measured in a different nucleus cannot enter this pairing.
source("56_direction/chemical_channels.R")
atlas_folder <- "56_direction/atlas"
atlas_columns <- c("count","higher","lower","equal","hi","lo","gap","nhi","nlo","mean","reference_plus","both_single")
read_half <- function(category,half) readRDS(file.path(atlas_folder,paste0(category,"_",half,".rds")))$counts
nuclear_pair <- function(cell) {
  data <- readRDS(file.path(atlas_folder,paste0(cell$acc,".rds")))
  slot <- data$index
  both <- which(diff(slot%/%2L)==0L)
  if (length(both)!=cell$pairs || any(slot[both]%%2L!=0L | slot[both]+1L!=slot[both+1L]))
     stop("Invalid dyad slots in ",cell$acc)
  data.frame(site=1L+slot[both]%/%2L,plus_m=data$counts[both,1],plus_n=data$counts[both,2],
             minus_m=data$counts[both+1L,1],minus_n=data$counts[both+1L,2],row.names=NULL)
}
pooled_pair <- function(counts) {
  i <- which(pmin(counts[,1,2],counts[,2,2])>0L)
  data.frame(site=i,plus_m=counts[i,1,1],plus_n=counts[i,1,2],
              minus_m=counts[i,2,1],minus_n=counts[i,2,2])
}

# Return one row per site observation with signed differences in points.
# If a position has one observation in each of multiple nuclei, keep
# those observations separate. An unmeasured side never contributes.
oriented_nuclei <- function(pairs,selection) {
  keep <- selection$keep[pairs$site]
  chosen <- pairs[keep,]
  index <- chosen$site
  flip <- selection$sign[index]<0
  depth <- orient_matrix(as.matrix(chosen[c("plus_n","minus_n")]),flip)
  marked <- orient_matrix(as.matrix(chosen[c("plus_m","minus_m")]),flip)
  stopifnot(all(depth>0),all(marked>=0 & marked<=depth))
  p <- 100*marked/depth
  higher <- p[,1]>p[,2]+1e-9
  lower <- p[,2]>p[,1]+1e-9
  y <- cbind(count=rep(1,nrow(chosen)),higher,lower,equal=!(higher|lower),hi=p[,1],lo=p[,2],
       gap=p[,1]-p[,2],nhi=depth[,1],nlo=depth[,2],mean=rowMeans(p),
       reference_plus=!flip,both_single=depth[,1]==1L & depth[,2]==1L)
  list(index=index,y=y)
}
# Each cell has equal weight per paired CpG in the same-nucleus
# calculation. The aggregate analysis counts the pooled site only once.
nuclear_sums <- function(pairs,criteria,panel,by_chromosome=TRUE) {
  records <- list()
  for (class_name in names(criteria)) {
    measurements <- oriented_nuclei(pairs,criteria[[class_name]])
    sites <- measurements$index
    for (group in c("gain","loss")) for (screen in age_screens) {
      keep <- panel_mask(panel,group,screen)[sites]
      y <- measurements$y[keep,,drop=FALSE]
      if (by_chromosome) {
        data <- matrix(0,19L,length(atlas_columns),dimnames=list(NULL,atlas_columns))
        if (nrow(y)) {
          totals <- rowsum(y,panel$chrom[sites[keep]],reorder=FALSE)
          data[as.integer(rownames(totals)),] <- totals
        }
        records[[length(records)+1L]] <- data.frame(group,screen,class_name,ch=1:19,data)
      } else {
        records[[length(records)+1L]] <- data.frame(group,screen,class_name,t(colSums(y)))
      }
    }
  }
  dplyr::bind_rows(records)
}
