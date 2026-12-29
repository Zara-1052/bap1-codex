# 29_contacts/section_29n02_contact_preferences.R
# Which of two equidistant partner bins is preferentially contacted?
# Unit    one focal summit and one lag in one age, normalization and genotype
# Inputs  29n01 focal and partner measurements and control boundaries, 35a maps
# Outputs 29_contacts/tables/ neighbor_choices.rds, neighbor_support.tsv and a direct example
# Working directory research/R
# Rscript 29_contacts/section_29n02_contact_preferences.R

library(data.table)
setDTthreads(1L)
source("29_contacts/neighbor_directions.R")
focal <- readRDS(file.path(neighbor_directory,"neighbor_focal.rds"))
regional <- readRDS(file.path(neighbor_directory,"neighbor_25kb.rds"))
domains <- fread(file.path(neighbor_directory,"neighbor_domains.tsv.gz"))
grid <- fread(file.path(neighbor_directory,"neighbor_grid.tsv"))
strong_cut <- 1/3

# 29n02.1  Inspect an equidistant comparison at the first focal site ----
# Preference is (right − left)/(right + left + 0.2). Adding 0.1
# on each side shrinks the contrast when both contacts are sparse.
# Call a side favored when |preference| reaches 1/3 and two of
# three Hi-C libraries agree with its direction.
x <- focal[chrom=="chr1"]
example <- read_contact("P13","ice","chr1")
observed <- contact_preference(example$oe,x$bin,"ctrl")
print(data.table(landmark=x$landmark[1],offset_bp=distance_bins[1:5]*25000L,
   left=observed$left[1,1:5],right=observed$right[1,1:5],preference=observed$preference[1,1:5],
   agreement=observed$replicated[1,1:5]))

# 29n02.2  Require a usable map and a measured partner on both sides ----
# The same control boundaries apply to both genotypes at an age.
# Shift the contact map alone by ten bins or half a chromosome for
# the controls. Missing shifted preferences count as zero, and do
# not remove that lag from the original genomic neighborhood.
measure_side <- function(values,sites,regions,domain,group) {
  n <- dim(values)[1]
  known <- logical(n)
  known[regions$start%/%25000L+1L] <- TRUE
  stopifnot(length(known)==n,all(known[sites$bin+1L]))
  index <- neighbor_indices(sites$bin,n)
  result <- contact_preference(values,sites$bin,group)
  usable <- result$valid & known[index$left] & known[index$right]
  high <- usable & result$replicated & abs(result$preference)>=strong_cut
  center <- matrix(domain[sites$bin+1L],nrow=nrow(sites),ncol=length(distance_bins))
  across_left <- domain[index$left]!=center
  across_right <- domain[index$right]!=center
  displaced <- contact_preference(values,(sites$bin+10L)%%n,group)
  remote <- contact_preference(values,(sites$bin+n%/%2L)%%n,group)
  list(landmark=sites$landmark,usable=usable,replicated=result$replicated,strong=high,
       observed=result$preference,displace=displaced$preference,remote=remote$preference,
       boundary_left=across_left,boundary_right=across_right)
}
measurements <- summary <- probes <- list()
for (chr in grid$chrom) {
  x <- focal[chrom==chr]
  marks <- regional[chrom==chr]
  n <- grid[chrom==chr,bins]
  for (j in seq_len(nrow(sources))) {
    input <- sources[j]
    spec <- input$method
    id <- paste(chr,spec)
    values <- read_contact(input$age,input$scale,chr)$oe
    stopifnot(identical(dim(values),c(as.integer(n),80L,6L)))
    boundaries <- domains[age==input$age & chrom==chr]
    stopifnot(all(boundaries$bin==seq_len(n)-1L))
    choice <- measure_side(values,x,marks,boundaries$domain,input$genotype)
    measurements[[id]] <- choice
    summary[[id]] <- data.table(chrom=chr,method=spec,sites=nrow(x),candidates=length(choice$usable),
                                 available=sum(choice$usable),strong=sum(choice$strong))
    # Recount each observed pair for a complete window without using
    # the stored preference. 29n03 compares this contact-weighted mean
    # against the linear term plus its directional correction.
    neighbors <- rep(NA_real_,n)
    neighbors[marks$start%/%25000L+1L] <- marks$A0_diff
    libraries <- if (input$genotype=="ctrl") 1:3 else 4:6
    for (label in names(distance_sets)) {
      lags <- distance_sets[[label]]
      full <- which(rowSums(choice$usable[,lags-1L,drop=FALSE])==length(lags))
      if (!length(full)) next
      i <- full[length(full)%/%2L+1L]
      center <- x$bin[i]+1L
      direct <- vapply(lags,function(lag) {
        left <- mean(values[center-lag,lag,libraries])+.1
        right <- mean(values[center,lag,libraries])+.1
        (neighbors[center+lag]*right+neighbors[center-lag]*left)/(right+left)
      },0)
      probes[[paste(id,label)]] <- data.table(landmark=x$landmark[i],chrom=chr,method=spec,band=label,
                                             directly_weighted=mean(direct))
    }
  }
  cat(chr,nrow(x),"measured focal bins and six choices of map\n")
}
count <- rbindlist(summary)
print(count[,.(candidates=sum(candidates),available=sum(available),strong=sum(strong)),by=method])
fwrite(count,file.path(neighbor_directory,"neighbor_support.tsv"),sep="\t")
saveRDS(measurements,file.path(neighbor_directory,"neighbor_choices.rds"))
write_precise(rbindlist(probes),file.path(neighbor_directory,"neighbor_probes.tsv"))
cat("Saved directional choices and domain annotations in",neighbor_directory,"\n")
