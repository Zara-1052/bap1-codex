# 48_inside_genes/block_contrasts.R
# For genes with any nominated block that fails a coverage or artifact
# screen, discard all nominated blocks. This preserves equal gene mass
# on the two sides even if a block changes sides across assignments.
source("48_inside_genes/four_profiles.R")
source("shared/age_effects.R")
source("shared/precision.R")
block_forms <- c("T","M","H","share","untyped")
block_keys <- as.vector(outer(block_forms,age_terms,function(f,a) paste(a,f,sep="_")))
read_block_data <- function(folder) {
  inputs <- read.delim(file.path(folder,"files.tsv"))
  pieces <- lapply(inputs$chrom,function(chr) readRDS(file.path(folder,paste0(chr,".rds"))))
  data <- dplyr::bind_rows(pieces)
  blocks <- readRDS(file.path(folder,"block_definitions.rds"))$blocks
  stopifnot(!anyDuplicated(data[c("block","mode")]))
  lapply(split(data,data$mode),function(x) {
    stopifnot(setequal(x$block,blocks$block))
    x[match(blocks$block,x$block), ]
  })
}
block_eligibility <- function(blocks,data,weights,rule) {
  nominated <- rowSums(weights)>0
  artifact <- blocks$cre | blocks$gap | blocks$artifact
  ok <- switch(rule,clean=data$n>=20 & !artifact,covered=data$n>=20,
               nonempty=data$n>0,ample=data$n>=100 & !artifact,stop("Unknown block rule ",rule))
  failed_ids <- unique(blocks$id[nominated & !ok])
  keep <- nominated & !(blocks$id %in% failed_ids)
  stopifnot(any(keep),all(data$n[keep]>0L))
  data.frame(block=blocks$block,id=blocks$id,n=data$n,artifact,nominated,ok,keep,
      reason=ifelse(!nominated,"not nominated",ifelse(keep,"kept",
             ifelse(ok,"another block failed","this block failed"))))
}
normalize_blocks <- function(w,keep) {
  a <- w[keep, ,drop=FALSE]
  mass <- colSums(a)
  stopifnot(min(mass)>0,abs(diff(mass))<1e-10)
  sweep(a,2,mass,"/")
}

# One row per retained block and one column per DNA pool. The share
# is evaluated inside each block before combining unequal weights.
block_chemistry <- function(x) {
  marks <- from_dna_table(x)
  typed <- marks$M+marks$H
  if (any(typed<=0 | !is.finite(typed))) {
    bad <- which(typed<=0 | !is.finite(typed),arr.ind=TRUE)[1, ]
    stop("Undefined share in block ",x$block[bad[1]]," pool ",bad[2]-1L)
  }
  marks$share <- 100*marks$H/typed
  marks$untyped <- marks$T-marks$M-marks$H
  marks
}
# Group four paired pool differences by age. The interaction subtracts
# the P12 genotype difference from the adult genotype difference.
pool_stages <- function(y) {
  ec <- y[,1:4,drop=FALSE]
  em <- y[,5:8,drop=FALSE]
  ac <- y[,9:12,drop=FALSE]
  am <- y[,13:16,drop=FALSE]
  list(P12=em-ec,adult=am-ac,interaction=am-ac-em+ec,normal=ac-ec,mut_age=am-em,
       P12_ctrl=ec,adult_ctrl=ac,P12_mut=em,adult_mut=am)
}
# Rows are blocks, columns are the 45 named comparisons. Return the
# pool values too so the interval can be checked without re-reading counts.
block_responses <- function(marks) {
  by_form <- lapply(marks,pool_stages)
  results <- list()
  for (stage in age_terms) {
    for (form in block_forms) {
      results[[paste(stage,form,sep="_")]] <- by_form[[form]][[stage]]
    }
  }
  means <- vapply(results,function(x) (x[,1]+x[,2]+x[,3]+x[,4])/4,numeric(nrow(marks$T)))
  stopifnot(identical(colnames(means),block_keys))
  list(by_pool=results,means=means)
}
# Pool intervals use four sex and batch pairs within an age. A
# difference of two ages uses a separate variance per age and Welch df.
block_pool_intervals <- function(by_pool) {
  half <- numeric(nrow(by_pool))
  stages <- rep(age_terms,each=length(block_forms))
  separate <- list(interaction=c("P12","adult"),normal=c("P12_ctrl","adult_ctrl"),
                   mut_age=c("P12_mut","adult_mut"))
  for (stage in age_terms) {
    i <- stages==stage
    if (stage %in% names(separate)) {
      pair <- separate[[stage]]
      half[i] <- pool_half(by_pool[stages==pair[1], ],by_pool[stages==pair[2], ])
    } else half[i] <- pool_half(by_pool[i, ])
  }
  half
}
