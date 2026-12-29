# 49_four_dna/site_sets.R
# Preserve the complete panel for the histone median cut. For the
# actual comparison require DNA measurements in every requested region.
source("48_inside_genes/gene_pieces.R")
regions_by_question <- list(main="window",genes="window",sides=c("window","tile"),
  remote=c("window","tile","distant_body"),body=c("window","gene"),
  solo=c("window","tile"),nearby=c("window","tile"))
models_by_question <- list(main=c("original","dna","squares"),genes=c("original","dna","squares"),
  sides=c("dna","squares"),remote=c("dna","squares","tri","rna"),body="dna",solo="dna",nearby="dna")
population <- function(name) if (name %in% c("genes","remote","body")) "genes" else "main"

# DNA columns T, M and H are percentages. Store each chemical form as
# a landmark by pool matrix with rows still in the parent roster order.
select_regions <- function(name,roster,region_means,tile) {
  regions <- regions_by_question[[name]]
  measured <- list()
  available <- list()
  for (label in regions) {
    q <- if (label=="tile") tile else region_means[region_means$scope==label, ]
    stopifnot(!anyDuplicated(q$landmark))
    i <- match(roster$landmark,q$landmark)
    covered <- !is.na(i) & q$n[i]>0
    clean <- if (label=="tile") q$tile_ok[i] else !(q$cre[i] | q$gap[i] | q$artifact[i])
    available[[label]] <- covered & clean
    measured[[label]] <- q[i, ]
  }
  included <- Reduce("&",available)
  if (name %in% c("solo","nearby"))
    included <- included & (measured$tile$isolated==(name=="solo"))
  frame <- roster[included, ]
  dna <- list()
  for (label in regions) {
    z <- measured[[label]][included, ]
    stopifnot(all(z$landmark==frame$landmark),all(z$chrom==frame$chrom),all(is.finite(as.matrix(z[pool_columns]))))
    dna[[label]] <- setNames(lapply(four_labels,function(form) as.matrix(z[paste0(form,0:15)])),four_labels)
    frame[[paste0("n_",label)]] <- z$n
  }
  stopifnot(length(unique(frame$chrom))==19L)
  list(sites=frame,dna=dna,included=included,eligibility=data.frame(landmark=roster$landmark,available,included))
}
