# 49_four_dna/section_49d_paired_DNA.R
# Are the DNA differences largest at the summit, the flanks or elsewhere in its gene?
# Unit: one four-group comparison across the same sites in all named regions.
# Inputs: 48a/b DNA and sites, 49a tile support, 49b populations, 49c refitted weights.
# Outputs: 49_four_dna/tables/{effects.tsv.gz,pools.tsv.gz,support.tsv,subset_effects.tsv,
# subset_support.tsv,paired.tsv} and the early review table.
# Working directory: research/R
# Rscript 49_four_dna/section_49d_paired_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("49_four_dna/paired_profiles.R")
source("shared/precision.R")
source("shared/age_effects.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
inside <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
roster <- readRDS(file.path(inside,"four_genes.rds"))
regions <- readRDS(file.path(inside,"four_dna.rds"))
tile <- readRDS(file.path(tables,"tile.rds"))
pools <- dna_pools()
analyses <- c("main","genes","sides","remote","body")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Inspect one distal gene region. The group weights in the first
# training fold pair with columns 2 and 4 in each age and genotype.
remote <- read_population("remote")
trained <- test_weights("remote","dna",remote$sites)
one <- remote$dna$distant_body
eligible <- typed_support(remote$dna)
example <- arm_profiles(one,trained,remote$sites$chrom,eligible)
print(head(data.frame(gene=remote$sites$gene,training1=trained[[1]][,2],
                      adult_control=one$M[,10],adult_mutant=one$M[,14])))
print(example["all",,c(10,14),"M"])

# 2. Reproduce the prior weighting within each regional population
# separately before requiring shared DNA coverage across those regions.
previous <- list()
for (panel in c("main","genes")) {
  scopes <- if (panel=="main") c("window","flank") else c("window","flank","gene","distant_body")
  for (scope in scopes) {
    sites <- roster[[panel]]
    d <- regions[regions$scope==scope & regions$n>0 & !regions$gap & !regions$artifact & !regions$cre, ]
    sites <- sites[sites$landmark %in% d$landmark, ]
    d <- d[match(sites$landmark,d$landmark), ]
    stopifnot(all(sites$chrom==d$chrom))
    dna <- setNames(list(from_dna_table(d)),scope)
    weights <- test_weights(panel,"frozen",sites)
    m <- matched_profiles(sites,dna,weights)
    tag <- data.frame(analysis=panel,method="published_weights",sites=nrow(sites),typed=sum(m$typed))
    previous[[length(previous)+1L]] <- profile_effects(m$contrasts,tag)
  }
}

# 3. Compare original weights restricted to these sites with weights
# fitted on control DNA. Keep each added adjustment separate. A change
# in association after matching RNA is descriptive.
compare_models <- function(name) {
  group <- read_population(name)
  sites <- group$sites
  methods <- c("frozen",setdiff(models_by_question[[name]],"original"))
  estimates <- supports <- libraries <- contrasts <- list()
  for (method in methods) {
    w <- test_weights(name,method,sites)
    m <- matched_profiles(sites,group$dna,w)
    header <- data.frame(analysis=name,method,sites=nrow(sites),typed=sum(m$typed))
    estimates[[method]] <- profile_effects(m$contrasts,header)
    supports[[method]] <- profile_support(sites,group$dna,w,header)
    contrasts[[method]] <- m$contrasts
    libraries[[method]] <- bind_rows(lapply(names(group$dna),function(band) {
      y <- pool_table(m$arms[[band]],pools) %>% rename(sample=sample_id)
      data.frame(header,band,y)
    }))
  }
  for (method in setdiff(methods,"frozen")) {
    base <- switch(method,dna="frozen",rna="tri","dna")
    label <- paste(method,"minus",base,sep="_")
    header$method <- label
    difference <- Map("-",contrasts[[method]],contrasts[[base]])
    estimates[[label]] <- profile_effects(difference,header)
  }

  # 4. Subset without refitting for the stricter site tests. For the
  # exact flank definition retain the distant gene regions if applicable.
  w <- test_weights(name,"dna",sites)
  variants <- list(no_S8=list(sites=sites,dna=group$dna,weights=test_weights(name,"dna",sites,"no_S8")))
  j <- match(sites$landmark,tile$landmark)
  n <- sites[grep("^n_",names(sites),value=TRUE)]
  restrictions <- list(n20=do.call(pmin,n)>=20L,isolated=tile$isolated[j])
  for (label in names(restrictions)) {
    keep <- restrictions[[label]]
    if (!all(keep)) variants[[label]] <- restrict_population(group,w,keep)
  }
  if ("tile" %in% names(group$dna)) {
    alt <- regions[regions$scope=="flank" & regions$n>0 & !regions$cre & !regions$artifact & !regions$gap, ]
    eligible <- sites$landmark %in% alt$landmark
    v <- restrict_population(group,w,eligible)
    alt <- alt[match(v$sites$landmark,alt$landmark), ]
    v$dna$tile <- NULL
    v$dna$flank <- from_dna_table(alt)
    v$sites$n_flank <- alt$n
    variants$flank <- v
  }
  for (label in names(variants)) {
    v <- variants[[label]]
    m <- matched_profiles(v$sites,v$dna,v$weights)
    header <- data.frame(analysis=name,method=label,sites=nrow(v$sites),typed=sum(m$typed))
    estimates[[label]] <- profile_effects(m$contrasts,header)
    supports[[label]] <- profile_support(v$sites,v$dna,v$weights,header)
  }
  cat(name,nrow(sites),"sites,",length(estimates),"fits, contrasts and checks\n")
  list(effects=bind_rows(estimates),support=bind_rows(supports),pools=bind_rows(libraries))
}
results <- parallel::mclapply(analyses,compare_models,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(analyses[bad[1]]," ",results[[bad[1]]])
effects <- bind_rows(bind_rows(previous),bind_rows(lapply(results,"[[","effects")))
write_precise(effects,file.path(tables,"effects.tsv.gz"))
write_precise(bind_rows(lapply(results,"[[","support")),file.path(tables,"support.tsv"))
write_precise(bind_rows(lapply(results,"[[","pools")),file.path(tables,"pools.tsv.gz"))

# 5. The later isolation analysis refits the matching model in each
# subset. Compare both estimates with the very same chromosome removed.
subsets <- list()
for (name in c("solo","nearby")) {
  g <- read_population(name)
  w <- test_weights(name,"dna",g$sites)
  m <- matched_profiles(g$sites,g$dna,w)
  h <- data.frame(analysis=name,method="dna",sites=nrow(g$sites),typed=sum(m$typed))
  subsets[[name]] <- list(header=h,values=m$contrasts,effects=profile_effects(m$contrasts,h),
                          support=profile_support(g$sites,g$dna,w,h))
}
difference <- Map("-",subsets$nearby$values,subsets$solo$values)
together <- bind_rows(lapply(subsets,"[[","header"))
tag <- data.frame(analysis="nearby_minus_solo",method="dna",sites=sum(together$sites),typed=sum(together$typed))
subset_effects <- bind_rows(subsets$solo$effects,subsets$nearby$effects,profile_effects(difference,tag))
write_precise(subset_effects,file.path(tables,"subset_effects.tsv"))
write_precise(bind_rows(lapply(subsets,"[[","support")),file.path(tables,"subset_support.tsv"))

# 6. The first review focused on adult DNA alone. Keep that exact
# question visible alongside its P12 and age-interaction follow-up.
paired <- effects %>% filter(stage %in% c("P12","adult","interaction"),
  contrast %in% c("discordant","concordant"),form!="untyped",method %in% c("frozen","dna"))
write_precise(paired,file.path(tables,"paired.tsv"))
interim <- paired %>% filter(stage=="adult",method=="dna",form!="share_region") %>%
  select(analysis,band,contrast,form,value,chr_lo,chr_hi,b1,b2)
write_precise(interim,file.path(tables,"interim.tsv"))
print(filter(interim,analysis=="remote",band=="distant_body",contrast=="discordant"))
cat(nrow(effects),"estimates and",nrow(subset_effects),"isolation results saved in",tables,"\n")
