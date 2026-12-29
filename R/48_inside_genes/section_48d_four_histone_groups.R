# 48_inside_genes/section_48d_four_histone_groups.R
# Does DNA vary with relative gains in H3K27me1 and H3K36me2 at one location?
# Unit: a landmark, repeatedly nominated by different histone library splits.
# Inputs: 29l2 entropy weights, 48a/b summit and gene measurements,
# 48c2 control center memberships and 03a peaks.
# Outputs: 48_inside_genes/tables/four_{alternatives.tsv.gz,effects.tsv.gz,
# support.tsv,pools.tsv.gz,disjoint.tsv.gz,eligibility.tsv.gz}.
# Working directory: research/R
# Rscript 48_inside_genes/section_48d_four_histone_groups.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/four_profiles.R")
source("shared/age_effects.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
weights_dir <- Sys.getenv("BAP1_FOUR_GROUPS","29_polycomb/tables/four_groups/retained")
roster <- readRDS(file.path(tables,"four_genes.rds"))
regions <- readRDS(file.path(tables,"four_dna.rds"))
ub <- data.table::fread("03_regions/tables/ub.tsv.gz",data.table=FALSE)
pools <- dna_pools()
centers <- data.table::fread(file.path(tables,"control_centers.tsv.gz"),data.table=FALSE)
programs <- c("main","genes","control_A","control_B")
primary <- c("window","core","shoulder","flank","gene","distant_body","promoter")
variants <- c("depth5","reads","visible")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Distinguish the original point annotation from the alternative
# H3K27ac intersection. Count neighboring primary windows, including self.
x <- roster$main
block <- as_bed_ranges(x)
peak <- as.integer(sub("^ub_","",x$landmark))+1L
stopifnot(!anyDuplicated(x$landmark),!anyDuplicated(centers$landmark))
address <- c("landmark","chrom","center")
absent <- anti_join(select(x,all_of(address)),centers,by=address)
if(nrow(absent)) {print(head(absent));stop("Missing center in 48c2")}
stopifnot(nrow(x)==nrow(centers),all(centers$active),all(centers$ac_hits>0),
          all(centers$me3_hits==0),all(ub$center[peak]==x$center),all(ub$chrom[peak]==x$chrom))
alternatives <- x %>% select(landmark,chrom,center) %>% mutate(alt_ac=ub$peak_ctrl_ac[peak],
  isolated=GenomicRanges::countOverlaps(block,block)==1L,far=ub$tss_dist[peak]>2000)
print(count(alternatives,alt_ac,isolated,far))
data.table::fwrite(alternatives,file.path(tables,"four_alternatives.tsv.gz"),sep="\t")

# 2. The primary weights average 288 library assignments. A site may
# contribute to more than one arm. Inspect both the pooled mass and the
# eight estimates from disjoint selection of the me1 libraries.
read_weights <- function(program,landmarks) {
  file <- paste0("methyl_disjoint_",program,"_weights.tsv.gz")
  z <- data.table::fread(file.path(weights_dir,file),data.table=FALSE)
  stopifnot(!anyDuplicated(z[c("split","landmark")]))
  take <- function(split) {
    rows <- z[z$split==split, ]
    stopifnot(nrow(rows)==length(landmarks),all(rows$used==if (split==-1L) 288L else 36L))
    w <- as.matrix(rows[match(landmarks,rows$landmark),four_arms])
    stopifnot(min(w)>=0,max(abs(colSums(w)-1))<1e-9)
    w
  }
  pooled <- take(-1L)
  members <- lapply(0:7,take)
  stopifnot(max(abs(Reduce("+",members)/8-pooled))<1e-12)
  list(weight=pooled,members=members)
}
prior <- read_weights("genes",roster$genes$landmark)
print(head(data.frame(gene=roster$genes$gene,prior$weight)))
print(four_tests)

# 3. Calculate a full set of effects on the same selected locations.
# The primary share uses arm-level means. The per-landmark alternative
# requires defined 5hmCG shares throughout all pools, with weights
# renormalized after exclusions. Return eligible mass for each estimand.
compare_dna <- function(d,w,program,scope,selection) {
  dna <- from_dna_table(d)
  typed <- typed_support(list(dna))
  profile <- arm_profiles(dna,list(w),d$chrom,typed)
  y <- arm_difference(profile)
  stopifnot(max(abs(y[,focal,, ]-y[,"K_average",, ]+y[,"M_average",, ]))<1e-9)
  mass <- colSums(w)
  tag <- data.frame(program,scope,selection,landmarks=nrow(d),n_with_share=sum(typed),
       mass_min=min(mass),mass_max=max(mass),min_ess=min(mass^2/colSums(w^2)),observation_sum=sum(d$n))
  support <- list()
  for (rule in c("all","share")) {
    i <- if (rule=="all") rep(TRUE,nrow(d)) else typed
    selected <- w[i,,drop=FALSE]
    h <- sweep(selected,2,colSums(selected),"/")
    support[[rule]] <- data.frame(tag,arm=four_arms,mass=colSums(selected),mode=rule,eligible=sum(i),
       positive_weights=colSums(selected>0),ess=1/colSums(h^2),max_weight=apply(h,2,max),
       dyads=as.vector(crossprod(h,d$n[i])),row.names=NULL)
  }
  full <- if (selection=="supported") data.frame(program,scope,pool_table(profile,pools))
  list(estimates=data.frame(tag,age_effects(y)),support=bind_rows(support),pools=full)
}

# 4. Check assignment sensitivity without counting the same landmark
# eight times in a sampling interval. Only the region-level ratio can
# be computed before pooling the locations.
by_assignment <- function(d,weights,program) {
  dna <- from_dna_table(d)
  typed <- typed_support(list(dna))
  estimates <- lapply(0:7,function(j) {
    profile <- arm_profiles(dna,list(weights[[j+1L]]),d$chrom,typed)
    effect <- age_effects(arm_difference(profile),c("adult","P12","interaction"))
    effect %>% filter(form!="share_group") %>%
      transmute(program,scope="window",split=j,contrast,form,stage,value)
  })
  bind_rows(estimates)
}
evaluate <- function(program) {
  key <- if (program=="genes") roster$genes else roster$main
  w <- read_weights(program,key$landmark)
  if (program %in% c("main","genes"))
    stopifnot(max(abs(w$weight-as.matrix(key[four_arms])))<1e-12)
  index <- alternatives[match(key$landmark,alternatives$landmark), ]
  stopifnot(all(key$chrom==index$chrom),all(key$center==index$center))
  scopes <- if (startsWith(program,"control")) "window" else c(primary,variants)
  if (program!="genes") scopes <- setdiff(scopes,c("gene","promoter","distant_body"))
  results <- eligibility <- list()
  for (scope in scopes) {
    table <- regions[regions$scope==scope, ]
    where <- match(key$landmark,table$landmark)
    d <- table[where, ]
    stopifnot(all(is.na(where) | d$chrom==key$chrom))
    observed <- !is.na(where) & d$n>0
    clean <- !is.na(where) & !(d$gap | d$artifact | d$cre)
    eligible <- observed & (clean | scope %in% c("window",variants))
    rules <- list(supported=eligible)
    if (scope=="window") {
      stopifnot(all(clean))
      if (!startsWith(program,"control")) rules <- c(rules,list(alt_ac=eligible & index$alt_ac,
        isolated=eligible & index$isolated,far=eligible & index$far,depth20=eligible & d$n>=20,
        other_peak=eligible & !index$alt_ac))
      split <- by_assignment(d[eligible, ],lapply(w$members,function(a) a[eligible, ]),program)
    }
    eligibility[[scope]] <- data.frame(program,scope,landmark=key$landmark,exists=!is.na(where),observed,clean,eligible)
    for (name in names(rules)) {
      i <- rules[[name]]
      results[[paste(scope,name)]] <- compare_dna(d[i, ],w$weight[i, ],program,scope,name)
    }
  }
  combined <- function(tag) bind_rows(lapply(results,"[[",tag))
  effects <- combined("estimates")
  # With no exclusions and linear measurements, a contrast of averages
  # must agree with the average of contrasts over the eight splits.
  average <- split %>% filter(form!="share_region") %>% group_by(contrast,form,stage) %>%
        summarise(split_mean=mean(value),.groups="drop")
  check <- inner_join(average,filter(effects,scope=="window",selection=="supported"),
                    by=c("contrast","form","stage"),relationship="one-to-one")
  stopifnot(nrow(check)==nrow(average),max(abs(check$split_mean-check$value))<1e-8)
  cat(program,nrow(effects),"estimates\n")
  list(effects=effects,support=combined("support"),pools=combined("pools"),disjoint=split,
       eligibility=bind_rows(eligibility))
}
out <- parallel::mclapply(programs,evaluate,mc.cores=workers)
bad <- which(!vapply(out,is.list,TRUE))
if (length(bad)) stop(programs[bad[1]]," ",out[[bad[1]]])
for (tag in names(out[[1]])) {
  rows <- bind_rows(lapply(out,"[[",tag))
  file <- paste0("four_",tag,if (tag=="support") ".tsv" else ".tsv.gz")
  write_precise(rows,file.path(tables,file))
}
print(filter(out[[2]]$effects,scope=="distant_body",contrast==focal,stage=="adult") %>%
     select(form,landmarks,value,chr_lo,chr_hi,pool_lo,pool_hi))
cat("Saved primary groups and alternative definitions in",tables,"\n")
