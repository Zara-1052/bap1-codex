# 19_long_genes/section_19i_flanks.R
# Does the contact change localize to the gene body compared with nearby sequence?
# Unit    One gene, its two pooled flanks and one adult contact library
# Inputs  19d complete contact sums, 19e effects, 19f/g weights and 19h common support
# Outputs 19_long_genes/tables/neighbor_{coverage,effects,libraries,rotations,summary}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19i_flanks.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/matching.R")
out <- "19_long_genes/tables"
tags <- c("lab100","lab25")
partners <- c("enh","gene","enh_gene","raw_enh","raw_gene","raw_enh_gene")
adult <- tail(lab_maps,6L)
selected <- read_long(file.path(out,"lab100_weights.tsv.gz")) %>% filter(primary != 0)
support <- read_long(file.path(out,"resolution_support.tsv.gz"))
samples <- read_long(file.path(out,"lab100_rotation_samples.tsv.gz")) %>% filter(measure == "enh")
weights <- read_long(file.path(out,"lab100_rotation_weights.tsv.gz"))
weights <- weights[match(selected$gid,weights$gid), ]
previous <- read_long(file.path(out,"resolution_rotations.tsv.gz")) %>%
  filter(subset == "shared",train == "lab100")
shared <- support$lab100_main & support$lab25_main & support$panel %in% c("Brd","Etv")
stopifnot(identical(support$gid[shared],selected$gid),identical(weights$gid,selected$gid))
cat(sum(shared),"shared panel genes,",
    sum(support$lab25_main & !support$lab100_main & support$panel %in% c("Brd","Etv")),"additional at 25 kb\n")

# 19i.1  Combine raw numerators and expectations before taking a log ratio
# The mid flanks cover 100–400 kb on each side. The far flanks cover
# 500–1,000 kb. No flank uses the first 100 kb immediately next to a gene.
combine_flanks <- function(counts) {
  data <- filter(counts,gid %in% selected$gid,sample %in% adult)
  parts <- list(body = "body",mid = c("up400","down400"),far = c("up1000","down1000"))
  expected <- paste(rep(selected$gid,length(adult)),rep(adult,each = nrow(selected)))
  reshape <- function(z) matrix(z,nrow = nrow(selected),dimnames = list(selected$gid,adult))
  result <- list()
  for (label in names(parts)) {
    d <- filter(data,part %in% parts[[label]])
    stopifnot(nrow(d) == length(expected)*length(parts[[label]]),!anyDuplicated(d[c("gid","sample","part")]))
    totals <- d %>% group_by(gid,sample) %>% summarise(across(where(is.numeric),sum),.groups = "drop")
    totals <- totals[match(expected,paste(totals$gid,totals$sample)), ]
    fraction <- switch(label,body = totals$frac,mid = totals$covered_bp/600000,far = totals$covered_bp/1000000)
    coverage <- reshape(fraction)
    stopifnot(all(coverage == coverage[,1]),all(coverage >= 0 & coverage <= 1))
    values <- contact_values(totals)[partners]
    result[[label]] <- c(list(coverage = coverage[,1]),lapply(values,reshape))
  }
  result
}
profiles <- lapply(setNames(tags,tags),function(tag) {
  counts <- readRDS(file.path(out,paste0(tag,"_contacts.rds")))
  result <- combine_flanks(counts)
  d <- read_long(file.path(out,paste0(tag,"_genes.tsv.gz")))
  d <- d[match(selected$gid,d$gid), ]
  for (key in partners) {
    body <- result$body[[key]]
    change <- rowMeans(body[,4:6])-rowMeans(body[,1:3])
    stopifnot(max(abs(change-d[[paste0("adult_",key,"_diff")]])) < 1e-8)
  }
  result
})

# 19i.2  A shared eligibility decision for both resolutions
# Require both the body and its designated flanks to have at least half
# the requested bp and a finite value in every map and both counting modes.
coverage <- effects <- libraries <- rotations <- list()
for (flank in c("mid","far")) {
  valid <- rep(TRUE,nrow(selected))
  for (tag in tags) for (place in c("body",flank)) {
    measurements <- profiles[[tag]][[place]]
    valid <- valid & measurements$coverage >= .5
    for (partner in partners) valid <- valid & rowSums(!is.finite(measurements[[partner]])) == 0L
    coverage[[length(coverage)+1L]] <- data.frame(resolution = tag,test = flank,place,gid = selected$gid,
                               fraction = unname(measurements$coverage),panel = selected$panel)
  }
  print(table(selected$panel,valid))

  # 19i.3  Keep the original 100 kb weights and held-out library identities
  # The unsupported genes are removed and both arms rescaled. Exact
  # covariate balance is no longer implied on the restricted gene set.
  for (tag in tags) for (partner in partners) {
    body <- profiles[[tag]]$body[[partner]]
    near <- profiles[[tag]][[flank]][[partner]]
    contrasts <- list(body = body,flank = near,body_minus_flank = body-near)
    for (region in names(contrasts)) {
      x <- contrasts[[region]]
      header <- data.frame(resolution = tag,flank,partner,region)
      a <- assay(partner,"adult","adult","log2",adult,rep(c(FALSE,TRUE),each = 3),matrix(1,6,1),x)
      for (rule in c("primary","external")) {
        w <- rescale_weights(selected[[rule]][valid])
        score <- drop(crossprod(w,x[valid, ]))
        fit <- estimate_score(a,score)
        spread <- chromosome_interval(w,a$change[valid],selected$chrom[valid])
        stopifnot(abs(fit$estimate-spread$summary) < 1e-9)
        effects[[length(effects)+1L]] <- data.frame(header,adjustment = rule,fit,spread,weight_support(w))
        libraries[[length(libraries)+1L]] <- data.frame(header,adjustment = rule,sample = adult,value = unname(score))
      }
      for (run in sort(unique(samples$run))) {
        m <- samples[samples$run == run, ]
        role <- m$role[match(adult,m$sample)]
        ctrl <- role == "control"
        mut <- role == "case"
        stopifnot(sum(ctrl) == 2L,sum(mut) == 2L,sum(ctrl[1:3]) == 2L,sum(mut[4:6]) == 2L)
        full_weights <- weights[[paste0("rotation_",run)]]
        change <- rowMeans(x[,mut])-rowMeans(x[,ctrl])
        if (region == "body") {
          earlier <- filter(previous,rotation == run,evaluate == tag,metric == partner)
          stopifnot(nrow(earlier) == 1L,abs(sum(full_weights*change)-earlier$effect) < 1e-8)
        }
        w <- rescale_weights(full_weights[valid])
        spread <- chromosome_interval(w,change[valid],selected$chrom[valid])
        rotations[[length(rotations)+1L]] <- data.frame(header,rotation = run,spread,weight_support(w))
      }
    }
  }
}
fixed <- bind_rows(effects)
sensitivity <- bind_rows(rotations)
for (d in list(fixed,sensitivity)) {
  estimate <- if ("estimate" %in% names(d)) "estimate" else "summary"
  key <- c("resolution","flank","partner",if ("adjustment" %in% names(d)) "adjustment" else "rotation")
  wide <- tidyr::pivot_wider(d[c(key,"region",estimate)],names_from = region,names_prefix = "value_",values_from = all_of(estimate))
  stopifnot(max(abs(wide$value_body-wide$value_flank-wide$value_body_minus_flank)) < 1e-9)
}
summary <- sensitivity %>% group_by(resolution,flank,partner,region) %>%
  summarise(mean = mean(summary),lo = min(summary),hi = max(summary),n1 = min(n1),n0 = min(n0),
            ess1 = min(ess1),ess0 = min(ess0),n = n(),.groups = "drop")
stopifnot(all(summary$n == 24L))
print(filter(summary,region == "body_minus_flank",partner %in% c("enh","gene")))
save <- function(x,label) write_long(x,file.path(out,paste0("neighbor_",label,".tsv.gz")),digits = 10L)
save(bind_rows(coverage),"coverage")
save(fixed,"effects")
save(bind_rows(libraries),"libraries")
save(sensitivity,"rotations")
save(summary,"summary")
