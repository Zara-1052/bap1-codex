# 29_sides/section_29s25_decompose_changes.R
# How much of the pooled contrast reflects position within a locus versus the amount from each locus?
# Unit    a summit with nonzero mass under a fixed nomination scheme, crossed over genotype groups
# Inputs  29s04 orientation refits, 29s05 MAPQ 30 H3K27me3 CPM and 29c12 library depths
# Outputs 29_sides/tables/ side_contribution effects, fixed shares, crossed library pairs, individual loci and omission estimates
# From research/R in mariner_env run
# Rscript 29_sides/section_29s25_decompose_changes.R

library(data.table)
setDTthreads(1L)
source("29_sides/position_shares.R")
out <- side_root
d <- side_key()
panel <- me3_panel("map30",d)
meta <- side_metadata(panel)
weights <- fread(file.path(out,"side_refit_weights.tsv.gz"))
scopes <- c("complete","within_gene","nonoverlap","no_new","baseline_A","baseline_B")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29s25.1  Restore whole fragments before adding a count prior ----
# A constant library-depth factor cancels in a side share. A
# half-fragment prior still needs the original integer count scale.
depth <- c(meta$early$map30,meta$adult$map30)
counts <- lapply(panel$values,function(x)lapply(x,function(v) {
  n <- sweep(v,2L,depth,"*")/1e6
  stopifnot(all(abs(n-round(n))<1e-7))
  round(n)
}))
cases <- split(weights[scope %in% scopes],by=c("scope","region"),sorted=TRUE)
sample <- weights[scope=="complete" & region=="outer"]
w <- side_mass(sample,d)
i <- which(rowSums(w)>0)[1L]
print(d[i])
print(oriented_amount(w,counts$outer)[i,,])

# 29s25.2  Resolve each change of log odds into two components ----
# At a locus, multiply the change in the high-side fraction by
# its mean share of total signal. The second term multiplies the
# change in total-signal share by its mean high-side fraction.
# The common slope converts both terms to log2 odds in 29c23.
decompose_assignment <- function(x) {
  scope <- x$scope[1L]
  chosen <- x$region[1L]
  mass <- side_mass(x,d)
  active <- rowSums(mass)>0
  q <- d[active,.(id=landmark,chrom)]
  q[,mass:=rowSums(mass[active,])]
  stopifnot(nrow(q)>=100L,setequal(q$chrom,autos))
  targets <- if (scope=="complete") bands else chosen
  adult <- adult_index(scope)
  libraries <- list(early=meta$early,adult=meta$adult[adult-8L])
  results <- fixed <- pairs <- loci <- omissions <- list()
  for (zone in targets) {
    key <- data.table(scope=scope,region=chosen,where=zone)
    y <- oriented_amount(mass,counts[[zone]])
    arms <- list(early=y[active,,1:8],adult=y[active,,adult])
    for (zero in c("carry","half")) {
      stats <- list()
      for (age in age_names) {
        tag <- cbind(key,zero=zero,age=age)
        z <- amount_summary(q,arms[[age]],libraries[[age]],zero,"all")
        results[[length(results)+1L]] <- amount_records(tag,z$stats)
        stats[[age]] <- z$stats
        if (zero=="carry") {
          pairs[[length(pairs)+1L]] <- cbind(z$samples,key,age=age)
          if (scope=="complete" && chosen==zone)
            loci[[length(loci)+1L]] <- cbind(z$point,key,age=age)
        }
      }

      # 29s25.3  Pair chromosome omissions across ages ----
      # Removing a library affects only its own age. Crossed
      # control-mutant combinations are a way to compute means.
      # They do not turn four animals per group into sixteen.
      a <- stats$early
      b <- stats$adult
      support <- copy(b$support)
      support[,any_zero:=NA_integer_]
      stats$adult_minus_early <- list(center=b$center-a$center,jack=b$jack-a$jack,
        omit=rbind(sweep(b$omit,2L,a$center,"-"),sweep(-a$omit,2L,b$center,"+")),support=support)
      results[[length(results)+1L]] <- amount_records(cbind(key,zero=zero,age="adult_minus_early"),
                                                     stats$adult_minus_early)
      omissions[[paste(zone,zero)]] <- stats
    }
    fixed[[zone]] <- cbind(key,fixed_shares(q,arms,libraries))
  }
  list(effects=rbindlist(results),pairs=rbindlist(pairs),loci=rbindlist(loci),
       fixed=rbindlist(fixed),omissions=omissions)
}
decomposed <- parallel::mclapply(cases,decompose_assignment,mc.cores=workers)
bad <- which(!vapply(decomposed,is.list,TRUE))
if (length(bad)) stop(names(cases)[bad[1L]]," ",decomposed[[bad[1L]]])
effects <- rbindlist(lapply(decomposed,"[[","effects"))
setnames(effects,"genes","loci")
print(effects[scope=="complete" & region==where & zero=="carry" &
         metric %in% c("total","within","amount"),.(region,age,metric,loci,any_zero,estimate,chr_lo,chr_hi)])
write_precise(effects,file.path(out,"side_contribution_effects.tsv"))
for (part in c("fixed","pairs","loci")) {
  table <- rbindlist(lapply(decomposed,"[[",part),fill=TRUE)
  path <- paste0("side_contribution_",part,if (part=="fixed") ".tsv" else ".tsv.gz")
  write_precise(table,file.path(out,path))
}
saveRDS(lapply(decomposed,"[[","omissions"),file.path(out,"side_omissions.rds"))
cat("Saved",nrow(effects),"pooled and fixed-mass contrasts in",out,"\n")
