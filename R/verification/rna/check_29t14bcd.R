# Rscript verification/rna/check_29t14bcd.R
# Native logit weights, chromosome and sample estimates are compared
# at 1e-9 absolute + 1e-10 relative. This is well below the historical
# balance criterion. Check event counts, memberships, signs and labels
# exactly, retaining both numerical solver messages for failed models.
source("verification/rna/takei_checks.R")
source("29_takei/site_responses.R")
unsupported <- fread("29_takei/historical/separation.tsv")
checks <- matrices <- draws <- list()
for (mode in c("median","fraction")) {
  branch <- paste0("sites_",mode)
  for (suffix in c("effects.tsv","samples.tsv.gz","weights.tsv.gz","rates.tsv","support.tsv")) {
    name <- paste0(branch,"_",suffix)
    checks[[name]] <- takei_table(name,atol=1e-9,rtol=1e-10)
  }
  path <- paste0("takei_",branch,"_unsupported.tsv")
  archived <- fread(file.path(panel_source,path))
  failed <- unsupported[profile==mode,names(archived),with=FALSE]
  checks[[path]] <- compare_sheet(as.data.frame(failed),as.data.frame(archived),path)
  i <- 0L
  for (set in c("single","all")) {
    d <- image_sites(mode,set,TRUE)
    for (field in exposures) {
      choice <- outer_sites(d,field)
      selected <- d[choice$keep]
      for (policy in c("unweighted","local","spatial")) {
        i <- i+1L
        x <- site_design(selected,field,policy)
        matrices[[length(matrices)+1L]] <- check_site_design(x,choice$case,branch,i)
      }
    }
  }
  draws[[paste(mode,"events")]] <- check_multinomial(chromosome_draws(d$chrom,551944L,10000L),branch,551944L)
  draws[[paste(mode,"effects")]] <- check_multinomial(chromosome_draws(d$chrom),branch,878839L)
}
design <- rbindlist(matrices)
resamples <- rbindlist(draws)
print(design[,.(n=.N,largest=max(largest),outside=sum(outside)),by=branch])
write_precise(design,"verification/rna/29t14_design.tsv")
write_precise(resamples,"verification/rna/29t14_draws.tsv")
stopifnot(!any(design$outside>0L),!any(resamples$changed>0L),!anyNA(unsupported$first_warning))
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t14.tsv")
