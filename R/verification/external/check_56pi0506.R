# Rscript verification/external/check_56pi0506.R
source("56_pilot/pair_estimates.R")
source("verification/external/direction_checks.R")
stage <- "pilot_support"
model <- readRDS(file.path(pilot_folder,"shared_models.rds"))
keys <- c("pair","screen","group","mode","coverage")
support <- model$support
sites <- support[setdiff(names(support),"skip")]
sites$size <- lengths(model$site)
sites$sha <- vapply(model$site,function(i) direction_hash(i-1L),"")
previous <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
sites$screen <- as.integer(sites$screen)
stopifnot(all(sites$n==sites$size),all((support$skip!="")==(support$minimum_chrom<100)))
checks <- list()
checks$sites <- compare_tables(sites,previous,"pilot common sites",keys)
checks$eligibility <- direction_file("pilot_shared_support",stage,keys,folder=pilot_folder)

# Normal equations were cross-checked against direct QR at 1e-8 for
# every fit. Allow 1e-8 points in contrasts including the interval
# endpoints. Record any sign or interval decision changed by roundoff.
key <- c("mode","group","coverage","feature","response")
checks$estimates <- direction_file("pilot_shared_effects",stage,key,1e-8,folder=pilot_folder)
expected <- read_parquet(file.path(direction_checks,stage,"pilot_shared_effects.parquet"))
actual <- read_tsv(file.path(pilot_folder,"pilot_shared_effects.tsv.gz"))
d <- dplyr::inner_join(actual,expected,by=key,suffix=c("_R","_previous"),relationship="one-to-one")
stopifnot(nrow(d)==nrow(actual),nrow(d)==nrow(expected))
diff <- dplyr::bind_rows(lapply(setdiff(names(expected),key),function(name) {
  a <- d[[paste0(name,"_R")]]
  b <- d[[paste0(name,"_previous")]]
  data.frame(d[key],field=name,current=a,previous=b)[sign(a)!=sign(b),]
}))
write_precise(diff,"verification/external/56pi06_signs.tsv")
print(table(diff$field,diff$response))
stopifnot(all(abs(diff$current)<1e-8),all(abs(diff$previous)<1e-8))
save_comparison(do.call(rbind,checks),"verification/external/56pi0506.tsv")
