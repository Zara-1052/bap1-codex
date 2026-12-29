# Rscript verification/external/check_56mx1011.R
source("56_mixtures/pilot_amounts.R")
source("verification/external/direction_checks.R")
stage <- "check_gain"
sets <- readRDS(file.path(mixture_folder,"pilot_region_sets.rds"))
tiles <- tile_input()
records <- list()
for (name in names(sets)) {
  fields <- strsplit(name," ",fixed=TRUE)[[1]]
  sites <- sets[[name]]$site
  record <- function(group,x) data.frame(mode=fields[2],group,screen=as.integer(fields[1]),
                                           size=nrow(x),sha=direction_hash(x))
  records[[name]] <- record("input",cbind(sites-1L,tiles$sites$window[sites]-1L))
  for (group in pilot_arms) {
    panels <- sets[[name]]$panels[[group]]
    records[[paste(name,group)]] <- record(group,cbind(panels$window-1L,panels$n))
  }
}
prior <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
checks <- list()
checks$sites <- compare_tables(do.call(rbind,records),prior,"pilot window memberships",c("mode","group","screen"))
# Compare every omission and threshold hit. Allow 1e-8 points for
# reductions over different groups. Require exact count fields.
group <- c("mode","pair","group","term")
checks$split <- direction_file("mature_pilot_splits",stage,c(group,"screen"),1e-8,
                   exact=c("windows","dyads","candidates","hits"),folder=mixture_folder)
checks$summary <- direction_file("mature_pilot",stage,group,1e-8,
           exact=c("windows_min","windows_max","dyads_min","dyads_max"),folder=mixture_folder)
current <- read_tsv(file.path(mixture_folder,"mature_pilot.tsv"))
original <- read_parquet(file.path(direction_checks,stage,"mature_pilot.parquet"))
key <- function(x) do.call(paste,x[group])
j <- match(key(current),key(original))
stopifnot(!anyNA(j))
changed <- dplyr::bind_rows(lapply(c("estimate","low","high"),function(field) {
  x <- current[[field]]
  y <- original[[field]][j]
  i <- which(sign(x)!=sign(y))
  data.frame(current[group],field,x,y)[i,]
}))
write_precise(changed,"verification/external/56mx11_signs.tsv")
print(head(changed))
stopifnot(max(c(0,abs(changed$x),abs(changed$y)))<1e-8)
save_comparison(do.call(rbind,checks),"verification/external/56mx1011.tsv")
