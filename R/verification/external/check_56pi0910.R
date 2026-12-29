# Rscript verification/external/check_56pi0910.R
source("56_pilot/neighbor_effects.R")
source("verification/external/direction_checks.R")
stage <- "offsets"
key <- c("source","pair","group")
support_keys <- c(key,"screen")
support <- read_tsv(file.path(pilot_folder,"offsets_support.tsv"))
sites <- readRDS(file.path(pilot_folder,"offset_sites.rds"))
stopifnot(identical(names(sites),do.call(paste,support[support_keys])))
support$size <- lengths(sites)
support$sha <- vapply(sites,function(i) direction_hash(i-1L),"")
stopifnot(all(support$size==support$complete))
prior <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
checks <- list()
checks$sites <- compare_tables(support,prior,"offset selections",support_keys)
checks$count <- direction_file("offsets_support",stage,support_keys,folder=pilot_folder)
# The original full-site QR check uses 1e-7. Keep agreement of
# coefficients and all limits at 1e-8 points. Exact control ranks,
# offset, site counts and signs for both slopes and interval ends.
checks$effects <- direction_file("offsets",stage,c(key,"offset"),1e-8,exact="index",
           signed=c("A","shift_A","A_lo","A_hi","shift_A_lo","shift_A_hi"),folder=pilot_folder)
checks$controls <- direction_file("offset_controls",stage,key,1e-8,
           exact=c("n_controls","n_more_negative","n_as_large"),
           signed=c("center","center_vs_control_mean","lo","hi"),folder=pilot_folder)
old <- read_npz(file.path(original_direction,"offsets.npz"))
new <- readRDS(file.path(pilot_folder,"offset_estimates.rds"))$average
stopifnot(identical(old$terms,shared_features),all(old$offsets==as.integer(dimnames(new[[1]])[[2]])))
current <- aperm(simplify2array(new),c(4,1,2,3))
stopifnot(identical(dim(old$values),dim(current)))
ix <- arrayInd(seq_along(current),dim(current))
labels <- read_tsv(file.path(pilot_folder,"offsets.tsv.gz"))
labels <- labels[match(seq_along(new)-1L,labels$index),key]
rows <- data.frame(labels[ix[,1],],omit=ix[,2]-1L,offset=old$offsets[ix[,3]],term=old$terms[ix[,4]])
checks$omissions <- compare_tables(data.frame(rows,value=as.numeric(current)),data.frame(rows,value=as.numeric(old$values)),
        "neighbor slopes",names(rows),"value",1e-8)
stopifnot(all(sign(current)==sign(old$values)))
save_comparison(do.call(rbind,checks),"verification/external/56pi0910.tsv")
