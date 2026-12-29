# 68_response/section_68nb02_chromosome_designs.R
# Is genotype sensitivity related to the direction or size of observed strand differences?
# Unit: centered measurements at two or more CpGs per tile, by screen, group and chromosome.
# Inputs: linked 68ns02 dyads and 53d score table. See 68nb01 for one window.
# Outputs: tables/phenotype_{index.tsv,moments.rds} and additional_{index.tsv,moments.rds}.
# Working directory: research/R
# Rscript 68_response/section_68nb02_chromosome_designs.R

source("68_response/local_response.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
d <- tail_sites()
profile <- read_preferences()
strict <- strict_sites(d,profile)
# 1. Construct exposure once per external site. Change the laboratory
# predictors and held-out responses together for each screening split.
collect_products <- function(chr) {
  i <- which(d$chrom==match(chr,autosomes))
  external <- external_scores(d,i,profile)
  region <- d$region[i]
  index <- products <- extra_index <- extra_products <- list()
  for (key in age_screens) {
    lab <- site_table(d,i,key,external)
    for (version in c("primary","strict")) for (group in response_sets) {
      selected <- d$masks[i,paste(group,key,sep="_")]
      if (version=="strict") selected <- selected & strict[i]
      use <- retained_pairs(which(selected),region)
      if (!length(use)) next
      centered <- center_in_tile(lab[use,],region[use])
      main <- weighted_products(centered)
      index[[length(index)+1L]] <- data.frame(chrom=chr,split=key,group,version,
                              tiles=length(centered$n),dyads=length(use))
      products[[length(products)+1L]] <- main
      # 2. The later alternative incorporates absolute gaps and
      # competing sequence preferences only on primary support.
      if (version=="primary") {
        stopifnot(length(use)==sum(selected))
        augmented <- cbind(lab[use,],external$additional[use,])
        fit <- weighted_products(center_in_tile(augmented,region[use]))
        stopifnot(max(abs(fit[response_terms,response_terms]-main))<1e-7)
        extra_index[[length(extra_index)+1L]] <- data.frame(chrom=chr,group,split=key,
                       tiles=length(centered$n),dyads=length(use))
        extra_products[[length(extra_products)+1L]] <- fit
      }
    }
  }
  cat(chr,length(products),"primary and strict sets,",length(extra_products),"extended sets\n")
  list(index=dplyr::bind_rows(index),products=products,extra_index=dplyr::bind_rows(extra_index),
       extra_products=extra_products)
}
pieces <- parallel::mclapply(autosomes,collect_products,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",pieces[[bad[1]]])
for (prefix in c("phenotype","additional")) {
  tag <- if (prefix=="phenotype") "" else "extra_"
  index <- dplyr::bind_rows(lapply(pieces,"[[",paste0(tag,"index")))
  moments <- unlist(lapply(pieces,"[[",paste0(tag,"products")),recursive=FALSE,use.names=FALSE)
  stopifnot(length(moments)==nrow(index),all(index$dyads>=2*index$tiles))
  print(head(index))
  write_precise(index,file.path(response_tables,paste0(prefix,"_index.tsv")))
  saveRDS(list(index=index,matrices=moments),file.path(response_tables,paste0(prefix,"_moments.rds")))
  cat("Saved",nrow(index),"sets of",prefix,"products in",response_tables,"\n")
}
