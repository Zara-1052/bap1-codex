# Rscript verification/rna/check_94c17_19.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
stats <- file.path(verifier,Sys.getenv("INDEPENDENT_REPLAY","statistics"))
checks <- raw <- list()
outputs <- c("counts_coarse.tsv","contrasts_verify.tsv","extra_checks.tsv","window_checks.tsv",
             "verify_stats_summary.txt")
for (file in outputs) raw[[file]] <- part4(paste(file,"source replay"),readLines(file.path(stats,file)),
                                          readLines(file.path(secondary,file)))
observed <- read_summary("workbook_counts.tsv")
observed$pct <- round(observed$pct,2L)
checks$counts <- check_chip("class counts",observed,read_ref("counts_coarse.tsv",secondary),tol=0)
reported <- read_ref("contrasts_verify.tsv",secondary)
effects <- read_summary("workbook_effects.tsv")
age <- read_summary("workbook_age_effects.tsv")
display <- rbind(effects[names(reported)],age[names(reported)])
for (j in c("est","lo","hi")) display[[j]] <- round(display[[j]],3L)
checks$effects <- check_chip("37 reported contrasts",display,reported,tol=0)
conditional <- read_summary("workbook_conditionals.tsv")
a <- subset(conditional,label=="adult_H2AK119ub")
b <- subset(conditional,label=="adult_ATAC")
stats_log <- readLines(file.path(secondary,"verify_stats_summary.txt"))
ad <- with(a,sprintf("1D promoter: down %d / %d  other down %d / %d  promoter up %d",
                     promoter_down,promoter,other_down,other,promoter_up))
ac <- with(b,sprintf("ATAC fraction Fold<0 at promoter %.2f of %d",percent_negative,promoter))
raw$ad <- part4("1D totals",ad,sub("  classes .*","",grep("^1D promoter",stats_log,value=TRUE)))
raw$ac <- part4("ATAC negative fraction",ac,grep("^ATAC fraction",stats_log,value=TRUE))

# Unrounded original arithmetic and every chromosome replicate.
columns <- c("est",primary)
shares <- read_summary("workbook_age_shares.tsv")
promoters <- read_summary("wide_promoters.tsv")
distances <- read_summary("workbook_distances.tsv")
wide <- read_summary("wide_distances.tsv")
series <- list(stats=rbind(effects[columns],shares[columns]),
               extra=rbind(promoters[columns],distances[columns]),tss3k=wide[columns])
for (name in names(series)) {
  y <- read_ref(paste0(name,"_omissions.tsv"),stats)
  checks[[name]] <- check_chip(paste(name,"full and omitted"),series[[name]],y[columns],
              tol=1e-10,signs=columns)
}
printed <- readLines(file.path(study,"verify/logs/verify_tss3k.log"))
numbers <- gsub("np.float64","",sub("^.*? [(]np[.]float64","",printed,perl=TRUE),fixed=TRUE)
split_num <- strsplit(gsub("[()]","",numbers),", ")
expected <- do.call(rbind,lapply(split_num,as.numeric))
raw$tss3k <- part4("four printed wider limits",round(as.matrix(wide[c("est","lo","hi")]),4),expected)
raw$tss_names <- part4("four wider estimates",wide$quantity,sub(" [(]np[.]float64.*","",printed))

# The paired age errors should also agree with the estimates starting
# at reannotated UIDs, in each omitted chromosome.
old <- subset(read_summary("paired_age_deletions.tsv"),geometry=="lab_summit" & tss==1000)
i <- match(c("down","up","invariant"),old$direction)
checks$paired <- check_chip("94c12 paired labels",distances[1:3,primary],old[i,primary],tol=1e-10)
extra <- read_ref("extra_checks.tsv",secondary)
fields <- c("label","quantity","est","lo","hi")
checks$promoter <- check_chip("direct distance and drop",promoters,subset(extra,check %in% c(2,4) &
                !is.na(lo))[fields],tol=1e-10,signs=c("est","lo","hi"))
checks$distance <- check_chip("paired and same-age TV",distances,subset(extra,check==5)[fields],tol=1e-10)
x <- read_summary("retained_atac.tsv")
drop <- data.frame(label="adult_ATAC",
        quantity=c("rows flagged merged or off-centre",sprintf("promoter share %s after drop (n=%d)",x$cls,x$n)),
        est=c(sum(x$excluded),x$percent))
checks$drop <- check_chip("retained ATAC counts",drop,subset(extra,check==4 & is.na(lo))[names(drop)])

# Model probabilities and covariances in addition to the reported odds.
odds <- read_summary("workbook_odds.tsv")
ref_odds <- subset(extra,check==3 & !is.na(lo))[fields]
checks$ratio <- check_chip("reported workbook odds",odds,ref_odds,tol=1e-8)
raw$ratio <- part4("interval above or below unity",as.numeric(odds$lo>1)-as.numeric(odds$hi<1),
                        as.numeric(ref_odds$lo>1)-as.numeric(ref_odds$hi<1))
widths <- read_summary("width_medians.tsv")
widths$quantity <- sprintf("median full-peak width %s (bp)",widths$cls)
checks$medians <- check_chip("log-width medians",widths,subset(extra,check==3 & is.na(lo))[names(drop)])
meta <- read_ref("fits.tsv",stats)
fits <- readRDS(file.path(table_dir,"workbook_models.rds"))
stopifnot(length(fits)==nrow(meta),all(meta$converged))
for (k in seq_len(nrow(meta))) {
  run <- meta[k,]
  id <- paste(run$label,run$model)
  model <- fits[[id]]
  stopifnot(nrow(model$x)==run$rows,model$converged)
  raw[[id]] <- part4(paste(id,"iterations"),model$iterations,run$iterations)
  ref_fit <- read_npz(file.path(stats,paste0("fit",k,".npz")))
  for (field in names(ref_fit)) {
    tag <- paste(id,field)
    tol <- if (field %in% c("y","chrom")) 0 else if (field=="x") 1e-12 else 1e-8
    raw[[tag]] <- part4(tag,model[[field]],ref_fit[[field]],tol=tol,sign_test=field=="beta")
  }
}
finish_chip(checks,"17_19")
chip_arrays(raw,"17_19_fits")
