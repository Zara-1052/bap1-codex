# The review recorded these log fields only. Check them and the full
# unrounded 250 kb input population against the supplied map files.
source("verification/contacts/trans_checks.R")
source("verification/contacts/significance_stream.R")
settings <- fread(file.path(out,"fit_settings.tsv"))
prior <- fread(file.path(outside,"results/fithic_run_logs.tsv"))
fields <- setdiff(names(prior),"log")
exact <- c("intra_pairs","intra_sum","inter_pairs","inter_sum","loci_total","loci_discarded")
tests <- list(summary=check_columns(settings[run!="matched_100kb"],prior,"reported run settings",
                     c("run","timepoint","cond"),fields=fields,exact=exact,relative=1e-13))
for (name in samples$id) {
    directory <- file.path(hic_root,"cooltools/mark_saddle/dev_comparison/results/dispersion_vs_compartment/fithic",name)
    for (kind in c("raw","matched","coarse")) {
        type <- switch(kind,raw="fig7_100kb",matched="matched_100kb",coarse="S9_250kb")
        file <- if (kind=="coarse") file.path(directory,"FitHiC.fithic.log") else run_files(name,kind)$log
        record <- read_record(file)
        expected <- settings[run==type & paste(timepoint,cond,sep="_")==name]
        tag <- paste(name,kind)
        tests[[tag]] <- check_columns(expected,record,tag,fields=intersect(names(expected),names(record)),
                        exact=exact,relative=1e-13)
    }
    coarse <- readRDS(file.path(out,"coarse_inputs",paste0(name,".rds")))
    b <- coarse$bins[autosome==TRUE]
    bias <- fread(file.path(directory,"bias.txt.gz"),header=FALSE,col.names=c("chrom","mid","bias"))
    fragment <- fread(file.path(directory,"fragments.txt.gz"),header=FALSE,
                     col.names=c("chrom","zero","mid","coverage","flag"))
    tests[[paste(name,"bias")]] <- check_columns(b,bias,paste(name,"bias"))
    tests[[paste(name,"marginal")]] <- check_columns(b,fragment,paste(name,"marginal"),
                                     fields=c("chrom","mid","coverage","flag"))
}
write_comparisons(tests,"39s6.tsv")

# Check the screened membership directly. The source visits chromosome
# pairs in numerical order, even when the Cooler uses another order.
check_hits <- function(name) {
    d <- readRDS(file.path(out,"coarse_inputs",paste0(name,".rds")))
    b <- d$bins
    directory <- file.path(hic_root,"cooltools/mark_saddle/dev_comparison/results/dispersion_vs_compartment/fithic",name)
    file <- file.path(directory,"FitHiC.spline_pass1.res250000.significances.txt.gz")
    reader <- significance_stream(file,b,250000L)
    on.exit(reader$close())
    all <- d$summary$inter_pairs
    n <- nrow(b)
    groups <- calls <- list()
    ix <- 0L
    while (all>0) {
        q <- min(1500000L,all)
        batch <- reader$pull(q)
        stopifnot(all(batch$count>=2L),all(b$autosome[batch$i]),all(b$autosome[batch$j]),
               all(b$chrom[batch$i]!=b$chrom[batch$j]),
               all(round(batch$left*1e4)==round(b$bias[batch$i]*1e4)),
               all(round(batch$right*1e4)==round(b$bias[batch$j]*1e4)))
        batch[, `:=`(arm1=pmin(b$chromosome[i],b$chromosome[j]),arm2=pmax(b$chromosome[i],b$chromosome[j]))]
        ix <- ix+1L
        groups[[ix]] <- batch[,.(n=.N,contacts=sum(count)),by=.(arm1,arm2)]
        selected <- batch[which(q<.05)]
        calls[[ix]] <- selected[,.(i=pmin(i,j),j=pmax(i,j),count,p,adjusted=q)]
        all <- all-q
    }
    stopifnot(reader$finish())
    totals <- rbindlist(groups)[,.(n=sum(n),contacts=sum(contacts)),by=.(arm1,arm2)]
    hits <- rbindlist(calls)
    checks <- list(support=check_columns(totals,d$by_chr,paste(name,"all chromosome pairs"),c("arm1","arm2")),
                   hits=check_columns(d$hits,hits,paste(name,"250 kb hits"),c("i","j"),
                                              exact="count",relative=5.001e-7))
    write_comparisons(checks,paste0("39s6_",name,".tsv"))
    TRUE
}
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
ids <- chosen_maps()
done <- parallel::mclapply(ids,check_hits,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(ids)) if (!isTRUE(done[[i]])) stop("Failed map ",ids[i]," ",done[[i]])
