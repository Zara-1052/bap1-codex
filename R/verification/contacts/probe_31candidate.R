source("31_panels/historical/crosswise_inputs.R")
panels <- readRDS(file.path(out,"panels.rds"))
x <- fread(file.path(out,"recorded.tsv"))
for (k in c("June","July6","July14S","September_A")) {
    d <- panels[[k]]
    sets <- if (k=="July6") panels$July7$query else d$target
    groups <- list(all=names(sets),selected=names(d$query))
    if (k=="June") groups$consensus <- grep("consensus",names(sets),value=TRUE)
    if (k=="July6") groups$loops_domains <- grep("TAD|_loops",names(sets),value=TRUE)
    for (g in names(groups)) {
        if (!all(groups[[g]]%in%names(sets))) next
        combined <- rbindlist(sets[groups[[g]]])
        for (z in c("unmasked","pre","post","split")) {
            universe <- switch(z,unmasked=merge_bed(combined),pre=merge_bed(unmasked(combined,mask)),
                            post=unmasked(merge_bed(combined),mask),
                            split=as_bed(GenomicRanges::setdiff(as_ranges(combined),as_ranges(mask))))
            tag <- names(d$query)[1L]
            obs <- x[archive==k & source==tag]
            error <- vapply(seq_len(min(6,nrow(obs))),function(i) {
                  hits <- countOverlaps(as_ranges(universe),as_ranges(d$target[[obs$target[i]]]))
                  (obs$mean[i]-obs$n_query[i]*mean(hits))/obs$sd[i]*100
            },0)
            print(data.table(k,g,z,n=nrow(universe),bp=bp(universe),max_err=max(abs(error))))
        }
    }
}
