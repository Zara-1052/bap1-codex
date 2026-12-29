# Compare the earlier numerical review and the separate laboratory tables.
# Model terms use 1e-10 absolute, 1e-10 relative for long weighted sums.
# Keys, support, classifications, masks and printed values are exact.
source("verification/contacts/trans_checks.R")
source("39_trans/saddle_inputs.R")
prior <- file.path(outside,"results/saddle")
raw <- file.path(root,"blacklist_masked")
tests <- list()
np <- reticulate::import("numpy",convert=FALSE)
record <- readRDS(file.path(folder,"bins.rds"))
scores <- rbindlist(lapply(samples$id,function(name) fread(file.path(folder,paste0(name,"_scores.tsv")))))
support <- fread(file.path(folder,"corners.tsv"))
curves <- fread(file.path(folder,"levels.tsv"))
resampled <- fread(file.path(folder,"resampled.tsv"))
differences <- fread(file.path(folder,"review_effects.tsv"))
sources <- fread(file.path(folder,"signal_sources.tsv"))
for (j in seq_len(nrow(sources))) {
    row <- sources[j]
    values <- signal_25(row$path,record$positions)
    quantile <- np$linspace(.025,.975,41L)
    edges <- np$nanpercentile(np$array(values),np$multiply(quantile,100))
    labels <- as.integer(array_from_file(np$digitize(values,edges,right=FALSE)))
    labels[!is.finite(values)] <- -1L
    name <- paste(row$stage,row$mark,row$group,sep="_")
    tests[[name]] <- check_columns(list(label=record$labels[[name]]),list(label=labels),name)
    x <- curves[stage==row$stage & mark==row$mark & group==row$group]
    tests[[paste(name,"quantiles")]] <- check_columns(x,list(value=array_from_file(edges)),paste(name,"quantiles"),tolerance=1e-12)
}

for (stage in c("adult","P13")) {
    for (corner_width in c(4L,8L)) {
        if (stage=="P13" && corner_width==8L) next
        version <- if (corner_width==4L) stage else paste0(stage,"_corner8")
        n <- support[timepoint==stage & corner==corner_width]
        labels <- fread(file.path(prior,paste0("labels_",version,".tsv")))
        tests[[paste(version,"membership")]] <- check_columns(n,labels,paste(version,"labels"),
                  c("mark","cond"),tolerance=1e-12,exact=c("n_top","n_bot","n_nan"))
        actual <- dcast(scores[timepoint==stage & mask=="review" & width==corner_width],
                    timepoint+cond+mark+partition~regime,value.var="score")
        setnames(actual,"longcis","longcis_smoothed")
        counts <- rbindlist(lapply(c("ctrl","mut"),function(g) {
            x <- fread(file.path(folder,paste0(stage,"_",g,"_support.tsv")))
            x[,.(cond=g,unusable_far_diags_smoothed=sum(smoothed_missing),
                     unusable_far_diags_unsmoothed=sum(raw_missing))]
        }))
        actual <- merge(actual,counts,by="cond")
        ref <- fread(file.path(prior,paste0("replay_scores_",version,".tsv")))
        tests[[paste(version,"fits")]] <- check_columns(actual,ref,paste(version,"review fits"),
                c("timepoint","cond","mark","partition"),tolerance=1e-10,
                exact=c("unusable_far_diags_smoothed","unusable_far_diags_unsmoothed"))
    }
    for (g in c("ctrl","mut")) {
        model <- readRDS(file.path(folder,paste0(stage,"_",g,"_matrix.rds")))
        for (suffix in c("","_corner10","_shortcis")) {
            file <- file.path(raw,stage,paste0("saddle_matrices_25kb",suffix,".npz"))
            matrices <- read_npz(file)
            keys <- grep(paste0("__",g,"$"),names(matrices),value=TRUE)
            for (key in keys) {
                id <- sub("__.*","_lab",key)
                label <- paste(stage,suffix,key)
                x <- model[[id]]$mean
                y <- matrices[[key]]
                stopifnot(identical(dim(x),dim(y)))
                tests[[label]] <- check_columns(list(oe=as.vector(x)),list(oe=as.vector(y)),label,
                                          tolerance=1e-10,relative=1e-10)
            }
        }
    }
    for (suffix in c("","_corner10","_shortcis")) {
        prior_scores <- fread(file.path(raw,stage,paste0("self_association_scores_25kb",suffix,".csv")))
        count <- if (suffix=="") 8L else 4L
        actual <- resampled[timepoint==stage & regime%in%prior_scores$regime & width==count]
        description <- paste(stage,suffix,"lab scores")
        tests[[description]] <- check_columns(actual,prior_scores,description,c("mark","regime","partition"),
                                          tolerance=1e-10,relative=1e-10)
    }
}
for (suffix in c("","_adult")) {
    ref <- fread(file.path(prior,paste0("compare_lab",suffix,".tsv")))
    keys <- c("timepoint","corner","mark","regime","partition")
    sample <- differences[ref,on=keys,nomatch=NULL,which=TRUE]
    tests[[paste("comparison",suffix)]] <- check_columns(differences[sample],ref,paste("comparison",suffix),
                                                          keys,tolerance=1e-10,relative=1e-10)
}
actual <- fread(file.path(folder,"figure4.tsv"))
published <- fread(file.path(hic_root,"paper/Figure4_development/results/F4DE_mark_selfassoc_dev.csv"))
tests$panel <- check_columns(actual,published,"Figure 4D and 4E",c("timepoint","mark","regime"))
decomposition <- fread(file.path(folder,"decomposition.tsv"))
for (long in c(TRUE,FALSE)) {
    name <- if (long) "F3F" else "F3G"
    ref <- fread(file.path(snap,paste0(name,".csv")))
    model <- if (long) "longcis" else "shortcis"
    actual <- decomposition[timepoint=="adult" & partition=="fixedctrl" & regime==model]
    tests[[name]] <- check_columns(actual,ref,name,"mark",
                           fields=c("partition","corner_pct","high_high","off_corner","net_score"),tolerance=1e-10)
}
write_comparisons(tests,"39t.tsv")
