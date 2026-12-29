# Rscript verification/contacts/check_31b4.R
# Exact printed input comparison using the same decimal transfers through
# the original readers. Compare the numerical area-derived mean before
# parsing with a 1e-12 absolute tolerance. Ordered physical keys are exact.
source("verification/contacts/compare.R")
source("shared/decimal_input.R")
folder <- "31_panels/tables/homer"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/cooltools/mark_saddle")
old <- "verification/contacts/31b4_first"
records <- fread(file.path(folder,"mark_profiles.tsv"))
checks <- list()
input_hashes <- list()
for (i in seq_len(nrow(records))) {
    row <- records[i]
    name <- paste(row$age,row$mark,row$group,sep="_")
    file <- paste0(name,".rds")
    small <- readRDS(file.path(folder,file))
    other <- readRDS(file.path(folder,"coarse",file))
    for (kb in c(25L,100L,250L)) {
        table <- if (kb==25L) small else other[[paste0("kb",kb)]]
        label <- paste(name,kb)
        target <- paste0("signal_",row$mark,"_",row$group,"_",kb,"kb.tsv")
        path <- file.path(lab,row$age,"data/signal_tracks",target)
        original <- fread(path)
        checks[[label]] <- check_columns(table,original,paste(label,"mean"),tolerance=1e-12,exact=c("start","end"))
        after <- if (kb==25L) table$trans_input else reparse_decimal(data.frame(value=table$value))$value
        checks[[paste(label,"transfer")]] <- check_columns(data.table(value=after),
            tsv_decimal(path,columns="value"),paste(label,"trans input"))
        input_hashes[[path]] <- data.table(path,sha256=digest::digest(file=path,algo="sha256"))
        if (kb==25L) {
            path <- file.path(lab,"blacklist_masked",row$age,target)
            checks[[paste(label,"masked")]] <- check_columns(data.table(value=small$saddle_input),
               tsv_decimal(path,columns="value"),paste(label,"saddle input"))
            input_hashes[[path]] <- data.table(path,sha256=digest::digest(file=path,algo="sha256"))
        }
    }
}
scores <- fread(file.path(folder,"summary_windows.tsv.gz"))
choices <- fread(file.path(old,"anchor_scores.tsv.gz"))
for (name in c("adult","P13")) {
    measured <- scores[track==paste0(name,"_K27me3")]
    checks[[paste(name,"initial")]] <- check_columns(
          measured[,.(chrom,start,end,missing,mean_signal=value)],choices[age==name],
          paste(name,"39p1 BigWig summary calls"),c("chrom","start","end"),c("missing","mean_signal"))
}
ring <- scores[track=="adult_RING1B"]
path <- file.path(lab,"blacklist_masked/adult/signal_RING1B_ctrl_25kb.tsv")
input_hashes[[path]] <- data.table(path,sha256=digest::digest(file=path,algo="sha256"))
checks$ring <- check_columns(ring[,.(chrom,start,end,value=export)],tsv_decimal(path),"39v1 RING1B")
write_precise(rbindlist(input_hashes),"verification/contacts/31b4_hashes.tsv")
write_comparisons(checks,"31b4.tsv")
