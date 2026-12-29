# 91_alignment/section_91f_site_filters.R
# Do changed counts at a site or altered library sizes drive the response?
# Unit  one fixed consensus site per library and read filter
# Inputs  91a model columns and annotated sites, 91c fragment assignments
# Outputs  91_alignment/tables/{matrices/,site_*,libsize_*,count_*,depth_*}
# Working directory  research/R. Rscript 91_alignment/section_91f_site_filters.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
out <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
where <- file.path(out,"matrices")
dir.create(where,showWarnings=FALSE)
models <- fread(file.path(original_panel,"model_columns.tsv"),colClasses="character")
runs <- fread(file.path(original_panel,"runs.tsv"))
settings <- c("Q0","Q10","Q15","Q30","Q0D","Q15D","Q30D")
focus <- "p12ub_250823"

# 91f.1  Start with the P12 mutant in replicate four -----------------------
# The denominator counts quality-passing reads then divides by two. A
# fragment must pass on both mates to contribute to a site. Coordinates
# overlapping several sites stay in depth but are omitted from site counts.
example <- readRDS(file.path(out,"filters/P12ub_mut4.rds"))
print(example$depth)
print(head(example$targets))
stopifnot(all(colSums(example$targets[,..settings])==example$depth$assigned))

# 91f.2  Align on the original site index, never the post-filter row --------
# Retain zeroes on the supported chromosomes. The dropped unplaced
# contigs are tabulated in 91c. The adult public data lack sex chromosomes.
build_counts <- function(id) {
    lib <- models[run==id]
    panels <- lapply(file.path(out,"filters",paste0(lib$lib,".rds")),readRDS)
    indices <- panels[[1]]$targets$site
    for (i in seq_along(panels)) {
        if (!identical(panels[[i]]$targets$site,indices)) stop(id," site order in ",lib$lib[i])
    }
    counts <- setNames(lapply(settings,function(s) {
        m <- do.call(cbind,lapply(panels,function(x) x$targets[[s]]))
        colnames(m) <- lib$column
        rownames(m) <- indices
        m
    }),settings)
    depths <- rbindlist(lapply(seq_along(panels),function(i) {
        x <- copy(panels[[i]]$depth)
        x[,`:=`(run=id,column=lib$column[i],condition=lib$condition[i],pair=lib$pair[i])]
    }))
    list(counts=counts,depths=depths)
}
inputs <- setNames(lapply(unique(models$run),build_counts),unique(models$run))
sizes <- rbindlist(lapply(inputs,"[[","depths"))
for (id in names(inputs)) saveRDS(inputs[[id]],file.path(where,paste0(id,".rds")))
write_precise(sizes,file.path(out,"depth_inputs.tsv"))

# 91f.3  Compare site losses before any model is fitted ---------------------
# Pool fragment counts within genotype. A zero Q0 denominator has no
# defined removal fraction. Duplicates use Q0D versus Q0 here.
fractions <- function(id) {
    columns <- models[run==id]
    panels <- fread(file.path(out,"sites",paste0(id,".tsv.gz")))
    counts <- inputs[[id]]$counts
    rows <- lapply(c("ctrl","mut"),function(gt) {
        members <- columns[condition==gt,column]
        totals <- lapply(counts,function(x) rowSums(x[,members,drop=FALSE]))
        d <- data.table(site=as.integer(rownames(counts$Q0)),genotype=gt,n_Q0=totals$Q0)
        reference <- fifelse(d$n_Q0>0,d$n_Q0,NA_real_)
        d[,`:=`(frac_lt10=1-totals$Q10/reference,frac_lt15=1-totals$Q15/reference,
                frac_dup=1-totals$Q0D/reference)]
        d
    })
    counts_by_site <- merge(rbindlist(rows),panels[,.(site,chrom,start,end,call)],by="site",all.x=TRUE)
    stopifnot(!anyNA(counts_by_site$call))
    write_precise(counts_by_site,file.path(out,paste0("site_fractions_",id,".tsv.gz")))
    paired <- dcast(counts_by_site,site+call~genotype,value.var=c("frac_lt10","frac_dup"))
    paired <- paired[!is.na(frac_lt10_ctrl) | !is.na(frac_lt10_mut)]
    paired[,.(sites=.N,low_ctrl=median(frac_lt10_ctrl,na.rm=TRUE),low_mut=median(frac_lt10_mut,na.rm=TRUE),
              high_low=sum(frac_lt10_ctrl>.5 | frac_lt10_mut>.5,na.rm=TRUE),
              dup_ctrl=median(frac_dup_ctrl,na.rm=TRUE),dup_mut=median(frac_dup_mut,na.rm=TRUE),
              high_dup=sum(frac_dup_ctrl>.5 | frac_dup_mut>.5,na.rm=TRUE)),by=call]
}
summary <- rbindlist(lapply(setNames(names(inputs),names(inputs)),fractions),idcol="run")
print(summary)
write_precise(summary,file.path(out,"site_removal_summary.tsv"))

# 91f.4  Distinguish within-pair shifts from a pooled loss fraction --------
# Pool within each collection date when multiple public libraries share
# the same date. Average log ratios over dates or replicate pairs.
depth <- dcast(sizes,run+pair+setting~condition,value.var="libsize_reads_div2",fun.aggregate=sum)
depth[,log_ratio:=log2(mut/ctrl)]
depth[,delta:=log_ratio-log_ratio[setting=="Q15"],by=.(run,pair)]
shifts <- depth[,.(n_pairs=.N,mean_shift_vs_Q15=mean(delta),min=min(delta),max=max(delta),
                   ctrl=sum(ctrl),mut=sum(mut)),by=.(run,setting)]
shifts[,`:=`(mean_frac_pairs_removed_ctrl=1-ctrl/ctrl[setting=="Q0"],
           mean_frac_pairs_removed_mut=1-mut/mut[setting=="Q0"]),by=run]
print(shifts[run==focus])
write_precise(depth,file.path(out,"depth_ratios.tsv"))
write_precise(shifts,file.path(out,"libsize_genotype_shift.tsv"))

# 91f.5  Which emulator is closest to the normalized laboratory counts? -----
# Exact agreement up to normalization means one constant ratio within
# library. Exclude zero denominators for ratios only. Use every counted
# site in the Q15 correlation. Also try counting twice per fragment.
test_column <- function(id,multiplier) {
    norm <- fread(paste0(runs[run==id,stem],"_normalized_counts.csv"))
    d <- inputs[[id]]
    quality <- d$depths[setting=="Q15"]
    q15_full <- list()
    comparison <- list()
    for (col in models[run==id,column]) {
        for (s in c("Q0","Q10","Q15","Q30","Q0D","Q15D")) {
            m <- d$counts[[s]]
            mine <- as.numeric(m[,col])*multiplier
            lab <- norm[[col]][as.integer(rownames(m))+1L]
            keep <- mine>0
            ratio <- lab[keep]/mine[keep]
            median_ratio <- median(ratio)
            within <- mean(abs(ratio/median_ratio-1)<.005)
            comparison[[paste(col,s)]] <- data.table(setting=s,column=col,frac_within_0.5pct=within,
                lab_lt_mine=mean(lab[keep]/median_ratio<mine[keep]-.5),
                lab_gt_mine=mean(lab[keep]/median_ratio>mine[keep]+.5))
            if (s=="Q15") {
                # Compare depths in the same units as the candidate counts.
                size <- quality[column==col,libsize_reads_div2]*multiplier
                q15_full[[col]] <- data.table(column=col,pearson_r=cor(mine,lab),median_ratio,
                    implied_size_factor=1/median_ratio,frac_within_0.5pct=within,
                    frac_within_5pct=mean(abs(ratio/median_ratio-1)<.05),frac_sites_zero_mine=1-mean(keep),
                    libsize_Q15=size,emulated_size_factor=size/mean(quality$libsize_reads_div2*multiplier))
            }
        }
    }
    list(match=rbindlist(comparison),validation=rbindlist(q15_full))
}
for (id in runs$run) {
    pair <- test_column(id,1)
    write_precise(pair$match,file.path(out,paste0("count_match_",id,".tsv")))
    write_precise(pair$validation,file.path(out,paste0("count_validation_",id,".tsv")))
    if (id!="mecp2_adult") {
        # The archived x2 comparison still read the undoubled Q15 matrix
        # for this diagnostic. Compare the matching doubled units as well.
        write_precise(pair$validation,file.path(out,paste0("count_validation_",id,"_x2.tsv")))
        write_precise(test_column(id,2)$validation,
                      file.path(out,paste0("count_validation_",id,"_double_units.tsv")))
    }
}
cat("Saved site and depth comparisons in",out,"\n")
