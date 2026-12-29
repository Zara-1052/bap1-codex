# 91_alignment/section_91j_call_changes.R
# Which differential sites are lost or gained under the alternative filters?
# Unit  fixed site index and signed FDR call across filters or counting units
# Inputs  91a coordinates and laboratory labels, 91f depth fractions, 91i fits
# Outputs  91_alignment/tables/{calls/,p12_switch*,chr8_calls,s48_calls}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91j_call_changes.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
input <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
folder <- file.path(input,"fits")
out <- file.path(input,"calls")
dir.create(out,showWarnings=FALSE)
files <- list.files(folder,"[.]rds$",full.names=TRUE)
if (workbook_start) {
    # All three non-ubiquitin or P12 site panels retain their original
    # full-width coordinates. Reuse just those 35 unaffected fits.
    other <- list.files(file.path(original_panel,"fits"),"[.]rds$",full.names=TRUE)
    old <- other[!startsWith(basename(other),"adultub_fullpeak_")]
    stopifnot(length(files)==7L,all(startsWith(basename(files),"adultub_fullpeak_")),length(old)==35L)
    files <- c(files,old)
    files <- files[order(basename(files))]
}
fits <- lapply(files,readRDS)
registry <- rbindlist(lapply(fits,function(x) x$summary))
registry[,run:=vapply(fits,function(x) x$design$run[1],"")]
stopifnot(!anyDuplicated(registry,by=c("version","setting")))
panels <- setNames(lapply(unique(registry$run),function(id)
    fread(file.path(input,"sites",paste0(id,".tsv.gz")))),unique(registry$run))
jaccard <- function(x,y) sum(x!=0 & y!=0)/sum(x!=0 | y!=0)

# 91j.1  Join by the pre-filter index including unplaced-contig exclusions ---
# Keep missing fitted values visible beside the laboratory call. Only for
# comparing directional calls does an omitted site contribute a zero.
membership <- function(i) {
    r <- registry[i]
    d <- copy(panels[[r$run]])
    d[,lab:=fcase(call=="up",1L,call=="down",-1L,default=0L)]
    if ("Fold" %in% names(d)) d[is.na(FDR),Fold:=0]
    x <- fits[[i]]$estimates
    d[x,on="site",`:=`(lfc=i.log2FC,q=i.padj,current=i.direction)]
    d[,included:=!is.na(current)]
    d[is.na(current),current:=0]
    d[,`:=`(setting=r$setting,version=r$version)]
    d
}
all <- lapply(seq_len(nrow(registry)),membership)
focus <- all[[which(registry$version=="p12ub_250823" & registry$setting=="Q15")]]
print(focus[, .N,by=.(included,lab,current)])

# 91j.2  Compare each setting with Q15 and with the laboratory report -------
# Recompute overlap on calls irrespective of sign. Then count disagreements
# among the shared calls, keeping sign reversals distinct from gains.
compare_calls <- function(tab,ref) {
    stopifnot(identical(tab$site,ref$site))
    now <- tab$current
    before <- ref$current
    lab <- tab$lab
    list(n_calls=sum(now!=0),n_up=sum(now>0),n_down=sum(now<0),
        calls_shared_with_ref=sum(now!=0 & before!=0),jaccard_vs_ref=jaccard(now,before),
        sign_disagree_vs_ref=sum(now*before<0),calls_shared_with_lab=sum(now!=0 & lab!=0),
        jaccard_vs_lab=jaccard(now,lab),sign_disagree_vs_lab=sum(now*lab<0),
        lost_vs_ref=sum(before!=0 & now==0),gained_vs_ref=sum(before==0 & now!=0),
        spearman_lfc_vs_ref=cor(tab$lfc,ref$lfc,method="spearman",use="complete.obs"),
        spearman_lfc_vs_labFold=cor(tab$lfc,tab$Fold,method="spearman",use="complete.obs"),
        median_abs_lfc_change_vs_ref=median(abs(tab$lfc-ref$lfc),na.rm=TRUE))
}
# Public H2AK119ub has only BED labels. Restrict to autosomes before
# comparing to them. These realignments lack original laboratory BAMs.
compare_labels <- function(tab,ref) {
    auto <- grepl("^chr[0-9]+$",tab$chrom)
    x <- tab$current[auto]
    y <- tab$lab[auto]
    list(n_calls_autosomal=sum(x!=0),n_up=sum(x>0),n_down=sum(x<0),
        lab_up_autosomal=sum(y>0),lab_down_autosomal=sum(y<0),
        agree_up=sum(x>0 & y>0),agree_down=sum(x<0 & y<0),jaccard_vs_lab=jaccard(x,y),
        sign_disagree_vs_lab=sum(x*y<0),jaccard_vs_Q15=jaccard(x,ref$current[auto]))
}
for (version in unique(registry$version)) {
    indices <- which(registry$version==version)
    data <- rbindlist(all[indices])
    write_precise(data,file.path(out,paste0(version,"_sites.tsv.gz")))
    reference <- if (endsWith(version,"x2")) "Q15x2" else if (version=="mecp2s48lab") "Q15LAB" else "Q15"
    base <- all[[indices[registry$setting[indices]==reference]]]
    compare <- if (version=="adultub_fullpeak") compare_labels else compare_calls
    summaries <- rbindlist(lapply(indices,function(i)
        as.data.table(c(list(setting=registry$setting[i]),compare(all[[i]],base)))))
    print(summaries[setting==reference])
    write_precise(summaries,file.path(out,paste0(version,".tsv")))
}

# 91j.3  Replace S48 only, then inspect the chromosome 8 block ---------------
# Check all directions, including unchanged nonsignificance, after the
# actual overlap recount. FDR differences use a floor only for logging.
s48 <- all[[which(registry$setting=="Q15LAB")]]
s48[,log10_q_gap:=abs(log10(pmax(1e-300,FDR))-log10(pmax(1e-300,q)))]
s48_summary <- s48[,.(matched=sum(lab==current),n=.N,calls=sum(current!=0),
              max_log10_q=max(log10_q_gap),fold_r=cor(lfc,Fold,method="spearman"))]
print(s48_summary)
write_precise(s48_summary,file.path(input,"s48_calls.tsv"))
id <- which(registry$run==registry$version & registry$run!="adultub_fullpeak" &
            registry$setting %in% c("Q0","Q15","Q30","Q15D"))
inside <- rbindlist(lapply(id,function(i)
    all[[i]][chrom=="chr8" & start>=30000000L & end<=43000000L,
             .(sites=.N,lab_calls=sum(lab!=0),lab_up=sum(lab>0),calls=sum(current!=0),up=sum(current>0)),
             by=.(version,setting)]))
print(inside)
write_precise(inside,file.path(input,"chr8_calls.tsv"))

# 91j.4  Which P12 sites change when MAPQ is ignored? -----------------------
# Preserve all coordinates and both signs. The historical "up" column
# reads the unfiltered coefficient even for sites lost under that model.
unfiltered <- all[[which(registry$version=="p12ub_250823" & registry$setting=="Q0")]]
frac <- fread(file.path(input,"site_fractions_p12ub_250823.tsv.gz"))
frac <- dcast(frac,site~genotype,value.var="frac_lt10")
unfiltered[,previous:=focus$current]
unfiltered[frac,on="site",`:=`(pct_low_ctrl=100*i.ctrl,pct_low_mut=100*i.mut)]
changed <- rbindlist(list(gained=unfiltered[current!=0 & previous==0],
                         lost=unfiltered[current==0 & previous!=0],
                         prior=unfiltered[previous!=0]),idcol="group")
distribution <- changed[,.(sites=.N,up_Q0=sum(lfc>0),up_Q15=sum(previous>0),
             Ctrl_pct=median(pct_low_ctrl,na.rm=TRUE),Mut_pct=median(pct_low_mut,na.rm=TRUE),
             block=sum(chrom=="chr8" & start>=30000000L & end<=43000000L)),by=group]
print(distribution)
write_precise(changed,file.path(input,"p12_switches.tsv.gz"))
write_precise(distribution,file.path(input,"p12_switch_summary.tsv"))
write_precise(changed[, .N,by=.(group,chrom)][order(group,-N)],file.path(input,"p12_switch_chromosomes.tsv"))
cat("Saved signed memberships and call comparisons in",out,"\n")
