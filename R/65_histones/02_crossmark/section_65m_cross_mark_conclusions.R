# 65_histones/02_crossmark/section_65m_cross_mark_conclusions.R
# Where do H3K27me3 gains and accessibility losses coincide with
# H3K27ac losses, and which marginal changes survive recentering?
# Unit    One shared peak across two tests, or one panel and scale.
# Inputs  65i laboratory statistics, 65j2 crossed fits and 65j3 bulk fits.
# Outputs 65_histones/02_crossmark/tables/{call_comparison,colocation,
#         colocation_changes}.tsv and colocation_pairs.tsv.gz.
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65m_cross_mark_conclusions.R

source("65_histones/02_crossmark/mark_models.R")
folder <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(folder,"panels.tsv"))
lab <- read.delim(file.path(folder,"lab_summary.tsv"))
claims <- c("4C/S7B H3K27me3 in ctrl H3K27ac peaks","4H/S7D H3K27ac in ctrl H3K27me3 peaks",
            "S6G ATAC in ctrl H3K27ac peaks","S6I ATAC in ctrl H3K27me3 peaks",
            "control: H3K27ac in own peaks","control: H3K27me3 in own peaks")
names(claims) <- panels$analysis

# 1. Summarize the six comparisons. Report significant gains/losses
# as two counts, with the denominator of tested rows alongside them.
# Bulk medians refer to all autosomal tests, including nonsignificant sites.
panel_calls <- function(name,coordinate) {
  report <- lab[lab$table==name,]
  read_fit <- function(q,file) {
    path <- file.path(folder,"models",paste(coordinate,q,sep="_"),name,file)
    read.delim(path,check.names=FALSE)
  }
  all <- read_fit("q0","factorial.tsv")
  high <- read_fit("q15","factorial.tsv")
  bulk <- read_fit("q15","bulk.tsv")
  quiet <- if (coordinate=="lab") "E_quiet_" else "E_quiet_bed_"
  reference <- all[all$arm=="D_full_g",]
  key <- function(d,arm) {
    selected <- d[d$arm==arm,]
    if (!nrow(selected)) return(NA_character_)
    stopifnot(nrow(selected)==1)
    paste(selected$up,selected$down,sep="/")
  }
  row <- data.frame(coordinate,analysis=name,claim=unname(claims[name]),
    lab_all_chr=paste(report$up_FDR05,report$down_FDR05,sep="/"),
    lab_autosomes=paste(reference$lab_up,reference$lab_down,sep="/"),
    n_tested=reference$n_tested)
  for (arm in union(all$arm,"E_anchor_dg")) row[[paste0("q0:",arm)]] <- key(all,arm)
  row[["q15:D_full_g"]] <- key(high,"D_full_g")
  row[["q15:E_quiet_g"]] <- key(bulk,paste0(quiet,"g"))
  row[["q15:E_quiet_dg"]] <- key(bulk,paste0(quiet,"dg"))
  row$depth_median_logFC <- reference$median_logFC
  row$depth_frac_pos <- reference$frac_logFC_pos
  row$quiet_dg_median_logFC <- bulk$median_logFC[bulk$arm==paste0(quiet,"dg")]
  row$tmm_offset_vs_depth <- all$norm_offset_vs_full[all$arm=="E_tmm_g"]
  row
}
comparisons <- rbind(do.call(rbind,lapply(panels$analysis,panel_calls,coordinate="lab")),
                     do.call(rbind,lapply(panels$analysis,panel_calls,coordinate="bed")))
print(comparisons[c("coordinate","analysis","lab_autosomes","q0:D_full_g","q15:E_quiet_dg",
                    "depth_median_logFC","depth_frac_pos")])
write_precise(comparisons,file.path(folder,"call_comparison.tsv"))

# 2. This post hoc exercise was originally done from rounded per-peak
# files. Compare the original four-place display to full precision.
# No row with an untested partner can enter a class-specific denominator.
site_calls <- function(name,coordinate) {
  path <- file.path(folder,"models",paste0(coordinate,"_q0"),name)
  x <- readRDS(file.path(path,"input.rds"))
  tests <- readRDS(file.path(path,"factorial.rds"))
  lab <- x$lab
  result <- list(lab=data.frame(peak_id=lab$peak_id,arm="lab",
            stored=ifelse(lab$FDR<.05,sign(lab$Fold),0),
            precise=ifelse(lab$FDR<.05,sign(lab$Fold),0)))
  for (arm in c("D_full_g","E_tmm_dg","E_bg_dg")) {
    d <- calls(tests[[arm]])
    result[[arm]] <- data.frame(peak_id=lab$peak_id,arm,
        stored=ifelse(signif(d$FDR,4)<.05,sign(round(d$logFC,4)),0),
        precise=ifelse(d$FDR<.05,sign(d$logFC),0))
  }
  do.call(rbind,result)
}
pair_calls <- function(other,coordinate) {
  ac <- site_calls("K27ac_inK27ac",coordinate)
  second <- site_calls(other,coordinate)
  joined <- merge(ac,second,by=c("arm","peak_id"),all=TRUE,suffixes=c("_ac","_other"))
  joined$both <- complete.cases(joined[c("precise_ac","precise_other")])
  joined$other <- other
  joined$coordinate <- coordinate
  joined
}
four_c <- pair_calls("K27me3_inK27ac","lab")
print(with(four_c,table(arm,both)))
pairs <- rbind(four_c,pair_calls("ATAC_inK27ac","lab"),
               pair_calls("K27me3_inK27ac","bed"),pair_calls("ATAC_inK27ac","bed"))
write_precise(pairs,file.path(folder,"colocation_pairs.tsv.gz"))
changed <- subset(pairs,both & (stored_ac!=precise_ac | stored_other!=precise_other))
write_precise(changed,file.path(folder,"colocation_changes.tsv"))

# 3. Count each H3K27ac class, even when none of its partners changed.
# The three categories partition only the shared rows in the pair.
shared <- subset(pairs,both)
classify <- function(d,precision) {
  ac <- d[[paste0(precision,"_ac")]]
  partner <- d[[paste0(precision,"_other")]]
  groups <- factor(ac,levels=c(-1,0,1),labels=c("H3K27ac down","H3K27ac n.s.","H3K27ac up"))
  n <- as.numeric(table(groups))
  up <- as.numeric(table(groups[partner>0]))
  down <- as.numeric(table(groups[partner<0]))
  data.frame(coordinate=d$coordinate[1],other=d$other[1],arm=d$arm[1],precision,
      h3k27ac_class=levels(groups),n,other_up=up,other_down=down,frac_up=up/n,frac_down=down/n)
}
panel_groups <- split(shared,shared[c("coordinate","other","arm")])
location <- do.call(rbind,lapply(panel_groups,function(group)
              rbind(classify(group,"stored"),classify(group,"precise"))))
print(subset(location,coordinate=="lab" & precision=="precise" & other=="K27me3_inK27ac"))
write_precise(location,file.path(folder,"colocation.tsv"))
cat("Stored values and full precision change",nrow(changed),"paired rows. Saved in",folder,"\n")
