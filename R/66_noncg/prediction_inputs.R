# 66_noncg/prediction_inputs.R
# The same columns and folds feed linear models, histogram trees and
# sensitivity analyses. Feature names match the historical panel release.
source("66_noncg/feature_tables.R")
source("66_noncg/pilot_measurements.R")
gst_targets <- c("adult_gst_log","adult_gst_diff","adult_gst_250724_log","adult_gst_250917_log",
                 "adult_gst_260404_log","P12_gst_log","P13_gst_log")
cg_terms <- c("adult_mCG_diff","adult_hCG_diff","adult_mCG_mid","adult_hCG_mid")
cg_density <- paste0(cg_terms, "_perkb")
cg_changes <- cg_density[1:2]
mark_changes <- paste0("adult_", pilot_histones, "_log")
mark_levels <- paste0("adult_", pilot_histones, "_mid")
paired_columns <- function(age, labels) {
    as.vector(rbind(paste0(age,"_",labels,"_log"), paste0(age,"_",labels,"_mid")))
}
added_marks <- c(paired_columns("adult",pilot_additional),paired_columns("P12",c("ub","ac","me3")))
sequence_terms <- c("GCpct","GC2","cg_perkb","cg_saturation","cg_observed","gene_overlaps",
                  "logwidth","cg_ref_present",paste0("perkb_",setdiff(context_names,"CTT")))
noncg_contexts <- c("CA","CAC","CTC","CC","CAother","CH")

# Read the same stored measurements for every predictor comparison. Per
# kb is the change in the expected number of modified sites per kilobase.
predictor_panel <- function(mark) {
    fields <- c("chr","start","end","width","row","feature","group","signal_ok","core_cre","Fold","FDR",
        "nref","ncg","GCpct","n_N","cg_coverage","overlap_GST401","overlap_GST401_up","overlap_GST401_down",
        "overlap_GSTbroad","overlap_gene","fold5","nref_200","cg_mc_log2fc","residual","pc1_ctrl","pc1_diff",
        gst_targets, cg_terms, mark_changes, mark_levels, added_marks, paste0("n_",pilot_predictors))
    for (method in pilot_methods) for (label in pilot_predictors) {
        suffix <- c("min","mean_n","diff","mid","pooldiff")
        if (label %in% noncg_contexts) suffix <- c(suffix,pilot_mice)
        fields <- c(fields, paste(method,label,suffix,sep = "_"))
    }
    d <- read_features(mark,fields)
    d[, chrom := as.integer(sub("^chr", "", chr))]
    d[, target := if (mark %in% c("GST401","GSTbroad")) Fold else adult_gst_log]
    d[, `:=`(cg_perkb = nref * 1000 / width, cg_ref_present = as.integer(nref > 0),
             logwidth = log(width), gene_overlaps = log1p(overlap_gene), GC2 = float32(float32(GCpct - 40)^2),
             cg_observed = fifelse(is.na(cg_coverage), 0, cg_coverage),
             adult_modCG_diff = float32(adult_mCG_diff + adult_hCG_diff))]
    d[, cg_saturation := log1p(cg_perkb)]
    for (field in c(cg_terms, "adult_modCG_diff")) {
        # Only a known absence of reference CpGs implies zero modified
        # CpGs per kb. Missing measurements at a real CpG remain missing.
        d[, (paste0(field,"_perkb")) := fifelse(nref == 0, 0, get(field) * cg_perkb / 100)]
    }
    for (label in context_names) {
        d[, (paste0("perkb_",label)) := get(paste0("n_",label)) * 1000 / width]
    }
    for (method in pilot_methods) for (label in noncg_contexts) {
        key <- paste(method, label, sep = "_")
        sites <- d[[paste0("n_",label)]]
        for (term in c("diff","mid")) {
            value <- paste(key,term,sep = "_")
            d[, (paste0(value,"_perkb")) := get(value) * sites * 10 / width]
        }
        x <- d[,paste(key,pilot_mice,sep = "_"),with = FALSE]
        # Two contrasts within genotypes test whether any four-mouse
        # signal could appear useful. Preserve float32 operation order.
        first <- float32(x[[2]] - x[[1]])
        d[, (paste0(key,"_control")) := float32(float32(first + x[[4]]) - x[[3]]) / 2]
        d[, (paste0(key,"_control2")) := float32(float32(first - x[[4]]) + x[[3]]) / 2]
        d[, (paste0(key,"_assayed")) := get(paste0(key,"_mean_n")) / ifelse(sites == 0L, NA_real_, sites)]
    }
    stopifnot(all(d$fold5 == (d$chrom - 1L) %% 5L))
    d
}

# Tile eligibility is a per-library observation requirement. Short
# intervals only need a CA call in each library. Additional unavailable
# predictors are handled by the individual model family.
prediction_eligible <- function(d, mark, method) {
    eligible <- d$signal_ok & is.finite(d$target)
    ca <- d[[paste0(method,"_CA_min")]]
    if (mark == "tile") {
        cac <- d[[paste0(method, "_CAC_min")]]
        cc <- d[[paste0(method, "_CC_min")]]
        threshold <- if (method == "emseq") c(50,25,25) else c(10,5,5)
        eligible <- eligible & d$width == 10000L & d$ncg >= 10L & 10*d$ncg >= 7*d$nref &
                       ca >= threshold[1] & cac >= threshold[2] & cc >= threshold[3]
    } else {
        eligible <- eligible & (d$nref == 0L | d$ncg > 0L) & ca >= 1L
    }
    !is.na(eligible) & eligible
}
comparison_population <- function(d, label) {
    switch(label, all = rep(TRUE, nrow(d)),
        no_diff_GST = d$overlap_GST401_up + d$overlap_GST401_down == 0,
        no_GST = d$overlap_GST401 == 0 & d$overlap_GSTbroad == 0,
        genic = d$overlap_gene > 0L, outside = d$overlap_gene == 0L,
        midGC = d$GCpct >= 35 & d$GCpct <= 45,
        highCG = d$nref > 100L, lowCG = d$nref < 50L,
        EMbalanced = d$emseq_CA_min >= 200L & d$emseq_CAC_min >= 50L,
        no_Ub_change = abs(d$adult_ub_log) < float32(.1),
        detectable = abs(d$adult_gst_log) > float32(.1),
        stop("Unknown comparison population ", label))
}

# The coverage panel has fewer requirements than the primary panel.
# Neither is an extra replicate of the other. The reverse models have
# a non-CG response, so all GST terms are explicit predictors there.
prediction_models <- function(method, kind) {
    values <- function(label) paste(method,label,c("diff","mid","diff_perkb","mid_perkb"),sep = "_")
    ca <- values("CA")
    cac <- values("CAC")
    cc <- values("CC")
    ctc <- values("CTC")
    seq <- c(sequence_terms,paste(method,c("CA","CC"),"assayed",sep = "_"))
    rich <- c(seq,cg_density,mark_changes,mark_levels)
    extended <- c(rich,added_marks)
    no_ub <- rich[!startsWith(rich,"adult_ub_")]
    no_cg <- c(seq,mark_changes,mark_levels)
    original <- c(mark_changes,cg_changes)
    if (kind == "reverse") return(list(CG = cg_changes, mc_only = cg_changes[1],
        totalCG = "adult_modCG_diff_perkb", GST = "adult_gst_log", Ub = "adult_ub_log", Hist = mark_changes,
        rich = rich, rich_GST = c(rich,"adult_gst_log"), extended = extended, extended_GST = c(extended,"adult_gst_log")))
    if (kind == "motifs") {
        spec <- list(rich = rich)
        for (label in c(context_names, "CA","CH","CY","CAother")) {
            spec[[paste0("rich_",label)]] <- c(rich, paste(method,label,"diff",sep = "_"))
        }
        spec$rich_all <- c(rich,paste(method,context_names,"diff",sep = "_"))
        spec$rich_exceptCAC <- c(rich,paste(method,setdiff(context_names,"CAC"),"diff",sep = "_"))
        return(spec)
    }
    base <- list(seq = seq, mc_only = cg_changes[1], CG = cg_changes, Ub = "adult_ub_log",
        Hist = mark_changes, CA = ca[1], ChromCG = original, ChromCG_CA = c(original, ca[1]), rich = rich,
        rich_CA = c(rich, ca), rich_CA_null1 = c(rich, paste0(method,"_CA_control")),
        rich_CA_null2 = c(rich, paste0(method,"_CA_control2")),
        extended = extended, extended_CA = c(extended,ca))
    if (kind == "coverage") return(base)
    stopifnot(kind == "primary")
    c(base,list(CAC = cac[1], CTC = ctc[1], CC = cc[1], ChromCG_CAC = c(original,cac[1]),
        ChromCG_CA_CAC = c(original,ca[1],cac[1]), rich_CAC = c(rich,cac),
        rich_CA_CAC = c(rich,ca,cac), rich_CTC = c(rich,ctc), rich_CC = c(rich,cc),
        rich_CA_noUb = c(no_ub,ca), rich_noUb = no_ub, rich_noCG = no_cg,
        rich_CA_noCG = c(no_cg, ca), extended_CA_CAC = c(extended, ca, cac)))
}
prediction_comparisons <- function(kind) {
    if (kind == "reverse") return(data.table(smaller = c("rich","extended","mc_only"),
                                        larger = c("rich_GST","extended_GST","totalCG")))
    if (kind == "motifs") {
        labels <- paste0("rich_", c(context_names,"CA","CH","CY","CAother","all"))
        return(data.table(smaller = c(rep("rich",length(labels)), "rich_exceptCAC"), larger = c(labels,"rich_all")))
    }
    simple <- data.table(smaller = c("Hist","ChromCG","rich","rich","rich","extended"),
                         larger = c("ChromCG","ChromCG_CA","rich_CA","rich_CA_null1","rich_CA_null2","extended_CA"))
    if (kind == "coverage") return(simple)
    rbind(simple,data.table(
         smaller = c("ChromCG","rich","rich","rich","rich_CA","rich_CAC","rich_CA_noUb",
                     "rich_noUb","rich_noCG","rich_CA_noCG","extended_CA"),
         larger = c("ChromCG_CAC","rich_CAC","rich_CTC","rich_CC","rich_CA_CAC","rich_CA_CAC",
                    "rich_CA","rich","rich","rich_CA","extended_CA_CAC")))
}
