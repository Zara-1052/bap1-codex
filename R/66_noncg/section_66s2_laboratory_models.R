# 66_noncg/section_66s2_laboratory_models.R
# How much variation in GST signal is associated uniquely with each predictor set?
# Unit  one interval with all control or change measurements
# Inputs  66s1 profile, 66q6 comparison on canonical chromosomes
# Outputs  66_noncg/tables/legacy62/{models,standardized,partition,variants,
#          residual_chromatin,residual_model,residual_band}.tsv
# Working directory  research/R. Rscript 66_noncg/section_66s2_laboratory_models.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy62"
signal <- readRDS(file.path(out,"peaks.rds"))
sets <- signal$models
d <- copy(signal$peaks)
restrictions <- fread("66_noncg/tables/legacy_models.tsv")
names_model <- c(CG = "CG only",chrom = "Chromatin only",full = "Full (CG + Chromatin)")
names_type <- c(binding = "Binding level", change = "Differential")

# 66s2.1  Reproduce the historical signal table's decimal handoff
# The uncached signal in 66s1 retains the complete input. Its TSV kept
# 15 significant figures before computing control levels and fitting.
# Rounded ratios can acquire new ties in rank correlations.
as_stored <- function(x) {
    i <- !is.na(x)
    x[i] <- as.numeric(sprintf("%.15g",x[i]))
    x
}
for (mark in c("mecp2","cg_mc","cg_hmc",sub("_log2fc$","",sets$change$chrom))) {
    field <- paste0(mark,"_ctrl")
    ctrl <- as_stored(d[[field]])
    level <- max(1e-6,quantile(ctrl[is.finite(ctrl) & ctrl > 0],.05))
    d[, (paste0(mark,"_ctrl_log")) := log2(ctrl + level)]
    ratio <- paste0(mark,"_log2fc")
    d[, (ratio) := as_stored(get(ratio))]
}
d[, Fold := as_stored(Fold)]
keep <- unique(c("Chr","Start","End","binding_valid","change_valid",unlist(sets,use.names = FALSE),"residual"))
saveRDS(d[, ..keep], file.path(out,"model_inputs.rds"))

# 66s2.2  Estimate one nested model and repeat across predictor sets
# Check the entire population for each fit. Ordinary least squares here
# measures in-sample association over an already selected set of loci.
fit_stats <- function(fit) {
    s <- summary(fit)
    test <- s$fstatistic
    data.table(n = nobs(fit),r_squared = s$r.squared,adj_r_squared = s$adj.r.squared,
               f_stat = unname(test[1]),f_p = pf(test[1],test[2],test[3],lower.tail = FALSE),
               aic = AIC(fit),bic = BIC(fit))
}
model <- lm(mecp2_ctrl_log ~ cg_mc_ctrl_log + cg_hmc_ctrl_log, data = d[binding_valid == TRUE])
print(fit_stats(model))
rows <- standardized <- variants <- list()
for (kind in names(sets)) {
    details <- sets[[kind]]
    target <- details$response
    data <- d[get(paste0(kind,"_valid"))]
    for (label in names(names_model)) {
        terms <- details[[label]]
        fit <- lm(reformulate(terms,target),data = data,na.action = na.fail)
        stopifnot(fit$rank == length(terms) + 1L)
        key <- paste(kind,label)
        rows[[key]] <- cbind(data.table(type = unname(names_type[kind]),model = unname(names_model[label])),
                             fit_stats(fit))
        # Restrict the offset population without changing the BigWig reader.
        restricted_target <- if (kind == "change") target else paste0(target,"_chr")
        restricted <- lm(reformulate(paste0(terms,"_chr"),restricted_target),data = data,na.action = na.fail)
        other <- if (label == "full") "both" else label
        details_kind <- kind
        direct <- restrictions[kind == details_kind & model == other]
        stopifnot(nrow(direct) == 1L)
        variants[[key]] <- data.table(kind,model = label,original = rows[[key]]$r_squared,
                                  canonical_offset = summary(restricted)$r.squared,direct = direct$R2)
    }
    # Standardize only the predictors. A coefficient is a response change
    # per sample SD of that predictor, conditional on the remaining marks.
    terms <- details$full
    data[, (terms) := lapply(.SD,function(v) as.numeric(scale(v))),.SDcols = terms]
    fit_z <- lm(reformulate(terms,target),data = data)
    s <- summary(fit_z)$coefficients[terms, ,drop = FALSE]
    ci <- confint(fit_z)[terms, ,drop = FALSE]
    coefficient <- data.table(predictor = terms,estimate = s[,1],se = s[,2],t_value = s[,3],p_value = s[,4],
                 ci_lo = ci[,1],ci_hi = ci[,2],mark_type = ifelse(startsWith(terms,"cg_"),"Methylation","Chromatin"))
    standardized[[kind]] <- coefficient[order(abs(estimate))]
}
stats <- rbindlist(rows)
variants <- rbindlist(variants)
variants[, `:=`(offset_change = canonical_offset - original,integration_change = direct - canonical_offset)]
print(stats)
print(variants,digits = 12)
write_precise(stats,file.path(out,"models.tsv"))
write_precise(variants,file.path(out,"variants.tsv"))
write_precise(rbindlist(standardized,idcol = "analysis"),file.path(out,"standardized.tsv"))

# 66s2.3  Reproduce the partition and identify the extra predictor
# In the change model, full minus 5mCG includes 5hmCG as well as chromatin.
# Separate the two consistent partitions by keeping 5hmCG in both CG sets
# or leaving it out of both. Neither calculation establishes a mechanism.
partition <- function(r, version, type) {
    cg <- r[1]
    marks <- r[2]
    full <- r[3]
    data.table(version,type,component = c("CG unique","Shared","Chromatin unique","Unexplained"),
               fraction = c(full - marks,cg + marks - full,full - cg,1 - full),
               R2_cg = cg,R2_chrom = marks,R2_full = full)
}
binding <- stats[type == "Binding level",r_squared]
change <- stats[type == "Differential",r_squared]
measured <- d[change_valid == TRUE]
two <- summary(lm(Fold ~ cg_mc_log2fc + cg_hmc_log2fc,data = measured))$r.squared
one <- summary(lm(reformulate(c(sets$change$CG,sets$change$chrom),"Fold"),data = measured))$r.squared
pieces <- rbind(partition(binding,"laboratory","Binding level"),partition(change,"laboratory","Differential"),
                partition(c(two,change[2:3]),"both_CG","Differential"),
                partition(c(change[1:2],one),"5mCG_only","Differential"))
stopifnot(all(abs(pieces[,sum(fraction),by = .(type,version)]$V1 - 1) < 1e-14))
print(pieces[type == "Differential"])
write_precise(pieces,file.path(out,"partition.tsv"))

# 66s2.4  Test associations with residual GST after adjusting only for 5mCG
# The original 56 table transferred the residual at 15 significant digits.
# These tests fit every measured interval, including nonsignificant ones.
fields <- sets$change$chrom
measured[, residual := as.numeric(sprintf("%.15g",residual))]
test <- lm(reformulate(fields,"residual"),data = measured,na.action = na.fail)
write_precise(fit_stats(test),file.path(out,"residual_model.tsv"))
association <- rbindlist(lapply(fields,function(label) {
    test <- cor.test(measured$residual,measured[[label]],method = "spearman",exact = FALSE)
    data.table(mark = label,rho = unname(test$estimate),p_value = test$p.value)
}))
print(association)
write_precise(association,file.path(out,"residual_chromatin.tsv"))
uncached <- signal$peaks[change_valid == TRUE]
impact <- rbindlist(lapply(fields,function(label) {
    a <- uncached[[label]]
    b <- measured[[label]]
    data.table(mark = label, changed = sum(a != b),
               new_ties = sum(duplicated(b)) - sum(duplicated(a)), rank_changes = sum(rank(a) != rank(b)),
               before = cor(a,measured$residual,method = "spearman"),
               after = cor(b,measured$residual,method = "spearman"))
}))
write_precise(impact,file.path(out,"decimal_impact.tsv"))
fit <- lm(residual ~ k27me3_log2fc,data = measured)
grid <- data.frame(k27me3_log2fc = seq(min(measured$k27me3_log2fc),max(measured$k27me3_log2fc),length.out = 80L))
line <- cbind(grid,predict(fit,newdata = grid,interval = "confidence"))
write_precise(line,file.path(out,"residual_band.tsv"))
cat("Saved model, partition, coefficients and signal checks in",out,"\n")
