# Rscript verification/contacts/check_66rst_plots.R
# Verify the historical plotting rows, quartile controls, regression
# bands, residual signs, state fills, and separate group denominators.
# Allow 1e-11 absolute for nominal fits and serialized estimates. The
# inherited Cd47 residual difference is recorded in 66r1.tsv.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
a <- file.path(out,"legacy58")
b <- file.path(out,"legacy62")
c <- file.path(out,"legacy86")
lab <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
signal <- as.data.table(read.delim(file.path(lab,"57_ecker_peak_signal.tsv")))
keys <- c("chr","start","end")
observed <- fread(file.path(a,"plot_signal.tsv.gz"))
checks <- list()
for (name in c("pooled","gains")) {
    use <- if (name == "gains") signal$mecp2_class == "MeCP2 Up" else signal$mecp2_class != "Not Significant"
    valid <- signal[use & is.finite(ecker_ch) & is.finite(residual)]
    x <- observed[population == name]
    checks[[name]] <- check_columns(x,valid,paste("scatter",name),keys,
                  fields = c("ecker_ch","mecp2_class","peak_group","residual"),tolerance = 1e-11)
    # OLS predicted mean and SE by the scalar regression formula.
    d <- fread(file.path(a,"plot_bands.tsv.gz"))[population == name]
    mu <- mean(valid$ecker_ch)
    beta <- cov(valid$ecker_ch,valid$residual) / var(valid$ecker_ch)
    fit <- mean(valid$residual)+beta*(d$ecker_ch-mu)
    e <- valid$residual - mean(valid$residual) - beta*(valid$ecker_ch-mu)
    width <- qt(.975,nrow(valid)-2L)*sqrt(sum(e^2)/(nrow(valid)-2L)*
                   (1/nrow(valid)+(d$ecker_ch-mu)^2/sum((valid$ecker_ch-mu)^2)))
    checks[[paste0(name,"_band")]] <- check_columns(d,data.table(fit,lwr = fit-width,upr = fit+width),
                      paste("OLS band",name),tolerance = 1e-11)
}
loess <- fread(file.path(a,"plot_bands.tsv.gz"))[population == "loess"]
stopifnot(nrow(loess) == 80L,all(loess$upr >= loess$fit),all(loess$lwr <= loess$fit))
# Recompute the local fit from the historical 15-digit measurement table.
z <- signal[mecp2_class == "MeCP2 Up" & is.finite(ecker_ch) & is.finite(residual)]
z <- as.data.table(merge(as.data.frame(z),as.data.frame(z[,..keys]),by = keys))
fit <- stats::loess(residual ~ ecker_ch,data = z,span = .75)
prediction <- predict(fit,newdata = loess,se = TRUE)
half <- qt(.975,prediction$df)*prediction$se.fit
checks$local <- check_columns(loess,data.table(fit = prediction$fit,lwr = prediction$fit-half,
                 upr = prediction$fit+half),"loess",tolerance = 1e-11)
three <- signal[is.finite(ecker_ch)]
set.seed(42L)
test <- three[c(which(three$mecp2_class != "Not Significant"),sample(which(three$mecp2_class == "Not Significant"),10000L))]
checks$sample <- check_columns(fread(file.path(a,"three_groups.tsv.gz")),test,"57e selected rows",
                    fields = c(keys,"mecp2_class","ecker_ch"),tolerance = 1e-12,exact = keys)
plots <- fread(file.path(a,"plot_levels.tsv.gz"))
for (field_id in unique(plots$field)) {
    earlier <- z[,.(chr,start,end,peak_group,signal = get(field_id))]
    checks[[field_id]] <- check_columns(plots[field == field_id],earlier,field_id,keys,tolerance = 1e-12)
}
d <- fread(file.path(b,"plot_residuals.tsv.gz"))
center <- fread(file.path(b,"residual_band.tsv"))
direct <- lm(residual ~ k27me3_log2fc,data = d)
expected <- as.data.table(predict(direct,newdata = center,interval = "confidence"))
checks$k27 <- check_columns(center,expected,"62f interval",tolerance = 1e-11)
states <- fread(file.path(b,"plot_states.tsv"))
prior <- fread(file.path(lab,"62_chromatin_state_r2.tsv"))
wide <- melt(prior,id.vars = c("chromatin_state","n"),measure.vars = c("r2_cg_only","r2_full"),
             variable.name = "model",value.name = "r2")
checks$states <- check_columns(states,wide,"62e bars",c("model","chromatin_state"),tolerance = 1e-11,exact = "n")
# Verify the earlier 86 figure from its source tables, including the
# difference between a finite signal and both arms above the offset.
data <- readRDS(file.path(c,"plot_data.rds"))
gene <- fread(file.path(lab,"59_quadrant_master.tsv"))[is.finite(gb_log2fc)]
gene[,weighted_status := fcase(mecp2_nearest_fdr < .05 & mecp2_mean_fold > 0,"MeCP2 Up",
            mecp2_nearest_fdr < .05 & mecp2_mean_fold < 0,"MeCP2 Down",default = "Not Significant")]
labels <- c("gene","gb_log2fc","weighted_status","gb_signal_class")
checks$violin <- check_columns(data$violin,gene,"86c population","gene",fields = labels)
wrong <- data$violin[any_gain_without_mc == TRUE,.(gene,gb_log2fc,weighted_status)]
stopifnot(nrow(wrong) == 356L,all(wrong$weighted_status == "Not Significant"))
profiles <- fread(file.path(lab,"60_mecp2_status_stats.tsv"))[mark != "k119ub_db"]
profiles[, se := abs(mean / ttest_t)]
profiles[, `:=`(ci_lo = mean-1.96*se,ci_hi = mean+1.96*se,sig = fifelse(wilcox_q < .05,"*","ns"))]
data$profile[, group := as.character(group)]
checks$means <- check_columns(data$profile,profiles,"86d means and intervals",c("mark","group"),
                fields = c("n","mean","se","ci_lo","ci_hi","sig"),tolerance = 1e-11,exact = "n")
units <- fread(file.path(c,"profile_units.tsv"))
stopifnot(all(units[mark %in% c("mc","hmc"),multiplier] == 100),all(units[!mark %in% c("mc","hmc"),multiplier] == 1),
        all(abs(units$se-units$sd/sqrt(units$n)) < 1e-11))
write_comparisons(checks,"66rst_plots.tsv")
