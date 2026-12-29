# 28_redteam/section_28r07_digestion_pairs.R
# Can a digestion difference account for the gradient within a date?
# Unit    each same-date mutant and control H2AK119ub library pair
# Inputs  28r04 displayed and exact lengths, 28r05 count panel, 28r06 body effects
# Outputs 28_redteam/tables/claim2_library_pairs.tsv, exact_pairs.tsv, pair_gradients.tsv and date trends
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r07_digestion_pairs.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
out <- "28_redteam/tables"
panel <- readRDS(file.path(out,"element_panel.rds"))
d <- panel$elements
histogram <- fread(file.path(out,"claim2_fragment_length_by_library.tsv"),colClasses=list(character="date"))
exact <- fread(file.path(out,"exact_lengths.tsv"),colClasses=list(character="date"))
stopifnot(identical(histogram$srr,panel$samples$srr),identical(exact$srr,histogram$srr))

# 28r07.1  Repeat each mutant with every contemporaneous control ----
# The last two dates each have four overlapping pair comparisons. Reuse
# makes these descriptive, with no independent ten-pair standard error.
ub <- panel$samples[mark==marks["ub"]]
mutant <- ub[genotype=="mut",.(date,mut=public_name,i=match(srr,panel$samples$srr))]
control <- ub[genotype=="ctrl",.(date,ctrl=public_name,j=match(srr,panel$samples$srr))]
pairs <- merge(mutant,control,by="date",allow.cartesian=TRUE)
pairs[,d_sub:=histogram$sub[i]-histogram$sub[j]]
print(pairs)

# 28r07.2  Sum library shares over all elements and the extreme deciles ----
pair_contrasts <- function(i,j,region,denominator) {
  mu <- panel$counts[[region]][,i]/panel$samples[[denominator]][i]
  ct <- panel$counts[[region]][,j]/panel$samples[[denominator]][j]
  ratio <- function(rows) log2(sum(mu[rows])/sum(ct[rows]))
  list(ratio(seq_along(mu)),ratio(d$ac_density_decile==10)-ratio(d$ac_density_decile==1))
}
pairs[,c("all_elements_all","top_minus_bottom_all"):=pair_contrasts(i,j,"body_all","readable_all"),by=.(i,j)]
pairs[,c("all_elements_mono","top_minus_bottom_mono"):=pair_contrasts(i,j,"body_mono","readable_mono"),by=.(i,j)]
displayed <- pairs[,!c("i","j")]
updated <- copy(displayed)
updated[,d_sub:=exact$sub[pairs$i]-exact$sub[pairs$j]]
print(displayed[which.min(abs(d_sub))])
write_precise(displayed,file.path(out,"claim2_library_pairs.tsv"))
write_precise(updated,file.path(out,"exact_pairs.tsv"))

# 28r07.3  Estimate where the fitted line crosses equal digestion ----
# The sub fraction does not move when the length-250 bin is split.
# The only predictor difference comes from the four-decimal handoff.
line_at_zero <- function(x) {
  columns <- grep("^(all_elements|top_minus)",names(x),value=TRUE)
  rbindlist(lapply(columns,function(field) {
    fit <- lm(x[[field]]~x$d_sub)
    data.table(measure=field,r=cor(x$d_sub,x[[field]]),intercept=coef(fit)[1],slope=coef(fit)[2])
  }))
}
lines <- rbindlist(list(displayed=line_at_zero(displayed),exact=line_at_zero(updated)),idcol="fractions")
print(lines)
write_precise(lines,file.path(out,"pair_gradients.tsv"))

# 28r07.4  Test the wording about monotone changes on every date ----
# Rising end to end is a weaker criterion than a rise at every step.
series <- fread(file.path(out,"claim2_decile_effects.tsv"))[
  table=="H2AK119ubLate by control ac_density decile"][order(decile)]
profiles <- melt(series,id.vars="decile",measure.vars=paste0("body_all_",sort(unique(ub$date))),
                 variable.name="date",value.name="log2_ratio",variable.factor=FALSE)
profiles[,date:=sub("body_all_","",date)]
profiles[,change:=log2_ratio-shift(log2_ratio),by=date]
print(profiles[change<=0])
write_precise(profiles,file.path(out,"date_increments.tsv"))
day_gap <- fread(file.path(out,"date_digestion.tsv"),colClasses=list(character="date"))
summed <- pooled_shares(panel,d$id,marks["ub"])
shift_by_day <- summed[,.(pooled_log2=log2(share[genotype=="mut"]/share[genotype=="ctrl"])),by=date]
day_comparison <- merge(day_gap[measurement=="exact"],shift_by_day,by="date")
print(day_comparison)
cat("Descriptive date correlation",cor(day_comparison$pooled_log2,day_comparison$sub_diff_mut_minus_ctrl),"\n")
write_precise(day_comparison,file.path(out,"date_gains.tsv"))
cat("Saved same-date contrasts under",out,"\n")
