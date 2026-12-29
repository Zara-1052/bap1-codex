# 84_spatial_recount/section_84f_four_arm_fit.R
# Can the four response groups be brought to the same control profile
# by solving the balance equations directly?
# Unit: one peak selected in a single rotation and held DNA fold.
# Inputs: 81d DNA profiles, 82a date roles and 84d–e sites and signals.
# Outputs: 84_spatial_recount/tables/{design_first.rds,newton_first.tsv,
#          means_first.tsv,weights_first.tsv}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84f_four_arm_fit.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/neutral_design.R")
source("84_spatial_recount/newton_balance.R")
peaks <- read_support()
dna <- element_dna(peaks)
signal <- readRDS(file.path(audit_tables,"signal.rds"))
groups <- nomination_frames()
rotation <- read_rotations()[1, ]
fold <- 0L
arms <- c("neither","U","A","both")

# 1. Inspect calibration controls at the selected peaks. Use the first
# female and male controls at each age here. Their partners supply
# the outcomes later. The sample suffix is independent of mark dates.
frame <- groups[[paste(rotation$split,"depth","group")]]
baseline <- baseline_features(peaks,dna,signal,fold)
control <- add_calibration(baseline,signal,rotation)
design <- control[frame$row+1L, ]
print(rotation)
print(head(data.frame(frame,design[c("core_early_T","core_adult_T","core_adult_H","ub_full","ac_full")])))
saveRDS(data.frame(frame,design),file.path(audit_tables,"design_first.rds"))

# 2. Each response group can tilt its mass toward similar controls.
# The three orthogonal contrasts let us move four means and avoid
# an arbitrary reference group. The penalty on the tilt is 0.003.
H <- helmert_rows(length(arms))
print(H)
stopifnot(max(abs(rowSums(H)))<1e-12,max(abs(tcrossprod(H)-diag(3)))<1e-12)
fit <- newton_balance(design,frame$group,arms,ridge=.003)
print(fit$path)
weights <- mutate(frame,w=fit$w)
print(weights %>% group_by(group) %>% summarise(n=n(),effective=1/sum(w^2),largest=max(w),.groups="drop"))
print(head(arrange(weights,desc(w))))

# 3. Compare the measured control means before and after matching.
# Remaining imbalance is allowed. Check its size on each feature.
means <- bind_rows(lapply(arms,function(label) {
  i <- weights$group==label
  x <- as.matrix(design[i, ])
  data.frame(group=label,term=names(design),unweighted=colMeans(x),
             matched=colSums(x*weights$w[i]),spread=fit$spread,row.names=NULL)
}))
gaps <- means %>% group_by(term) %>% summarise(gap=diff(range(matched))/ifelse(first(spread)<1e-7,1,first(spread)),
                                               .groups="drop") %>% arrange(desc(gap))
print(head(gaps))
write_precise(fit$path,file.path(audit_tables,"newton_first.tsv"))
write_precise(weights,file.path(audit_tables,"weights_first.tsv"))
write_precise(means,file.path(audit_tables,"means_first.tsv"))
cat(nrow(design),"peaks and",ncol(design),"control measurements in",audit_tables,"\n")
