# 94_scale_review/section_94n09_background_and_signal.R
# Does an epitope increase imply more reads per genome in the called losses?
# Unit    A four-date mean share contrasted with a specified total, or an
#         individual library under an explicit signal-plus-background model.
# Inputs  94n07 share estimates and control territory, 28v E. coli intervals.
# Outputs 94_scale_review/tables/{ratio_units.tsv,epitope_to_total.tsv,
#         background_boundary.tsv,observed_class_mixture.tsv,model_terms.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n09_background_and_signal.R

source("94_scale_review/scale_inputs.R")
means <- read_scale("reference_changes.tsv")
spike <- subset(read_scale("contrasts.tsv","28_spike/tables/expansion"),mark=="H2AK119ub" & unit=="date")
folds <- c(1.5,2,3)
fractions <- c(0,.2,.4,.5,.6)

# 1. Keep measurements, rounded inputs and assumptions separate.
# A 25% interval on a blot is a hypothetical range. The E. coli
# numbers concern recovered material in the reaction.
ratios <- data.frame(source=c(rep("E. coli, rounded",3),rep("E. coli, original",3),
          rep("hypothetical blot",2),"reported lab offset",rep("ESC example",3)),
       value=c(rep(c("low","estimate","high"),2),"low","high","estimate",paste0(folds,"x")),
       ratio=c(.95,1.17,1.44,spike$ratio_lo,spike$ratio,spike$ratio_hi,.75,1.25,2^(-.276),folds))
ratios$log2 <- log2(ratios$ratio)
ratios$percent_change <- 100*(ratios$ratio-1)
print(ratios)
save_scale(ratios,"ratio_units.tsv")

# 2. Suppose a fraction b of control fragments comes from background.
# If background per genome and capture efficiency are stable, multiplying
# the targeted epitope by F changes the total by F(1-b)+b.
grid <- expand.grid(b=fractions,F=folds,KEEP.OUT.ATTRS=FALSE)
grid$ratio <- with(grid,F*(1-b)+b)
grid$x <- log2(grid$ratio)
print(grid)
save_scale(grid,"epitope_to_total.tsv")
losses <- subset(means,field=="ov_down")
example <- subset(losses,version=="historical")
cat("At a 1.5-fold epitope rise and 50% background the loss-class change is",
    example$mean_share+log2(1.5*.5+.5),"log2 reads per genome\n")

# 3. Solve for the background fraction where the total would be large
# enough to compensate exactly for the observed loss of library share.
boundary <- outcomes <- list()
for (j in seq_len(nrow(losses))) {
  s <- losses$mean_share[j]
  version <- losses$version[j]
  boundary[[j]] <- data.frame(version,F=folds,share=s,x_needed=-s,
         ratio_needed=2^(-s),largest_b=(folds-2^(-s))/(folds-1))
  outcomes[[j]] <- data.frame(version,grid,loss_share=s,loss_total=s+grid$x,
         falling=s+grid$x<0)
}
limit <- do.call(rbind,boundary)
results <- do.call(rbind,outcomes)
print(limit)
print(subset(results,version=="both"))
save_scale(limit,"background_boundary.tsv")
save_scale(results,"observed_class_mixture.tsv")

# 4. Separate scale cancellation from epitope identification.
# For class r, R_r = k*G*(e*m_r + beta*g_r), where G is genomes,
# k is recovery, e is the response to a unit of epitope and
# g_r is the background distribution. Normalize G, k and e to one
# in the control. Its observed composition fixes the expected reads,
# but cannot separate the targeted and untargeted components.
# The example below gives background the shape of readable territory.
cells <- read_scale("pooled_locations.tsv",ub)
bases <- read_scale("territory.tsv",ub)
ctrl <- aggregate(n~cls,subset(cells,genotype=="ctrl"),sum)
territory <- aggregate(bins~cls,subset(bases,cls!="unreadable"),sum)
joint <- merge(ctrl,territory,by="cls",all=TRUE)
stopifnot(!anyNA(joint),nrow(joint)==7L)
y <- joint$n/sum(joint$n)
g <- joint$bins/sum(joint$bins)
# Require a nonnegative target for every class. An incompatible
# parameter is retained as a failed model, never truncated to zero.
mixture <- function(b,F=1,k=1,G=1,e=1) {
  target <- y-b*g
  expected <- k*G*(e*F*target+b*g)
  data.frame(b,F,k,G,e,cls=joint$cls,observed_control=y,background_shape=g,
       target_control=target,compatible=all(target>=0),expected=expected,
       depth_scale=expected/sum(expected),end_added=expected/k,per_genome=expected/(k*G))
}
models <- do.call(rbind,lapply(fractions,function(b)
  rbind(mixture(b),mixture(b,F=1.5),mixture(b,F=1.5,G=.75),mixture(b,F=1.5,k=.75),
        mixture(b,F=1.5,e=.75))))
print(subset(models,b==.5 & cls=="me3_only"))
save_scale(models,"model_terms.tsv")
cat("Saved background scenarios, compatibility checks and crossings in",tables,"\n")
