# 65_histones/04_overlap/section_65t4_joint_differences.R
# Does a gain in ATAC occur equally often at ubiquitin gains and losses?
# Unit    One pair of directional estimates evaluated on identical chromosome draws.
# Inputs  65t2 reciprocal and unpaired rows and bootstrap multiplicities.
# Outputs 65_histones/04_overlap/tables/{direct,reciprocal,ATAC_rates}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65t4_joint_differences.R

source("65_histones/04_overlap/overlap_effects.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
links <- readRDS(file.path(out,"links.rds"))
weights <- readRDS(file.path(out,"bootstrap.rds"))
data.table::setDTthreads(1L)

# 1. Restrict to mutually best partners. Compare the same outcome
# across two query groups. The denominators can be very different.
ub <- population(links$tables$adult_cap_GenoLate_ATAC,"reciprocal")
print(with(ub,table(label,partner_label)))
at_gain <- four_cells(ub,ub$label=="up",ub$gain,weights)
at_loss <- four_cells(ub,ub$label=="dn",ub$gain,weights)
rate <- function(d) d[,"hits"]/d[,"n"]
difference <- 100*(rate(at_gain)-rate(at_loss))
cat("ATAC gain rate at H2AK119ub gain minus loss, percentage points\n")
print(c(estimate=difference[1L],range95(difference[-1L])))

# 2. Form the difference inside each resample. Subtracting two
# marginal interval endpoints would discard the within-draw association.
contrast <- function(first,second,values,measure,direction) {
  stopifnot(all(is.finite(values)))
  interval <- range95(values[-1])
  data.frame(measure,estimate=values[1],low=interval[1],high=interval[2],direction,
       hits1=first[1,"hits"],n1=first[1,"n"],hits2=second[1,"hits"],n2=second[1,"n"])
}
joint <- function(x,selection) {
  d <- population(x,selection)
  gains <- d$label=="up"
  losses <- d$label=="dn"
  gg <- four_cells(d,gains,d$gain,weights)
  gl <- four_cells(d,gains,d$loss,weights)
  lg <- four_cells(d,losses,d$gain,weights)
  ll <- four_cells(d,losses,d$loss,weights)
  frequency <- "pp_gain_vs_loss_query"
  responses <- "diff_log2OR_target_up_minus_down"
  same <- "diff_log2OR_gain_gain_minus_loss_loss"
  results <- rbind(
    contrast(gg,lg,100*(rate(gg)-rate(lg)),frequency,"up"),
    contrast(gg,gl,odds(gg)-odds(gl),responses,"up"),
    contrast(gl,ll,100*(rate(gl)-rate(ll)),frequency,"dn"),
    contrast(lg,ll,odds(lg)-odds(ll),responses,"dn"),
    contrast(gg,ll,odds(gg)-odds(ll),same,"both"))
  data.frame(series=x$series[1],query=x$query[1],target=x$target[1],
             population=selection,results)
}
primary <- links$tables[links$primary]
all <- do.call(rbind,lapply(primary,function(x)
   rbind(joint(x,"all"),joint(x,"target"),joint(x,"reciprocal"))))
print(subset(all,query=="ATAC" & target=="GenoLate" & population=="all"))
write_precise(all,file.path(out,"direct.tsv"))

# 3. A full 3 by 3 table makes the support for each reciprocal
# effect visible. Keep the nonsignificant group on both axes.
composition <- function(x) {
  paired <- subset(x,paired)
  labels <- c("up","dn","other")
  cells <- with(paired,table(factor(label,labels),factor(partner_label,labels)))
  v <- as.data.frame(cells,stringsAsFactors=FALSE)
  names(v) <- c("direction","response","hits")
  data.frame(query=x$query[1],target=x$target[1],v,n_query=rowSums(cells)[v$direction],
       n_target=colSums(cells)[v$response],paired_n=nrow(paired),row.names=NULL)
}
write_precise(do.call(rbind,lapply(primary,composition)),file.path(out,"reciprocal.tsv"))

# 4. A summit can lie far from the full-peak midpoint. Repeat the
# ATAC contrast after reassigning all reciprocal partners for each
# geometry. The data therefore change as well as the window width.
by_width <- function(mode) {
  x <- links$tables[[paste0("adult_",mode,"_GenoLate_ATAC")]]
  d <- subset(joint(x,"reciprocal"),measure=="pp_gain_vs_loss_query")
  data.frame(d,geometry=mode)
}
rates <- rbind(by_width("cap"),by_width("full"),by_width("summit"))
print(rates[c("geometry","direction","hits1","n1","hits2","n2","estimate","low","high")])
write_precise(rates,file.path(out,"ATAC_rates.tsv"))
cat("Saved",nrow(all),"joint contrasts and the six resolution checks in",out,"\n")
