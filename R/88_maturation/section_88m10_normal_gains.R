# 88_maturation/section_88m10_normal_gains.R
# Do mutant cores lose modified CG even where normal development adds it in every band?
# Unit: one held-out comparison at one window and screening assignment.
# Inputs: 88m04 common granule CG profiles at Laas depth 5, 88m01 raw-U match and 88m06 draws.
# Outputs: tables/conditional_windows.rds, conditional_masks.rds, conditional_assignments.tsv and conditional.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m10_normal_gains.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
p <- load_mature("panel")
data <- load_mature("cg") %>% filter(coverage=="c1_depth5",core_n>0,mid_n>0,outer_n>0)
w <- load_mature("weights") %>% filter(comparison=="raw_U",row %in% data$row)
ids <- read_mature("figure_ids")
screens <- read_mature("assignments")
draws <- load_mature("chromosome_draws")

# 1. The extra screen must not see the four test pools. Withhold
# them at both ages. The stored band means are float32. Preserve
# that precision for the original arithmetic at the 0 and 2 cutoffs.
make_features <- function(sc) {
  cells <- w[w$assignment==sc,]
  index <- match(cells$row,data$row)
  lab <- profile_labels(ids,sc,"cg")
  key <- screens[screens$column==sc,]
  early <- paste0("T",key$early_screen-1L+c(0L,2L))
  adult <- paste0("T",8L+key$adult_screen-1L+c(0L,2L))
  if (any(c(early,adult) %in% lab)) stop("Pool leakage in ",sc)
  out <- data.frame(cells[c("row","assignment","group","w")],chr_n=p$chr_n[match(cells$row,p$row)])
  for (zone in names(bands)) {
    observed <- function(name) data[[paste0(zone,"_",name)]][index]
    avg <- function(pair) float32((observed(pair[1])+observed(pair[2]))/2)
    delta <- function(a,b) float32(observed(a)-observed(b))
    out[[paste0(zone,"_screen")]] <- float32(avg(adult)-avg(early))
    out[[paste0(zone,"_development")]] <- delta(lab["adult_C"],lab["P12_C"])
    out[[paste0(zone,"_effect")]] <- delta(lab["adult_M"],lab["adult_C"])
    out[[paste0(zone,"_effect_P12")]] <- delta(lab["P12_M"],lab["P12_C"])
    out[[paste0(zone,"_ref_P7")]] <- delta("Granule","P7")
    out[[paste0(zone,"_ref_P21")]] <- delta("Granule","P21")
  }
  out
}
windows <- bind_rows(lapply(ids$assignment,make_features))
values <- names(windows)[-(1:5)]
print(head(windows[c("row","assignment","group","core_screen","core_development","core_effect")]))
saveRDS(windows,file.path(mature_tables,"conditional_windows.rds"))

# 2. Apply strict gains at each requested band separately, varying
# the evidence required. The 'none' row is the common baseline.
zones <- list("outer",c("core","outer"),names(bands))
criteria <- list(lab="screen",public=c("ref_P7","ref_P21"),
                 both=c("ref_P7","ref_P21","screen"),none=character())
assignments <- effects <- masks <- list()
for (use in zones) for (threshold in c(0L,2L)) for (method in names(criteria)) {
  if (method=="none" && (threshold>0 || length(use)>1L)) next
  tag <- data.frame(bands=paste(use,collapse="+"),threshold,selection=method)
  valid <- rep(TRUE,nrow(windows))
  for (zone in use) for (term in criteria[[method]])
    valid <- valid & windows[[paste0(zone,"_",term)]]>threshold
  masks[[paste(tag$bands,threshold,method)]] <- valid

  # 3. Reweight inside each arm and assignment, then average the
  # eight means. A held-out normal gain is a result, not a criterion.
  for (arm in c("KR","Ac")) {
    estimates <- list()
    for (sc in ids$assignment) {
      d <- windows[valid & windows$group==arm & windows$assignment==sc,]
      if (!nrow(d)) stop("No eligible windows in ",sc," ",arm)
      summed <- chromosome_sums(as.matrix(d[values]),d$w,d$chr_n)
      estimate <- resampled_means(summed,draws)
      estimates[[sc]] <- estimate
      assignments[[length(assignments)+1L]] <- data.frame(tag,arm,assignment=sc,n=nrow(d),
                    mass=sum(d$w),ess=sum(d$w)^2/sum(d$w^2),as.list(estimate[1,]))
    }
    average <- Reduce(`+`,estimates)/length(estimates)
    for (column in values) effects[[length(effects)+1L]] <-
         data.frame(tag,arm,column,bootstrap_summary(average[,column]))
  }
}
result <- bind_rows(effects)
print(filter(result,bands=="core+mid+outer",threshold==2,selection=="both",
     grepl("_effect$|_development$",column)))
saveRDS(masks,file.path(mature_tables,"conditional_masks.rds"))
write_precise(bind_rows(assignments),file.path(mature_tables,"conditional_assignments.tsv"))
write_precise(result,file.path(mature_tables,"conditional.tsv"))
cat(length(masks),"screens,",nrow(result),"estimates in",mature_tables,"\n")
