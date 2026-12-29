# 55_regulatory/section_55m_pair_support.R
# How often do matched chemistry pairs show both signs in both sexes?
# Unit: a pair selected in 55l, evaluated independently from the window panel.
# Inputs: 45ae full panel, 55a prediction errors, 55b2 weights, 55l pair tables.
# Outputs: 55_regulatory/audit/{marker_overlap,prediction_review,pair_checks}.tsv
# and 55_regulatory/tables/figure_individual_pairs.tsv.gz
# Working directory: research/R
# Rscript 55_regulatory/section_55m_pair_support.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/normal_profiles.R")
audit <- "55_regulatory/audit"
tables <- "55_regulatory/tables"
data.table::setDTthreads(1L)
predictions <- read.delim(file.path(tables,"prediction_gain_quadratic.tsv"))
weights <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
pairs <- read.delim(file.path(audit,"pairs.tsv.gz"))
events <- read.delim(file.path(audit,"pair_assignments.tsv"))
x <- regulatory_grid()

# 1. Check whether calibration helps in each measured group. Unlike
# the mean imbalance, MSE includes errors at individual windows.
error <- predictions %>% filter(group!="all") %>% group_by(target) %>%
  summarise(rows=n(),worse=sum(mse_adjusted>mse_unadjusted),
            before=mean(mse_unadjusted),after=mean(mse_adjusted),.groups="drop")
print(error)
write_precise(error,file.path(audit,"prediction_review.tsv"))

# 2. The two disjoint labels allow a single positive marker in the
# acetylation-loss arm. Report both a count and its weighted fraction.
primary <- weights %>% filter(mode=="core",model=="calibrated") %>%
           mutate(sex=test_sex,arm=if_else(case,"KR","Ac"))
overlap <- lapply(c("flag_k4","flag_ring","flag_atac"),function(flag) {
  primary %>% mutate(positive=x[[flag]][site+1L]) %>% group_by(early,adult,sex,arm) %>%
      summarise(flag=flag,windows=n(),weighted_positive=sum(weight*positive),
                positive=sum(positive),.groups="drop")
})
markers <- bind_rows(overlap)
print(filter(markers,early==1,adult==1,sex=="F"))
write_precise(markers,file.path(audit,"marker_overlap.tsv"))

# 3. Recheck every pair against single-precision source means. This
# branch is independent of the higher precision dyad aggregation in 55l.
checks <- plots <- list()
for (subset in split(pairs,paste(pairs$mode,pairs$screen))) {
  mode <- subset$mode[1]
  screen <- subset$screen[1]
  left <- x[subset$KR+1L, ]
  right <- x[subset$Ac+1L, ]
  stopifnot(!anyDuplicated(subset$KR),!anyDuplicated(subset$Ac),
      all(left$flag_both & !left$flag_ac_loss & !right$flag_both & right$flag_ac_loss),
      all(left[[paste0("gain",screen)]] & right[[paste0("gain",screen)]]),
      all(left$chrom==right$chrom & abs(left$start-right$start)>=1000L))
  e <- screen%/%10L
  a <- screen%%10L
  gaps <- c()
  for (index in list(c(e-1,e+1),c(a+7,a+9))) for (mark in c("total","hmc")) {
    fields <- paste0(mark,index)
    gaps <- c(gaps,abs(rowMeans(left[fields])-rowMeans(right[fields])))
  }
  stopifnot(max(gaps)<5.0001)
  if (mode=="with_He7") stopifnot(min(left$external_n,right$external_n)>=3,
            max(abs(left$W7-right$W7),abs(left$T7-right$T7))<=5.000001)
  if (mode=="with_gc_n") stopifnot(max(left$n/right$n,right$n/left$n)<=1.5,max(abs(left$gc-right$gc))<=25)

  delta <- function(z) {
    test <- c(10L-a,12L-a)
    as.matrix(z[paste0("total",test+4L)])-as.matrix(z[paste0("total",test)])
  }
  l <- delta(left)
  r <- delta(right)
  reported <- events[events$mode==mode & events$screen==screen, ]
  contrast <- mean(l-r)
  target <- reported$value[reported$measure=="adult_contrast"]
  stopifnot(all(reported$pairs==nrow(left)),abs(target-contrast)<1e-5)
  checks[[length(checks)+1L]] <- data.frame(mode,screen,pairs=nrow(left),max_gap=max(gaps),
         adult_contrast=contrast,dyad_estimate=target,rounding_shift=contrast-target)

  # 4. The earlier figure subtracted and averaged the stored floats
  # before plotting. Colour depends on both sexes separately, even
  # when a point's mean lies in the expected quadrant.
  fig <- data.frame(subset,chrom=left$chrom,KR_start=left$start,
      KR_F=float32(l[,1]),KR_M=float32(l[,2]),Ac_start=right$start,Ac_F=float32(r[,1]),Ac_M=float32(r[,2]))
  fig$KR_average <- float32((fig$KR_F+fig$KR_M)/2)
  fig$Ac_average <- float32((fig$Ac_F+fig$Ac_M)/2)
  for (cut in c(0,5)) for (direction in c("expected","reverse")) {
    sign <- if (direction=="expected") 1 else -1
    incidence <- function(k,b,margin) list(
        joint=rowSums(k*sign< -margin & b*sign>margin)==2L,
        order=rowSums((k-b)*sign< -margin)==2L)
    strict <- incidence(l,r,cut)
    plotted <- incidence(float32(l),float32(r),cut+1e-6)
    for (name in names(strict)) {
      key <- paste("rate_both",direction,cut,name,sep="_")
      count <- reported$events[reported$measure==key]
      stopifnot(length(count)==1L,sum(strict[[name]])==count)
      if (mode=="chemistry") {
        stopifnot(sum(plotted[[name]])==count)
        fig[[key]] <- plotted[[name]]
      }
    }
  }
  if (mode=="chemistry") {
    fig$distance <- as.numeric(sprintf("%.8g",fig$distance))
    plots[[as.character(screen)]] <- fig
    cat(screen,nrow(fig),"pairs,",sum(fig$rate_both_expected_0_joint),"both signs,",
        sum(fig$rate_both_reverse_0_joint),"reversed\n")
  }
}
write_precise(bind_rows(checks),file.path(audit,"pair_checks.tsv"))
write_precise(bind_rows(plots),file.path(tables,"figure_individual_pairs.tsv.gz"))
cat("Saved caliper checks and plot points in",audit,"and",tables,"\n")
