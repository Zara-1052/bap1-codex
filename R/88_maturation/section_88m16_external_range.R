# 88_maturation/section_88m16_external_range.R
# Could any exchange among normal ages span the measured adult spatial difference?
# Unit: one core-minus-outer group difference per sample, assignment and genomic draw.
# Inputs: 88m15 full and eleven-digit chromosome numerators and 88m06 common draws.
# Outputs: tables/extended_bounds.tsv, extended_changes.tsv, figure_values.tsv,
#          figure_samples.tsv, age_extrema.tsv and direct_draws.rds.
# Working directory: research/R
# Rscript 88_maturation/section_88m16_external_range.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
draws <- load_mature("chromosome_draws")
sums <- read.delim(file.path(mature_tables,"extended_sums.tsv.gz"))
published <- read_sums("extended")
he <- c("weeks7a","weeks7b","weeks79a","weeks79b")
profiles <- c(lab_names,"P7","P21","Granule",he)
normal <- setdiff(profiles,c("P12_M","adult_M"))
assignments <- sort(unique(sums$assignment))

# 1. Form all four means on the same sampled chromosomes. A shift
# common to the two groups cancels, as does an additive shift across
# both bands within a group. Compute the core gap Ac minus KR first.
one_assignment <- function(x,sc) {
  selected <- x[x$assignment==sc,]
  band <- function(group,zone) {
    a <- selected[selected$arm==group & selected$band==zone,]
    q <- a[order(a$chrom),]
    stopifnot(all(q$chrom==1:19),nrow(q)==19)
    resampled_means(as.matrix(q[c("weight",profiles)]),draws)
  }
  list(KR=band("KR","core"),Ac=band("Ac","core"),
       outer_KR=band("KR","outer"),outer_Ac=band("Ac","outer"))
}
spatial <- extrema <- list()
for (sc in assignments) {
  data <- one_assignment(sums,sc)
  core <- data$Ac-data$KR
  outer <- data$outer_Ac-data$outer_KR
  d <- core-outer
  observed <- d[,"adult_M"]-d[,"adult_C"]

  # 2. Use the He mice separately when finding the extremes. The
  # range allows complete replacement and can vary by assignment.
  # This extension uses the positive direction already observed.
  alternatives <- d[,normal]
  maximum <- matrixStats::rowMaxs(alternatives)-matrixStats::rowMins(alternatives)
  spatial[[sc]] <- cbind(d,adult_effect=observed,maximum_exchange=maximum,excess=observed-maximum)
  extrema[[sc]] <- data.frame(assignment=sc,low=normal[which.min(alternatives[1,])],
      high=normal[which.max(alternatives[1,])],observed=observed[1],allowed=maximum[1])
}
average <- Reduce(`+`,spatial)/length(spatial)
bounds <- bind_rows(lapply(colnames(average),function(profile)
          data.frame(profile,bootstrap_summary(average[,profile]))))
print(bounds)
write_precise(bounds,file.path(mature_tables,"extended_bounds.tsv"))
write_precise(bind_rows(extrema),file.path(mature_tables,"age_extrema.tsv"))
saveRDS(average,file.path(mature_tables,"direct_draws.rds"))

# 3. The original plot reloaded its 11-digit text. Average the two
# He mice for each plotted age, retaining the individual symbols.
# For laboratory pools, collapse the two assignments of the same pool.
labels <- data.frame(profile=c("P7","P21","Granule","weeks7","weeks79","P12_C","P12_M","adult_C","adult_M"),
    label=c("P5–7 precursors","P21 granule","P56–63 granule","7 weeks","79 weeks",
            "P12 control","P12 mutant","Adult control","Adult mutant"),
    source=c("Laas","Laas","Liu","He","He",rep("Lab",4)))
panel <- setNames(lapply(assignments,function(sc) one_assignment(published,sc)),assignments)
observations <- series <- list()
for (i in seq_len(nrow(labels))) {
  name <- labels$profile[i]
  columns <- if (labels$source[i]=="He") paste0(name,c("a","b")) else name
  groups <- list()
  for (sc in assignments) {
    data <- panel[[sc]]
    collected <- list()
    for (col in columns) {
      kr <- data$KR[,col]
      ac <- data$Ac[,col]
      outer <- data$outer_Ac[,col]-data$outer_KR[,col]
      values <- cbind(KR=kr,Ac=ac,core=ac-kr,outer=outer,D=ac-kr-outer)
      pool <- col
      if (labels$source[i]=="Lab") {
        k <- if (startsWith(name,"P12")) 2L else 3L
        pool <- paste0(substr(sc,4,4),3-as.integer(substr(sc,k,k)))
      }
      observations[[length(observations)+1L]] <- data.frame(profile=name,pool,as.list(values[1,]))
      collected[[col]] <- values
    }
    groups[[sc]] <- Reduce(`+`,collected)/length(columns)
  }
  series[[name]] <- Reduce(`+`,groups)/length(groups)
}
summarize_metrics <- function(set) {
  bind_rows(lapply(colnames(set),function(metric) data.frame(metric,bootstrap_summary(set[,metric]))))
}
points <- bind_rows(lapply(names(series),function(name) {
  tag <- labels[labels$profile==name,]
  data.frame(tag[rep(1,5),],summarize_metrics(series[[name]]),row.names=NULL)
}))
samples <- bind_rows(observations) %>% group_by(profile,pool) %>%
          summarize(across(c(KR,Ac,core,outer,D),mean),.groups="drop")

# 4. Keep the age comparisons paired within the same genomic draw.
early <- series$P12_M-series$P12_C
adult <- series$adult_M-series$adult_C
changes <- bind_rows(early=summarize_metrics(early),adult=summarize_metrics(adult),
                     interaction=summarize_metrics(adult-early),.id="term")
print(changes)
write_precise(changes,file.path(mature_tables,"extended_changes.tsv"))
write_precise(points,file.path(mature_tables,"figure_values.tsv"))
write_precise(samples,file.path(mature_tables,"figure_samples.tsv"))
cat(nrow(samples),"sample or preparation summaries and",nrow(points),"plot estimates in",mature_tables,"\n")
