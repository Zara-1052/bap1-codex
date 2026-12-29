# 58_evoc/section_58l_two_coordinates.R
# Could moving each CpG along its own normal age trajectory reproduce both measurements?
# Unit: one genomic dyad with both strands observed in all 16 pools.
# Inputs: 58c strand counts, 56a masks, 57f public orientations and 53d scores.
# Outputs: tables/line{,_screens,_support}.tsv.gz and line_omissions.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58l_two_coordinates.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/age_geometry.R")
source("58_evoc/side_intervals.R")
data <- paired_strands()
jobs <- chemical_assignments()
reference <- readRDS(file.path(em_tables,"reference_P39.rds"))
directions <- timing_directions(data$design,reference)
axes <- list(c("T_mean","T_gap"),c("T_mean","H_mean"),c("T_gap","H_gap"),
        c("M_gap","H_gap"),c("H_mean","H_gap"),c("M_mean","M_gap"),
        c("T_F","H_F"),c("T_O","H_O"),c("T_F","T_O"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. For one assignment compare the change in mean T along the
# normal trajectory with the change in its signed strand gap.
# At a collinear site their cross-products have equal magnitude and sign.
job <- jobs[["11F"]]
included <- screen_sites(data$panel,"11")$gain & directions$strong$keep & data$common>=1
d <- state_axes(data$value[included,job$test,,,drop=FALSE],ifelse(directions$strong$reverse[included],-1,1))
first <- timing_products(d$T_mean,d$T_gap,d$T_mean,d$T_gap,"adult",TRUE)
print(head(cbind(data$panel[included,1:3],first[,1:5])))
print(colMeans(first))

# 2. Compute each determinant for the same sex and, separately,
# for the age path in one sex and genotype response in the other.
# A reference-measurement orientation requires at least 10 points
# of separation in the independent WGBS or nanopore preparation.
one_screen <- function(screen) {
  sets <- screen_sites(data$panel,screen)
  support <- rows <- results <- list()
  for (group in evoc_groups) for (name in names(directions)) {
    if (group!="gain" && !name %in% c("strong","seven_weeks","nanopore")) next
    levels <- if (name=="strong") c(1L,3L) else 1L
    for (depth in levels) {
      s <- oriented_sites(sets[[group]],directions[[name]],data$common,depth,data$chrom,data$panel$start)
      meta <- data.frame(group,orientation=name,depth)
      support[[length(support)+1L]] <- data.frame(meta,screen=as.integer(screen),eligible=s$support$eligible,
            n=length(s$index),minimum=s$support$fewest_after_omit)
      if (s$support$fewest_after_omit<100L) next
      i <- s$index
      sign <- 1L-2L*s$reverse
      samples <- lapply(c("F","M"),function(sex) {
        job <- jobs[[paste0(screen,sex)]]
        state_axes(data$value[i,job$test,,,drop=FALSE],sign)
      })
      n <- omit_sums(s$chrom,rep(1,length(i)))[,1]
      for (ordering in c("same","cross")) {
        options <- if (ordering=="same" && name=="strong" && depth==1L)
                      c("adult","interaction","from_mutant") else "adult"
        outcomes <- if (name=="strong") axes else axes[1:3]
        for (spec in options) for (axis in outcomes) {
          key <- data.frame(meta,ordering,spec,x=axis[1],y=axis[2])
          values <- list()
          for (sex in 1:2) {
            path <- samples[[sex]]
            response <- samples[[if (ordering=="same") sex else 3L-sex]]
            products <- timing_products(path[[axis[1]]],path[[axis[2]]],
                   response[[axis[1]]],response[[axis[2]]],spec,ordering=="same")
            estimate <- omit_sums(s$chrom,products)/n
            values[[sex]] <- estimate
            rows[[length(rows)+1L]] <- data.frame(key,screen=as.integer(screen),sex=c("F","M")[sex],
                                                        as.list(estimate[1,]))
          }
          results[[paste(key,collapse=" ")]] <- list(key=key,value=(values[[1]]+values[[2]])/2)
        }
      }
    }
  }
  cat(screen,length(rows),"sex-specific determinant fits\n")
  list(support=bind_rows(support),estimates=bind_rows(rows),fits=results)
}
screens <- c("11","12","21","22")
runs <- parallel::mclapply(screens,one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])

# 3. Scale by the change on x only if every omission exceeds one
# point in the same direction. For a contrast of groups require
# both to pass independently, then subtract on each omission.
fits <- lapply(runs,"[[","fits")
eligible <- Reduce(intersect,lapply(fits,names))
combined <- setNames(lapply(eligible,function(name) {
  fit <- fits[[1]][[name]]
  q <- Reduce("+",lapply(fits,function(s) s[[name]]$value))/4
  if (min(q[,"age_x"])>1 || max(q[,"age_x"])< -1)
     q <- cbind(q,scaled=q[,"det"]/q[,"age_x"],
              constant_shift_prediction=q[,"effect_x"]*q[,"age_y"]/q[,"age_x"])
  list(key=fit$key,values=q)
}),eligible)
for (pair in group_differences) for (name in eligible[startsWith(eligible,paste0(pair[1]," "))]) {
  other <- sub(paste0("^",pair[1]," "),paste0(pair[2]," "),name)
  if (!other %in% eligible) next
  a <- combined[[name]]
  b <- combined[[other]]
  fields <- intersect(colnames(a$values),colnames(b$values))
  a$key$group <- paste(pair,collapse="_minus_")
  a$values <- a$values[,fields]-b$values[,fields]
  combined[[paste(a$key,collapse=" ")]] <- a
}
out <- bind_rows(lapply(combined,function(z) {
  interval <- genomic_interval(z$values)
  data.frame(z$key[rep(1,nrow(interval)),],stat=interval$measure,interval[c("value","lo","hi")],row.names=NULL)
}))
print(filter(out,group=="gain",orientation=="strong",ordering=="same",spec=="adult",
             depth==1,x=="T_mean",stat=="det"))
saveRDS(combined,file.path(evoc_tables,"line_omissions.rds"))
write_precise(bind_rows(lapply(runs,"[[","support")),file.path(evoc_tables,"line_support.tsv.gz"))
write_precise(bind_rows(lapply(runs,"[[","estimates")),file.path(evoc_tables,"line_screens.tsv.gz"))
write_precise(out,file.path(evoc_tables,"line.tsv.gz"))
cat(nrow(out),"determinant contrasts in",evoc_tables,"\n")
