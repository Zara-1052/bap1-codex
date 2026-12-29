# 57_em/section_57p_compare_changes.R
# Does correspondence between age and genotype changes survive baseline adjustment?
# Unit: a cross-product on identical CpGs averaged over four control screens.
# Inputs: 57o partner matrices and row index. 19 matched chromosome omissions.
# Outputs: 57_em/tables/partners.tsv.gz and partners_flags.tsv.gz.
# Working directory: research/R
# Rscript 57_em/section_57p_compare_changes.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/profile_similarity.R")
index <- read.delim(file.path(em_tables,"partners_index.tsv.gz"))
matrices <- readRDS(file.path(em_tables,"partners.rds"))
grouping <- c("source","coverage","signal","group","model","form")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(all(index$row==seq_along(matrices)-1L))

# 1. At normal gains, compare the two signed changes after centering.
# A positive product of strand differences could reflect a shared
# baseline. Projecting out each control separately asks what remains.
initial <- subset(index,source=="He" & group=="gain" & coverage=="standard" &
                  signal=="orientation" & model=="centered" & form=="crossed")
print(initial)
z <- Reduce("+",matrices[initial$row+1L])/4
print(z[,,1])
unadjusted <- adjust_changes(z,3,6,"none")
adjusted <- adjust_changes(z,3,6,"own_WT")
print(rbind(before=unadjusted$measures[1,],after=adjusted$measures[1,]))

# 2. For changes between studies compare no adjustment, the lab
# baseline, separate baselines and joint adjustment. All other comparisons
# use the observed model directly. A one-age study has no second group.
one_model <- function(rows) {
  stopifnot(length(rows)==4L,setequal(index$screen[rows],as.integer(age_screens)))
  detail <- index[rows[1],grouping]
  mean <- Reduce("+",matrices[rows])/4
  stopifnot(max(abs(mean-aperm(mean,c(2,1,3))),na.rm=TRUE)<1e-7)
  estimates <- flags <- list()
  available <- if (is.na(mean[6,6,1])) 4L else 6L
  for (k in seq_len(nrow(partner_comparisons))) {
    a <- partner_comparisons[k,1]
    b <- partner_comparisons[k,2]
    if (b>available) next
    choices <- if (a==3 && b==6) c("none","B_WT","own_WT","both_WT") else "none"
    for (adjust in choices) {
      id <- data.frame(detail,x=partner_names[a],y=partner_names[b],adjust,row.names=NULL)
      fit <- adjust_changes(mean,a,b,adjust)
      if (!is.null(fit$reason)) flags[[length(flags)+1L]] <- data.frame(id,reason=fit$reason)
      if (is.null(fit$measures)) next
      result <- genomic_interval(fit$measures)
      estimates[[length(estimates)+1L]] <- data.frame(id,quantity=result$measure,result[c("value","lo","hi")])
    }
  }
  list(estimates=bind_rows(estimates),flags=bind_rows(flags))
}
models <- split(seq_len(nrow(index)),do.call(paste,index[grouping]))
fits <- parallel::mclapply(models,one_model,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(names(models)[bad[1]]," ",fits[[bad[1]]])

# 3. Keep the diagnostic flags, including every out-of-range crossed
# estimate. A large adjusted similarity can reflect a very small norm.
estimates <- bind_rows(lapply(fits,"[[","estimates"))
flags <- bind_rows(lapply(fits,"[[","flags"))
print(table(flags$reason))
print(estimates %>% filter(source=="He",group=="gain",coverage=="standard",
   model %in% c("centered","after_motif"),x=="B_delta",y=="other_delta",
   adjust %in% c("none","own_WT"),quantity=="similarity") %>%
   select(signal,model,form,adjust,value,lo,hi))
write_precise(estimates,file.path(em_tables,"partners.tsv.gz"))
write_precise(flags,file.path(em_tables,"partners_flags.tsv.gz"))
cat(nrow(estimates),"profile quantities and",nrow(flags),"diagnostics in",em_tables,"\n")
