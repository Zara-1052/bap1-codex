# Rscript verification/external/check_46t.R
# Start from the archival plot inputs. Ten significant digits with
# 1e-7 absolute subtraction bound for two rounded percentage endpoints.
# Point order, activity labels and pair offsets are held fixed.
source("verification/core/compare.R")
source("shared/age_effects.R")
old <- "../investigations/ring_dna/results"
tables <- "46_ring_dna/tables"
objects <- function(tag) read_tsv(file.path(tables,paste0("dual_",tag,".tsv")))
original <- function(tag) read_tsv(file.path(old,paste0(tag,".tsv.gz")))
full <- original("group_interaction")
study <- subset(full,panel=="ub" & spec=="main" & region=="core" & metric=="mean")
sites <- subset(original("group_summits"),panel=="ub")
ids <- dna_pools()$sample_id
groups <- c("both_active","both_other","ub_active","ub_other")
stopifnot(all(as.integer(table(factor(sites$group,levels=groups)))==c(100,384,2946,1473)))
ev <- list()
points <- objects("levels")
controls <- as.numeric(study[study$mark=="total" & study$group=="both_active",ids])
other <- as.numeric(study[study$mark=="total" & study$group=="both_other",ids])
for (k in 1:2) {
  z <- points[points$activity==c("Ac peak","No Ac peak")[k], ]
  values <- if (k==1L) controls else other
  stopifnot(identical(z$sample,ids),all(z$position==rep(1:4,each=4)),max(abs(z$x-z$position-
                    c(-.15,.15)[k]-rep((-1.5:1.5)*.029,4)))<1e-12)
  ev[[k]] <- compare_tables(z["value"],data.frame(value=values),groups[k],
                            numeric_fields="value",rtol=5.1e-10)
}
gap <- data.frame(position=1:4,delta=colMeans(matrix(controls-other,nrow=4L)))
stopifnot(all(round(objects("gap")$delta,1)==round(gap$delta,1)))
ev$gap <- compare_tables(objects("gap"),gap,"labels",numeric_fields="delta",atol=1e-7)
chem <- subset(study,group %in% groups,select=c("group","mark","adult","adult_chr_lo","adult_chr_hi"))
names(chem)[4:5] <- c("lo","hi")
chem$x <- match(chem$group,groups)+.22*(match(chem$mark,c("mc","hmc","total"))-2)
ev$chem <- compare_tables(objects("chemistry"),chem,"intervals",c("group","mark"),
                          c("adult","lo","hi","x"),atol=1e-13,rtol=5.1e-10)
distribution <- objects("ecdf")
for (name in groups[1:2]) {
  d <- sites[sites$group==name, ]
  expected <- sort(d$total_adult_mut-d$total_adult_ctrl)
  y <- data.frame(shift=c(-100,expected,100),share=100*c(0,seq_along(expected)/length(expected),1))
  ev[[name]] <- compare_tables(distribution[distribution$group==name,names(y)],y,paste0("ecdf_",name),
                                numeric_fields=names(y),atol=1e-7)
}
arm <- objects("adjusted")
original_fit <- subset(original("paired_weights"),panel=="ub" & outcome=="core_adult_total_d" &
             comparison=="all_ring" & model %in% c("unweighted","DNA","ub","initial_DNA","joint"))
original_fit$y <- 1L-match(original_fit$model,c("unweighted","DNA","ub","initial_DNA","joint"))
ev$fit <- compare_tables(arm,original_fit,"adjusted","model",c("B1","B2","estimate","lo","hi"),atol=2e-8)
events <- objects("risks")
stopifnot(sum(events$n_event[events$ring=="gain" & events$event=="total_up_both5"])==50,
          sum(events$n_event[events$ring=="gain" & events$event=="total_down_both5"])==122)
save_comparison(do.call(rbind,ev),"verification/external/46t.tsv")
