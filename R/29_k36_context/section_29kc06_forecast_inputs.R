# 29_k36_context/section_29kc06_forecast_inputs.R
# Which measurements can predict adult H3K27me3 at an active gain on a new chromosome?
# Unit    a 4,001 bp gain window with adult outcome libraries and two types of ub measurements
# Inputs  29l3 measurements, 29c11 direct counts, 29kc01 ChIP profiles, 29r18 events and 29j01 thresholds
# Outputs 29_k36_context/tables/prediction/ inputs, feature and sample keys, target matrices and model extensions
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc06_forecast_inputs.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/forecast_terms.R")
out <- forecast_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
base <- "29_polycomb/tables/rebalance"
counts <- "29_coding/tables"
raw <- "29_raw/tables/precision"
inventory <- fread(file.path(base,"inventory.tsv"))
files <- file.path(base,inventory$name)
stopifnot(all(file.size(files)==inventory$bytes),
          all(vapply(files,digest::digest,"",file=TRUE,algo="sha256")==inventory$sha256))
d <- readRDS(file.path(base,"d.rds"))
signal <- readRDS(file.path(base,"arrays.rds"))
public <- readRDS(file.path(context_root,"active_reference.rds"))
sites <- fread(file.path(counts,"count_sites.tsv.gz"))
calls <- fread(file.path(raw,"raw_adult_site_map30.tsv.gz"))
prior <- fread("29_joint/tables/joint_sites_all.tsv.gz")
stopifnot(nrow(d)==4752L,!anyDuplicated(d$landmark),setequal(d$chrom,autosomes),
     all(d$direction=="gain" & d$epi_ac & !d$epi_me3),identical(d$landmark,signal$landmark),
     identical(d$landmark,public$landmark),all(public$clean & public$part=="center"))

# 29kc06.1  Define outcomes without looking at fitted values ----
# Rebuild genotype-specific abundances from integer fragment
# counts. Check all four control and mutant libraries before
# using their logs for either response.
libraries <- fread(file.path(raw,"raw_adult_samples.tsv"))[order(condition,rep)]
seen <- fread(file.path(raw,"raw_adult_active_map30.tsv.gz"))
align <- function(x) {
  stopifnot(!anyDuplicated(x$landmark))
  i <- match(d$landmark,x$landmark)
  if (anyNA(i)) print(d[which(is.na(i))[1L],.(landmark,chrom,center)])
  stopifnot(!anyNA(i),identical(d$chrom,x$chrom[i]),all(d$center==x$center[i]))
  x[i]
}
adult <- align(seen)
y <- signal$adult_log
observed <- as.matrix(adult[,libraries$key,with=FALSE])
from_counts <- historical_log(sweep(observed,2L,libraries$map30,"/")*1e6+.25)
stopifnot(all(libraries$condition==rep(c("ctrl","mut"),each=4L)),
     all(libraries$rep==rep(1:4,2L)),max(abs(from_counts-cbind(y[,1L,],y[,2L,])))<1e-10)
events <- align(calls)
earlier <- align(prior)
d[,joint_rule:=earlier$early==3L & earlier$k36==1L]
stopifnot(all(events$end-events$start==4001L),sum(events$new_site)==54L,
     sum(events$gain)==1897L,identical(d$relative_new,events$new_site),
     sum(d$joint_rule)==694L,sum(d$joint_rule & events$new_site)==41L)
print(table(earlier_rule=d$joint_rule,new_peak=events$new_site))
saveRDS(y,file.path(out,"adult_log.rds"))
write_precise(cbind(d[,.(landmark,chrom,center)],as.data.table(observed)),file.path(out,"adult_counts.tsv.gz"))

# 29kc06.2  Distinguish normal age from a genotype comparison ----
# Two independent P12 and two P94 H3K27me1 libraries supply
# normal levels. Adult ub has six measurements per genotype.
# Read the same local midpoint count and matching library depth.
normal <- fread(file.path(counts,"fragment_depth_normal.tsv"))
ub <- fread(file.path(counts,"extension/fragment_depth_ub.tsv"))
stopifnot(identical(normal$condition,rep(c("P12","P94"),each=2L)),
         identical(ub$condition,rep(c("ctrl","mut"),each=6L)))
index <- match(d$landmark,sites$landmark)
stopifnot(!anyNA(index),!anyDuplicated(sites$landmark),all(sites$center[index]==d$center))
library_values <- function(samples) {
  n <- vapply(samples$key,function(id) {
    record <- readRDS(file.path(counts,"counts",paste0(id,".rds")))
    stopifnot(record$sample$key==id)
    record$values$sites[index,"map30_local"]
  },integer(nrow(d)))
  historical_log(sweep(n*1e6,2L,samples$map30,"/")+.25)
}
normal_log <- library_values(normal)
ub_log <- library_values(ub)
write_precise(rbindlist(list(adult=libraries,normal=normal,ub=ub),idcol="source",fill=TRUE),
              file.path(out,"sample_key.tsv"))
for (age in c("P12","P94")) {
  ix <- which(normal$condition==age)
  label <- paste0("normal_",age)
  d[,(label):=average(normal_log[,ix])]
  d[,(paste0(label,"_",1:2)):=list(normal_log[,ix[1L]],normal_log[,ix[2L]])]
}
d <- cbind(d,public[,..rank_columns])
print(d[1:4,.(landmark,normal_P12,normal_P94,P21_H3K27me3_adj)])

# 29kc06.3  Separate predictors by availability before fitting ----
# Calculate the early H3K27me3 response and each additional
# adult response as a mean of mutant minus control differences.
# The original panel contains other outcomes. Restrict the
# design matrix to the features in the 19 prespecified models.
d[,early_control:=average(signal$early_log[,1L,])]
d[,early_change:=average(signal$early_log[,2L,]-signal$early_log[,1L,])]
for (lab in c("ac","me1","k36")) {
  value <- switch(lab,ac=signal$ac_log,me1=signal$m,k36=signal$k)
  d[,(paste0(lab,"_base")):=average(value[,1L,])]
  d[,(paste0(lab,"_response")):=average(value[,2L,]-value[,1L,])]
}
d[,masked_sq:=hidden^2]
models <- families()
fields <- unique(unlist(models,use.names=FALSE))
stopifnot(max(abs(d$k36_response-d$k36me2_change))<1e-8,
          all(vapply(models,anyDuplicated,0L)==0L),!any(grepl("^(adult|me3_)",fields)))
terms <- rbindlist(lapply(names(models),function(label)
   data.table(model=label,feature=models[[label]],rank_training=models[[label]] %in% rank_columns)))
write_precise(extensions(),file.path(out,"extensions.tsv"))
keep <- c("landmark","chrom","center","held","joint_rule",fields,"normal_P12_1","normal_P12_2","normal_P94_1","normal_P94_2")

# 29kc06.4  Change only the source of ub ----
# 'normal' uses the original plotted track summaries. 'ub'
# replaces those two fields with direct fragment measurements.
for (stage in stages) {
  if (stage=="normal") {
    d[,ub_base:=ub_c]
    d[,ub_response:=ub_d]
  } else {
    d[,ub_base:=average(ub_log[,1:6])]
    d[,ub_response:=average(ub_log[,7:12]-ub_log[,1:6])]
  }
  panel <- cbind(d[,..keep],events[,..event_names])
  stopifnot(!anyDuplicated(names(panel)),all(is.finite(as.matrix(panel[,..fields]))))
  prefix <- file.path(out,paste0("propensity_",stage,"_"))
  write_precise(panel,paste0(prefix,"inputs.tsv.gz"))
  write_precise(terms,paste0(prefix,"features.tsv"))
  saveRDS(panel,paste0(prefix,"inputs.rds"))
  print(panel[1:3,.(landmark,ub_base,ub_response,early_change,k36_response,new_site)])
}
cat("Saved",nrow(terms),"model terms in",out,"\n")
