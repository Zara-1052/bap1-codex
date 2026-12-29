# 47_progression/section_47e_same_positions.R
# When the average changes sign, do the same genes also change sign?
# Unit: a region observed at both stages, with four pools per group.
# Inputs: 47d measurements and eligibility. Outputs: 47_progression/tables/
# summary.tsv.gz, directions.tsv.gz and twelve per-region contrast tables.
# Working directory: research/R
# Rscript 47_progression/section_47e_same_positions.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/measurements.R")
source("shared/precision.R")
folder <- "47_progression/measurements"
tables <- "47_progression/tables"
sources <- read.delim(file.path(tables,"populations.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
measures <- c("mc","hmc","total","share")
data.table::setDTthreads(1L)

# 1. At each gene the younger effect y and the adult effect a both
# subtract control from mutant. D is adult minus P12 in controls.
# If the mean flips, a positive rank correlation can still survive.
coding <- readRDS(file.path(folder,"genes.rds"))
bodies <- get_dna(coding,"genes","hmc")
contrasts <- age_contrasts(bodies$value)
effect <- bind_cols(bodies$regions,contrasts)
print(effect %>% filter(name=="Xkr4") %>% dplyr::select(name,ncg,yc,ym,ac,am,y,a,D,U,interaction))
print(summarise(effect,P12=mean(y),adult=mean(a),rho=cor(y,a,method="spearman")))
print(with(effect,table(P12=sign(y),adult=sign(a))))

# 2. Direction by itself counts tiny differences. Repeat with minimum
# absolute effects of one and two percentage points. The threshold is
# strict on both sides. The middle row and column include equality.
directions <- function(x,y) {
  directions <- c("minus","small","plus")
  labels <- paste(rep(directions,each=3),rep(directions,3),sep="_")
  rho <- cor(x,y,method="spearman")
  r <- cor(x,y)
  rows <- lapply(0:2,function(k) {
    block <- function(z) ifelse(z< -k,0L,ifelse(z>k,2L,1L))
    counts <- tabulate(3L*block(x)+block(y)+1L,nbins=9)
    stopifnot(sum(counts)==length(x))
    data.frame(threshold=k,rho,r,as.list(setNames(counts,labels)))
  })
  bind_rows(rows)
}
print(directions(contrasts$y,contrasts$a))

# 3. Compare genotype effects with each other and with batch, sex
# and the control age contrast. Each SD here is the sample SD across
# regions. These are descriptive margins on the observed pools.
pairs <- data.frame(x=c("y","D","D","D","B1","ctrl_batch","batch","ctrl_batch","mut_batch","sex"),
                    y=c("a","a","y","U","B2","mut_batch","a","a","a","a"))
describe <- function(z) {
  q <- quantile(z,c(.1,.25,.5,.75,.9),names=FALSE)
  data.frame(nonzero=sum(z!=0),mean=mean(z),sd=sd(z),positive=sum(z>0),negative=sum(z<0),
             q10=q[1],q25=q[2],median=q[3],q75=q[4],q90=q[5])
}
compare_effects <- function(data,panel,metric) {
  x <- get_dna(data,panel,metric)
  values <- age_contrasts(x$value)
  if (panel %in% c("genes","grid","long")) {
    key <- x$regions[c("id","chrom","start","end","ncg")]
    write_precise(cbind(key,values),file.path(tables,paste0(panel,"_",metric,".tsv.gz")),digits=9)
  }
  fields <- c("D","U","y","a","interaction","B1","B2","ctrl_batch","mut_batch","batch","sex")
  limits <- bind_rows(lapply(values[fields],describe),.id="name")
  signs <- bind_rows(lapply(seq_len(nrow(pairs)),function(i) {
    first <- pairs$x[i]
    second <- pairs$y[i]
    data.frame(x=first,y=second,directions(values[[first]],values[[second]]))
  }))
  key <- data.frame(panel,metric,n=nrow(values))
  list(summary=data.frame(key,limits),directions=data.frame(key,signs))
}

# 4. Use identical measurements for overlapping sensitivity groups.
# Only the first three panels need per-region exchange files downstream.
panel_comparisons <- function(origin) {
  data <- readRDS(file.path(folder,paste0(origin,".rds")))
  result <- list()
  for (panel in names(data$populations)) for (metric in measures)
    result[[paste(panel,metric)]] <- compare_effects(data,panel,metric)
  cat(origin,length(result),"comparisons\n")
  result
}
groups <- parallel::mclapply(unique(sources$source),panel_comparisons,mc.cores=workers)
stopifnot(all(vapply(groups,is.list,TRUE)))
individual <- do.call(c,groups)
distributions <- bind_rows(lapply(individual,"[[","summary"))
signs <- bind_rows(lapply(individual,"[[","directions"))
write_precise(distributions,file.path(tables,"summary.tsv.gz"),10)
write_precise(signs,file.path(tables,"directions.tsv.gz"),10)
print(filter(signs,panel %in% c("genes","grid","long"),x=="y",y=="a",threshold==0))
cat("Saved distributions and sign comparisons in",tables,"\n")
