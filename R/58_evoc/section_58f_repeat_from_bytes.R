# 58_evoc/section_58f_repeat_from_bytes.R
# Are the fitted chemical contributions recoverable without the 58c decoder?
# Unit: one chemical strand difference in one selected pool and control screen.
# Inputs: 57b independently aligned labels, 57e workbook and FASTA design,
# original evoC ZIP, 45a sample IDs.
# Outputs: 58_evoc/tables/{independent_fits.tsv,reconciled_effects.tsv}
# Working directory: research/R
# Rscript 58_evoc/section_58f_repeat_from_bytes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "58_evoc/tables"
archive <- "../investigations/evoc_strands/input/evoc_strands.zip"
control <- read.delim("57_em/tables/reference_labels.tsv.gz")
design <- readRDS("57_em/tables/workbook_design.rds")
identities <- read.delim("45_acquisition/tables/libraries.tsv")
measure <- c("T","M","H","untyped")
rules <- c("each1","all1","all3")
members <- unzip(archive,list=TRUE)$Name
samples <- sub("[.]bin$","",members[members!="manifest.json"])
stopifnot(length(samples)==16L,setequal(samples,identities$sample_id),nrow(design)==nrow(control))

# 1. Each record consists of five plus fields then five minus fields.
# Reconstruct untyped as the residual of three measured differences
# here, independently of the calculation from integer counts in 58c.
read_differences <- function(id) {
  stream <- unz(archive,paste0(id,".bin"),open="rb")
  on.exit(close(stream))
  raw <- readBin(stream,"integer",n=nrow(control)*10L+1L,size=2L,signed=FALSE,endian="little")
  stopifnot(length(raw)==nrow(control)*10L)
  rows <- matrix(raw,nrow=10L)
  plus <- rows[3, ]+rows[4, ]
  minus <- rows[8, ]+rows[9, ]
  stopifnot(all(plus<=rows[5, ]),all(minus<=rows[10, ]))
  d <- t(rows[c(3,1,2), ]/rep(plus,each=3)-rows[c(8,6,7), ]/rep(minus,each=3))*100
  y <- cbind(d,d[,1]-d[,2]-d[,3])
  colnames(y) <- measure
  list(depth=pmin(plus,minus),response=y)
}
observed <- setNames(lapply(samples,read_differences),samples)
minimum <- Reduce(pmin,lapply(observed,"[[","depth"))
cat(sum(minimum>0),"common dyads and",sum(minimum>=3),"at depth three\n")

# 2. Name the held-out libraries directly. A control screen using
# adult batch 1 leaves batch 2 to supply both genotype outcomes.
fit_library <- function(id,gain,assignment) {
  x <- observed[[id]]
  label <- data.frame(sample=id,group="gain",assignment)
  covered <- list(each1=x$depth>=1,all1=minimum>=1,all3=minimum>=3)
  bind_rows(lapply(rules,function(rule) {
    selected <- covered[[rule]] & gain
    model <- lm.fit(design[selected, ],x$response[selected, ])
    stopifnot(model$rank==7L,all(is.finite(model$coefficients)))
    data.frame(label,rule,available=sum(selected),field=measure,t(model$coefficients),row.names=NULL)
  }))
}
fits <- list()
for (early in 1:2) for (adult in 1:2) {
  young <- if (early==1) with(control,(total0+total2)/2) else with(control,(total1+total3)/2)
  older <- if (adult==1) with(control,(total8+total10)/2) else with(control,(total9+total11)/2)
  gain <- control$wide & control$tail==1 & older-young>=20
  for (sex in c("F","M")) for (gt in c("ctrl","mut")) for (age in c("P12","adult")) {
    id <- if (age=="P12") paste("evoC-Bap1-P12",gt,sex,3L-early,sep="-") else
          paste0("evoC-Bap1-",gt,"-",sex,if (adult==1L) "-B2" else "")
    stopifnot(id %in% samples)
    assignment <- data.frame(screen=10L*early+adult,age,sex,genotype=gt)
    fits[[length(fits)+1L]] <- fit_library(id,gain,assignment)
  }
}
results <- bind_rows(fits)
print(results %>% filter(field=="T") %>% group_by(rule,age,genotype) %>%
      summarise(minimum=min(available),maximum=max(available),A=mean(A),.groups="drop"))
write_precise(results,file.path(tables,"independent_fits.tsv"))

# 3. Recover the age interaction in both orders. Compare averaged
# coefficients within each chemical species and coverage definition.
columns <- colnames(design)
conditions <- results %>% group_by(rule,field,age,genotype) %>%
  summarise(across(all_of(columns),mean),.groups="drop")
effects <- list()
for (rule_name in rules) for (form in measure) {
  q <- filter(conditions,rule==rule_name,field==form)
  b <- as.matrix(q[columns])
  colnames(b)[1] <- "intercept"
  rownames(b) <- paste(q$age,q$genotype)
  early <- b["P12 mut", ]-b["P12 ctrl", ]
  adult <- b["adult mut", ]-b["adult ctrl", ]
  normal <- b["adult ctrl", ]-b["P12 ctrl", ]
  mutant <- b["adult mut", ]-b["P12 mut", ]
  stopifnot(max(abs((mutant-normal)-(adult-early)))<1e-12)
  y <- rbind(P12=early,adult=adult,normal=normal,mut_age=mutant,interaction=mutant-normal)
  effects[[paste(rule_name,form)]] <- data.frame(rule=rule_name,field=form,
                                         contrast=rownames(y),y,row.names=NULL)
}
changes <- bind_rows(effects)
print(select(filter(changes,contrast=="interaction"),rule,field,A,B,TM))
write_precise(changes,file.path(tables,"reconciled_effects.tsv"))
cat(nrow(results),"fits and",nrow(changes)*length(columns),"contrasts in",tables,"\n")
