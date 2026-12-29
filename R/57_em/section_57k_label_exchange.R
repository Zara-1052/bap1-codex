# 57_em/section_57k_label_exchange.R
# Does the genotype assignment give a more negative slope than its alternatives?
# Unit: a matched adult pool pair carrying the same label in evoC and EM-seq.
# Inputs: 57a EM panel, 45a tile percentages and 01f shared donor assignments.
# Outputs: 57_em/tables/exchange_inputs.rds, exchange_sites.rds, exchange_screens.tsv.gz,
# exchanges.tsv and exchange_counts.tsv.
# Working directory: research/R
# Rscript 57_em/section_57k_label_exchange.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_model.R")
em <- em_panel()
key <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
pools <- read.delim("45_acquisition/tables/libraries.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
general <- which(em$panel$background)
panel <- em$panel[general,]
design <- strand_design(panel)
minimum <- em$min_depth[general]
depths <- c(1L,3L)

# 1. Restrict to the independent 0.5% draw. Keeping the extra 15%
# tail sample after changing control labels would favor the real screen.
# Look up the relevant window for each individual sampled site.
tile_totals <- function(chr) {
  selected <- panel[panel$chrom==chr,]
  grid <- read_500(chr)
  k <- match(selected$start,grid$start)
  if (anyNA(k)) {print(selected[is.na(k),1:3]);stop("Missing tile")}
  stopifnot(!anyDuplicated(grid$start),all(grid$clean[k]),all(grid$n[k]>=5L))
  data.frame(chrom=chr,pos0=selected$pos0,start=selected$start,
             wide=grid$wide[k],as.data.frame(grid)[k,paste0("total",0:15)],row.names=NULL)
}
blocks <- parallel::mclapply(autosomes,tile_totals,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(blocks,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",blocks[[bad[1]]])
tiles <- bind_rows(blocks)
stopifnot(all(panel$pos0==tiles$pos0),identical(panel$chrom,tiles$chrom))
values <- as.matrix(tiles[paste0("total",0:15)])
stopifnot(all(is.finite(values)),min(values)>=0,max(values)<=100)
cat(length(general),"background sites,",sum(tiles$wide),"in the wide selection\n")

# 2. Each EM pair includes the same donors as two adult evoC pools.
# Match by ID before switching the sex order from female-first to male-first.
assignment <- distinct(key,em_sample,sample,sex,batch,condition)
assignment <- assignment[match(em$samples,assignment$em_sample),]
assignment$column <- match(assignment$sample,pools$sample_id)
print(assignment)
stopifnot(identical(pools$offset,0:15),all(assignment$column==c(11,12,9,10,15,16,13,14)),
          all(table(key$em_sample)==3),all(subset(pools,stage=="P12")$condition[1:4]=="control"))
# Rows of this matrix select the original or exchanged adult control.
control_columns <- matrix(assignment$column,2,4,byrow=TRUE,dimnames=list(c("original","swapped"),pair_labels))
gaps <- em$percent[general,,1]-em$percent[general,,2]
shifts <- gaps[,5:8]-gaps[,1:4]
colnames(shifts) <- pair_labels
saveRDS(list(keys=assignment,general=general,tiles=tiles,shifts=shifts,minimum=minimum),
        file.path(em_tables,"exchange_inputs.rds"))

# 3. Check the observed selection first. Two batches of adult control
# pairs and two early assignments give four distinct normal trajectories.
trajectory <- function(controls,early) {
  change <- rowMeans(values[,controls])-rowMeans(values[,c(early,early+2L)])
  list(gain=change>=20,loss=change<= -20,stable=abs(change)<=5)
}
for (screen in age_screens) {
  suffix <- as.integer(strsplit(screen,"")[[1]])
  masks <- trajectory(control_columns[1,c(0L,2L)+suffix[2]],suffix[1])
  for (group in names(masks)) stopifnot(all((tiles$wide & masks[[group]])==panel[[paste0(group,screen)]]))
}
# For example 1000 exchanges only M1. Its EM change switches sign.
# A measurement on batch 2 also uses the reassigned M1 for selection.
choices <- as.matrix(expand.grid(F2=0:1,F1=0:1,M2=0:1,M1=0:1)[pair_labels])
rownames(choices) <- apply(choices,1,paste0,collapse="")
print(choices[c("0000","1000"),])

# 4. Refit from the exchanged control screen. In each model the average
# of the male and female coefficients equals the slope on their mean.
fit_assignment <- function(label) {
  swap <- choices[label,]
  assigned <- control_columns[cbind(1L+swap,1:4)]
  change <- sweep(shifts,2,1-2*swap,"*")
  rows <- sites <- list()
  for (batch in 1:2) {
    measure <- c(batch,batch+2L)
    screen <- setdiff(1:4,measure)
    response <- cbind(mean=rowMeans(change[,measure]),change[,measure])
    for (early in 1:2) {
      masks <- trajectory(assigned[screen],early)
      for (depth in depths) for (group in names(masks)) {
        i <- which(tiles$wide & minimum>=depth & masks[[group]])
        x <- design[i,]
        fit <- lm.fit(x,response[i,])
        b <- fit$coefficients
        stopifnot(fit$rank==ncol(x),kappa(x,exact=TRUE)<100,max(abs(b[,1]-rowMeans(b[,2:3])))<1e-8)
        name <- paste(label,early,batch,depth,group)
        rows[[name]] <- data.frame(assignment=label,early,measured_batch=batch,depth,group,n=length(i),
            male=b["A",2],female=b["A",3],t(b[,1]),row.names=NULL)
        sites[[name]] <- i
      }
    }
  }
  list(rows=bind_rows(rows),sites=sites)
}
fits <- lapply(rownames(choices),fit_assignment)
detail <- bind_rows(lapply(fits,"[[","rows"))
saveRDS(do.call(c,lapply(fits,"[[","sites")),file.path(em_tables,"exchange_sites.rds"))

# 5. Compare the same exchange across groups. Every label assignment
# counts once, including the observed labels. Sixteen exchanges leave
# little resolution for a tail probability.
fields <- c(strand_terms,"male","female")
summaries <- detail %>% group_by(assignment,depth,group) %>%
   summarise(across(all_of(fields),mean),n_min=min(n),n_max=max(n),.groups="drop")
gain <- filter(summaries,group=="gain")
stable <- filter(summaries,group=="stable")
stopifnot(identical(gain[1:2],stable[1:2]))
delta <- data.frame(gain[1:2],group="gain_minus_stable",gain[fields]-stable[fields])
combined <- bind_rows(summaries,delta)
tails <- combined %>% tidyr::pivot_longer(all_of(strand_terms[-1]),names_to="term") %>%
   group_by(depth,group,term) %>%
   summarise(observed=value[assignment=="0000"],at_or_below=sum(value<=observed),
             abs_at_least=sum(abs(value)>=abs(observed)),min=min(value),max=max(value),n=n(),.groups="drop")
stopifnot(all(tails$n==16))
print(filter(tails,term=="A"))
write_precise(detail,file.path(em_tables,"exchange_screens.tsv.gz"))
write_precise(combined,file.path(em_tables,"exchanges.tsv"))
write_precise(tails,file.path(em_tables,"exchange_counts.tsv"))
cat(nrow(detail),"screen models and",nrow(tails),"exchange tests saved in",em_tables,"\n")
