# 65_gst_exposure/section_65ge13_count_evidence.R
# Can the pool counts and fitted comparisons recover the reported age and joint-gene decisions?
# Unit    Every eligible assay interval by stage, feature and chemical mark.
# Inputs  07c corrected counts, 09a model p values and coefficients, 09c equivalence
#         and 65ge09 local GST assignments.
# Outputs 65_gst_exposure/tables/{count_recheck.rds,count_families.tsv,changed_calls.tsv,
#         joint_totals.tsv,ambiguous_starts.tsv,reported_odds.tsv,reported_omissions.tsv}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge13_count_evidence.R

source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
stages <- c("P12","adult")
units <- c("peaks","genes")
marks <- c("mc","hmc","modc")
gene_results <- read_gst("gene_equivalence.tsv.gz",revised)
local <- read_local("gst_genes.tsv.gz")

# 1. Each of eight pools supplies its own percentage. Use the four
# pool means in each genotype. Recalculate q within stage, unit and
# chemical form before restricting to a histone or GST class.
recount <- function(stage,unit) {
  id <- paste(stage,unit,sep="_")
  samples <- read_gst(paste0(stage,"_samples.tsv"),new_counts)
  stopifnot(!anyDuplicated(samples$sample_id),
       sum(samples$condition=="mutant")==4L,sum(samples$condition=="control")==4L)
  mutant <- samples$condition=="mutant"
  sites <- as.data.frame(read_gst(paste0(id,".rds"),new_counts))
  x <- subset(sites,eligible)
  stopifnot(!anyDuplicated(x$row_id),all(x$zero_based_start==x$start-as.integer(unit=="peaks")),
       all(x$exclusive_end==x$end+as.integer(unit=="genes")))
  if (id=="P12_peaks") stopifnot(all(x$exclusive_end-x$zero_based_start==401L))
  counts <- function(label) as.matrix(x[paste0(samples$sample_id,"_",label)])
  depth <- counts("total_c")
  stopifnot(all(depth>0),all(counts("modc")<=depth),
            all(counts("mc")+counts("hmc")<=counts("modc")))
  fit <- read_gst(paste0(id,"_effects.tsv.gz"),revised)
  stopifnot(setequal(unique(fit$mark),marks))
  do.call(rbind,lapply(marks,function(mark) {
    row <- fit[fit$mark==mark,]
    stopifnot(identical(row$row_id,x$row_id),all(row$chrom==x$chrom),
       all(row$Annotation==x$Annotation),all(row$zero_based_start==x$zero_based_start),
       all(row$exclusive_end==x$exclusive_end))
    rate <- 100*counts(mark)/depth
    effect <- rowMeans(rate[,mutant])-rowMeans(rate[,!mutant])
    q <- p.adjust(row$p,"BH")
    call <- ifelse(q<threshold,sign(row$beta),0)
    changed <- x$archived & call!=row$original_call
    data.frame(stage,unit,mark,x[c("row_id","source_idx","chrom","zero_based_start",
       "exclusive_end","Annotation","archived","newly_testable")],
       original_call=row$original_call,effect,beta=row$beta,p=row$p,q,call,changed)
  }))
}
first <- recount("P12","peaks")
print(with(first,table(mark,newly_testable,call)))
tables <- list(P12_peaks=first,P12_genes=recount("P12","genes"),
               adult_peaks=recount("adult","peaks"),adult_genes=recount("adult","genes"))
summary <- do.call(rbind,lapply(tables,function(data) do.call(rbind,lapply(marks,function(form) {
  d <- data[data$mark==form,]
  data.frame(stage=d$stage[1],unit=d$unit[1],mark=form,n=nrow(d),newly_measured=sum(d$newly_testable),
             significant=sum(d$call!=0),down=sum(d$call<0),up=sum(d$call>0),changed=sum(d$changed))
}))))
print(summary)
write_precise(summary,file.path(local_tables,"count_families.tsv"))
changed <- do.call(rbind,lapply(tables,function(d) d[d$changed,]))
write_precise(changed,file.path(local_tables,"changed_calls.tsv"))
saveRDS(tables,file.path(local_tables,"count_recheck.rds"))

# 2. The count-based joint comparison requires 5mCG gain and 5hmCG
# loss on the same interval, each with q < 0.05. Support for total
# change inside a one-point margin is a separate two-sided requirement.
genes <- tables$adult_genes
mark_at <- function(name) {
  d <- genes[genes$mark==name,]
  i <- match(gene_results$source_idx,d$source_idx)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  d$call[i]
}
joint <- mark_at("mc")==1 & mark_at("hmc")== -1
stopifnot(identical(joint,gene_results$new_joint))
j <- gene_results[joint,]
inside <- j$inside_1<threshold
above <- j$above_1<threshold
below <- j$below_1<threshold
primary <- data.frame(genes=nrow(genes)/3,joint=nrow(j),point_inside=sum(abs(j$delta)<1),
                 supported_inside=sum(inside),above=sum(above),below=sum(below),
                 unresolved=sum(!(inside | above | below)))
print(primary)
write_precise(primary,file.path(local_tables,"joint_totals.tsv"))

# 3. A start and symbol do not uniquely identify a DNA record.
# Include the restored end when locating every GST outcome.
short <- gene_results[c("chrom","start","name")]
duplicates <- gene_results[duplicated(short) | duplicated(short,fromLast=TRUE),]
print(duplicates[c("chrom","start","name","exclusive_end")])
write_precise(duplicates,file.path(local_tables,"ambiguous_starts.tsv"))
m <- match(with(local,paste(chrom,start,gene,end)),
           with(gene_results,paste(chrom,start,name,exclusive_end)))
stopifnot(!anyNA(m),!anyDuplicated(m),all(local$n_local_clean>0L),
          all(local$new_joint==gene_results$new_joint[m]),!any(local$gene %in% duplicates$name))

# 4. Compare the odds of same-direction changes at H2AK119ub gain or
# loss sites versus the remaining below-threshold peaks. Repeat at
# local GST genes. No continuity correction enters these odds.
odds <- function(chrom,group,hit,dataset,mark) {
  stopifnot(setequal(chrom,autosomes),is.logical(group),is.logical(hit),!anyNA(group),!anyNA(hit))
  data <- do.call(rbind,lapply(c("none",autosomes),function(omit) {
    use <- chrom!=omit
    a <- sum(group & hit & use)
    n <- sum(group & use)
    b <- sum(!group & hit & use)
    m <- sum(!group & use)
    data.frame(dataset,mark,omit,agree=a,n,ref_agree=b,ref_n=m,OR=a*(m-b)/(b*(n-a)))
  }))
  q <- data[1,]
  half <- omit_width(log(data$OR[-1]))
  q$lo <- q$OR*exp(-half)
  q$hi <- q$OR*exp(half)
  list(full=q,omissions=data)
}
peak <- tables$adult_peaks
results <- list()
for (direction in c(1,-1)) for (form in c("mc","modc")) {
  name <- if (direction==1) "K119ub_Up" else "K119ub_Down"
  d <- peak[peak$mark==form & peak$Annotation %in% c(name,"K119ub_Invariant"),]
  target <- d$Annotation==name
  estimate <- odds(d$chrom,target,d$call==direction,name,form)
  results[[paste(name,form)]] <- estimate
}
results$GST <- odds(local$chrom,local$gain_local_new,local$new_joint,"local_GST","joint")
estimated <- do.call(rbind,lapply(results,"[[","full"))
print(estimated)
write_precise(estimated,file.path(local_tables,"reported_odds.tsv"))
write_precise(do.call(rbind,lapply(results,"[[","omissions")),file.path(local_tables,"reported_omissions.tsv"))

# 5. The reported descriptive gains use a one-ten-millionth point
# tolerance. The sign of the fitted coefficient supplies the test call.
positive <- do.call(rbind,lapply(c("mc","modc"),function(form) {
   d <- peak[peak$mark==form & peak$Annotation %in% c("K119ub_Up","K119ub_Invariant"),]
   selected <- d$Annotation=="K119ub_Up"
   data.frame(mark=form,positive=sum(d$effect[selected]>1e-7),
     reference_positive=sum(d$effect[!selected]>1e-7),median_pp=median(d$effect[selected]),
     called_loss=sum(d$call[selected]== -1),below_threshold=sum(d$call[selected]==0))
}))
print(positive)
write_precise(positive,file.path(local_tables,"positive_effects.tsv"))
cat("Saved twelve BH families and five genomic comparisons in",local_tables,"\n")
