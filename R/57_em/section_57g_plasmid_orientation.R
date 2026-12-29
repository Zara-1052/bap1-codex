# 57_em/section_57g_plasmid_orientation.R
# Can a technical control produce the same genotype-linked strand association?
# Unit: one CpG dyad on pUC19 in one adult EM-seq pool.
# Inputs: 50d reconstructed control calls, pUC19 FASTA, 53d enzyme profiles.
# Outputs: 57_em/tables/plasmid{,_pools}.tsv, plasmid_data.tsv.gz and plasmid_mask.tsv.
# Working directory: research/R
# Rscript 57_em/section_57g_plasmid_orientation.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_model.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
calls <- read.delim("50_assay_controls/connected/tables/em_control_calls.tsv.gz")
samples <- paste0(rep(c("ctrl_","mut_"),each=4),pair_labels)
margins <- c(-1L,0L,10L,20L,50L,100L,200L)
left <- 237L
right <- 309L

# 1. Both strands should be highly protected here. The plasmid is
# circular for context lookup only. The original alignment stays fixed.
sequence <- as.character(Biostrings::readDNAStringSet(fasta)[["plasmid_puc19c"]])
positions <- sort(unique(calls$dyad))
stopifnot(nchar(sequence)==2686L,length(positions)==173L,min(diff(positions))>1L)
circular <- paste0(sequence,sequence,sequence)
center <- nchar(sequence)+positions+1L
observed <- substring(circular,center-3L,center+4L)
shifted <- paste0(substring(circular,center+18L,center+20L),"CG",
                  substring(circular,center+23L,center+25L))
words <- read_preferences()$words
context <- data.frame(base0=positions,observed,shifted,
          code=match(observed,words)-1L,shift=match(shifted,words)-1L)
stopifnot(!anyNA(context),all(substr(observed,4,5)=="CG"))
design <- strand_design(context)

# 2. Match each reverse call to the same forward cytosine. At each
# dyad the two percentages use their own denominators. Equal weight
# across dyads and pooling all reads give different controls.
paired <- function(id) {
  library <- subset(calls,sample==id)
  plus <- subset(library,strand=="F")
  minus <- subset(library,strand=="R")
  stopifnot(!anyDuplicated(plus$dyad),!anyDuplicated(minus$dyad),
            setequal(plus$dyad,positions),setequal(minus$dyad,positions),
            all(library$coverage>0),all(library$m<=library$coverage),
            all(abs(100*library$m/library$coverage-library$freqC)<=.00500001))
  plus <- plus[match(positions,plus$dyad),]
  minus <- minus[match(positions,minus$dyad),]
  stopifnot(all(plus$base+1==minus$base))
  data.frame(sample=id,base0=positions,plus=100*plus$m/plus$coverage,
             minus=100*minus$m/minus$coverage,plus_n=plus$coverage,minus_n=minus$coverage,
             design,row.names=NULL)
}
pools <- setNames(lapply(samples,paired),samples)
first <- pools$ctrl_M1
print(head(first))
print(with(first,c(average=mean((plus+minus)/2),
             pooled=sum(plus*plus_n+minus*minus_n)/sum(plus_n+minus_n))))

# 3. A depth anomaly at [237,309) could distort one direction. Exclude
# both sides when either base touches the interval, then widen it.
# Padding -1 keeps every dyad. Only the response changes between fits.
included <- function(pad) pad<0 | positions+1L<left-pad | positions>=right+pad
control_fit <- function(d) {
  y <- with(d,cbind(gap=plus-minus,log_depth_ratio=log2(plus_n/minus_n),level=(plus+minus)/2))
  fit <- lm.fit(as.matrix(d[strand_terms]),y)
  stopifnot(fit$rank==length(strand_terms))
  slopes <- as.vector(t(fit$coefficients))
  names(slopes) <- paste(rep(strand_terms,each=3),colnames(y),sep="_")
  with(d,c(gap=mean(y[,1]),mean_log_depth_ratio=mean(y[,2]),level=mean(y[,3]),
      pooled_level=sum(plus*plus_n+minus*minus_n)/sum(plus_n+minus_n),
      forward_calls=sum(plus_n),reverse_calls=sum(minus_n),slopes))
}
print(control_fit(first[included(10),])[c("gap","A_gap","TM_gap","A_log_depth_ratio")])

# 4. Subtract the same sex and batch control within each pair. Four
# differences give three degrees of freedom for the pool interval.
fits <- masks <- measurements <- contrasts <- list()
for (pad in margins) {
  keep <- included(pad)
  key <- as.character(pad)
  masks[[key]] <- data.frame(pad,context,keep)
  values <- lapply(pools,function(z) z[keep,])
  if (pad %in% c(-1,10)) measurements[[key]] <- bind_rows(values) %>% mutate(pad=pad,.after=sample)
  all_fits <- do.call(rbind,lapply(values,control_fit))
  fits[[key]] <- data.frame(sample=samples,pad,dyads=sum(keep),all_fits,row.names=NULL)
  change <- all_fits[5:8,]-all_fits[1:4,]
  rownames(change) <- pair_labels
  effect <- colMeans(change)
  half <- qt(.975,3)*apply(change,2,sd)/2
  contrasts[[key]] <- data.frame(pad,dyads=sum(keep),field=colnames(all_fits),
           control=colMeans(all_fits[1:4,]),mutant=colMeans(all_fits[5:8,]),
           effect,lo=effect-half,hi=effect+half,t(change),row.names=NULL)
}
report <- bind_rows(contrasts)
print(subset(report,field=="A_gap",select=c(pad,dyads,control,mutant,effect,lo,hi)))
write_precise(report,file.path(em_tables,"plasmid.tsv"))
write_precise(bind_rows(masks),file.path(em_tables,"plasmid_mask.tsv"))
write_precise(bind_rows(fits),file.path(em_tables,"plasmid_pools.tsv"))
write_precise(bind_rows(measurements),file.path(em_tables,"plasmid_data.tsv.gz"))
cat(nrow(report),"pUC19 contrasts saved in",em_tables,"\n")
