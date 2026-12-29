# 46_ring_dna/historical/section_46ab2_constant_peaks.R
# How can a tested peak have a missing signed coefficient?
# Unit is an H2AK119ub summit with a full-width test of one DNA mark.
# Inputs are 03a peaks, 07c tested coordinates, 08b adult fits and the
# 46k summit roster. All use the historical endpoint convention.
# Outputs are historical/constant_peaks.tsv, constant_summary.tsv and
# missing_full_tests.tsv. The first attempt stopped before reporting rates.
# Working directory is research/R.
# Rscript 46_ring_dna/historical/section_46ab2_constant_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "46_ring_dna/historical"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
read_table <- function(path) data.table::fread(path,data.table=FALSE,na.strings="NA")
peaks <- read_table("03_regions/tables/ub.tsv.gz")
tested <- read_table("07_regional_counts/historical/adult_peaks_records.tsv.gz")
models <- read_table("08_pool_models/historical/peaks_sex_batch_models.tsv.gz")
measurements <- readRDS("46_ring_dna/tables/properties.rds")
cutoff <- .05

# 1. Some summits have no full-width test. Distinguish that loss from
# a measured peak whose coefficient cannot be estimated. The original
# full-width test copied the one-based left coordinate into BED.
key <- c("chrom","start","end")
locations <- peaks %>% transmute(chrom,start=start+1L,end,row=row_number()-1L,center,direction)
full <- inner_join(locations,select(tested,all_of(key),source_idx),by=key,relationship="one-to-one")
roster <- measurements %>% filter(panel=="ub") %>% select(row,chrom,center,direction,ring_direction)
address <- c("row","chrom","center","direction")
absent <- anti_join(roster,full,by=address)
present <- inner_join(roster,full,by=address,relationship="one-to-one")
stopifnot(nrow(full)==nrow(tested),nrow(absent)+nrow(present)==nrow(roster))
print(count(absent,direction))
write_precise(absent,file.path(out,"missing_full_tests.tsv"))

# 2. Only apply the coefficient's sign when the q value passes.
# Multiplying by zero still gives NA for a missing coefficient. This
# diagnostic illustrates the failure. The lost caller's exact expression
# was not retained. Every failed row must already have a null test result.
fit <- models %>% filter(method=="edgeR",mark %in% c("mc","hmc","modc")) %>%
    select(source_idx,mark,delta,beta,q)
stopifnot(!anyDuplicated(fit[c("source_idx","mark")]))
calls <- inner_join(present,fit,by="source_idx",relationship="one-to-many") %>%
    mutate(missing_beta=is.na(beta),product=sign(beta)*(q<cutoff),
           signed_call=if_else(q<cutoff,sign(beta),0))
bad <- calls %>% filter(!is.finite(q) | (missing_beta & (delta!=0 | q!=1)) | !is.finite(signed_call))
if(nrow(bad)) {print(head(bad));stop("Check the constant-peak interpretation")}
stopifnot(nrow(calls)==3*nrow(present),all(is.na(calls$product)==calls$missing_beta),
          all(calls$signed_call[!calls$missing_beta]==calls$product[!calls$missing_beta]))
constant <- filter(calls,missing_beta)
print(head(select(constant,row,chrom,center,direction,mark,delta,beta,q,product,signed_call)))
write_precise(constant,file.path(out,"constant_peaks.tsv"))

# 3. The test population includes these constant peaks. In the gain
# panel this is the denominator used by the historical branch of 46ab.
counts <- calls %>% group_by(mark,direction) %>%
    summarise(peaks=n(),unestimable=sum(missing_beta),loss=sum(signed_call<0),
              no_call=sum(signed_call==0),gain=sum(signed_call>0),
              changed_among_estimable=sum(product!=signed_call,na.rm=TRUE),.groups="drop")
print(counts)
write_precise(counts,file.path(out,"constant_summary.tsv"))
cat(nrow(present),"matched summits and",nrow(absent),"without tests. Saved tables in",out,"\n")
