# 54_biochemical_review/section_54b09c_maintenance_orientation.R
# Which strand of a published pair is described by the DNMT1 label?
# Unit    One six-base word in either orientation of each validation substrate.
# Inputs  Adam et al. retained supplement, 54e04 ranks and rates, 54e05 hairpin control.
# Outputs tables/dnmt1_labels.tsv, dnmt1_ratios.tsv and dnmt1_orientation.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b09c_maintenance_orientation.R

source("54_enzyme_controls/enzyme_inputs.R")
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
archive <- file.path(source_data,"dnmt1.zip")
ranks <- read_control("maintenance_ranks.tsv")
directions <- read_control("hairpin/DNMT1.tsv")
rates <- read_control("maintenance_rates.tsv")
gaps <- read_control("maintenance_differences.tsv")

# 1. These two Figure S8 labels were read from page 9. Identify
# the modified cytosine independently on page 15 (Table S1).
labels <- data.frame(description=c("good","bad"),displayed=c("TACGGA","CTCGCG"),
                     printed_HM=c(37,182),printed_OH=c(52,169),printed_UM=c(3,214))
stopifnot(sha(archive)=="7546912a1086918eb28546770c98c3f9f71b79a865e81c36e29ce298129d17b2")
pdf <- unzip(archive,files="D1_suppl_rev3.pdf",exdir=tempdir())
page <- system2("pdftotext",c("-layout","-f","15","-l","15",shQuote(pdf),"-"),stdout=TRUE)
upper <- sub(".*Bt-","",grep("Upper strand",page,value=TRUE))
lower <- sub(".* ","",grep("Lower strand HM",page,value=TRUE))
unmodified <- sub(".* ","",grep("Lower strand UM",page,value=TRUE))
stopifnot(length(upper)==2L,length(lower)==2L,
          all(sub("5m","",lower)==unmodified),all(reverse_word(unmodified)==upper))
# The two bases flanking 5mC on its 5' side and three after C form
# the six-base label. Read the opposite strand in its own direction.
cytosine <- regexpr("5mC",lower,fixed=TRUE)
stopifnot(all(cytosine>2L))
labels$modified_partner <- substring(unmodified,cytosine-2L,cytosine+3L)
labels$target <- reverse_word(labels$modified_partner)
labels$identifies_partner <- labels$displayed==labels$modified_partner
for (key in c("HM","OH","UM")) {
  labels[[paste0("label_",key)]] <- ranks[[key]][match(labels$displayed,ranks$hexamer)]
  labels[[paste0("target_",key)]] <- ranks[[key]][match(labels$target,ranks$hexamer)]
}
print(labels)

# 2. Treat the hemimethylated (HM) context as the numerator once
# per word. Take the mean after division. A ratio of means would
# give more influence to the largest OH or UM measurements.
summary_ratio <- function(denominator) {
  ratio <- ranks[[paste0("HM_",denominator)]]
  data.frame(denominator,n=length(ratio),mean=mean(ratio),min_word=ranks$hexamer[which.min(ratio)],
             minimum=min(ratio),max_word=ranks$hexamer[which.max(ratio)],maximum=max(ratio))
}
ratios <- rbind(summary_ratio("UM"),summary_ratio("OH"))
print(ratios)

# 3. Compare randomized assay orientation with the ordinal score.
# These tests use different experimental readouts. A correlation
# can support a mapping even if the validation label remains ambiguous.
ordinal <- rates[rates$score=="HM",]
direction <- gaps[gaps$score=="d_log_z_HM",]
orientation <- data.frame(readout=paste("right half",directions$matched,directions$case),
             n=256L,r_target=directions$r_log_target,r_partner=directions$r_log_opposite)
orientation <- rbind(orientation,data.frame(readout="HM vs ordinal over octamers",n=4096L,
             r_target=ordinal$plus_D1,r_partner=ordinal$minus_D1))
print(orientation)
print(direction[c("difference_D1","d_log_z_OH","d_log_z_UM")])
write_precise(labels,file.path(tables,"dnmt1_labels.tsv"))
write_precise(ratios,file.path(tables,"dnmt1_ratios.tsv"))
write_precise(orientation,file.path(tables,"dnmt1_orientation.tsv"))
cat("Saved the displayed and target sequences, ranks and orientation checks in",tables,"\n")
