# 67_snp_blocks/section_67j3_ub_peak_sets.R
# Are gains or losses more numerous per megabase in the linked interval?
# Unit    One tested adult H2AK119ub peak assigned by midpoint or any overlap.
# Inputs  07b coordinates for each tested peak and 67j family-wise and core regions.
# Outputs 67_snp_blocks/tables/ub_diffbind_peaks_in_interval.tsv, peak_definitions.tsv, ub_diffbind_window_shares.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67j3_ub_peak_sets.R

source("shared/precision.R")
source("67_snp_blocks/fragment_queries.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
intervals <- read.delim(file.path(out,"genotype_associated_intervals.tsv"))
reference <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
sizes <- read.delim(paste0(reference,".fai"),header=FALSE,col.names=c("chr","size","offset","bases","bytes"))
peak <- peak_catalog()
regions <- list(full=subset(intervals,group=="fwer05"),core=subset(intervals,group=="core_span"),
                extended=data.frame(chrom="chr8",start_mb=46L,end_mb=69L,n_windows=23L))
data.table::setDTthreads(1L)

# 1. The initial comparison used 2,475 Mb, and the later inline
# review displayed the assembly length as 2,463 Mb. The rates use
# the unrounded length. Compare both outside density denominators.
genome_mb <- sum(sizes$size[sizes$chr %in% paste0("chr",1:19)])/1e6
sizes <- c(earlier=2475,rounded=round(genome_mb),assembly=genome_mb)
print(sizes)
stopifnot(all(peak$chrom %in% paste0("chr",1:19)))
definitions <- list()
for (policy in c("supplied","restored")) {
  start <- if (policy=="supplied") peak$start else peak$zero_based_start
  midpoint <- (start+peak$end)/2
  for (label in names(regions)) {
    area <- regions[[label]]
    inside <- touch <- rep(FALSE,nrow(peak))
    for (i in seq_len(nrow(area))) {
      chrom <- peak$chrom==area$chrom[i]
      lo <- area$start_mb[i]*1e6
      hi <- area$end_mb[i]*1e6
      inside <- inside | (chrom & midpoint>=lo & midpoint<hi)
      touch <- touch | (chrom & peak$end>lo & start<hi)
    }
    mb <- sum(area$n_windows)
    for (class in c("up","down","invariant")) {
      use <- peak$class==class
      counts <- sum(inside & use)
      outside <- sum(!inside & use)
      definitions[[paste(policy,label,class)]] <- data.frame(policy,peaks=class,interval=label,
         n_inside=counts,overlap=sum(touch & use),per_mb_inside=counts/mb,n_outside=outside,
         per_mb_outside=outside/(sizes["earlier"]-mb),per_mb_rounded=outside/(sizes["rounded"]-mb),
         per_mb_assembly=outside/(sizes["assembly"]-mb),row.names=NULL)
    }
  }
}
rates <- do.call(rbind,definitions)
primary <- subset(rates,policy=="supplied" & interval!="extended",
                  c(peaks,interval,n_inside,per_mb_inside,n_outside,per_mb_outside))
primary <- primary[order(match(primary$peaks,c("up","down","invariant"))),]
print(primary)
write_precise(primary,file.path(out,"ub_diffbind_peaks_in_interval.tsv"))
write_precise(rates,file.path(out,"peak_definitions.tsv"))

# 2. A megabase may have few measured peaks even when its proportion
# of gains is large. Include in the share calculation only windows
# with at least one tested peak, regardless of its class.
assignment <- data.frame(chrom=peak$chrom,mb=(peak$start+peak$end)%/%2L%/%1000000L,
                         down=peak$class=="down",invariant=peak$class=="invariant",up=peak$class=="up")
restored_mb <- (peak$zero_based_start+peak$end)%/%2L%/%1000000L
changed <- restored_mb!=assignment$mb
write_precise(data.frame(peak[changed,],restored_mb=restored_mb[changed]),file.path(out,"changed_peak_bins.tsv"))
cat(sum(changed),"midpoint megabase changes on restoring the left base\n")
summary <- aggregate(cbind(down,invariant,up)~chrom+mb,assignment,sum)
summary <- summary[order(summary$chrom,summary$mb,method="radix"),]
summary$n <- rowSums(summary[c("down","invariant","up")])
summary$up_share <- summary$up/summary$n
stopifnot(sum(summary$n)==nrow(peak))
write_precise(summary,file.path(out,"ub_diffbind_window_shares.tsv.gz"))
cat(nrow(summary),"occupied autosomal windows saved in",out,"\n")
