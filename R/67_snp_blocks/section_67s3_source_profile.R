# 67_snp_blocks/section_67s3_source_profile.R
# Does a particular strain's private allele profile account for the H3K27me1 excess?
# Unit    A library and private strain or shared11 panel inside k6-defined B6 windows.
# Inputs  67b batch labels, 67q B6 calls and surviving alternate counts or 67s full-site counts.
# Outputs 67_snp_blocks/strain/{me1_strain,pooled_profiles,genotype_profiles,private_percent}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67s3_source_profile.R

source("shared/precision.R")
input <- Sys.getenv("SNP_STRAIN_COUNTS","../reviews/opus_audit/snp_blocks/verify/results")
out <- Sys.getenv("SNP_STRAIN_OUTPUT","67_snp_blocks/strain")
genome <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
samples <- subset(read.delim("67_snp_blocks/tables/libraries.tsv"),depth=="subsampled")
calls <- read.delim(file.path(genome,"historical/genome_window_calls.tsv.gz"))
data.table::setDTthreads(1L)
d <- data.table::fread(file.path(input,"me1_strain.tsv"),select=c("lib","sites","alt","reads"),
                        data.table=FALSE)
stopifnot(!anyDuplicated(d[c("lib","sites")]),setequal(d$lib,samples$lib),all(table(d$lib)==12L))
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. These profiles were measured where the independent k6 ratio
# was below 0.15 with at least 20 observations. That mask differs
# from the 2 Mb shared11 screen in 67s2. Keep the contributing Mb
# separate from the site totals, which survived only in aggregate.
b6 <- subset(calls,lib %in% samples$lib & call=="B6")
print(table(b6$lib))
write_precise(b6,file.path(out,"b6_selected_windows.tsv.gz"))
d$alt_frac <- d$alt/d$reads
write_precise(d,file.path(out,"me1_strain.tsv"))
wide <- reshape(d[c("lib","sites","alt_frac")],idvar="lib",timevar="sites",direction="wide")
names(wide) <- sub("^alt_frac[.]","",names(wide))
wide[-1L] <- lapply(wide[-1L],function(f) 100*f)
print(wide[c("lib","BALB_cJ","129S5SvEvBrd","shared11")])
write_precise(wide,file.path(out,"private_percent.tsv"))

# 2. Sum ALT and total observations before dividing across libraries.
# The other marks form one comparison group. Collection dates are
# recorded metadata rather than inferred from the observed fractions.
j <- match(d$lib,samples$lib)
d$genotype <- samples$genotype[j]
d$group <- ifelse(samples$assay[j]=="H3K27me1",paste0("me1_",samples$collection_date[j]),"ub_ac_me3")
groups <- unique(d[c("group","lib","genotype")])
print(with(groups,table(group,genotype)))
pooled <- aggregate(cbind(alt,reads)~group+sites,d,sum)
pooled$pct <- 100*pooled$alt/pooled$reads
print(subset(pooled,sites %in% c("BALB_cJ","129S5SvEvBrd","shared11")))
write_precise(pooled,file.path(out,"pooled_profiles.tsv"))

# 3. A similar profile in mutant and control libraries argues
# against a simple genotype-specific admixture. The source of the
# DNA cannot be assigned to an animal or reagent with these counts.
by_genotype <- aggregate(cbind(alt,reads)~group+genotype+sites,d,sum)
by_genotype$pct <- 100*by_genotype$alt/by_genotype$reads
print(subset(by_genotype,sites %in% c("BALB_cJ","shared11")))
write_precise(by_genotype,file.path(out,"genotype_profiles.tsv"))
cat("Saved shared and strain-private profiles to",out,"\n")
