# 67_snp_blocks/section_67a_reference_files.R
# Which exact strain calls define the non-C57BL/6J reference panel?
# Unit    One GRCm38 strain-specific SNP VCF in Mouse Genomes Project REL-1505.
# Inputs  Archived EBI receipt and any VCFs already staged locally in MGP_VCF_DIR.
# Outputs 67_snp_blocks/mgp_files.tsv and tables/reference_status.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67a_reference_files.R

# Keep retrieval separate from analysis. Point MGP_VCF_DIR at the
# local directory containing these thirteen compressed files.
folder <- Sys.getenv("MGP_VCF_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"mgp"))
root <- "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs"
log <- "../reviews/opus_audit/snp_blocks/logs/download_vcfs_v2.log"
out <- "67_snp_blocks"
strains <- c("129S1_SvImJ","129P2_OlaHsd","129S5SvEvBrd","C57BL_6NJ","C57BL_10J",
             "FVB_NJ","BALB_cJ","DBA_2J","CBA_J","C3H_HeJ","A_J","AKR_J","NOD_ShiLtJ")
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)

# 1. Preserve strain order because it determines the bit assigned to
# each strain in the union. Check file identity by both size and digest.
success <- grep(" OK ",readLines(log),value=TRUE)
rows <- read.table(text=success,col.names=c("time","filename","result","md5","bytes","attempts"))
filenames <- paste0(strains,".mgp.v5.snps.dbSNP142.vcf.gz")
stopifnot(!anyDuplicated(rows$filename),setequal(rows$filename,filenames))
ordered <- rows[match(filenames,rows$filename),]
panel <- data.frame(strain=strains,filename=filenames,bytes=ordered$bytes,md5=ordered$md5,
                    url=paste0(root,"/",filenames))
write.table(panel,file.path(out,"mgp_files.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

# 2. A file with a matching name but the wrong content cannot enter
# the site selection. Nothing here contacts EBI or modifies input data.
path <- file.path(folder,panel$filename)
actual <- file.size(path)
present <- !is.na(actual)
checksum <- rep(NA_character_,length(path))
checksum[present] <- unname(tools::md5sum(path[present]))
verified <- present & actual==panel$bytes & checksum==panel$md5
status <- data.frame(filename=panel$filename,present,actual_bytes=actual,actual_md5=checksum,verified)
print(status)
write.table(status,file.path(out,"tables","reference_status.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat(sum(panel$bytes),"compressed bytes in",nrow(panel),"files. Verified",sum(verified),"in",folder,"\n")
cat("Saved the reference list to",file.path(out,"mgp_files.tsv"),"\n")
