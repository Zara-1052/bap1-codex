# Rscript verification/external/check_80ef.R
# Exact count arrays, inherited region measurements and flags.
# For log2 and average differences and map readback, allow 2e-12,
# covering binary64 differences in log2, decimal input and summation.
# Measure even near-zero sign changes instead of discarding them.
source("shared/formats.R")
source("shared/retained_file.R")
source("shared/precision.R")
source("verification/core/compare.R")
source("80_discordance/regional_fields.R")
old <- "../investigations/discordance/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- region_directory()
tag <- if (Sys.getenv("BAP1_DISCORD_INPUT")=="retained") "80ef_retained" else "80ef"
if(nzchar(Sys.getenv("BAP1_DISCORD_REF"))) tag <- paste0(tag,"_rebuilt")
data.table::setDTthreads(1L)
grid <- readRDS(file.path(out,"grid_counts.rds"))
a <- regional_data()
b <- read_parquet(local_object(file.path(old,"regional.parquet")))
key <- c("chrom","start","end")
stopifnot(identical(a[key],b[key]) || all(a$chrom==b$chrom & a$start==b$start & a$end==b$end))
checks <- list()
checks$counts <- compare_tables(grid,file.path(old,"grid_counts.parquet") |> read_parquet(),"counts")
fields <- setdiff(names(b),c(context_variables(),names(readRDS(file.path(discord_tables,"regional_CG.rds"))),
                           "mb","chr_n","valid","map_ok"))
checks$combined <- compare_tables(a,b,"regional",key,fields,2e-12)
release <- read_tsv(file.path(old,"release_check.tsv"))
measure <- read_tsv(file.path(out,"release_check.tsv"))
checks$release <- compare_tables(measure[names(release)],release,"track and count differences",
               "field",setdiff(names(release),"field"),2e-12)
report <- lapply(fields,function(name) {
  x <- a[[name]]
  y <- b[[name]]
  j <- which(sign(x)!=sign(y))
  data.frame(field=name,tested=sum(!is.na(y)),changed=length(j),at=if (length(j))
             paste(a$chrom[j[1]],a$start[j[1]]) else NA_character_,
      magnitude=max(c(0,abs(x[j]),abs(y[j]))))
})
decisions <- do.call(rbind,report)
print(decisions[decisions$changed!=0, ])
write_precise(decisions,file.path("verification/external",paste0(tag,"_signs.tsv")))
# The initial panel lacked kept_bp. Adding it later preserved all
# earlier fields. Test the former staging file only if available.
# replay_80.py independently reconstructs all fields after retirement.
temp <- file.path(work,"retained/discordance/regional_new.pq")
if (file.exists(temp)) {
  archived <- read_parquet(temp)
  stopifnot(setequal(names(archived),names(b)))
  checks$staging <- compare_tables(archived,b,"failed replacement")
}
save_comparison(do.call(rbind,checks),file.path("verification/external",paste0(tag,".tsv")))
