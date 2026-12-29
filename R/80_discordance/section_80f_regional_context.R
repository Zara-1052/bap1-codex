# 80_discordance/section_80f_regional_context.R
# Where can local chromatin, transcription, non-CG and CG changes be compared?
# Unit: an occupied 25 kb bin in the earlier contact study, with one parent megabase.
# Inputs: 34v1 context, 80a integer-count means, 80b masks, 80e chromatin
# and 26c/h megabase maps. The supplied-input route is documented separately.
# Outputs: 80_discordance/tables/{regional.rds,release_check.tsv,megabase_map.tsv,
# region_support.tsv.gz,regional_losses.tsv.gz,lab_roles.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80f_regional_context.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_fields.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- region_directory()
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- Sys.getenv("BAP1_DISCORD_INPUT","rebuilt")
map_files <- if (input=="retained") "../investigations/ub_composition/results" else "26_background/tables/maps"
minimum <- 10L
bin_width <- 25000L
data.table::setDTthreads(1L)
dna <- as.data.frame(readRDS(file.path(discord_tables,"regional_CG.rds")))
histones <- readRDS(file.path(out,"regional_chromatin.rds"))
roster <- read.delim("45_acquisition/tables/libraries.tsv")
mask <- region_exclusions()
fields <- context_variables()
if (input=="retained") {
  previous <- read_parquet(file.path(work,"retained/contacts/context25.parquet"),fields)
} else {
  previous <- as.data.frame(readRDS("34_regional/tables/context25.rds"))[fields]
}

# 1. Join only on the full chromosome and fixed start key. The DNA
# grid can end before the last partial reference bin. The original
# 25 kb panel contains only full bins. Preserve the unused keys.
keys <- c("chrom","start")
stopifnot(!anyDuplicated(previous[keys]),all(previous$end-previous$start==bin_width),
          all(previous$start%%bin_width==0),!anyDuplicated(dna[keys]),!anyDuplicated(histones[keys]))
unselected <- bind_rows(DNA=anti_join(dna[c(keys,"exact_n")],previous,by=keys),
                chromatin=anti_join(histones[keys],previous,by=keys),.id="source")
x <- previous %>% left_join(dna,by=keys,relationship="one-to-one") %>%
                 left_join(histones,by=keys,relationship="one-to-one")
stopifnot(nrow(x)==nrow(previous),all(x$exact_n>=1L),all(x$exact_n<=x$ncg))
x$mb <- x$start%/%1000000L
x$chr_n <- as.integer(sub("chr","",x$chrom))
masked <- overlaps_bed(x,mask)
x$valid <- !masked & x$exact_n>=minimum & is.finite(x$all_CAC_diff)
noncg <- paste0("all_",c("CAC","CC","CTC","other_CA"),"_diff")
stopifnot(all(is.finite(as.matrix(x[x$valid,noncg]))))
cat(nrow(x),"bins with",sum(x$ncg),"fraction-track and",sum(x$exact_n),"integer-count dyads\n")
print(head(x[x$exact_n<x$ncg,c(keys,"ncg","exact_n")]))
write_precise(unselected,file.path(out,"regional_losses.tsv.gz"))

# 2. Calculate a single pool's H share after averaging its CpG
# percentages. The denominator is M + H. Untyped modified calls
# contribute to T but cannot be assigned to either component.
print(head(data.frame(chrom=x$chrom,start=x$start,M=x$M8,H=x$H8,T=x$T8,
                      share=100*x$H8/(x$M8+x$H8),untyped=x$T8-x$M8-x$H8)))
roles <- list(all=0:3,`1`=c(0L,2L),`2`=c(1L,3L))
roles_table <- bind_rows(lapply(names(roles),function(k)
             data.frame(part=k,roster[roster$offset%%4L %in% roles[[k]], ])))
write_precise(roles_table,file.path(out,"lab_roles.tsv"))

# 3. Compare mutant minus control within age and pool role. Check
# the older release before the new mask. Fraction tracks represent
# a different resolution and contain only the two typed modifications.
comparison <- list()
old_key <- c(T="total",H="hmc",M="mc",share="fraction")
for (age in c("adult","P12")) {
  ids <- roster$offset[roster$stage==age]
  marks <- setNames(lapply(c("T","H","M"),function(k) x[paste0(k,ids)]),c("T","H","M"))
  marks$share <- 100*marks$H/(marks$M+marks$H)
  for (part in names(roles)) for (key in names(marks)) {
    use <- roles[[part]]+1L
    y <- marks[[key]]
    ctrl <- Reduce(`+`,y[use])/length(use)
    mut <- Reduce(`+`,y[use+4L])/length(use)
    effect <- mut-ctrl
    prefix <- paste(age,key,sep="_")
    if (part=="all") {
      x[[prefix]] <- effect
      x[[paste0(prefix,"_ctrl")]] <- ctrl
      prior <- x[[paste(age,old_key[key],"response",sep="_")]]
      gap <- abs(effect-prior)
      comparison[[prefix]] <- data.frame(field=prefix,r=cor(effect,prior),med_abs_gap=median(gap),
             largest_abs_gap=max(gap),chrom=x$chrom[which.max(gap)],start=x$start[which.max(gap)],
             opposite_sign=sum(effect*prior<0))
    } else {
      x[[paste0(prefix,"_",part)]] <- effect
      x[[paste0(prefix,"_ctrl",part)]] <- ctrl
    }
  }
}
release <- bind_rows(comparison)
print(release)
write_precise(release,file.path(out,"release_check.tsv"))
stopifnot(min(release$r)>.95)

# 4. A single megabase is shared by up to forty bins. Average
# over collection dates for each quiet compartment, giving each date
# equal weight. Reuse the earlier decimal table reader at this handoff.
maps <- tsv_decimal(file.path(map_files,"map_pc1.tsv"),c("chrom","mb","ub_map","me1_map"))
dates <- tsv_decimal(file.path(map_files,"map_intergenic_by_date.tsv.gz"))
stopifnot(!anyDuplicated(dates[c("chrom","mb","mark","cls","date")]))
intergenic <- dates %>% group_by(chrom,mb,mark,cls) %>%
  summarise(lr=mean(lr,na.rm=TRUE),.groups="drop") %>%
  tidyr::pivot_wider(names_from=c(mark,cls),values_from=lr)
maps <- left_join(maps,intergenic,by=c("chrom","mb"),relationship="one-to-one")
x <- left_join(x,maps,by=c("chrom","mb"),relationship="many-to-one")
# The map can include DNA elsewhere in the megabase. Exclude the
# entire megabase if it can contain a Cre-linked bin.
broad_mask <- (x$chrom=="chr8" & x$mb>=30 & x$mb<=71) | (x$chrom=="chr6" & x$mb==64)
x$map_ok <- !is.na(x$ub_map) & !broad_mask
support <- x %>% transmute(chrom,start,ncg,exact_n,masked,below_minimum=exact_n<minimum,
         missing_CAC=is.na(all_CAC_diff),valid,mb,missing_map=is.na(ub_map),broad_mask,map_ok)
print(with(support,table(valid,map_ok)))
write_precise(maps,file.path(out,"megabase_map.tsv"))
write_precise(support,file.path(out,"region_support.tsv.gz"))
saveRDS(x,file.path(out,"regional.rds"))
cat(sum(x$valid),"valid bins,",sum(x$valid & x$map_ok),"with megabase support in",out,"\n")
