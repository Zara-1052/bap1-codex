# 56_pilot/section_56pi01_pilot_grid.R
# What strand information was available in each of the four male WGBS pilots?
# Unit: a common CpG in a clean 500 bp window, with a possible missing strand.
# Inputs: 01f donor roster, 53g population, 53f reference identity, 56d biological libraries,
# 01b–c measured evoC counts. Uses the full eligible grid before the tail restriction.
# Outputs: 56_pilot/chromosomes/*.rds, tables/coverage.tsv and tables/pilot_donors.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi01_pilot_grid.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/pilot_assays.R")
dir.create(pilot_folder,recursive=TRUE,showWarnings=FALSE)
dir.create(pilot_chromosomes,recursive=TRUE,showWarnings=FALSE)
cross <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
pilot <- read.delim("56_direction/tables/files_pilot.tsv")
he <- read.delim("56_direction/tables/files_WGBS.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Source order is two controls followed by two mutants in reversed
# batch order. Mouse 3139 and mouse 3391 both recur in adult batch 1.
donors <- cross[match(pilot$sample,cross$pilot),c("tag","pilot","batch","sex","condition","sample","em_sample")]
print(donors)
stopifnot(identical(pilot$sample,pilot_ids),identical(donors$pilot,pilot_ids),
          all(donors$batch==pilot_batch),all(donors$sex=="M"),
          all(he$sample==c("GSM4154655","GSM4154659","GSM4154663","GSM4154667")))
write_precise(donors,file.path(pilot_folder,"pilot_donors.tsv"))
inputs <- c(pilot_ids,he$sample)
observations <- setNames(lapply(inputs,function(id) readRDS(file.path("56_direction",paste0(id,".rds")))),inputs)
# Recover an integer call matrix, preserving zero depth. The selected
# grid uses one-based R positions even though a genomic position is base zero.
calls_at <- function(ids,chr,grid) {
  x <- array(0L,c(length(grid),length(ids),2L,2L),
          dimnames=list(NULL,ids,c("plus","minus"),c("m","n")))
  for (id in ids) x[,id,,] <- observations[[id]][[chr]][grid,,,drop=FALSE]
  stopifnot(min(x)>=0,all(x[,,,"m"]<=x[,,,"n"]))
  x
}

# 2. First keep every CpG measured by at least one pilot mouse. Include
# other classes of windows as well as age-dependent gains and losses.
# Use the actual sequence of each covered site, including its strand.
assemble <- function(chr) {
  population <- word_population(chr)
  grid <- population$sub
  full <- calls_at(pilot_ids,chr,grid)
  has_call <- which(rowSums(full[,,,"n"])>0)
  depth <- full[has_call,,,"n"]
  site <- grid[has_call]
  group <- population$region[has_call]
  age <- calls_at(he$sample,chr,site)
  agree <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))[site]
  known <- agree & minimum_count(age[,,,"n"])>0L
  # Both ages use the same support. The younger and older external
  # animals never set a pilot genotype label.
  panels <- data.frame(pos=population$grid[site],grid=site,region=group,
      start=population$windows$start[group],code=population$code[has_call],
      shift=population$shift[has_call],agree,known)
  stopifnot(all(panels$pos%/%500L*500L==panels$start),all(diff(panels$pos)>0L))
  # 3. Recompute the adult dyad mean from the original integer counts.
  # For a given genotype and batch, average the female and male pools
  # after dividing by their own classified depths.
  population$sub <- site
  laboratory <- lab_measurements(chr,population)[,paste0("total",8:15)]
  if (chr=="chr19") {
    print(head(panels))
    print(head(laboratory))
  }
  baseline <- cbind(ctrl1=(laboratory[,1]+laboratory[,3])/2,ctrl2=(laboratory[,2]+laboratory[,4])/2,
                  mut1=(laboratory[,5]+laboratory[,7])/2,mut2=(laboratory[,6]+laboratory[,8])/2)
  # The historical P20 end convention remains available alongside
  # the 53j2 sensitivity using the full annotated gene interval.
  alternatives <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$full_end
  saveRDS(list(sites=panels,pilot=full[has_call,,,,drop=FALSE],external=age,
      control=baseline[,1:2],mutant=baseline[,3:4],masks=population$masks,full_end=alternatives),
      file.path(pilot_chromosomes,paste0(chr,".rds")))
  cat(chr,length(grid),"eligible,",length(site),"seen at least once\n")
  data.frame(chrom=chr,sample=pilot_ids,eligible=length(grid),any_mouse=length(site),he=sum(known),
       plus=colSums(depth[,,1]>0),minus=colSums(depth[,,2]>0),both=colSums(pmin(depth[,,1],depth[,,2])>0),
       one=colSums((depth[,,1]>0)!=(depth[,,2]>0)),row.names=NULL)
}
by_chrom <- parallel::mclapply(autosomes,assemble,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chrom,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chrom[[bad[1]]])
support <- bind_rows(by_chrom)
print(support %>% group_by(sample) %>% summarise(across(eligible:one,sum)))
write_precise(support,file.path(pilot_folder,"coverage.tsv"))
cat(nrow(support),"mouse and chromosome records saved in",pilot_folder,"\n")
