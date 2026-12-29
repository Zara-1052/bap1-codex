# Rscript verification/contacts/check_97d0811.R from research/R
# Anchors have seven significant tail digits, six decimal expected calls
# and written biases. Check biases and selected identities exactly. Keep
# the original 1e-5 relative check for the independent R binomial tail.
# Geometry effects use 1e-12 for differences of logs, simulated tails
# 1e-14 relative for printed digits, and meeting decisions are discrete.
source("verification/contacts/compare.R")
read <- function(name,base="97_contact_discussion/tables") fread(file.path(base,name))
study <- "../reviews/synthesis_contacts"
lab <- file.path(study,"data/lab")
record <- file.path(study,"checks")
late <- "../synthesis/hic"
checks <- list()
coordinates <- c("chr1","start1","end1","chr2","start2","end2")
checks$finest <- check_columns(read("finest_choices.tsv.gz"),read("F2_finest.tsv.gz",lab),
                                "finest call per component",coordinates)
expected <- read("F7_bias.tsv",record)
checks$bias <- check_columns(read("bias_totals.tsv"),
  expected[,.(age,group,pairs=n_hits,trans_after_mask,nonzero_pixels=pixels,underflow=both_underflow)],
  "applied trans biases",c("age","group"))
x <- read("anchor_probability.tsv.gz")
coord <- c("chr1","mid1","chr2","mid2")
snapshots <- list()
for (name in unique(x$id)) {
  old <- read(paste0(name,"_hits.csv.gz"),lab)
  setnames(old,c("fragmentMid1","fragmentMid2","p-value","q-value"),c("mid1","mid2","p_value","q"))
  snapshots[[name]] <- old
  got <- x[id==name]
  got[,ExpCC:=expected]
  checks[[name]] <- check_columns(got,old,paste(name,"both ends"),coord,
             fields=c("bias1","bias2","contactCount"))
  checks[[paste(name,"tails")]] <- check_columns(got,old,paste(name,"fitted tails"),coord,
             fields=c("p_value","q"),relative=5.001e-7)
  checks[[paste(name,"expected")]] <- check_columns(got,old,paste(name,"expectation"),coord,
             fields="ExpCC",tolerance=5.001e-7)
  alternate <- got[,.(chr1,mid1,chr2,mid2,p_value=direct)]
  checks[[paste(name,"R")]] <- check_columns(alternate,old,paste(name,"R tail"),coord,
             fields="p_value",relative=1e-5)
  stopifnot(all(is.finite(got$log_p)))
}
write_precise(x[p_value==0],"verification/contacts/97d08_underflow.tsv")

# Width changes compare the complete figure-specific query families.
cells <- read("panel_directions.tsv")[geometry!="live"]
cells[geometry=="annotation",geometry:="staged"]
reference <- read("geometry.tsv",record)
keys <- c("stage","query","target","geometry")
checks$signs <- check_columns(cells,reference,"1C and S1F peak lengths",keys,
       fields=names(cells),tolerance=1e-12,exact=c("n","hits","other_n","other_hits"))
ratios <- read("A_prevalence.tsv")[geometry!="live"]
ratios[geometry=="annotation",geometry:="staged"]
checks$A <- check_columns(ratios,reference[stage=="adult" & query=="K119ub_up" & target=="A_cmpt",
    .(geometry,n,n_A=hits,other_n,other_A=other_hits,log2OR)],"control A","geometry",
    tolerance=1e-12,exact=c("n","n_A","other_n","other_A"))
width <- read("peak_widths.tsv")
summaries <- width[,.(n=.N,staged_401bp=sum(summit_bp==401),full_median=median(full_bp))]
checks$widths <- check_columns(summaries,read("lab_widths.tsv",record)[stage=="adult" &
   assay=="K119ub" & set=="tested"],"2E widths",fields=names(summaries))

# Replay rows 29 and 35 count the column header as line one.
replayed <- read("replay.tsv",late)
replayed[,source_line:=.I+1L]
loss <- replayed[query=="K119ub_down" & target=="loops_up"]
stopifnot(identical(loss$source_line,c(29L,35L)))
families <- read("overlap_family.tsv")[geometry!="live"]
keys <- c("geometry","query","target")
checks$shuffle <- check_columns(families,replayed,"all one-million-draw families",keys,
  fields=c("n","hits","N","all_hits","OR_log","p_perm","exact_p","adj","exact_adj"),
  tolerance=0,relative=1e-14,exact=c("n","hits","N","all_hits"))
interval <- read("compare.tsv",late)[query=="K119ub_down" & target=="loops_up",
           .(geometry,n=query_n,hits=query_hits,other_n,other_hits,log2OR=log2_OR,chr_lo,chr_hi)]
checks$omitted <- check_columns(read("loop_overlap.tsv")[geometry!="live"],interval,
  "H2AK119ub loss omissions","geometry",tolerance=1e-12,exact=c("n","hits","other_n","other_hits"))
revisions <- read("overlap_changes.tsv")
stopifnot(nrow(revisions)==24,sum(revisions$call_changed)==1L,
          sum(revisions$sign_changed)==1L,!any(revisions$later_call_changed))
files <- fread(file.path(late,"sources.tsv"),colClasses=c(mtime="character"))
closed <- fread("../synthesis/data/paper_last_check.tsv",colClasses=c(utc="character"))
stopifnot(all(startsWith(files[file=="F2E.csv",mtime],"2026-12-20T03:28")),
          all(startsWith(closed$utc,"2026-12-20T05:04")),all(closed$matches))
archived <- read("F7H.csv.gz",lab)
setnames(archived,c("fragmentMid1","fragmentMid2","log2"),c("mid1","mid2","colour"))
archived[,control:=!is.na(snapshots$adult_ctrl[.SD,on=coord,which=TRUE])]
archived[,mutant:=!is.na(snapshots$adult_mut[.SD,on=coord,which=TRUE])]
archived[,selection:=fcase(control & mutant,"both",control,"control_only",mutant,"mutant_only")]
archived[,weaker:=colour<0]
checks$selected <- check_columns(read("selected_pairs.tsv.gz"),archived,"selected RING1B contacts",coord,
     fields=c("control","mutant","selection","weaker","oe_wt","oe_ko","colour"),
     tolerance=1e-10,relative=1e-10)
checks$groups <- check_columns(read("detection_groups.tsv"),read("F7H.tsv",record),
    "7H detection categories","selection",tolerance=1e-10,exact=c("n","weaker","stronger"))
alternatives <- read("ring_split.tsv","39_trans/tables")[selection=="all",
                 .(policy,pairs=n_finite,weaker=lost,percent=100*fraction_weaker)]
checks$other <- check_columns(read("alternative_calls.tsv"),alternatives,"other call populations",
    "policy",tolerance=1e-10,exact=c("pairs","weaker"))
write_comparisons(checks,"97d0811.tsv")
