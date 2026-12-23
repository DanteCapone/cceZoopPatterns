# The surface tow/cast crosswalk is preserved in the archived sample metadata.
ps_reference <- readRDS(input("ps_surface_18s.rds"))
tow_map <- as(sample_data(ps_reference),"data.frame")
depth_m <- as.numeric(sub(".*_", "",tow_map$sample_id_phyto))
stopifnot(!anyDuplicated(tow_map$sample_id_phyto),all(is.finite(depth_m) & depth_m<=5))
phy_raw <- read_tsv(input("18SV9_count_tax.tsv"),locale=locale(encoding="latin1"),show_col_types=FALSE)
names(phy_raw)[1] <- "Hash"
names(phy_raw) <- tolower(sub("^P2107_","",names(phy_raw))); names(phy_raw)[1] <- "Hash"
counts <- as.matrix(phy_raw[tow_map$sample_id_phyto])
dimnames(counts) <- list(phy_raw$Hash,rownames(tow_map))
ref <- as(otu_table(ps_reference),"matrix")
stopifnot(all(ref==counts[rownames(ref),colnames(ref)]))
tax <- select(phy_raw,Hash,pr2_taxon) %>% separate(pr2_taxon,
  c("Kingdom","Supergroup","Phylum","Clade","Class","Order","Family","Genus","Species"),sep=";\\s*",extra="drop",fill="right") %>%
  filter(Kingdom!="Bacteria",Clade!="Metazoa")
phy_counts <- counts[tax$Hash,,drop=FALSE]
group <- with(tax,case_when(
  Class %in% c("Mediophyceae","Coscinodiscophyceae","Bacillariophyceae","Diatomeae_X")~"Diatom",
  Clade=="Dinoflagellata" & !Class %in% c("Oxyrrhea","Syndiniales")~"Dinoflagellate",
  Class %in% c("Prymnesiophyceae","Haptophyta_X","Haptophyta_XX","Haptophyta_Clade_HAP2","Haptophyta_Clade_HAP4")~"Haptophyte",
  Class %in% c("Chlorophyta_X","Mamiellophyceae","Chlorophyceae","Prasinodermophyceae","Ulvophyceae","Pyramimonadophyceae","Chlorarachniophyceae","Prasino-Clade-9")~"Chlorophyte",
  Class %in% c("Cryptophyceae","Cryptophyceae:nucl")~"Cryptophyte",TRUE~"Other"))
station_ids <- gsub("[.]","-",colnames(phy_counts))
phy_metrics <- map_dfr(unique(group),function(g) {
  a <- phy_counts[group==g,,drop=FALSE]
  tibble(Sample_ID_short=station_ids,group=g,RRA=colSums(a)/colSums(phy_counts),Hill_q0_richness=colSums(a>0))
})
phy_rich <- tibble(Sample_ID_short=station_ids,phyto=colSums(phy_counts[rowSums(phy_counts)>1,,drop=FALSE]>0))
table_out(mutate(phy_rich,unfiltered_reads=colSums(counts),retained_reads=colSums(phy_counts),all_ASVs=colSums(phy_counts>0),CTD=tow_map$sample_id_phyto,depth_m=depth_m),"surface_match")
table_out(phy_metrics,"surface_groups")
