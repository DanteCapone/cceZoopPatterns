library(vegan)
simper_taxa <- list(); ord_plots <- list(); indicators <- list(); maps <- list()
background <- read.csv(input("monthly_composite_predicted_PC1.csv")) %>% group_by(longitude,latitude) %>%
  summarise(predicted_PC1=mean(predicted_PC1,na.rm=TRUE),.groups="drop")
locations <- read.csv(input("env_metadata_impute_phyloseq_6.2.2023_for_map.csv")) %>% distinct(Sample_ID_short,Longitude,Latitude)
for (m in names(rebuilt)) {
  raw <- rebuilt[[m]]$ps; idx <- rebuilt[[m]]$index
  community <- t(as(otu_table(idx),"matrix"))
  md <- metadata %>% filter(Sample_ID %in% rownames(community)) %>%
    left_join(distinct(read.csv(input("zooscan_by_sample_biomass_esd.csv")),across(all_of(keys)),dryweight_C_mg_m2_sample),by=keys,relationship="many-to-one") %>%
    drop_na(PC1,PC2,Total_18S_Hill_q0_richness,dryweight_C_mg_m2_sample,max_size)
  stopifnot(!anyDuplicated(md$Sample_ID))
  hel <- decostand(community[md$Sample_ID,,drop=FALSE],"hellinger")
  fit <- capscale(hel~PC1+Total_18S_Hill_q0_richness+PC2+dryweight_C_mg_m2_sample+max_size,data=md,distance="bray")
  set.seed(123)
  extract_test <- function(a) as.data.frame(a) %>% rownames_to_column("term")
  overall <- extract_test(anova(fit,permutations=999))
  overall$n <- nrow(hel); overall$adj_R2 <- RsquareAdj(fit)$adj.r.squared
  table_out(overall,paste0("CAP_overall_",m))
  terms <- extract_test(anova(fit,by="terms",permutations=999)) %>%
    mutate(proportion_constrained=ifelse(term=="Residual",NA,SumOfSqs/sum(SumOfSqs[term!="Residual"])))
  table_out(terms,paste0("CAP_sequential_",m))
  within <- extract_test(anova(fit,by="margin",permutations=how(blocks=factor(md$Sample_ID_short),nperm=999)))
  table_out(filter(within,term=="max_size"),paste0("CAP_within_tow_size_",m),"sensitivity")
  # Move entire tows together within a cycle. Only exchange tows with identical observed fractions.
  perm_key <- md %>% group_by(Sample_ID_short,cycle) %>% summarise(pattern=paste(sort(max_size),collapse=","),.groups="drop")
  strata <- split(perm_key$Sample_ID_short,interaction(perm_key$cycle,perm_key$pattern,drop=TRUE))
  design <- paste(md$Sample_ID_short,md$max_size)
  permutations <- t(replicate(999,{
    shuffle <- unlist(lapply(strata,function(ids) setNames(sample(ids),ids)),use.names=FALSE)
    names(shuffle) <- unlist(strata,use.names=FALSE)
    match(paste(shuffle[md$Sample_ID_short],md$max_size),design)
  }))
  non_identity <- apply(permutations,1,function(x) any(x!=seq_len(nrow(md))))
  perm <- unique(permutations[non_identity,,drop=FALSE])
  if(nrow(perm)) table_out(mutate(extract_test(anova(fit,by="margin",permutations=perm)),distinct_shuffles=nrow(perm)) %>%
    filter(term %in% c("PC1","PC2","Total_18S_Hill_q0_richness")),paste0("CAP_whole_tows_",m),"sensitivity")
  xy <- as.data.frame(scores(fit,display="sites",choices=1:2))
  xy <- bind_cols(md,xy)
  set.seed(123); xy$cluster <- kmeans(xy[c("CAP1","CAP2")],4,nstart=50)$cluster
  labs <- xy %>% group_by(cluster) %>% summarise(small=sum(max_size==.5),fraction=mean(max_size==.5),n=n(),pc=mean(PC1),.groups="drop") %>%
    arrange(desc(small),desc(fraction),desc(n),cluster) %>% mutate(small_group=row_number()<=2) %>% arrange(desc(small_group),desc(pc),desc(small),cluster)
  xy$cluster <- factor(match(xy$cluster,labs$cluster))
  table_out(select(xy,Sample_ID,Sample_ID_short,max_size,cycle,PC1,CAP1,CAP2,cluster),paste0("CAP_scores_",m))
  si <- summary(simper(hel,xy$cluster,permutations=999),ordered=TRUE)
  all_si <- imap_dfr(si,~as.data.frame(.x) %>% rownames_to_column("taxon") %>% mutate(comparison=.y))
  table_out(all_si,paste0("SIMPER_",m))
  tax <- as(tax_table(idx),"matrix")
  allowed <- rownames(tax)[!is.na(tax[,"Order"]) & tax[,"Order"]!="other" & !is.na(tax[,"Genus"]) & !tax[,"Genus"] %in% c("","other")]
  top <- filter(all_si,taxon %in% allowed) %>% group_by(comparison) %>% arrange(desc(average),.by_group=TRUE) %>%
    filter(row_number()==1 | cumsum(average)/sum(average)<=.8) %>% slice_head(n=10) %>%
    ungroup() %>% filter(m!="coi" | average>.01) %>% mutate(signed=ifelse(ava>avb,average,-average))
  simper_taxa[[m]] <- unique(top$taxon)
  cluster_colours <- setNames(RColorBrewer::brewer.pal(4,"Set2"),1:4)
  vectors <- as.data.frame(scores(fit,display="bp")) %>% rownames_to_column("term")
  # CAP axis signs are arbitrary. Orient the COI hulls as in the submitted display.
  display_sites <- xy
  if(m=="coi") {
    display_sites$CAP2 <- -display_sites$CAP2
    vectors$CAP2 <- -vectors$CAP2
  }
  hulls <- display_sites %>% group_by(cluster) %>% slice(chull(CAP1,CAP2)) %>% ungroup()
  centers <- display_sites %>% group_by(cluster) %>% summarise(across(c(CAP1,CAP2),median),.groups="drop")
  perc <- 100 * fit$CCA$eig / sum(fit$CCA$eig)
  cap <- ggplot(display_sites,aes(CAP1,CAP2))+
    geom_polygon(data=hulls,aes(fill=cluster,colour=cluster,group=cluster),alpha=.5,show.legend=FALSE)+
    geom_point(aes(fill=cluster,shape=factor(max_size)),size=3,alpha=.8)+
    scale_shape_manual(values=c(21,22,24),labels=c("0.2–0.5","0.5–1","1–2"),name="Size class (mm)")+
    scale_fill_manual(values=cluster_colours,guide="none")+scale_colour_manual(values=cluster_colours,guide="none")+
    geom_segment(data=vectors,aes(x=0,y=0,xend=CAP1,yend=CAP2),inherit.aes=FALSE,
                 colour="grey40",arrow=arrow(length=unit(2,"mm")))+
    ggrepel::geom_label_repel(data=vectors,aes(CAP1*.92,CAP2*.92,label=term),size=9/.pt,
                             box.padding=.5,seed=123,label.padding=unit(.12,"lines"))+
    ggrepel::geom_label_repel(data=centers,aes(CAP1,CAP2,label=cluster,fill=cluster),size=10/.pt,
                             fontface="bold",alpha=.85,seed=123,show.legend=FALSE)+
    labs(x=sprintf("CAP1 (%.1f%%)",perc[1]),y=sprintf("CAP2 (%.1f%%)",perc[2]),tag="A")+
    theme_minimal()+theme(panel.grid=element_blank(),legend.position="bottom")
  sub <- filter(top,comparison %in% c("1_2","3_4","1_3","2_4"))
  sub <- sub %>% mutate(comparison=factor(comparison,levels=c("1_2","3_4","1_3","2_4")),higher=if_else(ava>avb,substr(comparison,1,1),substr(comparison,3,3)))
  bars <- ggplot(sub,aes(signed,reorder(taxon,signed),fill=higher))+geom_col(colour="black",linewidth=.2)+scale_fill_manual(values=cluster_colours)+theme_light(base_size=10)+geom_errorbar(aes(xmin=signed-sd,xmax=signed+sd),width=.2,orientation="y")+
    facet_grid(comparison~.,scales="free_y",space="free_y")+labs(x="Contribution to dissimilarity",y=NULL,tag="B")+theme(legend.position="none",axis.text.y=element_text(size=9,face="italic"),strip.background=element_rect(fill="#2E3440"),strip.text=element_text(colour="white"))
  plot_out(cap+bars+plot_layout(widths=c(1,1.4)),if(m=="coi") "6" else "S12",width=10,height=8)
  if(m=="coi") {
    long <- as.data.frame(community[,simper_taxa[[m]],drop=FALSE]) %>% rownames_to_column("Sample_ID") %>%
      pivot_longer(-Sample_ID,names_to="taxon",values_to="index") %>% left_join(metadata,by="Sample_ID")
    taxa_color_map_coi <- c(
  "Calanus pacificus" = "#1f77b4",
  "Calanoida" = "#aec7e8",
  "Neocalanus gracilis" = "#ff7f0e",
  "Pleuromamma a. edentata" = "#2ca02c",
  "Clausocalanus furcatus" = "#d62728",
  "Ctenocalanus vanus" = "#9467bd",
  "Candacia bipinnata" = "#8c564b",
  "Nanomia bijuga" = "#e377c2",
  "Eucalanus californicus" = "#7f7f7f",
  "Lensia campanella" = "#bcbd22",
  "Nematoscelis difficilis" = "#17becf",
  "Euchaeta marina" = "#ff9896",
  "Euphausia pacifica" = "#98df8a",
  "Rosacea cymbiformis" = "#c5b0d5",
  "Paraeuchaeta rubra" = "#c49c94",
  "Mecynocera clausi" = "#f7b6d2",
  "Ditrichocorycaeus anglicus" = "#dbdb8d",
  "Acrocalanus monachus" = "#9edae5"
)
    extra <- setdiff(sort(unique(long$taxon)),names(taxa_color_map_coi))
    if(length(extra)) taxa_color_map_coi <- c(taxa_color_map_coi,setNames(scales::hue_pal()(length(extra)),extra))
    long <- mutate(long,size=factor(max_size,levels=c(.5,1,2),labels=c("0.2–0.5 mm","0.5–1 mm","1–2 mm")))
    curves <- ggplot(long,aes(PC1,index,colour=taxon))+
      geom_point(aes(shape=size),alpha=.6,size=2)+
      geom_smooth(aes(linetype=size),method="loess",formula=y~x,se=TRUE,linewidth=.7,alpha=.2)+
      scale_colour_manual(values=taxa_color_map_coi,guide="none")+
      scale_shape_manual(values=c(21,22,24),name="Size fraction")+
      scale_linetype_manual(values=c("solid","dashed","dotted"),name="Size fraction")+
      facet_wrap(~taxon,ncol=3,scales="free_y")+labs(x="Offshore ← PC1 → Onshore",y="eDNA index")+
      theme_classic()+theme(strip.background=element_rect(fill="#2E3440"),strip.text=element_text(colour="white"),legend.position="bottom")
    plot_out(curves,"S13",width=9,height=12)
  }
  set.seed(123); ord <- metaMDS(phyloseq::distance(raw,"bray"),trace=FALSE)
  sites <- as.data.frame(scores(ord,display="sites")) %>% rownames_to_column("Sample_ID") %>% left_join(metadata,by="Sample_ID")
  ord_plots[[m]] <- ggplot(sites,aes(NMDS1,NMDS2))+geom_point(aes(fill=cycle,shape=factor(max_size)),size=3,stroke=.4)+
    stat_ellipse(aes(colour=factor(day_night_0_1)),linewidth=.8)+scale_colour_manual(values=c("0"="#FDB863","1"="#5E3C99"),labels=c("Day","Night"),name="Day/Night")+scale_fill_manual(values=cycle_cols,name="Cycle",guide=guide_legend(override.aes=list(shape=21)))+scale_shape_manual(values=c(21,22,24),labels=c("0.2–0.5","0.5–1","1–2"),name="Size class (mm)")+labs(title=toupper(m))
  rank <- if(m=="coi") "Species" else "Genus"
  ps <- tax_glom(raw,rank); tt <- as(tax_table(ps),"matrix")
  labels <- tt[,rank]
  if(m=="18s") {
    tt[tt=="other"] <- NA_character_
    labels <- coalesce(tt[,"Species"],tt[,"Genus"],if_else(!is.na(tt[,"Family"]),paste("Unidentified",tt[,"Family"]),NA_character_),if_else(!is.na(tt[,"Order"]),paste("Unidentified",tt[,"Order"]),NA_character_),"Unidentified Taxon")
  }
  keep <- if(m=="coi") !is.na(labels) & !grepl("other|NA|^Species$|^$",labels,ignore.case=TRUE) else rep(TRUE,length(labels))
  a <- t(as(otu_table(ps),"matrix")[keep,,drop=FALSE]); colnames(a) <- make.unique(labels[keep])
  sm <- metadata[match(rownames(a),metadata$Sample_ID),]
  ind <- function(a,region,control) {
    it <- indicspecies::multipatt(a,factor(region),control=control)
    as.data.frame(it$sign) %>% rownames_to_column("taxon") %>% mutate(marker=m,p_BH=p.adjust(p.value,"BH"),index_product=stat^2,
      group=case_when(s.onshore==1 & s.offshore==0~"Onshore",s.offshore==1 & s.onshore==0~"Offshore",TRUE~"Both"),
      selected=p.value<.05 & stat>ifelse(m=="coi",.6,.4))
  }
  set.seed(123); ind_rows <- ind(a,sm$offshore_onshore,how(nperm=999))
  ind_rows$order <- tt[keep,"Order"][match(ind_rows$taxon,colnames(a))]
  indicators[[m]] <- filter(ind_rows,selected,group!="Both")
  table_out(ind_rows,paste0("IndVal_",m))
  complete <- names(which(table(sm$Sample_ID_short)==3))
  use <- sm$Sample_ID_short %in% complete
  pooled <- rowsum(a[use,,drop=FALSE],sm$Sample_ID_short[use]); st <- station[match(rownames(pooled),station$Sample_ID_short),]
  table_out(ind(pooled,st$offshore_onshore,how(blocks=factor(st$cycle),nperm=999)),paste0("IndVal_whole_tows_",m),"sensitivity")
  top5 <- names(sort(taxa_sums(rebuilt[[m]]$grouped),decreasing=TRUE))[1:5]
  maps[[m]] <- as.data.frame(community[,top5,drop=FALSE]) %>% rownames_to_column("Sample_ID") %>% pivot_longer(-Sample_ID,names_to="taxon",values_to="index") %>%
    left_join(metadata,by="Sample_ID") %>% group_by(Sample_ID_short,taxon) %>% summarise(index=mean(index),.groups="drop") %>% left_join(locations,by="Sample_ID_short") %>% mutate(marker=m,order=tax[taxon,"Order"])
}
plot_out(wrap_plots(ord_plots,ncol=2,guides="collect"),"S18",width=9,height=5)
all_ind <- bind_rows(indicators)
palette_named <- c(
  "Aphragmophora"    = "#2ca02c",
  "Calanoida"        = "#9edae5",
  "Euphausiacea"     = "#fc798a",
  "Siphonophorae"    = "#c5b0d5",
  "Teuthida"         = "#ff9896",
  "Halocyprida"      = "#ff7f0e",
  "Amphipoda"        = "#1f77b4",
  "Chloropicales"    = "#17becf",
  "Cyclopoida"       = "#d62728",
  "Doliolida"        = "#bcbd22",
  "Pelagomonadales"  = "#9467bd",
  "Trachymedusae"    = "#8c564b",
  "other"            = "gray60"
)
map_data <- bind_rows(maps) %>% mutate(order=coalesce(order,"other"),
  label=if_else(taxon %in% all_ind$taxon,paste0(taxon," *"),taxon))
missing_orders <- setdiff(sort(unique(c(all_ind$order,map_data$order))),names(palette_named))
if(length(missing_orders)) {
  extra <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(12,"Set3"))(length(missing_orders))
  palette_named <- c(palette_named,setNames(extra,missing_orders))
}
dots <- ggplot(all_ind,aes(group,reorder(taxon,stat),size=stat,shape=marker,fill=order))+
  geom_point(stroke=.3)+scale_shape_manual(values=c(coi=21,"18s"=24),labels=c("18S","COI"),name="Barcode")+
  scale_fill_manual(values=palette_named,name="Order")+scale_size_continuous(range=c(1,5),name="Indicator value")+
  guides(fill=guide_legend(override.aes=list(shape=21,size=3)))+labs(x=NULL,y=NULL,tag="a")+
  theme_bw(base_size=10)+theme(axis.text.y=element_text(size=9,face="italic"),legend.position="left")
taxon_map <- function(marker_name) {
  d <- filter(map_data,marker==marker_name)
  bubbles <- lapply(split(d,d$order),function(rows) {
    geom_point(data=rows,aes(Longitude,Latitude,size=index),shape=21,fill=palette_named[[rows$order[1]]],
               colour="black",stroke=.2,alpha=.95)
  })
  ggplot()+geom_raster(data=background,aes(longitude,latitude,fill=predicted_PC1))+
    geom_contour(data=background,aes(longitude,latitude,z=predicted_PC1),breaks=0,linewidth=.25,colour="black")+
    geom_polygon(data=ggplot2::map_data("state",region="california"),aes(long,lat,group=group),
                 fill=NA,colour="grey60",linewidth=.3)+bubbles+
    scale_fill_gradientn(colours=rev(RColorBrewer::brewer.pal(11,"RdYlBu")),name="PC1")+
    scale_size_continuous(limits=c(0,1),range=c(0,3),name="Index")+
    coord_fixed(1.3,xlim=c(-132,-117),ylim=c(32,39))+
    facet_wrap(~label,ncol=1)+labs(title=toupper(marker_name),x="Longitude",y="Latitude")+
    theme_bw(base_size=10)+theme(panel.grid=element_blank(),strip.text=element_text(face="bold.italic"))
}
maps_panel <- (taxon_map("coi") | taxon_map("18s")) + plot_layout(guides="collect")
plot_out((dots | maps_panel)+plot_layout(widths=c(1.1,1)),"5",width=13,height=9)
