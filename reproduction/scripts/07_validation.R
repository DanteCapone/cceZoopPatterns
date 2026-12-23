# Compare posterior classifications on matched taxon and fraction keys.
for (num in c("7","S17")) {
  base <- read_csv(file.path("tables","baseline",paste0("Fig",num,"_archived_posterior.csv")),show_col_types=FALSE) %>%
    select(marker,taxon,size,archive_mean=mean,archive_lo=lo,archive_hi=hi)
  fresh <- read_csv(file.path("tables","sensitivity",paste0("Fig",num,"_refits.csv")),show_col_types=FALSE)
  compare <- left_join(fresh,base,by=c("marker","taxon","size")) %>%
    mutate(archived_call=case_when(archive_lo>0~1L,archive_hi<0~ -1L,!is.na(archive_lo)~0L),
           new_call=case_when(lo>0~1L,hi<0~ -1L,!is.na(lo)~0L))
  table_out(compare,paste0("Fig",num,"_coefficient_comparison"),"sensitivity")
  table_out(compare %>% group_by(marker,specification,size) %>%
    summarise(draws=min(draws),taxa=n(),comparable=sum(!is.na(archived_call+new_call)),
      supported=sum(abs(new_call),na.rm=TRUE),agreement=sum(new_call==archived_call,na.rm=TRUE),.groups="drop"),
    paste0("Fig",num,"_agreement"),"sensitivity")
}
taxonomic_labels <- map_dfr(names(rebuilt),function(m) read.csv(input(paste0("taxa_",m,"_holo_qc.csv"))) %>% mutate(marker=m))
named_count <- function(x) n_distinct(x[!is.na(x) & !tolower(trimws(x)) %in% c("","other","species","genus","unidentified","unassigned")])
table_out(taxonomic_labels %>% filter(Order %in% c("Calanoida","Euphausiacea")) %>% group_by(Order) %>%
  summarise(marker_features=n_distinct(marker,Hash),named_species=named_count(Species),named_genera=named_count(Genus),.groups="drop"),"two_marker_orders")
# Expected richness when subsampling each community to the smallest retained library of its marker.
fixed_depth <- imap_dfr(rebuilt,function(obj,m){
  a <- obj$before_normalization[phyloseq::taxa_names(obj$ps),phyloseq::sample_names(obj$ps),drop=FALSE]
  a <- a[rowSums(a)>1,,drop=FALSE]; size <- min(colSums(a))
  tibble(marker=m,Sample_ID=colnames(a),reference_depth=size,
         expected=as.numeric(vegan::rarefy(t(a),sample=size))) %>%
    left_join(select(metadata,Sample_ID,Sample_ID_short,size_fraction_numeric,cycle),by="Sample_ID")
})
table_out(fixed_depth,"expected_richness","sensitivity")
for (test in c("biomass","surface")) {
  d <- if(test=="biomass") left_join(fixed_depth,unique_bio,by=keys) %>% mutate(x=log(dryweight_C_mg_m2_sample)) else left_join(fixed_depth,phy_rich,by="Sample_ID_short") %>% mutate(x=phyto)
  table_out(d %>% mutate(y=expected) %>% group_by(marker,size_fraction_numeric) %>% group_modify(~cor_row(.x)) %>%
    group_by(marker) %>% mutate(p_BH=p.adjust(p,"BH")),paste0("equal_depth_",test),"sensitivity")
}
# Across fractions, differences in richness within a tow remove its common intercept.
# Restrict to tows with complete size series. The planned contrast is largest minus smallest.
slopes_by_size <- cross %>% filter(size_fraction_numeric %in% c(.2,1)) %>%
  select(marker,Sample_ID_short,cycle,x,size_fraction_numeric,y) %>%
  pivot_wider(names_from=size_fraction_numeric,values_from=y,names_prefix="rich") %>% drop_na(rich0.2,rich1) %>%
  mutate(y=rich1-rich0.2)
table_out(slopes_by_size %>% group_by(marker) %>% group_modify(~blocked(.x)) %>% ungroup() %>% mutate(p_BH=p.adjust(p,"BH")),"cross_trophic_large_minus_small","sensitivity")
table_out(tax_sizes %>% group_by(object_annotation_category) %>% group_modify(~bind_rows(
  ESD=cor_row(mutate(.x,x=PC1,y=esd_mm_median)),carbon=cor_row(mutate(.x,x=PC1,y=dryweight_C_ug_median)),
  carbon_slope_archived=cor_row(inner_join(.x,select(base_slopes,Sample_ID_short,slope),by="Sample_ID_short")%>%mutate(x=slope,y=dryweight_C_ug_median)),
  carbon_slope_areal=cor_row(inner_join(.x,select(correct_slopes,Sample_ID_short,slope),by="Sample_ID_short")%>%mutate(x=slope,y=dryweight_C_ug_median)),.id="relationship")) %>%
  group_by(relationship) %>% mutate(p_BH=p.adjust(p,"BH")),"ZooScan_taxon_tests","sensitivity")
# CAP used saved PC2 values that differ from the station-only PCA in Figure 1.
for (m in names(rebuilt)) {
  A <- t(as(otu_table(rebuilt[[m]]$index),"matrix"))
  md <- metadata %>% filter(Sample_ID %in% rownames(A)) %>%
    left_join(distinct(archived_biomass,across(all_of(keys)),dryweight_C_mg_m2_sample),by=keys) %>%
    drop_na(PC1,PC2,Total_18S_Hill_q0_richness,dryweight_C_mg_m2_sample,max_size) %>%
    select(-PC2) %>% left_join(select(scores,Sample_ID_short,PC2),by="Sample_ID_short")
  hel <- vegan::decostand(A[md$Sample_ID,,drop=FALSE],"hellinger")
  fit <- vegan::capscale(hel~PC1+Total_18S_Hill_q0_richness+PC2+dryweight_C_mg_m2_sample+max_size,data=md,distance="bray")
  set.seed(123)
  out <- as.data.frame(anova(fit,by="terms",permutations=999)) %>% rownames_to_column("term") %>%
    mutate(n=nrow(md),adj_R2=vegan::RsquareAdj(fit)$adj.r.squared)
  table_out(out,paste0("CAP_figure1_PC2_",m),"sensitivity")
}
# Sensitivity to defining the scanned fraction at the physical mesh level.
fractions <- prepare_ecotaxa_esd(scan_raw) %>%
  distinct(sample_id,acq_min_mesh,replicate,acq_sub_part) %>%
  group_by(sample_id,acq_min_mesh) %>% summarise(scanned=sum(1/acq_sub_part),.groups="drop")
scan_coverage <- individuals %>% left_join(fractions,by=c("sample_id","acq_min_mesh")) %>%
  mutate(physical_weight=as.numeric(object_depth_max)/(as.numeric(sample_tot_vol)*scanned))
coverage <- scan_coverage %>% group_by(Sample_ID_short) %>% summarise(objects=n(),different_weights=sum(abs(physical_weight-sample_conc)>1e-9,na.rm=TRUE),
  below_0.2=sum(esd_mm<.2),.groups="drop")
table_out(coverage,"physical_scan_coverage","sensitivity")
bounds <- c(.6*2^(.333*(0:21)),80)
mesh_bins <- scan_coverage %>% mutate(bin=cut(dryweight_C_ug,bounds,labels=FALSE,include.lowest=TRUE)) %>%
  filter(!is.na(bin),is.finite(physical_weight),physical_weight>0) %>% group_by(Sample_ID_short,bin) %>%
  summarise(B=sum(dryweight_C_ug*physical_weight),.groups="drop") %>%
  mutate(log10_w=log10(sqrt(bounds[bin]*bounds[bin+1])),log10_biomass_normalized=log10(B/diff(bounds)[bin]))
mesh_slopes <- fit_spectra(mesh_bins)
table_out(mesh_slopes,"NBSS_physical_scan_slopes","sensitivity")
table_out(env_fit(mesh_slopes),"NBSS_physical_scan_environment","sensitivity")
# Audit the descriptive environmental ranges and loadings directly.
table_out(as_tibble(pca$imputed,rownames="tow") %>% pivot_longer(-tow,names_to="variable") %>%
  group_by(variable) %>% summarise(min=min(value),max=max(value),tow_min=tow[which.min(value)],tow_max=tow[which.max(value)],.groups="drop"),"environment_ranges")
table_out(as.data.frame(pca$fit$rotation[,1:2]) %>% rownames_to_column("variable") %>%
  mutate(PC1_contribution=100*PC1^2,PC2_contribution=100*PC2^2),"environment_loadings")
