# All panel statistics use the same rows as the associated points.
cor_row <- function(d) {
  d <- filter(d,is.finite(x),is.finite(y))
  if(nrow(d)<4 || n_distinct(d$x)<2 || n_distinct(d$y)<2)
    return(tibble(n=nrow(d),tows=n_distinct(d$Sample_ID_short),r=NA_real_,r2=NA_real_,p=NA_real_,lower=NA_real_,upper=NA_real_))
  test <- cor.test(d$x,d$y)
  tibble(n=nrow(d),tows=n_distinct(d$Sample_ID_short),r=unname(test$estimate),r2=r^2,p=test$p.value,
         lower=test$conf.int[1],upper=test$conf.int[2])
}
samples <- imap_dfr(rebuilt,function(b,m) {
  a <- as(otu_table(b$ps),"matrix"); pre <- b$before_normalization[rownames(a),colnames(a)]
  md <- metadata[match(colnames(a),metadata$Sample_ID),]
  md %>% transmute(marker=m,Sample_ID_short,size_fraction_numeric,cycle,day_night_0_1,PC1,
     y=colSums(a[rowSums(a)>1,,drop=FALSE]>0),all_ASV=colSums(a>0),before=colSums(pre>0),depth=colSums(pre))
})
stopifnot(!anyDuplicated(samples[c("marker",keys)]))
table_out(samples,"richness_depth_and_singletons")
table_out(samples %>% group_by(marker,size_fraction_numeric) %>% group_modify(~cor_row(mutate(.x,x=log(depth),y=before))),"richness_depth","sensitivity")
unions <- imap_dfr(rebuilt,function(b,m) {
  a <- as(otu_table(b$ps),"matrix"); a <- a[rowSums(a)>1,,drop=FALSE]
  md <- metadata[match(colnames(a),metadata$Sample_ID),]
  map_dfr(unique(md$Sample_ID_short),function(s) tibble(marker=m,Sample_ID_short=s,
    fractions=sum(md$Sample_ID_short==s),y=sum(rowSums(a[,md$Sample_ID_short==s,drop=FALSE])>0)))
}) %>% left_join(station,by="Sample_ID_short")
size_title <- c("0.2"="0.2-0.5 mm","0.5"="0.5-1 mm","1"="1-2 mm")
panel_data <- function(d,num,version,label,metric="r2") {
  d <- filter(d,is.finite(x),is.finite(y))
  st <- d %>% group_by(marker,size_fraction_numeric) %>% group_modify(~cor_row(.x)) %>%
    group_by(marker) %>% mutate(p_BH=p.adjust(p,"BH")) %>% ungroup() %>% mutate(p_BH_all=p.adjust(p,"BH"))
  if(all(d$size_fraction_numeric=="pooled")) st$p_BH <- st$p_BH_all
  table_out(st,paste0("Fig",num,"_tests"),version)
  st$annotation <- sprintf("%s = %.2f, BH p %s",if(metric=="r2") "R²" else "r",st[[metric]],ifelse(st$p_BH<.001,"< 0.001",sprintf("= %.3f",st$p_BH)))
  marker_levels <- c("coi","18s")
  d$marker <- factor(d$marker,levels=marker_levels,labels=c("COI","18S"))
  st$marker <- factor(st$marker,levels=marker_levels,labels=c("COI","18S"))
  marker_plot <- function(m) {
    sub <- filter(d,marker==m)
    labels <- filter(st,marker==m)
    p <- ggplot(sub,aes(x,y))+geom_point(aes(fill=factor(cycle),shape=factor(day_night_0_1)),
        size=3,alpha=.9,colour="black",stroke=.6)+
      geom_text(data=labels,aes(x=Inf,y=Inf,label=annotation),hjust=1.03,vjust=1.35,size=3.2,inherit.aes=FALSE)+
      scale_fill_manual(values=cycle_cols,name="Cycle",guide=guide_legend(override.aes=list(shape=21)))+scale_shape_manual(values=c(21,24),labels=c("Day","Night"),name="Day/Night")+
      labs(title=toupper(m),x=label,y="Zooplankton ASV richness")+theme_bw(base_size=10)
    if(any(sub$size_fraction_numeric!="pooled")) p <- p+facet_wrap(~size_fraction_numeric,nrow=1,scales="free",labeller=labeller(size_fraction_numeric=as_labeller(size_title)))
    if(num=="S5") p <- p+geom_smooth(method="lm",formula=y~x,colour="black",linewidth=.5)
    p
  }
  p <- wrap_plots(lapply(levels(d$marker),marker_plot),ncol=1,guides="collect") & theme(legend.position="bottom")
  plot_out(p,num,version,8,5)
}
for (mode in c("baseline","corrected")) {
  sizes <- if(mode=="baseline") select(bio,all_of(keys),dryweight_C_mg_m2_sample) else unique_bio
  d <- inner_join(samples,sizes,by=keys,relationship="many-to-many") %>% mutate(x=log(dryweight_C_mg_m2_sample))
  panel_data(d,"S5",mode,"ln ZooScan carbon biomass (mg C per square metre)")
  if(mode=="baseline") {
    pooled <- bio %>% group_by(Sample_ID_short) %>% summarise(x=log(sum(dryweight_C_mg_m2_sample)),.groups="drop") %>%
      inner_join(unions,by="Sample_ID_short")
  } else {
    pooled <- samples %>% inner_join(sizes,by=keys,relationship="many-to-one") %>%
      group_by(marker,Sample_ID_short) %>% summarise(matched=n(),x=log(sum(dryweight_C_mg_m2_sample)),.groups="drop") %>%
      inner_join(unions,by=c("marker","Sample_ID_short")) %>% filter(matched==3,fractions==3)
  }
  panel_data(mutate(pooled,size_fraction_numeric="pooled"),"S7",mode,"ln pooled ZooScan carbon biomass (mg C per square metre)","r")
}
cross <- inner_join(samples,phy_rich,by="Sample_ID_short") %>% mutate(x=phyto)
panel_data(cross,"S6","baseline","Surface eukaryotic richness")
panel_data(cross,"S8","baseline","Surface eukaryotic richness","r")
aggregated <- inner_join(unions,phy_rich,by="Sample_ID_short") %>% mutate(x=phyto,size_fraction_numeric="pooled")
panel_data(aggregated,"S9","baseline","Surface eukaryotic richness","r")
panel_data(filter(aggregated,fractions==3),"S9","corrected","Surface eukaryotic richness (three fractions available)","r")
# A cycle-adjusted comparison estimates a within-cycle pattern. Retain transect identities.
blocked <- function(d) {
  d <- d[complete.cases(d[c("x","y","cycle")]),]
  f <- lm(y~factor(cycle)+x,d); a <- coef(summary(f))
  tibble(n=nrow(d),cycles=n_distinct(d$cycle),slope=a["x","Estimate"],p=a["x","Pr(>|t|)"])
}
table_out(bind_rows(biomass=inner_join(samples,unique_bio,by=keys)%>%mutate(x=log(dryweight_C_mg_m2_sample)),phyto=cross,.id="test") %>%
  group_by(test,marker,size_fraction_numeric) %>% group_modify(~blocked(.x)) %>% group_by(test,marker) %>% mutate(p_BH=p.adjust(p,"BH")),"within_cycle_richness","sensitivity")
