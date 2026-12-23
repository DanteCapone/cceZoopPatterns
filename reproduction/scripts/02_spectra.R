# Refit archived bins first so changes in the image-processing chain can be localized.
fit_spectra <- function(bins) {
  bins %>% group_by(Sample_ID_short) %>% filter(n()>=3) %>%
    group_modify(~{
      fit <- lm(log10_biomass_normalized ~ log10_w, data=.x)
      tibble(slope=unname(coef(fit)[2]),intercept=unname(coef(fit)[1]),r2=summary(fit)$r.squared,bins=nrow(.x))
    }) %>% ungroup() %>% left_join(station,by="Sample_ID_short")
}
archive_bins <- read.csv(input("normalized_biomass_spectrum_data_esd.csv"))
archive_slopes <- read.csv(input("normalized_biomass_spectrum_slopes_esd.csv"))
base_slopes <- fit_spectra(archive_bins)
delta <- inner_join(base_slopes,archive_slopes,by="Sample_ID_short",suffix=c("",".saved"))
stopifnot(nrow(delta)==nrow(archive_slopes),max(abs(delta$slope-delta$slope.saved))<1e-8)
table_out(base_slopes,"NBSS")
individuals <- zoo$individuals %>% filter(!is.na(Sample_ID_short),is.finite(dryweight_C_ug),dryweight_C_ug>0)
# The historical metadata join multiplied each image by its number of fraction records.
tow_copies <- count(metadata_input,Sample_ID_short,name="copies")
individuals <- left_join(individuals,tow_copies,by="Sample_ID_short")
bin_individuals <- function(lower,upper,n_bins=NULL,area=TRUE) {
  breaks <- if (is.null(n_bins)) {
    proposed <- lower*2^(0.333*seq(0,ceiling(log2(upper/lower)/0.333)))
    c(proposed[proposed<upper],upper)
  } else exp(seq(log(lower),log(upper),length.out=n_bins+1L))
  breaks[c(1,length(breaks))] <- c(lower,upper)
  individuals %>% mutate(bin=cut(dryweight_C_ug,breaks,labels=FALSE,include.lowest=TRUE),
    mass=if(area) dryweight_C_ug*sample_conc else dryweight_C_ug/1000*copies) %>%
    filter(!is.na(bin),is.finite(mass),mass>0) %>% group_by(Sample_ID_short,bin) %>%
    summarise(B=sum(mass),objects=n(),.groups="drop") %>% mutate(width=diff(breaks)[bin],
      log10_w=log10(sqrt(breaks[bin]*breaks[bin+1L])),
      log10_biomass_normalized=log10(B/width+if(area) 0 else 1e-9))
}
historical_bins_from_images <- bin_individuals(.6,80,area=FALSE)
table_out(historical_bins_from_images,"NBSS_image_validation")
schemes <- list(raw_legacy=historical_bins_from_images,extended=bin_individuals(.6,80),
  core=bin_individuals(8,80),extended_five=bin_individuals(.6,80,5),core_five=bin_individuals(8,80,5),
  stated_lower=bin_individuals(.3,80))
spectra <- bind_rows(c(list(archived=base_slopes),lapply(schemes,fit_spectra)),.id="scheme")
table_out(spectra,"NBSS_binning","sensitivity")
correct_slopes <- filter(spectra,scheme=="extended")
env_fit <- function(d) {
  map_dfr(c("PC1","distance_from_shore"),function(x) map_dfr(c("slope","intercept"),function(y) {
    dx <- d[[x]]; dy <- d[[y]]
    map_dfr(1:2,function(degree) {
      f <- lm(dy~poly(dx,degree,raw=TRUE)); s <- summary(f); F <- s$fstatistic
      tibble(predictor=x,outcome=y,degree,n=nobs(f),R2=s$r.squared,beta=coef(f)[2],
        p=pf(F[1],F[2],F[3],lower.tail=FALSE))
    })
  }))
}
sensitivity <- spectra %>% group_by(scheme) %>% group_modify(~{
  d <- .x
  cases <- c(list(all=d,without_two_named=filter(d,!Sample_ID_short %in% c("C2-T9-H19","CT2-T4-H39")),
    fit_R2_at_least_half=filter(d,r2>=.5)),setNames(lapply(d$Sample_ID_short,function(s) filter(d,Sample_ID_short!=s)),paste0("omit_",d$Sample_ID_short)))
  imap_dfr(cases,function(dat,lab) if(nrow(dat)>=5) mutate(env_fit(dat),sample_set=lab))
}) %>% ungroup()
table_out(sensitivity,"NBSS_environment_influence","sensitivity")
for (version in c("baseline","corrected")) {
  bins <- if(version=="baseline") archive_bins else schemes$extended
  slopes <- if(version=="baseline") base_slopes else correct_slopes
  bins <- bins %>% mutate(Sample_ID_short=factor(Sample_ID_short,levels=arrange(slopes,PC1)$Sample_ID_short))
  labels <- slopes %>% mutate(Sample_ID_short=factor(Sample_ID_short,levels=levels(.env$bins$Sample_ID_short)),label=sprintf("m = %.2f, R² = %.2f",slope,r2))
  bins <- bins %>% select(-any_of(c("cycle","day_night_0_1"))) %>% left_join(select(station,Sample_ID_short,cycle,day_night_0_1),by="Sample_ID_short") %>% mutate(Sample_ID_short=factor(Sample_ID_short,levels=levels(labels$Sample_ID_short)))
  p <- ggplot(bins,aes(log10_w,log10_biomass_normalized))+geom_point(aes(colour=cycle,shape=factor(day_night_0_1)),size=1.3)+scale_colour_manual(values=cycle_cols,name="Cycle")+scale_shape_manual(values=c(16,17),labels=c("Day","Night"),name="Time of day")+theme_bw()+
    geom_smooth(method="lm",formula=y~x,se=FALSE,colour="black",linewidth=.45)+geom_text(data=labels,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.02,vjust=1.25,size=9/.pt)+facet_wrap(~Sample_ID_short,ncol=6)+theme(legend.position="bottom")+
    labs(title="Normalized biomass size spectrum by tow, ordered by PC1",x="log10 individual mass (micrograms C)",y=if(version=="baseline") "log10 scanned mass (mg C) per microgram C" else "log10 areal carbon per unit mass (per square metre)")
  plot_out(p,"S14",version,10,6)
  panel <- function(x,y,quadratic=FALSE) {
    p <- ggplot(slopes,aes(.data[[x]],.data[[y]],fill=factor(cycle),shape=factor(day_night_0_1)))+
      geom_point(size=2.8)+scale_fill_manual(values=cycle_cols,name="Cycle")+scale_shape_manual(values=c(21,24),labels=c("Day","Night"),name="Time of day")
    axis_labels <- c(PC1="Environmental PC1",distance_from_shore="Distance from shore (km)",slope="NBSS slope",intercept="NBSS intercept")
    p <- p + labs(x=axis_labels[[x]],y=axis_labels[[y]])
    test <- cor.test(slopes[[x]],slopes[[y]])
    p <- p+annotate("text",x=Inf,y=Inf,hjust=1.03,vjust=1.4,label=sprintf("r = %.2f, p = %.3f",test$estimate,test$p.value),size=3)
    if(quadratic) p <- p+geom_smooth(aes(group=1),method="lm",formula=y~poly(x,2),colour="black",linewidth=.5)
    p
  }
  plot_out((panel("PC1","slope",TRUE)|panel("PC1","intercept",TRUE))/panel("intercept","slope")+plot_layout(guides="collect"),"S15",version)
  plot_out(panel("distance_from_shore","slope")/panel("distance_from_shore","intercept")+plot_layout(guides="collect"),"S16",version)
}
tax_sizes <- zoo$individuals %>% filter(object_annotation_category %in% c("Calanoida","Chaetognatha","Cyclopoida","Eucalanidae","Euphausiacea","Hydrozoa","Ostracoda","Poecilostomatoida","Polychaeta","tetrazoid")) %>%
  group_by(Sample_ID_short,PC1,cycle,day_night_0_1,object_annotation_category) %>%
  summarise(across(c(esd_mm,dryweight_C_ug),list(median=~median(.x,na.rm=TRUE),mean=~mean(.x,na.rm=TRUE),sd=~sd(.x,na.rm=TRUE))),.groups="drop")
for (v in c("esd_mm","dryweight_C_ug")) {
  med <- paste0(v,"_mean"); spread <- paste0(v,"_sd")
  tax_tests <- tax_sizes %>% group_by(object_annotation_category) %>% group_modify(~{
    test <- cor.test(.x$PC1,.x[[med]])
    tibble(n=unname(test$parameter)+2,r=unname(test$estimate),r2=r^2,p=test$p.value)
  }) %>% ungroup() %>% mutate(p_BH=p.adjust(p,"BH"),label=sprintf("R² = %.2f, p = %.2g",r2,p))
  table_out(tax_tests,paste0(if(v=="esd_mm") "FigS10" else "FigS11","_tests"))
  p <- ggplot(tax_sizes,aes(PC1,.data[[med]]))+geom_errorbar(aes(ymin=pmax(0,.data[[med]]-replace_na(.data[[spread]],0)),ymax=.data[[med]]+replace_na(.data[[spread]],0)),width=0)+
    geom_point(aes(fill=cycle,shape=day_night_0_1),size=2)+geom_text(data=tax_tests,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=-.03,vjust=1.3,size=9/.pt)+
    labs(x="Offshore ← PC1 → Onshore",y=if(v=="esd_mm") "Mean ESD (mm)" else "Mean individual carbon (µg C)")+scale_shape_manual(values=c(21,24),labels=c("Day","Night"),name="Time of day")+scale_fill_manual(values=cycle_cols,name="Cycle")+
    facet_wrap(~object_annotation_category,scales="free_y",ncol=3)+theme(strip.background=element_blank())
  plot_out(p,if(v=="esd_mm") "S10" else "S11")
}
table_out(tax_sizes,"imaged_taxon_sizes")
