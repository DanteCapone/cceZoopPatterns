env <- read.csv(input("env_metadata_all_samples.csv"))
alternative_pca <- prepare_environmental_pca(env)
pca <- prepare_environmental_pca(read.csv(input("env_metadata_just_sites_8.16.2023.csv")))
archived_pc <- t(as.matrix(read.csv(input("env_pca_dist_for_clustering_8.8.2023.csv"), row.names=1, check.names=FALSE)))
stopifnot(max(abs(100*apply(archived_pc,2,var)/sum(apply(archived_pc,2,var)) -
              100*pca$fit$sdev^2/sum(pca$fit$sdev^2))) < 1e-5)
scores <- as.data.frame(pca$fit$x[,1:2]) %>% rownames_to_column("Sample_ID_short")
station_key <- station %>% select(-PC1,-PC2) %>% left_join(scores,by="Sample_ID_short") %>% arrange(PC1) %>% mutate(Station=row_number())
markers <- map(rebuilt,~list(raw=.x$ps))
size_labels <- c("0.5"="0.2-0.5","1"="0.5-1","2"="1-2")
idx <- env$X[match(rownames(pca$input),env$Sample_ID_short)]
index_fit <- prcomp(missMDA::imputePCA(cbind(X=idx,alternative_pca$input),ncp=1)$completeObs,scale.=TRUE)
table_out(bind_rows(submitted_station_table=as_tibble(100*pca$fit$sdev^2/sum(pca$fit$sdev^2)),other_all_samples=as_tibble(100*alternative_pca$fit$sdev^2/sum(alternative_pca$fit$sdev^2)),including_index=as_tibble(100*index_fit$sdev^2/sum(index_fit$sdev^2)),.id="specification") %>% group_by(specification) %>% mutate(axis=row_number()),"PCA_variance")
table_out(inner_join(station,scores,by="Sample_ID_short",suffix=c("_historical","_rebuilt")),"station_scores")
set.seed(123)
hc <- pvclust::pvclust(t(archived_pc),method.dist="cor",method.hclust="average",nboot=1000,quiet=TRUE)
ragg::agg_png("figures/baseline/FigS1.png",width=8,height=6,units="in",res=600,background="white"); par(font.lab=2,font.sub=2)
plot(hc,hang=-1,cex=1.2,xlab="Sample ID",main="Environmental PCA Clusterings\nwith p-values (%)"); pvclust::pvrect(hc,lwd=2); dev.off()
table_out(as_tibble(hc$edges,rownames="edge"),"environment_bootstrap")
table_out(tibble(tow=rownames(archived_pc),correlation=cutree(hc$hclust,2),euclidean=cutree(hclust(dist(archived_pc),method="average"),2)),"distance_comparison","sensitivity")
historical_env <- read.csv(input("env_metadata_impute_phyloseq_6.9.2023.csv"))
repeated_env <- historical_env[,sort(environmental_variables)]
rho <- cor(repeated_env)
pv <- corrplot::cor.mtest(repeated_env)$p
pv[] <- p.adjust(as.vector(pv),"BH")
ragg::agg_png("figures/baseline/FigS2.png",width=6,height=6,units="in",res=600,background="white"); par(font.lab=2,font.sub=2)
corrplot::corrplot(rho,p.mat=pv,type="lower",order="FPC",tl.col="black",tl.cex=.85,pch.cex=.85,tl.srt=45)
dev.off()
dat <- as.data.frame(pca$imputed)
pairs <- combn(names(dat),2,simplify=FALSE)
unique_environment <- historical_env[!duplicated(historical_env$Sample_ID_short),environmental_variables]
cs <- map_dfr(pairs,function(v) {
  test <- cor.test(unique_environment[[v[1]]],unique_environment[[v[2]]])
  tibble(a=v[1],b=v[2],r=unname(test$estimate),p=test$p.value)
}) %>% mutate(BH=p.adjust(p,"BH"))
table_out(cs,"environment_correlations","corrected")
adjusted <- matrix(0,ncol(unique_environment),ncol(unique_environment),
                   dimnames=list(names(unique_environment),names(unique_environment)))
pair_indices <- cbind(match(cs$a,rownames(adjusted)),match(cs$b,colnames(adjusted)))
adjusted[pair_indices] <- cs$BH
adjusted <- adjusted + t(adjusted)
ragg::agg_png("figures/corrected/FigS2.png",width=6,height=6,units="in",res=600,background="white")
par(font.lab=2,font.sub=2)
corrplot::corrplot(cor(unique_environment),p.mat=adjusted,type="lower",order="FPC",
                   tl.col="black",tl.cex=.85,pch.cex=.85,tl.srt=45)
dev.off()
variables <- dat %>% rownames_to_column("Sample_ID_short") %>% left_join(select(station_key,Sample_ID_short,PC1),by="Sample_ID_short") %>%
 pivot_longer(all_of(environmental_variables),names_to="variable")
label_exprs <- list(
  potemp2 = "Potential~Temperature",
  density2 = "Density",
  oxy_sat = "Oxygen~Saturation",
  Sal2 = "Salinity",
  NO2 = "NO[2]",
  NO3 = "NO[3]",
  PO4 = "PO[4]",
  NH4 = "NH[4]",
  SIL = "SiO[2]",
  nitracline_depth = "Nitracline~Depth",
  fluorescence = "Fluorescence",
  hypoxia_depth = "Hypoxia~Depth",
  chl_max_depth = "Chl~Max~Depth",
  beam_depth = "Particle~Max~Depth",
  chl_max = "Chlorophyll~Max",
  mixedlayerdepths = "Mixed~Layer~Depth",
  intergrated_chl = "Integrated~Chlorophyll",
  day_night_0_1 = "Time~of~Day",
  distance_from_shore = "Distance~from~Shore",
  PAR_1_depth_adj = "Depth~of~1*\"%\"~PAR"
)
# --- Define variables to plot ---
vars_to_plot <- names(label_exprs)

# --- Assign colors per variable (suitably thematic) ---
var_colors <- c(
  potemp2 = "#d73027",             # warm for temperature
  density2 = "#666666",            # neutral gray
  oxy_sat = "#1f78b4",             # oxygen = blue
  Sal2 = "#6a3d9a",                # deep purple (salinity)
  NO2 = "#1b9e77",
  NO3 = "#33a02c",
  PO4 = "#b2df8a",
  NH4 = "#66c2a5",
  SIL = "#e6ab02",
  nitracline_depth = "#a6cee3",
  fluorescence = "#ff7f00",
  hypoxia_depth = "#cab2d6",
  chl_max_depth = "#fdbf6f",
  beam_depth = "#b15928",
  chl_max = "#f46d43",
  mixedlayerdepths = "#91bfdb",
  intergrated_chl = "#abd9e9",
  day_night_0_1 = "#000000",
  distance_from_shore = "#999999",
  PAR_1_depth_adj = "#fee08b"
)

y_axis_labels <- c(
  potemp2 = "Temperature (°C)",
  density2 = "Density (kg/m³)",
  oxy_sat = "O₂ Saturation (%)",
  Sal2 = "Salinity (PSU)",
  NO2 = "NO₂ (μmol/L)",
  NO3 = "NO₃ (μmol/L)",
  PO4 = "PO₄ (μmol/L)",
  NH4 = "NH₄ (μmol/L)",
  SIL = "SiO₂ (μmol/L)",
  nitracline_depth = "Depth (m)",
  fluorescence = "Chlorophyll-a (μg L^-1)",
  hypoxia_depth = "Depth (m)",
  chl_max_depth = "Depth (m)",
  beam_depth = "Depth (m)",
  chl_max = "Chl Max (μg/L)",
  mixedlayerdepths = "Depth (m)",
  intergrated_chl = "Integrated Chl (mg/m²)",
  day_night_0_1 = "Time (0=Day, 1=Night)",
  distance_from_shore = "Distance (km)",
  PAR_1_depth_adj = "Depth (m)"
)

env_plot_df <- variables %>% rename(Variable=variable,Value=value)
labels_for_PC1 <- distinct(env_plot_df,Sample_ID_short,PC1) %>% arrange(PC1)
bottom_row_vars <- vars_to_plot[17:20]

# Build individual plots
plot_list <- map(vars_to_plot, function(var) {
  dat <- env_plot_df %>% filter(Variable == var)

  is_bottom <- var %in% bottom_row_vars

  base_plot <- ggplot(dat, aes(x = as.factor(PC1), y = Value, group = 1)) +
    geom_line(color = var_colors[[var]], size = 0.7) +
    geom_point(color = var_colors[[var]], size = 1) +
    labs(
      x = if (is_bottom) "" else NULL,
      title = parse(text = label_exprs[[var]])
    ) +
    scale_x_discrete(labels = labels_for_PC1$Sample_ID_short) +
    theme_minimal(base_size = 9) +
    theme(
      plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
      axis.text.x = if (is_bottom) element_text(angle = 90, size = 9, hjust = 1, vjust = 0.5) else element_blank(),
      axis.ticks.x = if (is_bottom) element_line(size = 0.2) else element_blank(),
      axis.title.x = if (is_bottom) element_text(size = 9) else element_blank(),
      axis.title.y = element_text(size = 9),
      panel.grid.minor = element_blank()
    )

  # Special handling for day/night
  if (var == "day_night_0_1") {
    base_plot <- base_plot +
      scale_y_continuous(
        name = "Time of Day",
        breaks = c(0, 1),
        labels = c("Day", "Night")
      )
  } else {
    base_plot <- base_plot +
      scale_y_continuous(name = y_axis_labels[[var]])
  }

  return(base_plot)
})

# Combine in 4x5 layout
env_vars_plot <- wrap_plots(plot_list, ncol = 4, guides = "collect")



plot_out(env_vars_plot,"S3",width=11,height=9)
# Surface functional groups use the historical tow-matched metrics.
phy <- inner_join(phy_metrics, station, by="Sample_ID_short") %>% mutate(tow=reorder(Sample_ID_short,PC1))
historic_phy <- read.csv(input("phyto_metrics_df.csv")) %>% pivot_longer(matches("^(Diatom|Dinoflagellate|Haptophyte|Chlorophyte|Cryptophyte|Other)_(RRA|Hill_q0_richness)$"),names_to=c("group",".value"),names_pattern="^([^_]+)_(.*)$")
table_out(inner_join(phy_metrics,historic_phy,by=c("Sample_ID_short","group"),suffix=c("_rebuilt","_archived")) %>% select(Sample_ID_short,group,starts_with("RRA"),starts_with("Hill_q0_richness")),"surface_group_validation")
phyto_colors <- setNames(c("#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#A0A0A0"),c("Diatom","Dinoflagellate","Haptophyte","Chlorophyte","Cryptophyte","Other"))
plots <- lapply(split(phy,factor(phy$group,levels=names(phyto_colors))),function(d) {
  ratio <- max(d$Hill_q0_richness)/max(d$RRA)
  ggplot(d,aes(tow,RRA))+geom_col(fill=unname(phyto_colors[d$group[1]]))+geom_line(aes(y=Hill_q0_richness/ratio,group=1),colour=colorspace::darken(phyto_colors[d$group[1]],.35))+
    geom_point(aes(y=Hill_q0_richness/ratio),colour=colorspace::darken(phyto_colors[d$group[1]],.35),size=1)+scale_y_continuous(sec.axis=sec_axis(~.*ratio,name="ASVs"))+
    labs(title=d$group[1],x=NULL)+theme(axis.text.x=element_blank())
})
all_phy <- ggplot(phy,aes(tow,RRA,fill=group))+geom_col()+scale_fill_manual(values=phyto_colors)+theme(axis.text.x=element_text(angle=90,hjust=1))+labs(x="Tow ordered by PC1",y="Relative reads")
plot_out((wrap_plots(plots,ncol=3)/all_phy)+plot_layout(heights=c(2,1)),"S4",width=11,height=8)

  map_metadata <- read.csv(input("env_metadata_impute_phyloseq_6.2.2023_for_map.csv")) %>%
    select(Sample_ID_short, Longitude, Latitude) %>% distinct(Sample_ID_short, .keep_all = TRUE) %>%
    left_join(station_key, by = "Sample_ID_short")
  coastline <- ggplot2::map_data("state", region = "california")
  variable_key <- tibble(Variable = environmental_variables, Code = seq_along(environmental_variables),
    Label = c("Temperature", "Density", "Oxygen sat.", "Salinity", "NO2", "Nitracline", "NO3", "Fluorescence",
              "Hypoxia depth", "Chl max depth", "PO4", "Si", "NH4", "Beam depth", "Chl max", "Mixed layer",
              "Integrated chl", "Day/night", "Coast distance", "1% PAR depth"))
  loadings <- as.data.frame(pca$fit$rotation[, 1:2]) %>% rownames_to_column("Variable") %>% left_join(variable_key, by = "Variable")
  variance <- 100 * pca$fit$sdev^2 / sum(pca$fit$sdev^2)
  point_scores <- scores %>% left_join(station_key %>% select(Sample_ID_short, cycle, day_night_0_1), by = "Sample_ID_short")
  station_colours <- setNames(c("#8c271c","#ed6b5c","#f5d787","#f5a42a","#bf54b5",
    "#fbb8ff","#8387EB","#788FE7","#6D98E3","#62A1DE","#57A9DA","#4CB2D6",
    "#41BBD1","#8BC9CC","#77f2a2","#73a630","#176630"), sort(unique(point_scores$Sample_ID_short)))
  vector_scale <- 4
  p_pca <- ggplot(point_scores, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.25) +
    geom_segment(data = loadings, aes(x = 0, y = 0, xend = PC1 * vector_scale, yend = PC2 * vector_scale),
                 inherit.aes = FALSE, arrow = arrow(length = unit(1.5, "mm")), colour = "grey50", linewidth = 0.3) +
    geom_point(aes(colour = Sample_ID_short, shape = factor(day_night_0_1)), size = 3.6) +
    ggrepel::geom_text_repel(data = loadings, aes(PC1 * vector_scale, PC2 * vector_scale, label = Label),
                            inherit.aes = FALSE, size = 9 / .pt, seed = 123, max.overlaps = Inf,
                            box.padding = 0.3, min.segment.length = 0) +
    scale_colour_manual(values = station_colours, name = "Station ID") +
    scale_shape_manual(values = c("0" = 16, "1" = 17), labels = c("Day", "Night"), name = NULL) +
    labs(x = sprintf("PC1 (%.1f%%)", variance[1]), y = sprintf("PC2 (%.1f%%)", variance[2]), tag = "a") +
    theme(legend.position = "none")
  contributions <- loadings %>% mutate(PC1 = 100 * PC1^2, PC2 = 100 * PC2^2,
                                      Label = Label) %>%
    pivot_longer(c(PC1, PC2), names_to = "Axis", values_to = "Contribution")
  p_contrib <- ggplot(contributions, aes(Contribution, factor(Label, levels = rev(unique(Label))), fill = Axis)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = c(PC1 = "#9E2A2B", PC2 = "#263674"), name = NULL) +
    labs(x = "Contribution (%)", y = NULL, tag = "b") + theme(legend.position = "bottom")
  chlorophyll <- readRDS(input("chl_p2107_monthly_cache.rds")) %>%
    group_by(longitude, latitude) %>% summarise(mean_log_chlorophyll = mean(mean_log_chlorophyll), .groups = "drop")
  p_map <- ggplot() +
    geom_raster(data = chlorophyll, aes(longitude - 360, latitude, fill = exp(mean_log_chlorophyll))) +
    geom_polygon(data = coastline, aes(long, lat, group = group), fill = "grey55", colour = "grey40", linewidth = 0.2) +
    geom_point(data = map_metadata, aes(Longitude, Latitude, colour = Sample_ID_short, shape = factor(day_night_0_1)), size = 2.7) +
    scale_fill_gradientn(colours=rev(RColorBrewer::brewer.pal(11,"RdYlBu")),trans = "log10", breaks = c(0.1, 1, 10), name = "Chl a\n(mg m−3)", na.value = "white") +
    scale_colour_manual(values = station_colours, name="Station ID",guide=guide_legend(ncol=2)) +
    scale_shape_manual(values = c("0" = 16, "1" = 17), labels=c("Day","Night"),name="Day/Night") +
    coord_quickmap(xlim = c(-132, -118), ylim = c(32, 38), expand = FALSE) +
    scale_x_continuous(breaks = c(-130, -125, -120)) +
    labs(x = "Longitude", y = "Latitude", tag = "c") +
    theme(legend.position = "right", legend.key.height=unit(3,"mm"), legend.key.width = unit(4, "mm"))
  fig1 <- ((p_pca | p_contrib) + plot_layout(widths=c(1,1.1))) / p_map + plot_layout(heights=c(1,1.1))
  plot_out(fig1,"1",width=9,height=8)
  table_out(variable_key,"pca_variable_key")

  richness <- imap_dfr(markers, function(objects, marker) {
    ps <- objects$raw
    as(sample_data(ps), "data.frame") %>% rownames_to_column("Sample") %>%
      mutate(Richness = colSums(as(otu_table(ps), "matrix") > 0), Marker = ifelse(marker == "coi", "COI", "18S"))
  }) %>% mutate(cycle = factor(cycle, levels = names(cycle_cols)),
                Marker = factor(Marker, levels = c("COI", "18S"), labels = c("(a) COI", "(b) 18S")),
                Size = factor(max_size, levels = c(0.5, 1, 2), labels = size_labels))
  richness_stats <- richness %>% group_by(Marker, Size) %>%
    summarise(test = list(cor.test(PC1, Richness)), .groups = "drop") %>%
    mutate(R = map_dbl(test, ~unname(.x$estimate)), p = map_dbl(test, ~.x$p.value)) %>%
    group_by(Marker) %>% mutate(p_BH = p.adjust(p, "BH")) %>% ungroup() %>%
    mutate(label = sprintf("R = %.2f\npBH = %.3f", R, p_BH))
  table_out(richness_stats %>% select(-test),"richness_pc1_tests")
  phyto_range <- range(richness$Total_18S_Hill_q0_richness, na.rm = TRUE)
  zoo_range <- range(richness$Richness)
  scale_phyto <- function(x) (x - phyto_range[1]) / diff(phyto_range) * diff(zoo_range) + zoo_range[1]
  richness$Phyto_scaled <- scale_phyto(richness$Total_18S_Hill_q0_richness)
  missing_phyto <- richness %>%
    filter(!is.finite(Total_18S_Hill_q0_richness)) %>%
    select(Marker, Sample, Sample_ID_short, Size, PC1, Total_18S_Hill_q0_richness)
  table_out(missing_phyto,"richness_missing_phytoplankton")
  richness_panel <- function(m) {
    d <- filter(richness,Marker==m)
    ggplot(d, aes(PC1, Richness)) +
    geom_point(aes(colour = cycle, shape = factor(day_night_0_1)), size = 1.7) +
    geom_point(data = filter(d, is.finite(Phyto_scaled)), aes(y = Phyto_scaled),
               shape = 21, fill = "darkseagreen4", colour = scales::alpha("black", .25), alpha=.35, stroke=.3, size = 2) +
    geom_text(data = filter(richness_stats,Marker==m), aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = 1.03, vjust = 1.1, lineheight = 0.95, size = 9 / .pt) +

    scale_colour_manual(values = cycle_cols, name = "Cycle") +
    scale_shape_manual(values = c("0" = 7, "1" = 8), labels = c("Day", "Night"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.4)),
      sec.axis = sec_axis(~(. - zoo_range[1]) / diff(zoo_range) * diff(phyto_range) + phyto_range[1], name = "Phytoplankton ASV richness")) +
    scale_x_continuous(breaks = seq(-6, 6, 2)) +
    facet_wrap(~Size,ncol=1,labeller=as_labeller(function(z) paste(z,"mm"))) +
    labs(title=as.character(m),x = "Offshore ← PC1 → Onshore", y = "Zooplankton ASV richness") +
    theme(legend.position = "right", strip.background = element_rect(fill = "grey95"),
          axis.text.y.right = element_text(colour = "#007550"), axis.title.y.right = element_text(colour = "#007550"))
  }
  plot_out(wrap_plots(lapply(levels(richness$Marker),richness_panel),ncol=2,guides="collect"),"2",width=9,height=6)

  composition <- imap_dfr(markers, function(objects, marker) {
    psmelt(objects$raw) %>% mutate(Order = ifelse(is.na(Order) | Order == "", "other", Order)) %>%
      group_by(Sample, Sample_ID_short, max_size, PC1, Order) %>% summarise(Reads = sum(Abundance), .groups = "drop") %>%
      group_by(Sample) %>% mutate(Proportion = Reads / sum(Reads)) %>% ungroup() %>% mutate(Marker = ifelse(marker == "coi", "COI", "18S"))
  }) %>% left_join(station_key %>% select(Sample_ID_short, Station), by = "Sample_ID_short")
  top_orders <- composition %>% group_by(Marker, Order) %>% summarise(Total = sum(Proportion), .groups = "drop") %>%
    group_by(Marker) %>% slice_max(Total, n = 15, with_ties = FALSE) %>% pull(Order) %>% unique()
  composition <- composition %>% mutate(Order = ifelse(Order %in% top_orders, Order, "other"))
  order_levels <- sort(unique(composition$Order))
order_colours <- c(
  other = "#bdbdbd",                     # neutral gray
  Calanoida = "#1f78b4",                 # strong blue
  Aphragmophora = "#b3de69",             # light green (requested)
  Siphonophorae = "#cab2d6",             # lavender (requested)
  Euphausiacea = "#fc798a",              # light pink
  Amphipoda = "#4daf4a",                 # leafy green
  Halocyprida = "#fdb462",               # orange (requested)
  Cyclopoida = "#1b9e77",                # teal
  Pelagomonadales = "#3288bd",           # turquoise
  Chloropicales = "#984ea3",             # medium purple
  Diptera = "#ff7f0e",                   # orange
  Doliolida = "#f781bf",                 # raspberry
  Pteropoda = "#d62728",                 # red
  Syndiniales = "#e377c2",               # pinkish purple
  Decapoda = "#6a3d9a",                  # deep indigo
  Collodaria = "#fdb462",                # same orange as Halocyprida (OK if non-overlapping)
  Pyrosomatida = "#e7298a",              # bright pink (requested)
  Phyllodocida = "#ffed6f",              # bright yellow
  Copelata = "#a6cee3",                  # light blue
  Salpida = "#33a02c",                   # vibrant green
  Trachymedusae = "#80b1d3",             # sky blue
  Phascolosomatiformes = "#a6761d"       # golden brown
)
  composition$Order <- factor(ifelse(composition$Order %in% names(order_colours),composition$Order,"other"),levels=names(order_colours))
  composition_long <- bind_rows(
    composition %>% filter(!Order %in% c("Calanoida", "Euphausiacea")) %>% mutate(Panel = "Minority", Value = asin(sqrt(Proportion))),
    composition %>% mutate(Panel = "All", Value = Proportion)
  ) %>% mutate(Size = factor(max_size, levels = c(0.5, 1, 2), labels = size_labels),
                Panel = factor(paste(Marker, Panel),
                               levels = c("COI Minority", "COI All", "18S Minority", "18S All"),
                               labels = c("(a) COI Minority", "COI All", "(b) 18S Minority", "18S All")))
  p_composition <- ggplot(composition_long, aes(Station, Value, fill = Order)) + geom_col(width = 0.9) +
    facet_grid(Panel ~ Size, scales = "free_y") +
    scale_fill_manual(values = order_colours, name = NULL) +
    scale_x_continuous(breaks=station_key$Station,labels=station_key$Sample_ID_short) +
    labs(x = "Station rank: offshore → onshore (key in table)", y = "Read proportion / arcsine-square-root proportion") +
    guides(fill = guide_legend(ncol = 3, byrow = TRUE)) +
    theme(legend.position = "bottom", panel.spacing = unit(2, "mm"), strip.text.y = element_text(angle = 0),
          strip.background = element_rect(fill = "grey95"), legend.key.size = unit(2.5, "mm"))
  # Align both markers horizontally as in the printed comparison.
  plot_marker <- function(m) {
    panel <- p_composition
    panel$data <- filter(composition_long,Marker==m)
    panel +
      facet_grid(Panel~Size,scales="free_y",drop=TRUE) + labs(title=m) +
      theme(strip.text.y=element_blank(),axis.title.x=element_blank(),axis.text.x=element_text(angle=90,hjust=1,size=9))
  }
  plot_out((plot_marker("COI") | plot_marker("18S"))+plot_layout(guides="collect") & theme(legend.position="bottom"),"3",width=12,height=6)
