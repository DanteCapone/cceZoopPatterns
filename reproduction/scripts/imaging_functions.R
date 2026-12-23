ecotaxa_columns <- c(
  "object_id", "object_depth_max", "object_annotation_status",
  "object_annotation_category", "object_annotation_hierarchy", "object_area",
  "object_major", "object_minor", "object_feret", "object_area_exc",
  "sample_id", "sample_tot_vol", "acq_id", "acq_min_mesh",
  "acq_sub_part", "acq_scan_date"
)

read_ecotaxa_export <- function(path) {
  message("Reading EcoTaxa export: ", basename(path))
  result <- readr::read_tsv(
    path,
    col_select = dplyr::all_of(ecotaxa_columns),
    locale = readr::locale(encoding = "Latin1"),
    na = c("", "NA", "NaN"),
    show_col_types = FALSE,
    progress = interactive(),
    name_repair = "minimal"
  )
  missing <- setdiff(ecotaxa_columns, names(result))
  if (length(missing)) stop("EcoTaxa export is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  result
}

prepare_zooscan_metadata <- function(path) {
  metadata <- read.csv(path, check.names = TRUE) %>%
    mutate(
      sample_id = tolower(str_replace_all(Sample_ID_short, "-", "_")),
      PC1 = as.numeric(PC1),
      cycle = as.character(cycle),
      day_night_0_1 = as.character(day_night_0_1)
    ) %>%
    select(sample_id, Sample_ID_short, PC1, cycle, day_night_0_1) %>%
    distinct(sample_id, .keep_all = TRUE)
  if (anyDuplicated(metadata$sample_id)) stop("Metadata contains duplicate station IDs.", call. = FALSE)
  metadata
}

prepare_ecotaxa_esd <- function(data) {
  data %>%
    mutate(
      sample_tot_vol = if_else(sample_tot_vol == 9999, 279, as.numeric(sample_tot_vol)),
      replicate = case_when(
        str_detect(acq_id, "_d1_|d1_") ~ "d1",
        str_detect(acq_id, "_d2_|d2_") ~ "d2",
        TRUE ~ NA_character_
      ),
      acq_scan_date = as.Date(as.character(acq_scan_date), format = "%Y%m%d")
    ) %>%
    group_by(sample_id, acq_min_mesh) %>%
    filter(if (any(acq_scan_date >= as.Date("2023-02-24"), na.rm = TRUE)) {
      acq_scan_date >= as.Date("2023-02-24")
    } else TRUE) %>%
    ungroup() %>%
    filter(
      object_annotation_status == "validated",
      !str_detect(object_annotation_hierarchy, regex("not-living", ignore_case = TRUE))
    ) %>%
    mutate(
      process_particle_pixel_size_mm = 0.0106,
      object_feret = as.numeric(object_feret) * process_particle_pixel_size_mm,
      area_mm2 = as.numeric(object_area) * process_particle_pixel_size_mm^2,
      esd_mm = 2 * sqrt(area_mm2 / pi),
      size_fraction = case_when(
        esd_mm <= 0.5 ~ "0.2-0.5",
        esd_mm <= 1 ~ "0.5-1",
        esd_mm <= 2 ~ "1-2",
        esd_mm <= 5 ~ ">2",
        TRUE ~ NA_character_
      ),
      size_fraction_numeric = recode(size_fraction, "0.2-0.5" = 0.2, "0.5-1" = 0.5,
                                     "1-2" = 1, ">2" = 2, .default = NA_real_),
      sample_id = str_replace_all(sample_id, "-", "_"),
      sample_id = recode(sample_id,
                         "c2_t1_h36" = "ct2_t1_h36", "ct1_t8_h10" = "c1_t8_h10",
                         "ct2_t9_h19" = "c2_t9_h19", "c3_bt6_h25" = "c3_t6_h25"),
      object_annotation_category = if_else(
        str_detect(object_annotation_category, "calyptopis"),
        "Euphausiacea", object_annotation_category
      )
    ) %>%
    filter(
      !object_annotation_category %in% c(
        "part<Crustacea", "dark<sphere", "multiple organisms", "head<Chaetognatha",
        "egg<Actinopterygii", "other<living", "Insecta"
      ),
      !(acq_min_mesh == 200 & is.na(replicate)),
      !is.na(size_fraction)
    ) %>%
    group_by(sample_id, acq_min_mesh) %>%
    mutate(acq_sub_part = min(as.numeric(acq_sub_part), na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(acq_sub_part = case_when(
      sample_id == "c2_t8_h18" & acq_min_mesh == 200 & replicate %in% c("d1", "d2") ~ 100,
      sample_id == "ct1_t4_h31" & acq_min_mesh == 200 & replicate %in% c("d1", "d2") ~ 40,
      sample_id == "ct1_t4_h31" & acq_min_mesh == 1000 & replicate %in% c("d1", "d2") ~ 20,
      TRUE ~ as.numeric(acq_sub_part)
    ))
}

derive_zooscan_summaries <- function(ecotaxa, metadata) {
  processed <- prepare_ecotaxa_esd(ecotaxa)

  esd_stats <- processed %>%
    group_by(sample_id, size_fraction, size_fraction_numeric) %>%
    summarise(
      median_esd_mm = median(esd_mm, na.rm = TRUE),
      mean_esd_mm = mean(esd_mm, na.rm = TRUE),
      sd_esd_mm = sd(esd_mm, na.rm = TRUE),
      n_objects = n(), .groups = "drop"
    ) %>%
    left_join(metadata, by = "sample_id")

  scanned_fraction <- processed %>%
    distinct(sample_id, size_fraction, acq_min_mesh, replicate, acq_sub_part) %>%
    mutate(acq_sub_part_fraction = 1 / acq_sub_part) %>%
    group_by(sample_id, size_fraction, acq_min_mesh) %>%
    summarise(acq_sub_part_combined = sum(acq_sub_part_fraction, na.rm = TRUE), .groups = "drop")

  concentration <- processed %>%
    group_by(sample_id, size_fraction, acq_min_mesh) %>%
    summarise(
      object_depth_max = mean(as.numeric(object_depth_max), na.rm = TRUE),
      sample_tot_vol = mean(as.numeric(sample_tot_vol), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(scanned_fraction, by = c("sample_id", "size_fraction", "acq_min_mesh")) %>%
    mutate(sample_conc = object_depth_max / (sample_tot_vol * acq_sub_part_combined))

  individuals <- processed %>%
    filter(object_annotation_category != "Eumalocostraca") %>%
    left_join(concentration, by = c("sample_id", "size_fraction", "acq_min_mesh"),
              suffix = c("", "_summary")) %>%
    individual_carbon() %>%
    mutate(
      dryweight_C_mg = dryweight_C_ug / 1000,
      dryweight_C_mg_m2 = dryweight_C_mg * sample_conc,
      abundance_m2 = sample_conc
    ) %>%
    left_join(metadata, by = "sample_id")

  biomass <- individuals %>%
    group_by(sample_id, Sample_ID_short, size_fraction, size_fraction_numeric,
             object_annotation_category, PC1, cycle, day_night_0_1) %>%
    summarise(
      dryweight_C_mg_m2_taxa = sum(dryweight_C_mg_m2, na.rm = TRUE),
      abundance_m2 = sum(abundance_m2, na.rm = TRUE), .groups = "drop"
    ) %>%
    group_by(sample_id, Sample_ID_short, size_fraction, size_fraction_numeric,
             PC1, cycle, day_night_0_1) %>%
    mutate(
      dryweight_C_mg_m2_sample = sum(dryweight_C_mg_m2_taxa, na.rm = TRUE),
      total_m2 = sum(abundance_m2, na.rm = TRUE),
      biomass_prop_taxa = dryweight_C_mg_m2_taxa / dryweight_C_mg_m2_sample,
      relative_abundance = abundance_m2 / total_m2,
      dryweight_C_mg_m2_taxa_mean = dryweight_C_mg_m2_taxa,
      abundance_m2_mean = abundance_m2
    ) %>%
    ungroup()

  list(individuals = individuals, esd = esd_stats, biomass = biomass)
}

safe_cor <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3 || length(unique(x[keep])) < 2) return(c(R = NA_real_, p = NA_real_))
  test <- cor.test(x[keep], y[keep], method = "pearson")
  c(R = unname(test$estimate), p = test$p.value)
}

make_zooscan_figure4 <- function(esd, biomass) {
  size_levels <- c("0.2-0.5", "0.5-1", "1-2", ">2")
  size_labels <- c("0.2-0.5" = "0.2\u20130.5 mm", "0.5-1" = "0.5\u20131 mm",
                   "1-2" = "1\u20132 mm", ">2" = "2\u20135 mm")
  cycle_colours <- c("1" = "#0072B2", "2" = "#009E73", "3" = "#D55E00",
                     "T1" = "#E69F00", "T2" = "#CC79A7")
  station_key <- bind_rows(
    esd %>% select(Sample_ID_short, PC1),
    biomass %>% select(Sample_ID_short, PC1)
  ) %>%
    filter(!is.na(Sample_ID_short), is.finite(PC1)) %>%
    distinct(Sample_ID_short, .keep_all = TRUE) %>%
    arrange(PC1) %>% mutate(Station = row_number())

  esd_plot_data <- esd %>%
    filter(is.finite(PC1), is.finite(median_esd_mm)) %>%
    mutate(Size = factor(size_fraction, size_levels, unname(size_labels[size_levels])),
           cycle = factor(cycle, levels = names(cycle_colours)))
  esd_tests <- esd_plot_data %>%
    group_by(Size) %>%
    summarise(result = list(safe_cor(PC1, median_esd_mm)), .groups = "drop") %>%
    mutate(R = vapply(result, `[[`, numeric(1), "R"),
           p = vapply(result, `[[`, numeric(1), "p"),
           p_BH = p.adjust(p, "BH"),
           p_label = if_else(p_BH < 0.001, "pBH < 0.001", sprintf("pBH = %.3f", p_BH)),
           label = sprintf("R = %.2f; %s", R, p_label))
  annotations <- esd_plot_data %>% distinct(Size) %>%
    left_join(esd_tests %>% select(Size, label), by = "Size") %>%
    mutate(x = -Inf, y = Inf)

  p_esd <- ggplot(esd_plot_data, aes(PC1, median_esd_mm)) +
    geom_smooth(method = "lm", se = TRUE, colour = "grey35", linewidth = 0.45) +
    geom_errorbar(aes(ymin = pmax(0, median_esd_mm - replace_na(sd_esd_mm, 0)),
                      ymax = median_esd_mm + replace_na(sd_esd_mm, 0)),
                  width = 0, colour = "black", linewidth = 0.25) +
    geom_point(aes(fill = cycle, shape = day_night_0_1),
               colour = "black", stroke = 0.3, size = 1.8) +
    geom_label(data = annotations, aes(x, y, label = label), inherit.aes = FALSE,
               hjust = -0.05, vjust = 1.05, size = 9 / .pt,
               fill = scales::alpha("white", 0.9), linewidth = 0,
               label.padding = unit(0.3, "mm")) +
    facet_wrap(~Size, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = cycle_colours, name = "Cycle", drop = FALSE) +
    scale_shape_manual(values = c("0" = 21, "1" = 24), labels = c("Day", "Night"), name = NULL) +
    guides(
      fill = guide_legend(override.aes = list(shape = 21, size = 2)),
      shape = guide_legend(override.aes = list(fill = "grey75", size = 2))
    ) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3),
                       expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = "Offshore \u2190 PC1 \u2192 Onshore", y = "Median ESD (mm)", tag = "a") +
    theme_classic(base_size = 9) +
    theme(
      text = element_text(size = 9), axis.text = element_text(size = 9),
      axis.title = element_text(size = 9), legend.text = element_text(size = 9),
      legend.title = element_text(size = 9), strip.text = element_text(size = 9),
      plot.tag = element_text(size = 10, face = "bold"),
      legend.position = "bottom", strip.background = element_rect(fill = "grey95"),
      panel.spacing = unit(2.5, "mm")
    )

  top_taxa <- biomass %>% group_by(object_annotation_category) %>%
    summarise(total = sum(relative_abundance,na.rm=TRUE) + sum(biomass_prop_taxa,na.rm=TRUE), .groups = "drop") %>%
    slice_max(total, n = 12, with_ties = FALSE) %>% pull(object_annotation_category)
  biomass_plot_data <- biomass %>%
    left_join(station_key, by = c("Sample_ID_short", "PC1")) %>%
    filter(!is.na(Station), size_fraction %in% size_levels) %>%
    mutate(
      Size = factor(size_fraction, size_levels, unname(size_labels[size_levels])),
      Taxon = if_else(object_annotation_category %in% top_taxa,
                      object_annotation_category, "Other")
    )
  taxa_colours <- c(setNames(c("#9edae5","#98df8a","#1f77b4","#fc798a","#CDA4DE","#2E8B57",
                                  "#ff7f0e","#66CDAA","#ffaec9","#9467bd","#e377c2","#8c564b")[seq_along(top_taxa)],top_taxa),Other="#B3B3B3")
  biomass_plot_data$Taxon <- factor(biomass_plot_data$Taxon,levels=names(taxa_colours))
  biomass_tests <- biomass_plot_data %>% distinct(Size, Sample_ID_short, PC1, dryweight_C_mg_m2_sample) %>%
    group_by(Size) %>% summarise(n=n(), result=list(safe_cor(PC1,dryweight_C_mg_m2_sample)),.groups="drop") %>%
    mutate(r=map_dbl(result,"R"),r2=r^2,p=map_dbl(result,"p"),p_BH=p.adjust(p,"BH"),
           label=sprintf("R² = %.2f, BH p = %.3f",r2,p_BH)) %>% select(-result)
  p_biomass <- ggplot(biomass_plot_data,
                      aes(Station, dryweight_C_mg_m2_taxa_mean, fill = Taxon)) +
    geom_col(width = 0.9) +
    geom_text(data=biomass_tests,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=-.04,vjust=1.2,size=9/.pt) +
    facet_wrap(~Size, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = taxa_colours, name = NULL) +
    scale_x_continuous(breaks = station_key$Station,labels=station_key$Sample_ID_short) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
    labs(x = "Station rank: offshore \u2192 onshore", y = "Carbon biomass (mg m\u22122)", tag = "b") +
    theme_classic(base_size = 9) +
    theme(
      text = element_text(size = 9), axis.text = element_text(size = 9),
      axis.title = element_text(size = 9), legend.text = element_text(size = 9),
      legend.title = element_text(size = 9), strip.text = element_text(size = 9),
      plot.tag = element_text(size = 10, face = "bold"),
      legend.position = "bottom", strip.background = element_rect(fill = "grey95")
    ) +
    guides(fill = guide_legend(ncol = 3, byrow = TRUE))

  list(
    plot = p_esd / p_biomass + plot_layout(heights = c(0.9, 1.1)),
    esd_tests = esd_tests %>% select(-result),
    biomass_tests = biomass_tests,
    station_key = station_key
  )
}
